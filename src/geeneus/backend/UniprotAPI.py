# UniProt and InterPro access layer (private)
#
# Copyright 2012-2026 by Alex Holehouse - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu

"""Fetch UniProtKB entries, turn their XML into ProteinObjects, and get Pfam
domain coordinates from InterPro.

UniProt entries are fetched in batches through the REST API's
``/uniprotkb/accessions`` endpoint and matched back to the requested
accessions by the ``<accession>`` elements in each entry (UniProt silently
drops accessions it doesn't know, so position in the reply means nothing).

Isoform sequences are rebuilt locally from the entry's splice-variant
features, so they cost no extra requests. UniProt XML doesn't include domain
coordinates, so those come from InterPro, but only when someone asks for them.
"""

import logging
import xml.etree.ElementTree as ET
from collections.abc import Iterator, Mapping, MutableMapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Final

import requests

from .Accessions import (
    SWISSPROT_LOCUS_LABEL,
    UNKNOWN_CODE,
    ID_type,
    uniprot_query_accession,
)
from .Isoforms import IsoformDescription, SpliceEvent, build_isoforms
from .Networking import INTERPRO, UNIPROT, HttpClient, NetworkError
from .ProteinObject import UNIPROT_DATABASE, ProteinObject, build_deletion, build_substitution

logger = logging.getLogger(__name__)

UNIPROT_NAMESPACE: Final = "http://uniprot.org/uniprot"
NS: Final = {"u": UNIPROT_NAMESPACE}
ENTRY_TAG: Final = f"{{{UNIPROT_NAMESPACE}}}entry"

# keep the default namespace (rather than "ns0:") when we write entries back
# out as raw XML strings
ET.register_namespace("", UNIPROT_NAMESPACE)

# Source: https://rest.uniprot.org/docs/ (UniProtKB "accessions" endpoint)
UNIPROT_ACCESSIONS_URL: Final = "https://rest.uniprot.org/uniprotkb/accessions"

# The accessions endpoint only finds entries by their *primary* accession. An
# old accession that's been merged into another entry (so it's now one of that
# entry's secondary accessions) gets nothing back, so we look for those
# afterwards by searching the sec_acc field. Checked December 2026: B4DY49,
# merged into P42685, gets an empty reply from the accessions endpoint but
# P42685 from a sec_acc search.
# Source: https://www.uniprot.org/help/query-fields
UNIPROT_SEARCH_URL: Final = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_SECONDARY_ACCESSION_FIELD: Final = "sec_acc"

# Search results come at most 500 to a page (UniProt's own error message for
# more: "'size' must be less than or equal to 500"), each linking to the next
# with a Link header. Source: https://www.uniprot.org/help/pagination
UNIPROT_SEARCH_PAGE_SIZE: Final = 500

# The accessions endpoint accepts at most 1000 accessions per request (its
# own error message: "Only '1000' accessions are allowed in each request").
# Entries are ~50-150 kB of XML each, so we ask for 100 at a time to keep
# each reply to around 10 MB.
UNIPROT_BATCH_SIZE: Final = 100

# Pfam was retired in 2023 and its data now lives in InterPro.
# Source: https://interpro-documentation.readthedocs.io/en/latest/api.html
INTERPRO_PFAM_URL_TEMPLATE: Final = "https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/{accession}/"


class UniprotAPIException(Exception):
    """Raised when a UniProt entry is missing data we rely on."""


@dataclass
class UniprotFetchResult:
    """What came back from a batch UniProt lookup.

    Attributes
    ----------
    records : dict of str to ProteinObject
        Parsed records keyed by the requested accession.
    failed : set of str
        Requested accessions we couldn't retrieve or parse.

    Requested accessions in neither collection weren't found by UniProt.
    """

    records: dict[str, ProteinObject] = field(default_factory=dict)
    failed: set[str] = field(default_factory=set)


# ==========================================================================
# UniProt XML parsing


def _text(element: ET.Element | None) -> str:
    """Return an element's text (empty string if there's no element or text).

    Parameters
    ----------
    element : Element or None
        XML element.

    Returns
    -------
    str
        Stripped text content.
    """
    if element is None or element.text is None:
        return ""
    return element.text.strip()


def entry_accessions(entry: ET.Element) -> list[str]:
    """Return every accession (primary first, then secondary) of an entry.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.

    Returns
    -------
    list of str
        Upper-case accessions.
    """
    return [_text(accession).upper() for accession in entry.findall("u:accession", NS)]


def _protein_name(entry: ET.Element, accession: str) -> str:
    """Return the recommended (or failing that, submitted) full name.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.
    accession : str
        Accession, for error messages.

    Returns
    -------
    str
        The protein's full name.

    Raises
    ------
    UniprotAPIException
        If the entry doesn't have exactly one ``<protein>`` element or names
        no protein at all.
    """
    proteins = entry.findall("u:protein", NS)
    if len(proteins) != 1:
        raise UniprotAPIException(f"Expected one 'protein' element for {accession}, found {len(proteins)}")

    for name_path in ("u:recommendedName/u:fullName", "u:submittedName/u:fullName"):
        full_name = _text(proteins[0].find(name_path, NS))
        if full_name:
            return full_name

    raise UniprotAPIException(f"Unable to find a protein name in the UniProt entry for {accession}")


def _canonical_sequence(entry: ET.Element, accession: str) -> tuple[str, str]:
    """Return the canonical sequence (lower case) and its version.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.
    accession : str
        Accession, for error messages.

    Returns
    -------
    tuple of (str, str)
        ``(sequence, version)``.

    Raises
    ------
    UniprotAPIException
        If the entry has no sequence.
    """
    sequence_element = entry.find("u:sequence", NS)
    if sequence_element is None or not sequence_element.text:
        raise UniprotAPIException(f"No sequence in the UniProt entry for {accession}")

    sequence = "".join(sequence_element.text.split()).lower()
    return sequence, sequence_element.get("version", "1")


def _gene_name(entry: ET.Element) -> str:
    """Return the entry's gene name.

    The primary name of the first ``<gene>`` element is used, falling back to
    its first listed name.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.

    Returns
    -------
    str
        Gene name, or an empty string if the entry names no gene.
    """
    gene = entry.find("u:gene", NS)
    if gene is None:
        return ""

    names = gene.findall("u:name", NS)
    for name in names:
        if name.get("type") == "primary":
            return _text(name)
    return _text(names[0]) if names else ""


def _gene_id(entry: ET.Element) -> str:
    """Return the NCBI GeneID cross-reference of an entry.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.

    Returns
    -------
    str
        The GeneID, or an empty string if there isn't one.
    """
    reference = entry.find("u:dbReference[@type='GeneID']", NS)
    return reference.get("id", "") if reference is not None else ""


def _typed_accession(accession: str) -> tuple[str, str] | None:
    """Pair an accession with its type name, if it's a recognised type.

    Parameters
    ----------
    accession : str
        Any accession.

    Returns
    -------
    tuple of (str, str) or None
        ``(type, accession)``, or None for unrecognised accessions.
    """
    type_code, type_name = ID_type(accession)
    if type_code == UNKNOWN_CODE:
        return None
    return str(type_name), accession


def _other_accessions(entry: ET.Element) -> list[tuple[str, str]]:
    """List the accessions an entry is known by.

    Covers the entry's own accessions, its entry name (as a Swissprot-Locus),
    EMBL protein IDs and RefSeq/IPI cross references - the same set as
    earlier geeneus versions, now as ``(type, accession)`` pairs to match
    NCBI-derived records.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.

    Returns
    -------
    list of (str, str)
        Sorted, de-duplicated ``(type, accession)`` pairs.
    """
    candidates = entry_accessions(entry)

    for reference in entry.findall("u:dbReference[@type='EMBL']", NS):
        for prop in reference.findall("u:property[@type='protein sequence ID']", NS):
            candidates.append(prop.get("value", ""))

    for reference in entry.findall("u:dbReference", NS):
        if reference.get("type") in ("RefSeq", "IPI"):
            candidates.append(reference.get("id", ""))

    typed_accessions = {pair for pair in map(_typed_accession, candidates) if pair is not None}

    entry_name = _text(entry.find("u:name", NS))
    if entry_name:
        typed_accessions.add((SWISSPROT_LOCUS_LABEL, entry_name))
    return sorted(typed_accessions)


def _species(entry: ET.Element) -> str | None:
    """Return the scientific name of the source organism.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.

    Returns
    -------
    str or None
        Scientific name, or None if the entry doesn't give one.
    """
    name = entry.find("u:organism/u:name[@type='scientific']", NS)
    return _text(name) if name is not None else None


def _host(entry: ET.Element, accession: str) -> str:
    """Return the viral host as ``"Scientific name (Common name)"``.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.
    accession : str
        Accession, for error messages.

    Returns
    -------
    str
        Host description, or ``"N/A"`` for non-viral proteins.

    Raises
    ------
    UniprotAPIException
        If there's an ``organismHost`` element that names no organism.
    """
    host = entry.find("u:organismHost", NS)
    if host is None:
        return "N/A"

    scientific_name = _text(host.find("u:name[@type='scientific']", NS))
    common_name = _text(host.find("u:name[@type='common']", NS))
    if scientific_name and common_name:
        return f"{scientific_name} ({common_name})"
    if scientific_name or common_name:
        return scientific_name or common_name

    raise UniprotAPIException(f"'organismHost' in the UniProt entry for {accession} names no organism")


def _taxonomy(entry: ET.Element) -> list[str]:
    """Return the lower-case lineage of the source organism, root first.

    Lower case matches the NCBI-derived lineage.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.

    Returns
    -------
    list of str
        Lineage.
    """
    return [_text(taxon).lower() for taxon in entry.findall("u:organism/u:lineage/u:taxon", NS)]


def _feature_location(feature: ET.Element) -> tuple[int, int] | None:
    """Return the 1-based, inclusive (start, end) of a UniProt feature.

    Parameters
    ----------
    feature : Element
        A UniProt ``<feature>`` element.

    Returns
    -------
    tuple of (int, int) or None
        Start and end, or None if the location is unknown or uncertain.
    """
    position = feature.find("u:location/u:position", NS)
    if position is not None and position.get("position"):
        point = int(position.get("position", ""))
        return point, point

    begin = feature.find("u:location/u:begin", NS)
    end = feature.find("u:location/u:end", NS)
    if begin is None or end is None or not begin.get("position") or not end.get("position"):
        return None
    return int(begin.get("position", "")), int(end.get("position", ""))


def _variant_notes(feature: ET.Element) -> str:
    """Build the notes field for a UniProt variant (description plus ID).

    Parameters
    ----------
    feature : Element
        A ``sequence variant`` feature.

    Returns
    -------
    str
        e.g. ``"In dbSNP:rs34704018. id=VAR_041702"``.
    """
    description = feature.get("description", "")
    feature_id = feature.get("id")
    return f"{description} id={feature_id}" if feature_id else description


def _variants(entry: ET.Element, sequence: str, accession: str) -> list[dict[str, Any]]:
    """Build the variant list for a UniProt entry.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.
    sequence : str
        Canonical sequence, used to fill in deleted residues.
    accession : str
        Accession, for warning messages.

    Returns
    -------
    list of dict
        Variant dictionaries in the same format as NCBI-derived records. A
        feature listing several alternative residues gives one dictionary per
        alternative. Features with no usable location are skipped with a
        warning.
    """
    variants = []
    skipped_ids = []

    for feature in entry.findall("u:feature[@type='sequence variant']", NS):
        location = _feature_location(feature)
        if location is None:
            skipped_ids.append(feature.get("id", "<no id>"))
            continue

        start, end = location
        notes = _variant_notes(feature)
        original = _text(feature.find("u:original", NS)) or sequence[start - 1 : end].upper()
        alternatives = [_text(variation) for variation in feature.findall("u:variation", NS)]

        # a variant with no <variation> element is a deletion of the region
        if not any(alternatives):
            variants.append(build_deletion(start, end, sequence, notes))
            continue

        for alternative in alternatives:
            variants.append(build_substitution(start, original, alternative, notes))

    if skipped_ids:
        logger.warning(
            "Skipped %d variant(s) of %s with no known location: %s", len(skipped_ids), accession, skipped_ids
        )
    return variants


def _splice_events(entry: ET.Element, accession: str) -> dict[str, SpliceEvent]:
    """Collect an entry's splice-variant features as SpliceEvents.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.
    accession : str
        Accession, for warning messages.

    Returns
    -------
    dict of str to SpliceEvent
        Events keyed by VSP ID.
    """
    events = {}
    for feature in entry.findall("u:feature[@type='splice variant']", NS):
        event_id = feature.get("id")
        location = _feature_location(feature)
        if event_id is None or location is None:
            logger.warning("Skipping a splice variant of %s with no ID or location", accession)
            continue

        start, end = location
        original = _text(feature.find("u:original", NS)) or None
        replacement = _text(feature.find("u:variation", NS))
        events[event_id] = SpliceEvent(event_id, start - 1, end, replacement, original)
    return events


def _isoform_descriptions(entry: ET.Element) -> list[IsoformDescription]:
    """List the isoforms that are described by splice events.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.

    Returns
    -------
    list of IsoformDescription
        The displayed (canonical) isoform and isoforms whose sequence is
        "external" or "not described" are left out, as in NCBI records.
    """
    descriptions = []
    for isoform in entry.findall("u:comment[@type='alternative products']/u:isoform", NS):
        sequence_info = isoform.find("u:sequence", NS)
        if sequence_info is None or sequence_info.get("type") != "described":
            continue

        isoform_id = _text(isoform.find("u:id", NS))
        name = _text(isoform.find("u:name", NS))
        event_ids = tuple(sequence_info.get("ref", "").split())
        if isoform_id and event_ids:
            descriptions.append(IsoformDescription(isoform_id, name, event_ids))
    return descriptions


def _pfam_short_names(entry: ET.Element) -> dict[str, str]:
    """Map each Pfam family referenced by the entry to its short name.

    Parameters
    ----------
    entry : Element
        A UniProt ``<entry>`` element.

    Returns
    -------
    dict of str to str
        e.g. ``{"PF00017": "SH2"}``.
    """
    short_names = {}
    for reference in entry.findall("u:dbReference[@type='Pfam']", NS):
        entry_name = reference.find("u:property[@type='entry name']", NS)
        if entry_name is not None and reference.get("id"):
            short_names[reference.get("id", "")] = entry_name.get("value", "")
    return short_names


def parse_uniprot_entry(accession: str, entry: ET.Element) -> ProteinObject:
    """Turn one UniProt ``<entry>`` element into a ProteinObject.

    Domains are left unfetched (they need an InterPro request); everything
    else, including isoform sequences, comes from the entry itself.

    Parameters
    ----------
    accession : str
        Datastore key the record is stored under.
    entry : Element
        A UniProt ``<entry>`` element.

    Returns
    -------
    ProteinObject
        A record with ``exists()`` True.

    Raises
    ------
    UniprotAPIException
        If the entry is missing data every record should have.
    """
    sequence, version = _canonical_sequence(entry, accession)
    known_accessions = entry_accessions(entry)
    primary_accession = known_accessions[0] if known_accessions else None
    created = entry.get("created", "")
    if not created:
        raise UniprotAPIException(f"No creation date in the UniProt entry for {accession}")

    return ProteinObject.from_fields(
        accession,
        database=UNIPROT_DATABASE,
        raw_xml=ET.tostring(entry, encoding="unicode"),
        name=_protein_name(entry, accession),
        version=version,
        sequence=sequence,
        creation_date=created,
        gene_id=_gene_id(entry),
        gene_name=_gene_name(entry),
        other_accessions=_other_accessions(entry),
        species=_species(entry),
        taxonomy=_taxonomy(entry),
        host=_host(entry, accession),
        domains=None,
        isoforms=build_isoforms(sequence, _isoform_descriptions(entry), _splice_events(entry, accession), accession),
        variants=_variants(entry, sequence, accession),
        pfam_short_names=_pfam_short_names(entry),
        uniprot_accession=primary_accession,
    )


def parse_interpro_pfam_domains(
    payload: Mapping[str, Any], protein_accession: str, short_names: Mapping[str, str]
) -> list[dict[str, Any]]:
    """Turn one page of an InterPro Pfam-by-protein reply into domain dicts.

    Parameters
    ----------
    payload : mapping
        Decoded JSON from ``/api/entry/pfam/protein/uniprot/<accession>/``.
    protein_accession : str
        Protein accession to record in each domain (as earlier versions did).
    short_names : mapping of str to str
        Pfam accession -> short name (e.g. ``PF00017 -> SH2``), from the
        UniProt entry. InterPro's longer name is used for any family missing
        from this map.

    Returns
    -------
    list of dict
        One dictionary per domain occurrence with keys type, label, accession,
        start and stop (1-based, inclusive). Discontinuous domains run from
        their first fragment's start to their last fragment's end.
    """
    domains = []
    for result in payload.get("results", []):
        metadata = result["metadata"]
        label = short_names.get(metadata["accession"]) or metadata.get("name")

        for protein in result.get("proteins", []):
            for location in protein.get("entry_protein_locations", []):
                fragments = location["fragments"]
                domains.append(
                    {
                        "type": "pfam",
                        "label": label,
                        "accession": protein_accession,
                        "start": min(int(fragment["start"]) for fragment in fragments),
                        "stop": max(int(fragment["end"]) for fragment in fragments),
                    }
                )
    return domains


def iter_uniprot_xml_entries(path: str | Path) -> Iterator[ET.Element]:
    """Stream ``<entry>`` elements from a UniProt XML file.

    The file is read incrementally, so very large downloads don't have to fit
    in memory. Each element is cleared once the caller moves on.

    Parameters
    ----------
    path : str or Path
        A UniProt XML file (e.g. downloaded from the UniProt website).

    Yields
    ------
    Element
        One ``<entry>`` element at a time.
    """
    for _event, element in ET.iterparse(path, events=("end",)):
        if element.tag == ENTRY_TAG:
            yield element
            element.clear()


# ==========================================================================
# Networking


class UniprotAPI:
    """Fetches and parses UniProt entries, and Pfam domains from InterPro.

    Parameters
    ----------
    http : HttpClient, optional
        Client used for every request. A new one is created by default.
    """

    def __init__(self, http: HttpClient | None = None) -> None:
        self.http = http if http is not None else HttpClient()

    def fetch_records(self, accessions: Sequence[str]) -> UniprotFetchResult:
        """Fetch and parse UniProt entries for a set of accessions.

        Parameters
        ----------
        accessions : sequence of str
            Upper-case UniProt accessions (versions and isoform suffixes are
            removed before querying).

        Returns
        -------
        UniprotFetchResult
            Parsed records and the accessions that failed. Anything in
            neither wasn't found by UniProt (or was split into several
            entries, so it can't be resolved to one).
        """
        result = UniprotFetchResult()
        unique_accessions = list(dict.fromkeys(accessions))

        for batch_start in range(0, len(unique_accessions), UNIPROT_BATCH_SIZE):
            batch = unique_accessions[batch_start : batch_start + UNIPROT_BATCH_SIZE]
            self._fetch_batch(batch, result)

        # anything still missing may be an old accession that's since been
        # merged into another entry, which the accessions endpoint can't find
        missing = [
            accession
            for accession in unique_accessions
            if accession not in result.records and accession not in result.failed
        ]
        for batch_start in range(0, len(missing), UNIPROT_BATCH_SIZE):
            self._fetch_by_secondary_accession(missing[batch_start : batch_start + UNIPROT_BATCH_SIZE], result)
        return result

    def _fetch_batch(self, accessions: Sequence[str], result: UniprotFetchResult) -> None:
        """Fetch one batch of accessions by their primary accession into ``result``.

        If UniProt rejects the batch as a bad request, it's split in half and
        each half retried, so one odd accession can't sink the rest.

        Only primary accessions are matched here. An entry in the reply may
        list a requested accession as secondary, but other entries we didn't
        ask for could list it too (when an entry is split in two, both halves
        keep the old accession), so that's left to
        ``_fetch_by_secondary_accession``, which sees every entry that does.

        Parameters
        ----------
        accessions : sequence of str
            At most ``UNIPROT_BATCH_SIZE`` accessions.
        result : UniprotFetchResult
            Collects records and failures.
        """
        query_accessions = [uniprot_query_accession(accession) for accession in accessions]
        params = {"accessions": ",".join(dict.fromkeys(query_accessions)), "format": "xml"}

        try:
            response = self.http.request(UNIPROT, "GET", UNIPROT_ACCESSIONS_URL, params=params)
        except NetworkError as error:
            logger.warning("Couldn't fetch %d UniProt entries: %s", len(accessions), error)
            result.failed.update(accessions)
            return

        if response.status_code == requests.codes.bad_request and len(accessions) > 1:
            middle = len(accessions) // 2
            self._fetch_batch(accessions[:middle], result)
            self._fetch_batch(accessions[middle:], result)
            return

        entries = self._entries_from_reply(response, accessions, result)
        if entries is None:
            return

        entries_by_primary_accession = {
            entry_accessions(entry)[0]: entry for entry in entries if entry_accessions(entry)
        }
        for accession, query_accession in zip(accessions, query_accessions, strict=True):
            matched_entry = entries_by_primary_accession.get(query_accession)
            if matched_entry is not None:
                self._store_entry(accession, matched_entry, result)

    def _fetch_by_secondary_accession(self, accessions: Sequence[str], result: UniprotFetchResult) -> None:
        """Look for accessions that other entries now list as secondary.

        One search finds every entry listing any of the accessions. An
        accession listed by exactly one entry gets that entry. One listed by
        several was split up (demerged), so there's no single right answer
        and it's left out with a warning, like any other accession UniProt
        doesn't have.

        Parameters
        ----------
        accessions : sequence of str
            At most ``UNIPROT_BATCH_SIZE`` well-formed accessions that weren't
            found by primary accession.
        result : UniprotFetchResult
            Collects records and failures.
        """
        query_accessions = [uniprot_query_accession(accession) for accession in accessions]
        query = " OR ".join(
            f"{UNIPROT_SECONDARY_ACCESSION_FIELD}:{query_accession}"
            for query_accession in dict.fromkeys(query_accessions)
        )
        entries = self._search_entries(query, accessions, result)
        if entries is None:
            return

        entries_by_secondary_accession: dict[str, list[ET.Element]] = {}
        for entry in entries:
            for secondary_accession in entry_accessions(entry)[1:]:
                entries_by_secondary_accession.setdefault(secondary_accession, []).append(entry)

        found = 0
        for accession, query_accession in zip(accessions, query_accessions, strict=True):
            listing_entries = entries_by_secondary_accession.get(query_accession, [])
            if len(listing_entries) == 1:
                self._store_entry(accession, listing_entries[0], result)
                found += 1
            elif len(listing_entries) > 1:
                primary_accessions = ", ".join(entry_accessions(entry)[0] for entry in listing_entries)
                logger.warning(
                    "%s was split into %d UniProt entries (%s), so it can't be resolved to one",
                    accession,
                    len(listing_entries),
                    primary_accessions,
                )

        if found:
            logger.info(
                "Found %d of %d accession(s) as secondary accessions of other UniProt entries", found, len(accessions)
            )

    def _search_entries(
        self, query: str, accessions: Sequence[str], result: UniprotFetchResult
    ) -> list[ET.Element] | None:
        """Run a UniProt search and return the entries from every page of results.

        Parameters
        ----------
        query : str
            UniProt query, e.g. ``"sec_acc:B4DY49 OR sec_acc:Q13128"``.
        accessions : sequence of str
            The accessions the search is for, marked as failed if it fails.
        result : UniprotFetchResult
            Collects failures.

        Returns
        -------
        list of Element or None
            Every ``<entry>`` found, or None if any page couldn't be retrieved.
        """
        url: str | None = UNIPROT_SEARCH_URL
        params: dict[str, str] | None = {"query": query, "format": "xml", "size": str(UNIPROT_SEARCH_PAGE_SIZE)}
        visited_urls = set()
        entries: list[ET.Element] = []

        while url is not None and url not in visited_urls:
            visited_urls.add(url)
            try:
                response = self.http.request(UNIPROT, "GET", url, params=params)
            except NetworkError as error:
                logger.warning("Couldn't search UniProt for %d secondary accession(s): %s", len(accessions), error)
                result.failed.update(accessions)
                return None

            page = self._entries_from_reply(response, accessions, result)
            if page is None:
                return None
            entries.extend(page)

            # each page links to the next one, and the link carries the query
            url = response.links.get("next", {}).get("url")
            params = None
        return entries

    @staticmethod
    def _entries_from_reply(
        response: requests.Response, accessions: Sequence[str], result: UniprotFetchResult
    ) -> list[ET.Element] | None:
        """Read the entries out of a UniProt XML reply.

        Parameters
        ----------
        response : requests.Response
            The reply.
        accessions : sequence of str
            The accessions it's for, marked as failed if it can't be used.
        result : UniprotFetchResult
            Collects failures.

        Returns
        -------
        list of Element or None
            The ``<entry>`` elements, or None if the reply wasn't HTTP 200 or
            wasn't readable XML.
        """
        if response.status_code != requests.codes.ok:
            logger.warning(
                "UniProt returned HTTP %d for %s: %s", response.status_code, list(accessions), response.text[:200]
            )
            result.failed.update(accessions)
            return None

        try:
            root = ET.fromstring(response.content)
        except ET.ParseError as error:
            logger.warning("UniProt returned unreadable XML for %d entries: %s", len(accessions), error)
            result.failed.update(accessions)
            return None
        return root.findall("u:entry", NS)

    @staticmethod
    def _store_entry(accession: str, entry: ET.Element, result: UniprotFetchResult) -> None:
        """Parse an entry into a record for ``accession``, or mark it failed if it can't be parsed.

        Parameters
        ----------
        accession : str
            The requested accession (the record is stored under it).
        entry : Element
            Its ``<entry>`` element.
        result : UniprotFetchResult
            Collects the record or the failure.
        """
        try:
            result.records[accession] = parse_uniprot_entry(accession, entry)
        except UniprotAPIException as error:
            logger.warning("Skipping UniProt entry for %s: %s", accession, error)
            result.failed.add(accession)

    def fetch_pfam_domains(self, record: ProteinObject) -> list[dict[str, Any]]:
        """Fetch Pfam domain coordinates for a UniProt record from InterPro.

        Parameters
        ----------
        record : ProteinObject
            A UniProt-derived record.

        Returns
        -------
        list of dict
            Domains sorted by start position (empty if InterPro has none).

        Raises
        ------
        NetworkError
            If InterPro can't be reached or answers unexpectedly.
        """
        # query by the entry's primary accession: the record may have been
        # requested under a secondary accession or an isoform ID
        accession = record.uniprot_accession or uniprot_query_accession(str(record.accession))
        url: str | None = INTERPRO_PFAM_URL_TEMPLATE.format(accession=accession)
        visited_urls = set()
        domains = []

        # InterPro pages its results; follow "next" links until they run out
        while url is not None and url not in visited_urls:
            visited_urls.add(url)
            response = self.http.request(INTERPRO, "GET", url)

            # 204 means InterPro has no Pfam matches for this protein
            if response.status_code == requests.codes.no_content:
                break
            if response.status_code != requests.codes.ok:
                raise NetworkError(
                    f"InterPro returned HTTP {response.status_code} for {accession}: {response.text[:200]}",
                    response.status_code,
                )

            payload = response.json()
            domains.extend(parse_interpro_pfam_domains(payload, str(record.accession), record.pfam_short_names))
            url = payload.get("next")

        return sorted(domains, key=lambda domain: (domain["start"], domain["stop"]))

    def load_domains(self, record: ProteinObject) -> None:
        """Fill in a UniProt record's domains if they haven't been fetched yet.

        On failure the domains stay unfetched (and ``get_domains()`` returns
        None), so a later call can try again.

        Parameters
        ----------
        record : ProteinObject
            Record to update in place.
        """
        if not record.domains_pending:
            return
        try:
            record.domains = self.fetch_pfam_domains(record)
        except (NetworkError, ValueError, KeyError) as error:
            logger.warning("Couldn't get Pfam domains for %s from InterPro: %s", record.accession, error)
            return
        record.domains_pending = False

    # ------------------------------------------------------------------
    # Methods kept for code written against geeneus <= 0.1.9

    def getProteinObjectFromUniProt(
        self, datastore: MutableMapping[str, ProteinObject] | int, accessionID: str
    ) -> ProteinObject | int | None:
        """Fetch one UniProt record (including its domains).

        Parameters
        ----------
        datastore : dict or int
            If a dictionary, the record is stored in it under ``accessionID``
            and nothing is returned. If ``-1``, the record is returned.
        accessionID : str
            UniProt accession.

        Returns
        -------
        ProteinObject, int or None
            With ``datastore=-1``: the record, or -1 on failure. Otherwise
            None.
        """
        result = self.fetch_records([accessionID])
        record = result.records.get(accessionID)
        if record is not None:
            self.load_domains(record)

        if isinstance(datastore, int):
            return record if record is not None else -1
        if record is not None:
            datastore[accessionID] = record
        return None

    def batchFetch(self, IDLIST: Sequence[str], datastore: MutableMapping[str, ProteinObject]) -> None:
        """Fetch several UniProt records into a datastore dictionary.

        Parameters
        ----------
        IDLIST : sequence of str
            UniProt accessions.
        datastore : dict
            Records are stored here under their requested accession.
        """
        datastore.update(self.fetch_records(IDLIST).records)
