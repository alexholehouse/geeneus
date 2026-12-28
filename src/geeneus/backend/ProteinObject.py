# Provides an object-based API for a protein (private)
# Part of the geeneus package
#
# Copyright 2012-2026 by Alex Holehouse, with significant contributions
# from Matt Matlock - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu

"""The ProteinObject record and the parsing of NCBI (GenPept) XML into one.

A ProteinObject holds everything geeneus knows about one accession. It's
built either from NCBI XML (``ProteinObject(accession, records)``, the same
constructor geeneus has always had) or from already-extracted values
(``ProteinObject.from_fields``, used for UniProt records).

Every record is in one of three states:

* ``exists()`` True - a real protein record; the getters return its data.
* ``exists()`` and ``error()`` both False - the server answered but had no
  usable protein record (e.g. the accession is unknown, or it's an mRNA).
* ``error()`` True - we couldn't get or understand a record (network
  failure, malformed XML, invalid accession). Every getter returns None.

The NCBI parsing helpers are plain functions so they can be tested on saved
XML without any networking.
"""

import logging
import re
from collections.abc import Collection, Iterable, Mapping, Sequence
from typing import Any, Final

from .Accessions import SWISSPROT_LOCUS_LABEL, UNKNOWN_CODE, ID_type, strip_version
from .Isoforms import IsoformDescription, SpliceEvent, build_isoforms

logger = logging.getLogger(__name__)

# NCBI and UniProt both use this database label in records' source field
NCBI_DATABASE: Final = "NCBI"
UNIPROT_DATABASE: Final = "UniProt"

# Region names NCBI uses for UniProt-derived variant and splice annotations
NCBI_VARIANT_REGION: Final = "Variant"
NCBI_SPLICE_REGION: Final = "Splicing variant"

# NCBI marks Pfam-derived (CDD) domains with a "pfamNNNNN" reference in the note
NCBI_PFAM_MARKER: Final = "pfam"

# Splice/variant notes look like "ABC -> DEF (in isoform 2). /evidence=..."
# or "Missing (in isoform 2). /id=VSP_000001."
SPLICE_EVENT_ID_PATTERN: Final = re.compile(r"/id=(VSP_\d+)")
VARIANT_NOTE_PATTERN: Final = re.compile(
    r"^\s*(?:(?P<missing>Missing)"
    r"|(?P<original>[A-Z]+(?: [A-Z]+)*)\s*-?>\s*(?P<mutant>[A-Z]+(?: [A-Z]+)*))"
    r"(?P<notes>.*)$",
    re.DOTALL,
)
GENE_ID_PATTERN: Final = re.compile(r"GeneID:(\d+)")

# [ALTERNATIVE PRODUCTS] comment parsing
ALTERNATIVE_PRODUCTS_HEADER: Final = "[ALTERNATIVE PRODUCTS]"
ISOFORM_BLOCK_SEPARATOR: Final = re.compile(r"(?:^|;\s*)Name=")
ISOFORM_ID_PATTERN: Final = re.compile(r"IsoId=([^;]+)")
ISOFORM_SEQUENCE_PATTERN: Final = re.compile(r"Sequence=([^;]+)")
VSP_ID_PATTERN: Final = re.compile(r"VSP_\d+")


class BadXMLException(Exception):
    """Raised when XML is well formed but is missing data we rely on."""


class ProteinObjectException(Exception):
    """Raised when a protein annotation can't be interpreted."""


def classify_mutation(original: str, mutant: str) -> str:
    """Name the type of a sequence change.

    The vocabulary is the one documented in CHANGES.txt (v0.1.6) and is
    shared by NCBI- and UniProt-derived records.

    Parameters
    ----------
    original : str
        Original residues.
    mutant : str
        Replacement residues, or ``"-"`` for a deletion.

    Returns
    -------
    str
        One of "Deletion", "Insertion", "Insertion & substitution",
        "Deletion & substitution", "Substitution (single)",
        "Substitution (double)" or "Substitution (N)".
    """
    if mutant == "-":
        return "Deletion"

    if len(mutant) > len(original):
        if original in mutant:
            return "Insertion"
        return "Insertion & substitution"

    if len(mutant) < len(original):
        return "Deletion & substitution"

    if len(mutant) == 1:
        return "Substitution (single)"
    if len(mutant) == 2:
        return "Substitution (double)"
    return f"Substitution ({len(mutant)})"


def build_deletion(location: int, end: int, sequence: str, notes: str) -> dict[str, Any]:
    """Build a variant dictionary for a deletion ("Missing") variant.

    Parameters
    ----------
    location : int
        1-based position of the first deleted residue.
    end : int
        1-based position of the last deleted residue.
    sequence : str
        The protein sequence the positions refer to.
    notes : str
        Free-text annotation notes.

    Returns
    -------
    dict
        Variant dictionary with location/original/mutant/variant/type/notes.
    """
    return {
        "location": location,
        "original": sequence[location - 1 : end].upper(),
        "mutant": "-",
        "variant": "",
        "type": "Deletion",
        "notes": notes,
    }


def build_substitution(location: int, original: str, mutant: str, notes: str) -> dict[str, Any]:
    """Build a variant dictionary for a substitution/insertion variant.

    Parameters
    ----------
    location : int
        1-based position of the first changed residue.
    original : str
        Original residues (spaces are removed).
    mutant : str
        Replacement residues (spaces are removed).
    notes : str
        Free-text annotation notes.

    Returns
    -------
    dict
        Variant dictionary with location/original/mutant/variant/type/notes.
    """
    original = original.replace(" ", "")
    mutant = mutant.replace(" ", "")
    return {
        "location": location,
        "original": original,
        "mutant": mutant,
        "variant": f"{original} -> {mutant}",
        "type": classify_mutation(original, mutant),
        "notes": notes,
    }


class ProteinObject:
    """Everything geeneus knows about one protein accession.

    Parameters
    ----------
    accession : str or int
        The accession this record was requested under (the datastore key).
    proteinxml : sequence of dict-like, or int
        The parsed NCBI records (``Bio.Entrez.read`` output) for this
        accession. ``-1`` builds an error record, and an empty list builds a
        "doesn't exist" record.

    Raises
    ------
    BadXMLException
        If the XML is missing a field every protein record should have.
    """

    accession: str | int
    raw_XML: Any
    database: str | None
    name: str | None
    version: str | None
    sequence: str | None
    sequence_length: int | None
    sequence_create_date: str | None
    geneID: str | None
    gene_name: str | None
    other_accessions: list[tuple[str, str]] | None
    species: str | None
    taxonomy: list[str] | None
    host: str | None
    domains: list[dict[str, Any]] | None
    isoforms: dict[str, list[str]] | None
    protein_variants: list[dict[str, Any]] | None
    domains_pending: bool
    pfam_short_names: dict[str, str]
    uniprot_accession: str | None

    def __init__(self, accession: str | int, proteinxml: Sequence[Mapping[str, Any]] | int) -> None:
        self._set_empty(accession)

        if isinstance(proteinxml, int):
            # -1 is the historical "something went wrong" sentinel
            self._error = True
            return

        if not ncbi_xml_is_protein_record(proteinxml):
            # keep the XML when we have it: it's useful to see why a record
            # was rejected (e.g. an accession that's actually an mRNA)
            if len(proteinxml) > 0:
                self.raw_XML = proteinxml[0]
            return

        self._populate_from_ncbi(proteinxml[0])

    def _set_empty(self, accession: str | int) -> None:
        """Set every attribute to its 'no data' value.

        Parameters
        ----------
        accession : str or int
            Accession the record belongs to.
        """
        self.accession = accession
        self._exists = False
        self._error = False
        self.raw_XML = None
        self.database = None
        self.name = None
        self.version = None
        self.sequence = None
        self.sequence_length = None
        self.sequence_create_date = None
        self.geneID = None
        self.gene_name = None
        self.other_accessions = None
        self.species = None
        self.taxonomy = None
        self.host = None
        self.domains = None
        self.isoforms = None
        self.protein_variants = None

        # UniProt records don't carry domain coordinates, so those are
        # fetched from InterPro the first time they're asked for
        self.domains_pending = False
        self.pfam_short_names = {}

        # primary UniProt accession of UniProt-derived records (the datastore
        # key may be a secondary accession), used for InterPro lookups
        self.uniprot_accession = None

    def _populate_from_ncbi(self, record: Mapping[str, Any]) -> None:
        """Fill in every attribute from one NCBI GBSeq record.

        Parameters
        ----------
        record : dict-like
            One parsed GBSeq record.

        Raises
        ------
        BadXMLException
            If a required field is missing.
        """
        accession = str(self.accession)
        try:
            feature_table = record["GBSeq_feature-table"]
            sequence = str(record["GBSeq_sequence"]).lower()

            self.raw_XML = record
            self.database = NCBI_DATABASE
            self.name = extract_protein_name(str(record["GBSeq_definition"]))
            self.version = extract_version(record)
            self.sequence = sequence
            self.sequence_length = len(sequence)
            self.sequence_create_date = str(record["GBSeq_create-date"])
            self.geneID = extract_gene_id(str(record.get("GBSeq_source-db", "")), feature_table)
            self.gene_name = extract_gene_name(feature_table)
            self.other_accessions = extract_other_accessions(record, accession)
            self.species = str(record["GBSeq_organism"])
            self.taxonomy = extract_taxonomy(str(record["GBSeq_taxonomy"]))
            self.host = extract_host(feature_table)
            self.domains = extract_domain_list(feature_table)
            self.isoforms = extract_isoforms(record, accession, sequence)
            self.protein_variants = extract_variant_features(feature_table, accession, sequence)
        except KeyError as missing_field:
            logger.warning(
                "Skipping NCBI record for %s: its XML has no %s entry. The record may be out of date or removed, "
                "so it's worth checking it by hand.",
                accession,
                missing_field,
            )
            raise BadXMLException(f"NCBI record for {accession} is missing {missing_field}") from missing_field

        self._exists = True

    @classmethod
    def from_fields(
        cls,
        accession: str,
        *,
        database: str,
        raw_xml: Any,
        name: str,
        version: str,
        sequence: str,
        creation_date: str,
        gene_id: str,
        gene_name: str,
        other_accessions: list[tuple[str, str]],
        species: str | None,
        taxonomy: list[str],
        host: str,
        domains: list[dict[str, Any]] | None,
        isoforms: dict[str, list[str]],
        variants: list[dict[str, Any]],
        pfam_short_names: dict[str, str] | None = None,
        uniprot_accession: str | None = None,
    ) -> "ProteinObject":
        """Build an existing record from values that have already been extracted.

        Used for UniProt records. Passing ``domains=None`` marks the domains as
        not yet fetched, so they're loaded on demand.

        Parameters
        ----------
        accession : str
            Datastore key for the record.
        database : str
            Source database label (e.g. ``"UniProt"``).
        raw_xml : Any
            The raw record, kept for ``get_raw_xml()``.
        name, version, sequence, creation_date, gene_id, gene_name : str
            Record fields (sequence in lower case).
        other_accessions : list of (str, str)
            ``(type, accession)`` pairs.
        species : str or None
            Scientific name of the source organism.
        taxonomy : list of str
            Lower-case lineage, root first.
        host : str
            Viral host or ``"N/A"``.
        domains : list of dict or None
            Pfam domains, or None if they haven't been fetched yet.
        isoforms : dict of str to list of str
            Isoforms keyed by isoform ID, each as ``[name, sequence]``.
        variants : list of dict
            Variant dictionaries.
        pfam_short_names : dict of str to str, optional
            Pfam accession -> short name, used to label lazily fetched domains.
        uniprot_accession : str, optional
            The entry's primary UniProt accession, if it came from UniProt.

        Returns
        -------
        ProteinObject
            A record with ``exists()`` True.
        """
        protein = cls(accession, [])
        protein._exists = True
        protein.database = database
        protein.raw_XML = raw_xml
        protein.name = name
        protein.version = version
        protein.sequence = sequence
        protein.sequence_length = len(sequence)
        protein.sequence_create_date = creation_date
        protein.geneID = gene_id
        protein.gene_name = gene_name
        protein.other_accessions = other_accessions
        protein.species = species
        protein.taxonomy = taxonomy
        protein.host = host
        protein.domains = domains
        protein.domains_pending = domains is None
        protein.isoforms = isoforms
        protein.protein_variants = variants
        protein.pfam_short_names = dict(pfam_short_names or {})
        protein.uniprot_accession = uniprot_accession
        return protein

    @classmethod
    def error_record(cls, accession: str | int) -> "ProteinObject":
        """Build a record for an accession we couldn't retrieve or understand.

        Parameters
        ----------
        accession : str or int
            Accession the record belongs to.

        Returns
        -------
        ProteinObject
            A record with ``error()`` True and every field None.
        """
        return cls(accession, -1)

    @classmethod
    def missing_record(cls, accession: str) -> "ProteinObject":
        """Build a record for an accession the database says it doesn't hold.

        Parameters
        ----------
        accession : str
            Accession the record belongs to.

        Returns
        -------
        ProteinObject
            A record with ``exists()`` and ``error()`` both False.
        """
        return cls(accession, [])

    # ------------------------------------------------------------------
    # Getters (kept so code written against geeneus <= 0.1.9 still works)

    def exists(self) -> bool:
        """Return True if this is a real protein record."""
        return self._exists

    def error(self) -> bool:
        """Return True if the record couldn't be retrieved or understood."""
        return self._error

    def get_raw_xml(self) -> Any:
        """Return the raw record (NCBI parsed XML or a UniProt XML string)."""
        return self.raw_XML

    def get_protein_name(self) -> str | None:
        """Return the protein name."""
        return self.name

    def source(self) -> str | None:
        """Return the database the record came from ("NCBI" or "UniProt")."""
        return self.database

    def get_version(self) -> str | None:
        """Return the record's sequence version ("1" if unversioned)."""
        return self.version

    def get_protein_sequence(self) -> str | None:
        """Return the lower-case amino acid sequence."""
        return self.sequence

    def get_creation_date(self) -> str | None:
        """Return the record's creation date, as the source database writes it."""
        return self.sequence_create_date

    def get_protein_sequence_length(self) -> int | None:
        """Return the sequence length in residues."""
        return self.sequence_length

    def get_other_accessions(self) -> list[tuple[str, str]] | None:
        """Return ``(type, accession)`` pairs for other IDs of this protein."""
        return self.other_accessions

    def get_geneID(self) -> str | None:
        """Return the NCBI GeneID ("" if there isn't one)."""
        return self.geneID

    def get_gene_name(self) -> str | None:
        """Return the gene name ("" if there isn't one)."""
        return self.gene_name

    def get_species(self) -> str | None:
        """Return the scientific name of the source organism."""
        return self.species

    def get_taxonomy(self) -> list[str] | None:
        """Return the lower-case taxonomic lineage, root first."""
        return self.taxonomy

    def get_host(self) -> str | None:
        """Return the viral host, or "N/A" for non-viral proteins."""
        return self.host

    def get_domains(self) -> list[dict[str, Any]] | None:
        """Return the Pfam domains (None if not yet fetched for UniProt records)."""
        return self.domains

    def get_isoforms(self) -> dict[str, list[str]] | None:
        """Return isoforms as ``{isoform ID: [name, sequence]}``."""
        return self.isoforms

    def get_variants(self) -> list[dict[str, Any]] | None:
        """Return the list of variant dictionaries."""
        return self.protein_variants


# ==========================================================================
# NCBI (GenPept) XML parsing helpers


def ncbi_xml_is_protein_record(proteinxml: Sequence[Mapping[str, Any]]) -> bool:
    """Check that parsed NCBI XML is exactly one protein record.

    Parameters
    ----------
    proteinxml : sequence of dict-like
        Parsed GBSeq records for a single accession.

    Returns
    -------
    bool
        True if there's exactly one record and it's an amino acid sequence.
        (Despite asking for db="protein", GI lookups can return other
        molecule types.)
    """
    if len(proteinxml) > 1:
        logger.warning("NCBI returned %d records for a single accession; ignoring them", len(proteinxml))
        return False

    if len(proteinxml) == 0:
        return False

    try:
        return bool(proteinxml[0]["GBSeq_moltype"] == "AA")
    except (KeyError, TypeError):
        return False


def feature_qualifiers(feature: Mapping[str, Any]) -> list[Mapping[str, Any]]:
    """Return a feature's qualifier list, or an empty list if it has none.

    Parameters
    ----------
    feature : dict-like
        One GBFeature.

    Returns
    -------
    list of dict-like
        The GBFeature_quals entries.
    """
    return list(feature.get("GBFeature_quals", []))


def get_qualifier(names: Collection[str], qualifiers: Iterable[Mapping[str, Any]]) -> str | None:
    """Return the value of the first qualifier whose name is in ``names``.

    Parameters
    ----------
    names : collection of str
        Acceptable qualifier names. Always pass a collection (e.g. a tuple):
        a bare string would be matched as a substring.
    qualifiers : iterable of dict-like
        GBQualifier entries.

    Returns
    -------
    str or None
        The qualifier value, or None if no qualifier matches.
    """
    for qualifier in qualifiers:
        if qualifier.get("GBQualifier_name") in names and "GBQualifier_value" in qualifier:
            return str(qualifier["GBQualifier_value"])
    return None


def feature_span(feature: Mapping[str, Any]) -> tuple[int, int]:
    """Return the 1-based, inclusive (start, end) of a feature's first interval.

    Parameters
    ----------
    feature : dict-like
        One GBFeature.

    Returns
    -------
    tuple of (int, int)
        Start and end positions. Single-residue features have start == end.

    Raises
    ------
    KeyError
        If the feature has no usable interval.
    """
    interval = feature["GBFeature_intervals"][0]
    if "GBInterval_point" in interval:
        point = int(interval["GBInterval_point"])
        return point, point
    return int(interval["GBInterval_from"]), int(interval["GBInterval_to"])


def try_feature_span(feature: Mapping[str, Any]) -> tuple[int, int] | None:
    """Like ``feature_span`` but returns None when there's no usable interval.

    Parameters
    ----------
    feature : dict-like
        One GBFeature.

    Returns
    -------
    tuple of (int, int) or None
        1-based, inclusive (start, end), or None.
    """
    try:
        return feature_span(feature)
    except (KeyError, IndexError, ValueError):
        return None


def extract_protein_name(definition: str) -> str:
    """Pull the protein name out of a GBSeq definition line.

    UniProt-derived definitions look like ``"RecName: Full=Huntingtin;
    AltName: ..."``; everything after the first ``=`` is returned, which is
    what geeneus has always done. Other definitions are returned unchanged.

    Parameters
    ----------
    definition : str
        The GBSeq_definition value.

    Returns
    -------
    str
        The protein name.
    """
    equals_position = definition.find("=")
    if equals_position >= 0:
        return definition[equals_position + 1 :]
    return definition


def extract_version(record: Mapping[str, Any]) -> str:
    """Return the sequence version of an NCBI record.

    Parameters
    ----------
    record : dict-like
        One GBSeq record.

    Returns
    -------
    str
        The version number. Older records without a version are taken to be
        version "1".
    """
    versioned_accession = str(record.get("GBSeq_accession-version", ""))
    parts = versioned_accession.split(".")
    if len(parts) > 1 and parts[1]:
        return parts[1]
    return "1"


def extract_gene_id(source_db: str, feature_table: Sequence[Mapping[str, Any]]) -> str:
    """Find the NCBI GeneID for a protein.

    Parameters
    ----------
    source_db : str
        The GBSeq_source-db value (searched first, as in earlier versions).
    feature_table : sequence of dict-like
        The GBSeq feature table, whose ``db_xref`` qualifiers are searched.

    Returns
    -------
    str
        The GeneID, or an empty string if the protein has none.
    """
    match = GENE_ID_PATTERN.search(source_db)
    if match:
        return match.group(1)

    for feature in feature_table:
        for qualifier in feature_qualifiers(feature):
            if qualifier.get("GBQualifier_name") != "db_xref":
                continue
            match = GENE_ID_PATTERN.search(str(qualifier.get("GBQualifier_value", "")))
            if match:
                return match.group(1)
    return ""


def extract_gene_name(feature_table: Sequence[Mapping[str, Any]]) -> str:
    """Find the gene name for a protein.

    An explicit ``gene`` feature wins; otherwise the ``gene`` qualifier of the
    last CDS feature is used.

    Parameters
    ----------
    feature_table : sequence of dict-like
        The GBSeq feature table.

    Returns
    -------
    str
        The gene name, or an empty string if none is given.
    """
    gene_name = None
    for feature in feature_table:
        key = feature.get("GBFeature_key")
        qualifiers = feature_qualifiers(feature)

        if key == "gene":
            explicit_name = get_qualifier(("Gene", "gene"), qualifiers)
            if explicit_name:
                return explicit_name

        if key == "CDS":
            gene_name = get_qualifier(("gene",), qualifiers)

    return gene_name or ""


def extract_domain_list(feature_table: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    """Build the list of Pfam domains annotated in an NCBI record.

    NCBI annotates conserved domains as ``Region`` features; the Pfam-derived
    ones carry a ``pfamNNNNN`` reference in their note.

    Parameters
    ----------
    feature_table : sequence of dict-like
        The GBSeq feature table.

    Returns
    -------
    list of dict
        One dictionary per domain with keys type, label, accession, start and
        stop (1-based, inclusive), sorted by position to match UniProt-derived
        records.
    """
    domains = []
    for feature in feature_table:
        if feature.get("GBFeature_key") != "Region":
            continue

        qualifiers = feature_qualifiers(feature)
        note = get_qualifier(("note",), qualifiers)
        if note is None or NCBI_PFAM_MARKER not in note:
            continue

        span = try_feature_span(feature)
        if span is None:
            logger.warning("Skipping a Pfam region with no usable location: %s", note)
            continue
        start, stop = span
        interval_accession = str(feature["GBFeature_intervals"][0].get("GBInterval_accession", ""))

        domains.append(
            {
                "type": "pfam",
                "label": get_qualifier(("region_name",), qualifiers),
                "accession": interval_accession,
                "start": start,
                "stop": stop,
            }
        )
    return sorted(domains, key=lambda domain: (domain["start"], domain["stop"]))


def extract_host(feature_table: Sequence[Mapping[str, Any]]) -> str:
    """Return the viral host recorded in a feature table.

    Parameters
    ----------
    feature_table : sequence of dict-like
        The GBSeq feature table.

    Returns
    -------
    str
        The first ``host`` qualifier value, or ``"N/A"`` if there isn't one.
    """
    for feature in feature_table:
        host = get_qualifier(("host",), feature_qualifiers(feature))
        if host is not None:
            return host
    return "N/A"


def extract_taxonomy(taxonomy: str) -> list[str]:
    """Split a GBSeq taxonomy string into a lower-case lineage list.

    Parameters
    ----------
    taxonomy : str
        Semicolon separated lineage, e.g. ``"Eukaryota; Metazoa; ..."``.

    Returns
    -------
    list of str
        Lineage, root first, in lower case.
    """
    return [taxon.strip().lower() for taxon in taxonomy.split(";") if taxon.strip()]


def _accessions_in_seqid(seqid: str) -> list[tuple[str, str]]:
    """Pull typed accessions out of one NCBI seqid string.

    Parameters
    ----------
    seqid : str
        A seqid such as ``"sp|P42685.1|FRK_HUMAN"``, ``"ref|NP_002736.3|"``
        or ``"gi|66932916"``, or a bare accession.

    Returns
    -------
    list of (str, str)
        ``(type, accession)`` pairs for every recognised accession.
    """
    found = []
    parts = seqid.split("|")
    database_tag = parts[0].lower() if len(parts) > 1 else ""

    if database_tag == "sp" and len(parts) >= 3:
        candidate = parts[1]
        if parts[2]:
            found.append((SWISSPROT_LOCUS_LABEL, parts[2]))
    elif database_tag == "gi":
        candidate = parts[1]
    elif len(parts) == 3:
        candidate = parts[1]
    elif len(parts) == 1:
        candidate = seqid
    else:
        # two-part IDs other than gi| (e.g. "bbm|326947") are internal NCBI
        # identifiers, not protein accessions
        return found

    type_code, type_name = ID_type(candidate)
    if type_code != UNKNOWN_CODE:
        found.append((str(type_name), candidate))
    return found


def extract_other_accessions(record: Mapping[str, Any], accession: str) -> list[tuple[str, str]]:
    """List every recognised accession attached to an NCBI record.

    Parameters
    ----------
    record : dict-like
        One GBSeq record.
    accession : str
        The accession the record was requested under (included in the list).

    Returns
    -------
    list of (str, str)
        Sorted, de-duplicated ``(type, accession)`` pairs. Only types geeneus
        recognises are included.
    """
    seqids = set(str(seqid) for seqid in record.get("GBSeq_other-seqids", []))
    seqids.add(accession)
    seqids.add(str(record.get("GBSeq_primary-accession", accession)))

    typed_accessions = set()
    for seqid in seqids:
        typed_accessions.update(_accessions_in_seqid(seqid))
    return sorted(typed_accessions)


def extract_variant_features(
    feature_table: Sequence[Mapping[str, Any]], accession: str, sequence: str
) -> list[dict[str, Any]]:
    """Build the variant list from an NCBI feature table.

    Parameters
    ----------
    feature_table : sequence of dict-like
        The GBSeq feature table.
    accession : str
        Accession of the record, used in warning messages.
    sequence : str
        The protein sequence (used to fill in deleted residues).

    Returns
    -------
    list of dict
        One dictionary per variant with keys location (1-based), original,
        mutant ("-" for deletions), variant, type and notes. Variants whose
        notes can't be parsed are skipped with a warning.
    """
    variants = []
    skipped_notes = []

    for feature in feature_table:
        qualifiers = feature_qualifiers(feature)
        if get_qualifier(("region_name",), qualifiers) != NCBI_VARIANT_REGION:
            continue

        note = get_qualifier(("note",), qualifiers) or ""
        match = VARIANT_NOTE_PATTERN.match(note)
        span = try_feature_span(feature)
        if match is None or span is None:
            skipped_notes.append(note)
            continue

        start, end = span
        notes = match.group("notes").strip()
        if match.group("missing"):
            variants.append(build_deletion(start, end, sequence, notes))
        else:
            variants.append(build_substitution(start, match.group("original"), match.group("mutant"), notes))

    if skipped_notes:
        logger.warning(
            "Skipped %d variant(s) of %s that couldn't be parsed: %s", len(skipped_notes), accession, skipped_notes
        )
    return variants


def parse_alternative_products(comment: str) -> list[IsoformDescription]:
    """Read the isoform list from a record's ``[ALTERNATIVE PRODUCTS]`` comment.

    The comment section looks like ``Name=1; IsoId=P42685-1;
    Sequence=Displayed; Name=2; IsoId=P42685-2; Sequence=VSP_056496,
    VSP_056497.`` Only isoforms described by splice events are returned; the
    displayed (canonical) isoform and isoforms described elsewhere are left
    out.

    Parameters
    ----------
    comment : str
        The full GBSeq_comment value.

    Returns
    -------
    list of IsoformDescription
        One entry per described isoform, in the order listed.
    """
    start = comment.find(ALTERNATIVE_PRODUCTS_HEADER)
    if start < 0:
        return []

    # the section runs until the next "[TOPIC]" heading
    end = comment.find("; [", start)
    section = comment[start : end if end >= 0 else len(comment)]

    descriptions = []
    for block in ISOFORM_BLOCK_SEPARATOR.split(section)[1:]:
        name = block.split(";")[0].strip()
        isoform_id_match = ISOFORM_ID_PATTERN.search(block)
        sequence_match = ISOFORM_SEQUENCE_PATTERN.search(block)
        if isoform_id_match is None or sequence_match is None:
            continue

        event_ids = tuple(VSP_ID_PATTERN.findall(sequence_match.group(1)))
        if not event_ids:
            # "Displayed", "External" or "Not described"
            continue

        isoform_id = isoform_id_match.group(1).split(",")[0].strip()
        descriptions.append(IsoformDescription(isoform_id, name, event_ids))
    return descriptions


def parse_splice_note(note: str) -> tuple[str, str | None] | None:
    """Interpret the change described by a splice-variant note.

    Parameters
    ----------
    note : str
        A note such as ``"KTLAL -> RLRAS (in isoform 2). /id=VSP_000001."``
        or ``"Missing (in isoform 2)."``. A bare ``>`` instead of ``->`` is
        accepted, because some older records use it.

    Returns
    -------
    tuple of (str, str or None), or None
        ``(replacement residues, original residues)``; for "Missing" events
        the replacement is ``""`` and the original is None. None means the
        note couldn't be interpreted.
    """
    if " (in " in note:
        change_text = note.split(" (in ")[0]
    else:
        change_text = note.split(". /")[0]

    compact = re.sub(r"\s+", "", change_text).upper().rstrip(".")
    if compact == "MISSING":
        return "", None

    match = re.fullmatch(r"([A-Z]+)-?>([A-Z]+)", compact)
    if match is None:
        return None
    return match.group(2), match.group(1)


def extract_splice_events(feature_table: Sequence[Mapping[str, Any]], accession: str) -> dict[str, SpliceEvent]:
    """Collect the splice events annotated in an NCBI feature table.

    Parameters
    ----------
    feature_table : sequence of dict-like
        The GBSeq feature table.
    accession : str
        Accession of the record, used in warning messages.

    Returns
    -------
    dict of str to SpliceEvent
        Events keyed by VSP ID. Events that can't be interpreted are left out
        (with a warning), so any isoform needing them is skipped later.
    """
    events = {}
    for feature in feature_table:
        qualifiers = feature_qualifiers(feature)
        if get_qualifier(("region_name",), qualifiers) != NCBI_SPLICE_REGION:
            continue

        note = get_qualifier(("note",), qualifiers) or ""
        event_id_match = SPLICE_EVENT_ID_PATTERN.search(note)
        change = parse_splice_note(note)
        span = try_feature_span(feature)
        if event_id_match is None or change is None or span is None:
            logger.warning("Couldn't interpret splice variant note on %s: %s", accession, note)
            continue

        start, end = span
        replacement, original = change
        event_id = event_id_match.group(1)
        events[event_id] = SpliceEvent(event_id, start - 1, end, replacement, original)
    return events


def extract_isoforms(record: Mapping[str, Any], accession: str, sequence: str) -> dict[str, list[str]]:
    """Rebuild isoform sequences from an NCBI record's annotations.

    Parameters
    ----------
    record : dict-like
        One GBSeq record.
    accession : str
        Accession of the record, used in warning messages.
    sequence : str
        The canonical sequence (lower case).

    Returns
    -------
    dict of str to [str, str]
        ``{isoform ID: [isoform name, sequence]}``. Empty if the record lists
        no alternative isoforms.
    """
    descriptions = parse_alternative_products(str(record.get("GBSeq_comment", "")))
    if not descriptions:
        return {}

    events = extract_splice_events(record["GBSeq_feature-table"], accession)
    return build_isoforms(sequence, descriptions, events, accession)


def ncbi_record_identifiers(record: Mapping[str, Any]) -> set[str]:
    """List every ID an NCBI record could have been requested under.

    Parameters
    ----------
    record : dict-like
        One GBSeq record.

    Returns
    -------
    set of str
        Upper-case identifiers: the primary accession, versioned and
        unversioned forms of every seqid, and its GI.
    """
    identifiers = set()
    raw_identifiers = [str(record.get("GBSeq_primary-accession", "")), str(record.get("GBSeq_accession-version", ""))]

    for seqid in record.get("GBSeq_other-seqids", []):
        parts = str(seqid).split("|")
        # "gi|123" -> "123"; "sp|P42685.1|FRK_HUMAN" -> "P42685.1", "FRK_HUMAN"
        raw_identifiers.extend(parts[1:])

    for identifier in raw_identifiers:
        identifier = identifier.strip().upper()
        if identifier:
            identifiers.add(identifier)
            identifiers.add(strip_version(identifier))
    return identifiers


def ncbi_record_version_number(record: Mapping[str, Any]) -> int:
    """Return an NCBI record's sequence version as an integer.

    Parameters
    ----------
    record : dict-like
        One GBSeq record.

    Returns
    -------
    int
        The version, or 0 if it isn't a number.
    """
    version = extract_version(record)
    return int(version) if version.isdigit() else 0
