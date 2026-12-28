# Deals with caching and storing of protein data objects, as well as
# coordinating network access (private)
#
# Copyright 2012-2026 by Alex Holehouse - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu

"""The datastore that sits behind ProteinManager.

ProteinRequestParser keeps a dictionary of ProteinObjects keyed by accession
and decides where each accession should be looked up:

* UniProt-style accessions that NCBI may not mirror go straight to UniProt
  when ``shortcut`` is on.
* PDB IDs are translated into GIs first. In batches, PDB chains are
  translated together with esummary, up to ``NCBI_BATCH_SIZE`` per request.
* Everything else is fetched from NCBI, in batches of up to
  ``NCBI_BATCH_SIZE`` IDs per request.
* UniProt accessions that NCBI can't supply fall back to UniProt.

Records are matched back to the accessions that asked for them by their
identifiers (accession, version, GI), never by their position in the reply,
because both NCBI and UniProt silently drop unknown IDs.
"""

import contextlib
import copy
import logging
import pickle
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Final, TypeVar

from .Accessions import (
    IDTYPES,
    PDB_CODE,
    SWISSPROT_LOCUS_LABEL,
    UNIPROT_CODE,
    UNKNOWN_CODE,
    ID_type,
    classify_accession,
    is_pdb_chain,
    is_uniprot_code,
    ncbi_query_id,
    strip_uniprot_isoform,
    strip_version,
)
from .DataStructures import CaseInsensitiveDict
from .Networking import HttpClient, NcbiClient, NetworkError
from .ProteinObject import BadXMLException, ProteinObject, ncbi_record_identifiers, ncbi_record_version_number
from .UniprotAPI import UniprotAPI, UniprotAPIException, entry_accessions, iter_uniprot_xml_entries, parse_uniprot_entry

__all__ = ["IDTYPES", "ID_type", "ProteinRequestParser", "match_ncbi_records"]

logger = logging.getLogger(__name__)

T = TypeVar("T")

# NCBI asks for POST once more than ~200 IDs are sent in one request; we cap
# each request at that size so a single failed request costs at most 200 IDs.
# Source: https://www.ncbi.nlm.nih.gov/books/NBK25499/ (EFetch, "id")
NCBI_BATCH_SIZE: Final = 200

# Suffix save_datastore() adds to file names (kept from earlier versions)
DATASTORE_SUFFIX: Final = ".pi"

# Record returned for accessions that don't look like any known format. It's
# never stored, so it doesn't count towards the datastore size.
INVALID_ACCESSION_KEY: Final = -1


@dataclass
class NcbiFetchResult:
    """What came back from a batch NCBI lookup.

    Attributes
    ----------
    records : dict of str to dict-like
        Parsed GBSeq records keyed by the requested accession.
    failed : set of str
        Requested accessions whose request failed.

    Requested accessions in neither collection weren't found by NCBI.
    """

    records: dict[str, Any] = field(default_factory=dict)
    failed: set[str] = field(default_factory=set)


def match_ncbi_records(requested_ids: Sequence[str], records: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Pair up requested IDs with the NCBI records returned for them.

    NCBI leaves out IDs it doesn't recognise and repeats records for repeated
    IDs, so records can't be matched by position. Instead each record is
    indexed under every identifier it carries; when two records share an
    unversioned identifier (e.g. ``NP_002736.2`` and ``NP_002736.3`` were
    both requested) the newest version wins for unversioned requests.

    Parameters
    ----------
    requested_ids : sequence of str
        Upper-case IDs as stored in the datastore (e.g. ``"GI|61742777"``).
    records : sequence of dict-like
        Parsed GBSeq records from one efetch call.

    Returns
    -------
    dict of str to dict-like
        Requested ID -> its record. IDs NCBI didn't return are absent.
    """
    index: dict[str, Mapping[str, Any]] = {}
    for record in records:
        for identifier in ncbi_record_identifiers(record):
            current = index.get(identifier)
            if current is None or ncbi_record_version_number(record) > ncbi_record_version_number(current):
                index[identifier] = record

    matched: dict[str, Any] = {}
    for requested_id in requested_ids:
        query_id = ncbi_query_id(requested_id)
        matched_record = index.get(query_id) or index.get(strip_version(query_id))
        if matched_record is not None:
            matched[requested_id] = matched_record

    # when exactly one ID was asked for and one record came back, the record is
    # the answer even if it no longer lists that ID (e.g. merged accessions)
    distinct_records = {id(record): record for record in records}
    if len(requested_ids) == 1 and not matched and len(distinct_records) == 1:
        matched[requested_ids[0]] = records[0]
    return matched


class ProteinRequestParser:
    """Caching datastore of ProteinObjects with batched remote lookups.

    Parameters
    ----------
    email : str or None
        Contact email sent to NCBI with every request, as NCBI asks.
    cache : bool, optional
        If True (default), records are fetched once and reused. If False,
        every request re-fetches the record.
    retry : int, optional
        Number of retries after a transient network failure.
    loud : bool, optional
        Ignored; kept for backwards compatibility. Messages now go through
        the ``logging`` module (logger ``"geeneus"``).
    shortcut : bool, optional
        If True, UniProt accessions NCBI isn't expected to mirror are sent
        straight to UniProt instead of trying NCBI first.
    api_key : str or None, optional
        NCBI API key, which raises NCBI's rate limit from 3 to 10 requests/s.
    http : HttpClient, optional
        Client to use for every request (tests pass in a fake).
    """

    def __init__(
        self,
        email: str | None,
        cache: bool = True,
        retry: int = 3,
        loud: bool = True,
        shortcut: bool = True,
        api_key: str | None = None,
        http: HttpClient | None = None,
    ) -> None:
        self.http = http if http is not None else HttpClient(max_retries=retry)
        self.ncbi = NcbiClient(self.http, email=email, api_key=api_key)
        self.UniprotAPI = UniprotAPI(self.http)

        self.cache = cache
        self.shortcut = shortcut
        self.protein_datastore: dict[str, ProteinObject] = {}
        self.protein_translationMap: dict[str, str] = {}
        self.error_status = False

        # gene loci from NCBI Gene, keyed by GeneID rather than stored on each
        # record, so every isoform of a gene shares one lookup
        self.gene_loci: dict[str, dict[str, Any]] = {}

        # set while assembling batch results, so getters read what we just
        # fetched instead of re-fetching it when caching is off
        self._datastore_only_depth = 0

    # ------------------------------------------------------------------
    # Datastore housekeeping

    def error(self) -> bool:
        """Return True if the parser couldn't be set up (always False now)."""
        return self.error_status

    def keys(self) -> list[str]:
        """Return the accessions currently in the datastore."""
        return list(self.protein_datastore)

    def accession_classes(self) -> list[str]:
        """Return the accession type names that can appear in other_accessions.

        Returns
        -------
        list of str
            Unique type names, in code order, plus the Swissprot-Locus label.
        """
        unknown_name = IDTYPES[UNKNOWN_CODE]
        type_names = [name for _code, name in sorted(IDTYPES.items()) if name != unknown_name]
        return list(dict.fromkeys(type_names)) + [SWISSPROT_LOCUS_LABEL]

    def has_key(self, ID: str) -> bool:
        """Return True if a record for this accession is already stored.

        Never triggers a download (PDB IDs are only resolved if they've been
        translated before).

        Parameters
        ----------
        ID : str
            Accession.

        Returns
        -------
        bool
            Whether the datastore holds a record for it.
        """
        return self.get_stored_record(ID) is not None

    def get_stored_record(self, ID: object) -> ProteinObject | None:
        """Return the stored record for an accession without downloading anything.

        Parameters
        ----------
        ID : object
            Accession.

        Returns
        -------
        ProteinObject or None
            The record, or None if it hasn't been fetched.
        """
        key = self._datastore_key(ID, allow_network=False)
        if key is None:
            return None
        return self.protein_datastore.get(key)

    def __contains__(self, ID: object) -> bool:
        """Support ``ID in parser`` (same as ``has_key``)."""
        return isinstance(ID, str) and self.has_key(ID)

    def datastore_size(self) -> int:
        """Return the number of records in the datastore."""
        return len(self.protein_datastore)

    def purge_data_store(self) -> None:
        """Remove every record (and cached PDB translation and gene locus) from the datastore."""
        self.protein_datastore = {}
        self.protein_translationMap = {}
        self.gene_loci = {}

    def save_datastore(self, filename: str | Path = "datastore") -> Path:
        """Pickle the datastore to disk.

        Parameters
        ----------
        filename : str or Path, optional
            Destination. ``.pi`` is appended unless it's already there.

        Returns
        -------
        Path
            The file written.
        """
        path = Path(filename)
        if path.suffix != DATASTORE_SUFFIX:
            path = path.with_name(path.name + DATASTORE_SUFFIX)

        with open(path, "wb") as handle:
            pickle.dump(self.protein_datastore, handle, protocol=pickle.HIGHEST_PROTOCOL)
        logger.info("Saved %d records to %s", len(self.protein_datastore), path)
        return path

    def load_datastore(self, filename: str | Path) -> None:
        """Replace the datastore with one saved by ``save_datastore``.

        Only load files you created yourself: unpickling can run arbitrary
        code, so never load a datastore from an untrusted source.

        Parameters
        ----------
        filename : str or Path
            File written by ``save_datastore``.

        Raises
        ------
        TypeError
            If the file doesn't contain a geeneus datastore.
        """
        with open(filename, "rb") as handle:
            loaded = pickle.load(handle)

        if not isinstance(loaded, dict):
            raise TypeError(f"{filename} doesn't contain a geeneus datastore")

        # datastores written by geeneus <= 0.1.9 contain a -1 placeholder entry
        loaded.pop(INVALID_ACCESSION_KEY, None)
        if not all(isinstance(record, ProteinObject) for record in loaded.values()):
            raise TypeError(f"{filename} doesn't contain a geeneus datastore")
        self.protein_datastore = loaded
        logger.info("Loaded %d records from %s", len(loaded), filename)

    def load_datatore(self, filename: str | Path) -> None:
        """Misspelled alias of ``load_datastore`` kept for backwards compatibility."""
        self.load_datastore(filename)

    def loadfile(self, filename: str | Path) -> int:
        """Add every entry in a local UniProt XML file to the datastore.

        Parameters
        ----------
        filename : str or Path
            UniProt XML file (e.g. a UniProt website download).

        Returns
        -------
        int
            Number of entries loaded.
        """
        loaded = 0
        skipped = 0
        for entry in iter_uniprot_xml_entries(filename):
            accessions = entry_accessions(entry)
            if not accessions:
                skipped += 1
                continue
            try:
                self.protein_datastore[accessions[0]] = parse_uniprot_entry(accessions[0], entry)
            except UniprotAPIException as error:
                logger.warning("Skipping entry %s in %s: %s", accessions[0], filename, error)
                skipped += 1
                continue
            loaded += 1

        if skipped:
            logger.warning("Skipped %d unusable entries in %s", skipped, filename)
        logger.info("Loaded %d UniProt entries from %s", loaded, filename)
        return loaded

    # ------------------------------------------------------------------
    # Accession handling

    def get_ID_type(self, ProteinID: object) -> list[int | str]:
        """Return ``[type code, type name]`` for an accession."""
        return ID_type(ProteinID)

    def translate_Asc2GI(self, Accession: str) -> str | int:
        """Translate an accession (e.g. a PDB chain) into a GI with esearch.

        Successful translations are cached.

        Parameters
        ----------
        Accession : str
            Accession to translate.

        Returns
        -------
        str or int
            The GI, or -1 if the search failed or didn't give exactly one GI.
        """
        if Accession in self.protein_translationMap:
            return self.protein_translationMap[Accession]

        try:
            ids = self.ncbi.esearch_protein_ids(Accession)
        except NetworkError as error:
            logger.warning("Unable to carry out esearch for %s: %s", Accession, error)
            return -1

        if len(ids) != 1:
            # common for bare PDB IDs, where each chain is its own protein
            logger.warning("%s matches %d proteins (%s), so it can't be resolved to one GI", Accession, len(ids), ids)
            return -1

        self.protein_translationMap[Accession] = ids[0]
        return ids[0]

    def _translate_pdb_chains(self, accessions: Iterable[str]) -> None:
        """Translate PDB chains into GIs in as few requests as possible.

        This is the batch version of ``translate_Asc2GI``: rather than an
        esearch per chain, chains go to esummary up to ``NCBI_BATCH_SIZE`` at a
        time. Translations are cached in the same place ``translate_Asc2GI``
        keeps them, so later lookups (batch or single) don't ask again.

        Only unversioned chain IDs (``2YMB_A``) are translated here, because
        esummary rejects anything else. Bare entry IDs (``2YMB``) still go
        through ``translate_Asc2GI`` one at a time.

        Parameters
        ----------
        accessions : iterable of str
            Upper-case accessions. Anything that isn't a PDB chain we haven't
            translated yet is ignored.
        """
        untranslated = [
            accession
            for accession in dict.fromkeys(accessions)
            if is_pdb_chain(accession) and accession not in self.protein_translationMap
        ]
        for batch_start in range(0, len(untranslated), NCBI_BATCH_SIZE):
            self._translate_pdb_chain_batch(untranslated[batch_start : batch_start + NCBI_BATCH_SIZE])

    def _translate_pdb_chain_batch(self, chain_ids: Sequence[str]) -> None:
        """Translate one batch of PDB chains with a single esummary request.

        Parameters
        ----------
        chain_ids : sequence of str
            At most ``NCBI_BATCH_SIZE`` upper-case PDB chain IDs.
        """
        try:
            uids = self.ncbi.esummary_protein_uids(chain_ids)
        except NetworkError as error:
            logger.warning("Unable to translate %d PDB chain(s) into GIs: %s", len(chain_ids), error)
            return

        unknown_chains = []
        for chain_id in chain_ids:
            uid = uids.get(chain_id)
            if uid is None:
                unknown_chains.append(chain_id)
            else:
                self.protein_translationMap[chain_id] = uid

        if unknown_chains:
            logger.warning(
                "NCBI doesn't know %d of %d PDB chain(s), so they can't be looked up: %s",
                len(unknown_chains),
                len(chain_ids),
                unknown_chains,
            )

    def _datastore_key(self, ID: object, allow_network: bool = True) -> str | None:
        """Turn a user-supplied accession into the key its record is stored under.

        Parameters
        ----------
        ID : object
            Accession as given (non-strings are rejected).
        allow_network : bool, optional
            If False, PDB IDs are only resolved from previously cached
            translations. That's also what happens while batch results are
            being assembled, since ``prefetch`` has already done every
            translation the batch needs.

        Returns
        -------
        str or None
            The key, or None if the accession is invalid or can't be resolved.
        """
        if not isinstance(ID, str):
            return None

        accession = ID.strip().upper()
        type_code = classify_accession(accession)

        if type_code == PDB_CODE:
            assembling_batch = self._datastore_only_depth > 0
            if not allow_network or assembling_batch:
                return self.protein_translationMap.get(accession)
            gi = self.translate_Asc2GI(accession)
            return gi if isinstance(gi, str) else None

        if type_code < 0:
            return None

        # isoform accessions share the canonical record
        return strip_uniprot_isoform(accession)

    # ------------------------------------------------------------------
    # Fetching

    def get_record(self, ID: object) -> ProteinObject:
        """Return the record for one accession, fetching it if necessary.

        Parameters
        ----------
        ID : object
            Accession.

        Returns
        -------
        ProteinObject
            The record. Invalid accessions get an error record that isn't
            stored.
        """
        key = self._datastore_key(ID)
        if key is None:
            logger.warning("%r is not a valid accession number, so no database will be queried", ID)
            return ProteinObject.error_record(INVALID_ACCESSION_KEY)

        if not self._is_fresh(key):
            self._fetch_into_datastore([key])
        return self.protein_datastore[key]

    def _is_fresh(self, key: str) -> bool:
        """Return True if a stored record can be used without re-fetching.

        Parameters
        ----------
        key : str
            Datastore key.

        Returns
        -------
        bool
            True if the record is stored and caching (or batch assembly) lets
            us reuse it.
        """
        return self._reuse_allowed() and key in self.protein_datastore

    def _reuse_allowed(self) -> bool:
        """Return True if cached answers can be used rather than asking again.

        Returns
        -------
        bool
            True if caching is on, or a batch is being assembled (batches fetch
            everything once per call even with caching off).
        """
        return self.cache or self._datastore_only_depth > 0

    @contextlib.contextmanager
    def _serving_from_datastore(self) -> Iterator[None]:
        """Within this block, stored records are reused even if caching is off."""
        self._datastore_only_depth += 1
        try:
            yield
        finally:
            self._datastore_only_depth -= 1

    def prefetch(self, IDs: Iterable[object]) -> None:
        """Make sure records for every accession are in the datastore.

        Missing records are fetched together in as few requests as possible,
        and so are the PDB chain translations needed to find them.

        Parameters
        ----------
        IDs : iterable of object
            Accessions. Invalid ones are skipped.
        """
        accessions = [ID.strip().upper() for ID in IDs if isinstance(ID, str)]
        self._translate_pdb_chains(accessions)

        keys = []
        for accession in accessions:
            # every chain was just looked up in one go, so a chain that didn't
            # translate isn't worth a separate esearch of its own
            key = self._datastore_key(accession, allow_network=not is_pdb_chain(accession))
            if key is not None and not self._is_fresh(key):
                keys.append(key)
        if keys:
            self._fetch_into_datastore(keys)

    def batchFetch(self, function: Callable[[str], T], listOfIDs: Sequence[str]) -> CaseInsensitiveDict[T]:
        """Apply a getter to many accessions, fetching their records in batches.

        Parameters
        ----------
        function : callable
            One of this parser's per-accession getters, e.g.
            ``parser.get_sequence``.
        listOfIDs : sequence of str
            Accessions.

        Returns
        -------
        CaseInsensitiveDict
            Read-only, case-insensitive mapping of accession -> result.
        """
        self.prefetch(listOfIDs)
        with self._serving_from_datastore():
            results = {ID: function(ID) for ID in listOfIDs}
        return CaseInsensitiveDict(results)

    def batch_fetch_gene_loci(self, listOfIDs: Sequence[str]) -> CaseInsensitiveDict[dict[str, Any] | None]:
        """Get the gene loci of many proteins, looking every gene up together.

        ``batchFetch(get_gene_locus, ...)`` would fetch the records in batches
        but then ask NCBI Gene about each gene separately, so this collects
        every record's GeneID first and looks them all up in one go.

        Parameters
        ----------
        listOfIDs : sequence of str
            Accessions.

        Returns
        -------
        CaseInsensitiveDict
            Read-only, case-insensitive mapping of accession -> locus (see
            ``get_gene_locus``), or None where there isn't one.
        """
        self.prefetch(listOfIDs)
        with self._serving_from_datastore():
            records = {ID: self.get_record(ID) for ID in listOfIDs}

        # outside the block above, so that with caching off the batch still
        # asks NCBI Gene afresh (once) rather than reusing an earlier answer
        gene_ids = [record.get_geneID() for record in records.values()]
        self._load_gene_loci([gene_id for gene_id in gene_ids if gene_id])

        results = {ID: self._cached_gene_locus(record) for ID, record in records.items()}
        return CaseInsensitiveDict(results)

    def _fetch_into_datastore(self, keys: Sequence[str]) -> None:
        """Fetch records for a set of datastore keys and store them.

        Parameters
        ----------
        keys : sequence of str
            Valid datastore keys (see ``_datastore_key``).
        """
        unique_keys = list(dict.fromkeys(keys))
        direct_to_uniprot = [key for key in unique_keys if self.shortcut and classify_accession(key) == UNIPROT_CODE]
        direct_to_uniprot_set = set(direct_to_uniprot)
        via_ncbi = [key for key in unique_keys if key not in direct_to_uniprot_set]

        uniprot_fallback = self._fetch_from_ncbi(via_ncbi)
        if uniprot_fallback:
            logger.info("Falling back to UniProt for %d accession(s) NCBI couldn't supply", len(uniprot_fallback))
        self._fetch_from_uniprot(direct_to_uniprot + uniprot_fallback)

    def _fetch_from_ncbi(self, keys: Sequence[str]) -> list[str]:
        """Fetch records from NCBI, storing whatever comes back.

        Parameters
        ----------
        keys : sequence of str
            Datastore keys to fetch from NCBI.

        Returns
        -------
        list of str
            UniProt accessions NCBI couldn't supply, which should be tried at
            UniProt instead.
        """
        result = NcbiFetchResult()
        for batch_start in range(0, len(keys), NCBI_BATCH_SIZE):
            self._fetch_ncbi_batch(keys[batch_start : batch_start + NCBI_BATCH_SIZE], result)

        uniprot_fallback = []
        for key in keys:
            record = result.records.get(key)
            if record is not None:
                self.protein_datastore[key] = self._build_ncbi_record(key, record)
            elif is_uniprot_code(classify_accession(key)):
                uniprot_fallback.append(key)
            elif key in result.failed:
                self.protein_datastore[key] = ProteinObject.error_record(key)
            else:
                self.protein_datastore[key] = ProteinObject.missing_record(key)
        return uniprot_fallback

    def _fetch_ncbi_batch(self, keys: Sequence[str], result: NcbiFetchResult) -> None:
        """Fetch one batch from NCBI into ``result``.

        NCBI leaves unknown IDs out of its reply rather than rejecting the
        request, so a failed request (after the HTTP client's retries) marks
        the whole batch as failed. Splitting it up would only send more
        requests to a server that's refusing them.

        Parameters
        ----------
        keys : sequence of str
            At most ``NCBI_BATCH_SIZE`` datastore keys.
        result : NcbiFetchResult
            Collects records and failures.
        """
        query_ids = list(dict.fromkeys(ncbi_query_id(key) for key in keys))
        try:
            records = self.ncbi.efetch_protein_records(query_ids)
        except NetworkError as error:
            logger.warning("Couldn't fetch %d record(s) from NCBI: %s", len(keys), error)
            result.failed.update(keys)
            return

        result.records.update(match_ncbi_records(keys, records))

    @staticmethod
    def _build_ncbi_record(key: str, record: Mapping[str, Any]) -> ProteinObject:
        """Build a ProteinObject from an NCBI record, turning bad XML into an error record.

        Parameters
        ----------
        key : str
            Datastore key.
        record : dict-like
            Parsed GBSeq record.

        Returns
        -------
        ProteinObject
            The record (an error record if the XML lacked required fields).
        """
        try:
            return ProteinObject(key, [record])
        except BadXMLException:
            return ProteinObject.error_record(key)

    def _fetch_from_uniprot(self, keys: Sequence[str]) -> None:
        """Fetch records from UniProt and store them.

        Parameters
        ----------
        keys : sequence of str
            Datastore keys (UniProt accessions).
        """
        if not keys:
            return

        result = self.UniprotAPI.fetch_records(keys)
        for key in keys:
            if key in result.records:
                self.protein_datastore[key] = result.records[key]
            elif key in result.failed:
                self.protein_datastore[key] = ProteinObject.error_record(key)
            else:
                self.protein_datastore[key] = ProteinObject.missing_record(key)

    # ------------------------------------------------------------------
    # Gene loci (from NCBI Gene, looked up by each record's GeneID)

    def _load_gene_loci(self, gene_ids: Iterable[str]) -> None:
        """Look up the loci of genes we can't answer for from the cache.

        Genes go to NCBI Gene up to ``NCBI_BATCH_SIZE`` at a time. A gene whose
        lookup fails stays uncached, so asking again later retries it.

        Parameters
        ----------
        gene_ids : iterable of str
            NCBI GeneIDs.
        """
        reuse_allowed = self._reuse_allowed()
        wanted = [gene_id for gene_id in dict.fromkeys(gene_ids) if not (reuse_allowed and gene_id in self.gene_loci)]
        for batch_start in range(0, len(wanted), NCBI_BATCH_SIZE):
            self._load_gene_locus_batch(wanted[batch_start : batch_start + NCBI_BATCH_SIZE])

    def _load_gene_locus_batch(self, gene_ids: Sequence[str]) -> None:
        """Look up one batch of gene loci with a single NCBI Gene request.

        Parameters
        ----------
        gene_ids : sequence of str
            At most ``NCBI_BATCH_SIZE`` GeneIDs.
        """
        # these are being looked up afresh, so a failed lookup mustn't leave an
        # old answer behind (only possible with caching off)
        for gene_id in gene_ids:
            self.gene_loci.pop(gene_id, None)

        try:
            loci = self.ncbi.esummary_gene_loci(gene_ids)
        except NetworkError as error:
            logger.warning("Couldn't get the loci of %d gene(s) from NCBI Gene: %s", len(gene_ids), error)
            return

        unknown_genes = [gene_id for gene_id in gene_ids if gene_id not in loci]
        if unknown_genes:
            logger.warning(
                "NCBI Gene has no record of %d of %d GeneID(s), so they have no locus: %s",
                len(unknown_genes),
                len(gene_ids),
                unknown_genes,
            )
        for gene_id in gene_ids:
            if gene_id in loci:
                self.gene_loci[gene_id] = loci[gene_id]

    def _cached_gene_locus(self, record: ProteinObject) -> dict[str, Any] | None:
        """Return a copy of the cached locus of a record's gene.

        It's a copy because isoforms share one cached locus, so changing what
        one call returned mustn't change the answer for the others.

        Parameters
        ----------
        record : ProteinObject
            The record.

        Returns
        -------
        dict or None
            The locus, or None if the record has no GeneID or its locus isn't
            cached.
        """
        gene_id = record.get_geneID()
        if not gene_id or gene_id not in self.gene_loci:
            return None
        return copy.deepcopy(self.gene_loci[gene_id])

    # ------------------------------------------------------------------
    # Per-accession getters (each fetches the record if needed)

    def protein_error(self, ID: str) -> bool:
        """Return the record's error flag."""
        return self.get_record(ID).error()

    def protein_exists(self, ID: str) -> bool:
        """Return the record's exists flag."""
        return self.get_record(ID).exists()

    def get_creation_date(self, ID: str) -> str | None:
        """Return the record's creation date."""
        return self.get_record(ID).get_creation_date()

    def get_protein_source(self, ID: str) -> str | None:
        """Return the database the record came from."""
        return self.get_record(ID).source()

    def get_protein_name(self, ID: str) -> str | None:
        """Return the protein name."""
        return self.get_record(ID).get_protein_name()

    def get_record_version(self, ID: str) -> str | None:
        """Return the record's sequence version."""
        return self.get_record(ID).get_version()

    def get_sequence(self, ID: str) -> str | None:
        """Return the lower-case amino acid sequence."""
        return self.get_record(ID).get_protein_sequence()

    def get_variants(self, ID: str) -> list[dict[str, Any]] | None:
        """Return the record's variants."""
        return self.get_record(ID).get_variants()

    def get_geneID(self, ID: str) -> str | None:
        """Return the NCBI GeneID."""
        return self.get_record(ID).get_geneID()

    def get_protein_sequence_length(self, ID: str) -> int | None:
        """Return the sequence length."""
        return self.get_record(ID).get_protein_sequence_length()

    def get_other_accessions(self, ID: str) -> list[tuple[str, str]] | None:
        """Return the record's other accessions."""
        return self.get_record(ID).get_other_accessions()

    def get_species(self, ID: str) -> str | None:
        """Return the source species."""
        return self.get_record(ID).get_species()

    def get_taxonomy(self, ID: str) -> list[str] | None:
        """Return the taxonomic lineage."""
        return self.get_record(ID).get_taxonomy()

    def get_host(self, ID: str) -> str | None:
        """Return the viral host."""
        return self.get_record(ID).get_host()

    def get_gene_name(self, ID: str) -> str | None:
        """Return the gene name."""
        return self.get_record(ID).get_gene_name()

    def get_gene_locus(self, ID: str) -> dict[str, Any] | None:
        """Return where the protein's gene sits in the genome, from NCBI Gene.

        Parameters
        ----------
        ID : str
            Accession.

        Returns
        -------
        dict or None
            The locus (format in ``ProteinManager.get_gene_locus``), or None
            if there's no record, the record has no GeneID, or NCBI Gene
            couldn't supply the locus.
        """
        record = self.get_record(ID)
        gene_id = record.get_geneID()
        if gene_id:
            self._load_gene_loci([gene_id])
        return self._cached_gene_locus(record)

    def get_isoforms(self, ID: str) -> dict[str, list[str]] | None:
        """Return the record's isoforms."""
        return self.get_record(ID).get_isoforms()

    def get_raw_xml(self, ProteinID: str) -> Any:
        """Return the record's raw XML."""
        return self.get_record(ProteinID).get_raw_xml()

    def get_domains(self, ID: str) -> list[dict[str, Any]] | None:
        """Return the Pfam domains, fetching them from InterPro for UniProt records.

        Parameters
        ----------
        ID : str
            Accession.

        Returns
        -------
        list of dict or None
            Domains, or None if they couldn't be retrieved.
        """
        record = self.get_record(ID)
        self.UniprotAPI.load_domains(record)
        return record.get_domains()
