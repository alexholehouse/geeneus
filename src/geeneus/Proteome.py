# Public facing API for accessing protein information
#
# Copyright 2012-2026 by Alex Holehouse - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu

"""Protein lookups by accession: the part of geeneus you actually use.

Create a :class:`ProteinManager` and ask it about accessions. It works out
which database to query, caches what comes back, and keeps every request
within the servers' rate limits::

    from geeneus import Proteome

    manager = Proteome.ProteinManager("you@example.com")
    manager.get_protein_name("P42685")
"""

from collections.abc import Iterable
from pathlib import Path
from typing import Any

from .backend.DataStructures import CaseInsensitiveDict
from .backend.ProteinParser import ProteinRequestParser


def _upper(ID: object) -> str:
    """Normalise an accession to an upper-case string.

    Parameters
    ----------
    ID : object
        Accession (GIs may be given as integers).

    Returns
    -------
    str
        ``str(ID).upper()``.
    """
    return str(ID).upper()


def _upper_all(IDList: Iterable[object]) -> list[str]:
    """Normalise a list of accessions to upper-case strings.

    Parameters
    ----------
    IDList : iterable of object
        Accessions.

    Returns
    -------
    list of str
        Upper-case accessions, in the same order.
    """
    return [_upper(ID) for ID in IDList]


class ProteinManager:
    """Queryable, caching store of protein records.

    Every per-accession method takes an accession in any supported format
    (GI, RefSeq, UniProt, GenBank/EMBL/DDBJ protein ID or PDB chain), in any
    case, downloads the record the first time it's needed and answers from
    the cache after that.

    Parameters
    ----------
    email : str or None
        Your email address. NCBI asks for a contact address on every request
        so they can get in touch before blocking a misbehaving script (see
        https://www.ncbi.nlm.nih.gov/books/NBK25497/). ``None`` works too,
        but please give one.
    cache : bool, optional
        If True (the default) each record is downloaded once and reused. If
        False, every lookup goes back to the server (batch functions still
        download each record only once per call).
    retry : int, optional
        How many times to retry a request that fails for a transient reason:
        a timeout, a dropped connection or HTTP 408/429/5xx. Retries back off
        exponentially (2, 4, 8 s and so on, capped at 60 s) and honour any
        ``Retry-After`` header the server sends. Defaults to 3.
    uniprotShortcut : bool, optional
        If True (the default), UniProt accessions NCBI isn't expected to hold
        (type code 7, see :meth:`get_ID_type`) go straight to UniProt. If
        False, NCBI is always tried first.
    api_key : str or None, optional
        NCBI API key. Raises NCBI's limit from 3 to 10 requests per second
        (see https://ncbiinsights.ncbi.nlm.nih.gov/2017/11/02/new-api-keys-for-the-e-utilities/).

    Attributes
    ----------
    datastore : geeneus.backend.ProteinParser.ProteinRequestParser
        The cache and lookup machinery behind the manager.
    """

    def __init__(
        self,
        email: str | None,
        cache: bool = True,
        retry: int = 3,
        uniprotShortcut: bool = True,
        api_key: str | None = None,
    ) -> None:
        self.datastore = ProteinRequestParser(email, cache, retry, shortcut=uniprotShortcut, api_key=api_key)
        self.error_status = self.datastore.error()

    # ----------------------------------------------------------------------
    # Datastore-wide functions (not tied to a specific accession)

    def keys(self) -> list[str]:
        """List the accessions held in the datastore.

        Returns
        -------
        list of str
            Upper-case accessions, as they're stored. UniProt isoform IDs are
            stored under their canonical accession (``P42685-2`` becomes
            ``P42685``) and PDB IDs under the GI they translate to.
        """
        return self.datastore.keys()

    def accession_classes(self) -> list[str]:
        """List the accession type names :meth:`get_other_accessions` can report.

        Returns
        -------
        list of str
            Each type name once, plus ``"Swissprot-Locus"`` for UniProt
            entry names such as ``FRK_HUMAN``.
        """
        return self.datastore.accession_classes()

    def has_key(self, ID: object) -> bool:
        """Check whether a record is already in the datastore.

        Never downloads anything.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        bool
            True if the record has been fetched (or loaded) already.
        """
        return self.datastore.has_key(_upper(ID))

    def error(self, ID: object) -> bool | None:
        """Check whether a stored record hit an error when it was downloaded.

        Never downloads anything.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        bool or None
            True if fetching the record failed (e.g. the server was
            unreachable even after retrying), False if it didn't, and None
            if the record hasn't been fetched yet or the accession is
            invalid.
        """
        record = self.datastore.get_stored_record(_upper(ID))
        return record.error() if record is not None else None

    def exists(self, ID: object) -> bool | None:
        """Check whether a stored record turned out to be a real protein record.

        Never downloads anything.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        bool or None
            True if the database returned a protein record, False if we
            asked and it had none (or the lookup failed), and None if the
            record hasn't been fetched yet or the accession is invalid.
        """
        record = self.datastore.get_stored_record(_upper(ID))
        return record.exists() if record is not None else None

    def purge(self) -> None:
        """Empty the datastore.

        Handy in long-running scripts, where the cache would otherwise keep
        every record ever fetched in memory.
        """
        self.datastore.purge_data_store()

    def datastore_size(self) -> int:
        """Count the records in the datastore.

        Returns
        -------
        int
            Number of stored records, including ones that turned out not to
            exist (they're cached too, so we don't ask again).
        """
        return self.datastore.datastore_size()

    def load_local_uniprot_xml(self, filename: str | Path) -> int:
        """Load every entry from a UniProt XML file into the datastore.

        The file is read incrementally, so big downloads don't need to fit in
        memory. No network requests are made, apart from InterPro if you later
        ask for domains.

        Parameters
        ----------
        filename : str or Path
            UniProt XML file (e.g. a download from https://www.uniprot.org).

        Returns
        -------
        int
            Number of entries loaded. Each one is stored under its primary
            accession; unusable entries are skipped with a warning.
        """
        return self.datastore.loadfile(filename)

    def save_datastore(self, filename: str | Path) -> Path:
        """Save the datastore to disk.

        Parameters
        ----------
        filename : str or Path
            Where to save it. ``.pi`` is appended unless the name already
            ends with it.

        Returns
        -------
        Path
            The file written.
        """
        return self.datastore.save_datastore(filename)

    def load_datastore(self, filename: str | Path) -> None:
        """Replace the datastore with one written by :meth:`save_datastore`.

        Only load files you created yourself: datastores are pickles, and
        unpickling a file can run arbitrary code.

        Parameters
        ----------
        filename : str or Path
            File written by :meth:`save_datastore`.

        Raises
        ------
        TypeError
            If the file doesn't contain a geeneus datastore.
        """
        self.datastore.load_datastore(filename)

    def load_datatore(self, filename: str | Path) -> None:
        """Misspelled alias of :meth:`load_datastore`, kept so old scripts keep working.

        Parameters
        ----------
        filename : str or Path
            File written by :meth:`save_datastore`.
        """
        self.datastore.load_datastore(filename)

    # ----------------------------------------------------------------------
    # Per-accession functions. Each downloads the record if it isn't loaded,
    # and returns None if there's no usable record.

    def get_record_source(self, ID: object) -> str | None:
        """Say which database a record came from.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        str or None
            ``"NCBI"`` or ``"UniProt"``.
        """
        return self.datastore.get_protein_source(_upper(ID))

    def get_record_creation_date(self, ID: object) -> str | None:
        """Get the date the record was created.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        str or None
            The date as the source database writes it: ``"01-NOV-1995"``
            for NCBI records and ``"1995-11-01"`` for UniProt ones.
        """
        return self.datastore.get_creation_date(_upper(ID))

    def get_protein_name(self, ID: object) -> str | None:
        """Get the protein's name.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        str or None
            The name. For NCBI records it's the record's definition line
            (e.g. ``"p21 [Homo sapiens]"``), except for the Swiss-Prot
            records NCBI mirrors, where it's everything after
            ``RecName: Full=`` (so it can include ``AltName`` sections too).
            For UniProt records it's the recommended (or submitted) full
            name.
        """
        return self.datastore.get_protein_name(_upper(ID))

    def get_record_version(self, ID: object) -> str | None:
        """Get the record's sequence version.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        str or None
            The version number as a string (``"1"`` for unversioned records).
        """
        return self.datastore.get_record_version(_upper(ID))

    def get_protein_sequence(self, ID: object) -> str | None:
        """Get the primary amino acid sequence.

        Parameters
        ----------
        ID : str or int
            Accession. Isoform IDs (``P42685-2``) give the canonical
            sequence; use :meth:`get_isoforms` for the isoform itself.

        Returns
        -------
        str or None
            The sequence, in lower case.
        """
        return self.datastore.get_sequence(_upper(ID))

    def get_raw_xml(self, ID: object) -> Any:
        """Get the raw record behind an accession.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        object or None
            For NCBI records, the parsed GBSeq record (a dictionary-like
            ``Bio.Entrez`` object, so ``record["GBSeq_moltype"]`` works). For
            UniProt records, the entry's XML as a string.
        """
        return self.datastore.get_raw_xml(_upper(ID))

    def get_variants(self, ID: object) -> list[dict[str, Any]] | None:
        """Get the protein's annotated sequence variants.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        list of dict or None
            One dictionary per variant (a variant listing several
            alternative residues gives one dictionary each), with keys:

            ``location``
                1-based position of the first changed residue (int).
            ``original``
                Original residue(s), upper case. For deletions this is the
                whole deleted segment.
            ``mutant``
                Replacement residue(s), or ``"-"`` for a deletion.
            ``type``
                ``"Deletion"``, ``"Insertion"``, ``"Insertion & substitution"``,
                ``"Deletion & substitution"``, ``"Substitution (single)"``,
                ``"Substitution (double)"`` or ``"Substitution (N)"``.
            ``variant``
                ``"Original -> Mutant"`` summary (empty for deletions).
            ``notes``
                The record's annotation text (its format depends on the
                source database).
        """
        return self.datastore.get_variants(_upper(ID))

    def get_geneID(self, ID: object) -> str | None:
        """Get the NCBI GeneID of the gene encoding the protein.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        str or None
            The GeneID, or ``""`` if the record doesn't give one.
        """
        return self.datastore.get_geneID(_upper(ID))

    def get_gene_name(self, ID: object) -> str | None:
        """Get the name of the gene encoding the protein.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        str or None
            The gene name, or ``""`` if the record doesn't give one.
        """
        return self.datastore.get_gene_name(_upper(ID))

    def get_gene_locus(self, ID: object) -> dict[str, Any] | None:
        """Get where the protein's gene sits in the genome.

        The locus comes from NCBI's Gene database, looked up by the record's
        GeneID (see :meth:`get_geneID`). So it's the same whichever database
        the record came from, and every isoform of a gene shares it. The
        first call for each gene makes one request to NCBI and the answer's
        cached; :meth:`batch_get_gene_locus` looks up lots of genes together.
        Loci aren't saved by :meth:`save_datastore`.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        dict or None
            A dictionary with keys:

            ``gene_id``
                The GeneID it was looked up by (str).
            ``chromosome``
                e.g. ``"22"``. ``"X, Y"`` for genes in the pseudoautosomal
                regions, and ``""`` if NCBI doesn't give one (e.g. viruses).
            ``map_location``
                The cytogenetic band, e.g. ``"22q11.22"`` (``""`` if NCBI
                doesn't give one).
            ``locations``
                One dictionary per place the gene is annotated on the current
                reference assembly. Usually that's one, but pseudoautosomal
                genes have two and unannotated genes none. Each has:

                ``chromosome``
                    e.g. ``"22"``.
                ``accession``
                    The chromosome's sequence accession, e.g.
                    ``"NC_000022.11"``.
                ``start``, ``stop``
                    1-based, inclusive (int). ``start`` is always the smaller,
                    whichever strand the gene is on.
                ``strand``
                    ``"+"`` or ``"-"``.
                ``exon_count``
                    Number of exons (int).

            None if there's no record, the record has no GeneID (common for
            GenBank-only and viral proteins), or NCBI Gene couldn't supply the
            locus (asking again later will retry).
        """
        return self.datastore.get_gene_locus(_upper(ID))

    def get_taxonomy(self, ID: object) -> list[str] | None:
        """Get the source organism's lineage.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        list of str or None
            Lineage from the root down (e.g. ``["eukaryota", "metazoa",
            ...]``), lower case whichever database it came from.
        """
        return self.datastore.get_taxonomy(_upper(ID))

    def get_domains(self, ID: object) -> list[dict[str, Any]] | None:
        """Get the protein's Pfam domains.

        NCBI records carry their Pfam annotations, so those are free. UniProt
        records don't, so the first call for a UniProt-derived record makes
        one request to InterPro (Pfam's home since the Pfam website was
        retired) and caches the answer.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        list of dict or None
            One dictionary per domain, sorted by start position, with keys:

            ``start``
                1-based start position (int).
            ``stop``
                1-based end position, inclusive (int).
            ``type``
                Always ``"pfam"``.
            ``accession``
                The protein accession the domain was annotated on.
            ``label``
                The Pfam family's short name, e.g. ``"SH2"``.

            None if there's no record, or if InterPro couldn't be reached
            (asking again later will retry).
        """
        return self.datastore.get_domains(_upper(ID))

    def get_species(self, ID: object) -> str | None:
        """Get the species the protein comes from.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        str or None
            Scientific name, e.g. ``"Homo sapiens"``.
        """
        return self.datastore.get_species(_upper(ID))

    def get_host(self, ID: object) -> str | None:
        """Get the host organism of a viral protein.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        str or None
            e.g. ``"Homo sapiens (Human)"``, or ``"N/A"`` for non-viral
            proteins.
        """
        return self.datastore.get_host(_upper(ID))

    def get_other_accessions(self, ID: object) -> list[tuple[str, str]] | None:
        """Get the other accessions the protein is known by.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        list of (str, str) or None
            Sorted ``(accession type, accession)`` pairs. Types come from the
            vocabulary in :meth:`accession_classes`. UniProt records list far
            more cross-references (EMBL/GenBank protein IDs, RefSeq) than
            NCBI's copies do.
        """
        return self.datastore.get_other_accessions(_upper(ID))

    def get_protein_sequence_length(self, ID: object) -> int | None:
        """Get the length of the primary sequence.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        int or None
            Number of residues.
        """
        return self.datastore.get_protein_sequence_length(_upper(ID))

    def get_ID_type(self, ID: object) -> list[int | str]:
        """Work out what kind of accession something is, without looking it up.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        list
            ``[type code, type name]``. Codes: -2 IPI (retired, can't be
            looked up), -1 unknown, 0 GI, 1 RefSeq, 2 UniProt (mirrored by
            NCBI), 3 DDBJ, 4 GenBank, 5 EMBL, 6 PDB and 7 UniProt (not
            mirrored by NCBI).
        """
        return self.datastore.get_ID_type(_upper(ID))

    def get_isoforms(self, ID: object) -> dict[str, list[str]] | None:
        """Get the protein's alternative isoforms.

        Isoform sequences are rebuilt from the record's splice-variant
        annotations, so this never needs an extra request.

        Parameters
        ----------
        ID : str or int
            Accession.

        Returns
        -------
        dict or None
            Maps each isoform ID (e.g. ``"P42685-2"``) to ``[isoform name,
            sequence]``, sequence in lower case. The canonical isoform isn't
            included, and isoforms whose annotation doesn't fit the sequence
            are left out with a warning.
        """
        return self.datastore.get_isoforms(_upper(ID))

    def run_translation(self, Acc: object) -> str | int:
        """Translate an accession (usually a PDB chain) into a GI.

        Uses NCBI's esearch; successful translations are cached.

        Parameters
        ----------
        Acc : str
            Accession, e.g. ``"2YMB_A"``.

        Returns
        -------
        str or int
            The GI, or -1 if the search failed or didn't match exactly one
            protein (a bare PDB ID like ``"2YMB"`` matches every chain).
        """
        return self.datastore.translate_Asc2GI(_upper(Acc))

    # ----------------------------------------------------------------------
    # Batch functions. Records are fetched in as few requests as possible and
    # results come back in a read-only, case-insensitive dictionary.

    def batch_get_protein_sequence(self, IDList: Iterable[object]) -> CaseInsensitiveDict[str | None]:
        """Get the sequences of many proteins in as few requests as possible.

        Parameters
        ----------
        IDList : iterable of str or int
            Accessions.

        Returns
        -------
        CaseInsensitiveDict
            Read-only ``{accession: sequence}``; ``None`` for accessions with
            no usable record.
        """
        return self.datastore.batchFetch(self.datastore.get_sequence, _upper_all(IDList))

    def batch_get_protein_name(self, IDList: Iterable[object]) -> CaseInsensitiveDict[str | None]:
        """Get the names of many proteins in as few requests as possible.

        Parameters
        ----------
        IDList : iterable of str or int
            Accessions.

        Returns
        -------
        CaseInsensitiveDict
            Read-only ``{accession: protein name}``; ``None`` for accessions
            with no usable record.
        """
        return self.datastore.batchFetch(self.datastore.get_protein_name, _upper_all(IDList))

    def batch_get_variants(self, IDList: Iterable[object]) -> CaseInsensitiveDict[list[dict[str, Any]] | None]:
        """Get the variants of many proteins in as few requests as possible.

        Parameters
        ----------
        IDList : iterable of str or int
            Accessions.

        Returns
        -------
        CaseInsensitiveDict
            Read-only ``{accession: variant list}`` (see
            :meth:`get_variants` for the format); ``None`` for accessions
            with no usable record.
        """
        return self.datastore.batchFetch(self.datastore.get_variants, _upper_all(IDList))

    def batch_get_gene_locus(self, IDList: Iterable[object]) -> CaseInsensitiveDict[dict[str, Any] | None]:
        """Get the gene loci of many proteins in as few requests as possible.

        The records are fetched in batches as usual, then every gene they
        name is looked up in NCBI Gene together (up to 200 genes per
        request), so isoforms of one gene cost a single lookup.

        Parameters
        ----------
        IDList : iterable of str or int
            Accessions.

        Returns
        -------
        CaseInsensitiveDict
            Read-only ``{accession: locus}`` (see :meth:`get_gene_locus` for
            the format); ``None`` where there's no locus.
        """
        return self.datastore.batch_fetch_gene_loci(_upper_all(IDList))
