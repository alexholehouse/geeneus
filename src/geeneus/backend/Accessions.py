# Accession number classification (private)
#
# Copyright 2012-2026 by Alex Holehouse - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu

"""Work out what kind of protein accession a string is from its format alone.

This lets geeneus decide which database to ask (NCBI or UniProt) and lets us
avoid sending queries that have no hope of matching anything to remote
servers. Everything here is pure string handling - no networking.
"""

import re
from typing import Final

# ---------------------------------------------------------------------------
# Accession type codes. These numbers are part of the public API (they're the
# first element of ProteinManager.get_ID_type()), so they're kept identical to
# geeneus <= 0.1.9.
IPI_CODE: Final = -2
UNKNOWN_CODE: Final = -1
GI_CODE: Final = 0
REFSEQ_CODE: Final = 1
UNIPROT_IN_NCBI_CODE: Final = 2
DDBJ_CODE: Final = 3
GENBANK_CODE: Final = 4
EMBL_CODE: Final = 5
PDB_CODE: Final = 6
UNIPROT_CODE: Final = 7

# Human readable names for each code. UniProt accessions get the same label
# whether or not we expect NCBI to hold them (codes 2 and 7), because there's
# no way to tell Swiss-Prot and TrEMBL apart from the accession alone. Code 8
# has never been returned but is kept so existing lookups don't break.
IDTYPES: Final[dict[int, str]] = {
    IPI_CODE: "International Protein Index",
    UNKNOWN_CODE: "Unknown protein accession type",
    GI_CODE: "GI",
    REFSEQ_CODE: "RefSeq",
    UNIPROT_IN_NCBI_CODE: "UniProtKB/Swiss-Prot",
    DDBJ_CODE: "DDBJ",
    GENBANK_CODE: "GenBank",
    EMBL_CODE: "EMBL",
    PDB_CODE: "PDB",
    UNIPROT_CODE: "UniProtKB/Swiss-Prot",
    8: "Unknown protein accession type",
}

# Label used for UniProt entry names (e.g. FRK_HUMAN) in other_accessions lists
SWISSPROT_LOCUS_LABEL: Final = "Swissprot-Locus"

# ---------------------------------------------------------------------------
# Accession formats. All patterns are anchored and applied to an upper-case
# accession with any ".version" suffix removed.

# RefSeq protein prefixes (AP_, NP_, XP_, YP_, WP_; ZP_ is retired but was
# accepted by earlier geeneus versions). Source: NCBI RefSeq accession table,
# https://www.ncbi.nlm.nih.gov/books/NBK21091/table/ch18.T.refseq_accession_numbers_and_mole/
REFSEQ_PATTERN: Final = re.compile(r"^(?:AP|NP|XP|YP|WP|ZP)_\d+$")

# GI numbers, either bare digits or with a "GI|" / "GI" prefix
GI_PATTERN: Final = re.compile(r"^(?:GI\|?)?\d+$")

# PDB IDs are a digit followed by three alphanumerics, optionally with a chain
# suffix (e.g. 2YMB_A). Source: https://www.wwpdb.org/documentation/file-format
PDB_PATTERN: Final = re.compile(r"^\d[A-Z0-9]{3}(?:_[A-Z0-9]{1,4})?$")

# A PDB chain exactly as NCBI's protein database names it (entry, underscore,
# chain, no version). Only these can be translated to GIs in batches: esummary
# rejects bare entry IDs (2YMB) and versioned chains (2YMB_A.1) as invalid
# (checked December 2026).
PDB_CHAIN_PATTERN: Final = re.compile(r"^\d[A-Z0-9]{3}_[A-Z0-9]{1,4}$")

# UniProtKB accession format, with an optional isoform suffix (e.g. P12345-2).
# Source: https://www.uniprot.org/help/accession_numbers
UNIPROT_PATTERN: Final = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$"
)

# Old-style 6 character accessions starting with O, P or Q are the ones we
# expect NCBI to mirror, so they're tried at NCBI first (code 2). Everything
# else UniProt-shaped goes to UniProt directly when shortcutting is on.
UNIPROT_IN_NCBI_PATTERN: Final = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9](?:-\d+)?$")

# UniProt isoform suffix, which we strip before looking anything up
UNIPROT_ISOFORM_SUFFIX: Final = re.compile(r"-\d+$")

# International Protein Index IDs (retired in 2011, so neither NCBI nor UniProt
# can look them up, but they're still a valid accession type)
IPI_PATTERN: Final = re.compile(r"^IPI\d+$")

# INSDC (GenBank/EMBL/DDBJ) protein IDs are 3 letters followed by 5 or 7 digits
INSDC_PROTEIN_PATTERN: Final = re.compile(r"^[A-Z]{3}(?:\d{5}|\d{7})$")

# Which INSDC partner issued a protein ID, keyed by its first letter. Source:
# "protein" rows of https://www.ncbi.nlm.nih.gov/genbank/acc_prefix/
# (retrieved 2026-12-27). NCBI-issued IDs are reported as GenBank.
INSDC_PROTEIN_PREFIX_TO_CODE: Final[dict[str, int]] = {
    **{letter: GENBANK_CODE for letter in "ADEHJKMNOPQRTUWXY"},
    **{letter: DDBJ_CODE for letter in "BFGILZ"},
    **{letter: EMBL_CODE for letter in "CSV"},
}


def strip_version(accession: str) -> str:
    """Remove a trailing ``.version`` from an accession.

    Parameters
    ----------
    accession : str
        Accession, e.g. ``"NP_002736.3"``.

    Returns
    -------
    str
        The accession up to (but not including) the first ``"."``, e.g.
        ``"NP_002736"``. Strings without a version are returned unchanged.
    """
    dot_position = accession.find(".")
    if dot_position > 0:
        return accession[:dot_position]
    return accession


def classify_accession(accession: str) -> int:
    """Return the accession type code for an accession string.

    Parameters
    ----------
    accession : str
        Any protein accession. Case and a trailing ``.version`` are ignored.

    Returns
    -------
    int
        One of the ``*_CODE`` constants defined in this module.
        ``UNKNOWN_CODE`` (-1) means the string doesn't look like any
        accession we know how to look up.
    """
    candidate = strip_version(accession.strip().upper())

    # the order matters: GIs are all digits so must be caught before PDB IDs,
    # and RefSeq IDs contain underscores which nothing else allows
    if REFSEQ_PATTERN.match(candidate):
        return REFSEQ_CODE

    if GI_PATTERN.match(candidate):
        return GI_CODE

    if PDB_PATTERN.match(candidate):
        return PDB_CODE

    if UNIPROT_PATTERN.match(candidate):
        if UNIPROT_IN_NCBI_PATTERN.match(candidate):
            return UNIPROT_IN_NCBI_CODE
        return UNIPROT_CODE

    if IPI_PATTERN.match(candidate):
        return IPI_CODE

    if INSDC_PROTEIN_PATTERN.match(candidate):
        return INSDC_PROTEIN_PREFIX_TO_CODE.get(candidate[0], UNKNOWN_CODE)

    return UNKNOWN_CODE


def ID_type(ProteinID: object) -> list[int | str]:
    """Classify an accession, returning ``[code, type name]``.

    Kept with its original name and return shape because it's exposed through
    ``ProteinManager.get_ID_type()``.

    Parameters
    ----------
    ProteinID : object
        The accession. Anything that isn't a string (e.g. the old ``-1``
        sentinel) is reported as unknown.

    Returns
    -------
    list of [int, str]
        The type code and its human readable name from ``IDTYPES``.
    """
    if not isinstance(ProteinID, str):
        return [UNKNOWN_CODE, IDTYPES[UNKNOWN_CODE]]

    code = classify_accession(ProteinID)
    return [code, IDTYPES[code]]


def is_uniprot_code(code: int) -> bool:
    """Return True if an accession type code is one of the UniProt codes.

    Parameters
    ----------
    code : int
        Accession type code from ``classify_accession``.

    Returns
    -------
    bool
        True for ``UNIPROT_IN_NCBI_CODE`` and ``UNIPROT_CODE``.
    """
    return code in (UNIPROT_IN_NCBI_CODE, UNIPROT_CODE)


def is_pdb_chain(accession: str) -> bool:
    """Return True if an accession is an unversioned PDB chain ID like ``2YMB_A``.

    Parameters
    ----------
    accession : str
        Any accession. Case and surrounding whitespace are ignored, but a
        ``.version`` suffix isn't: versioned chains don't count.

    Returns
    -------
    bool
        True if it matches ``PDB_CHAIN_PATTERN``, so NCBI's esummary can
        translate it.
    """
    return PDB_CHAIN_PATTERN.match(accession.strip().upper()) is not None


def strip_uniprot_isoform(accession: str) -> str:
    """Remove an isoform suffix (e.g. ``-2``) from a UniProt accession.

    geeneus stores and returns the canonical record for isoform accessions,
    so ``Q96QD8-1`` and ``Q96QD8`` share one datastore entry.

    Parameters
    ----------
    accession : str
        Upper-case accession.

    Returns
    -------
    str
        The accession without its isoform suffix. Non-UniProt accessions are
        returned unchanged.
    """
    if is_uniprot_code(classify_accession(accession)):
        return UNIPROT_ISOFORM_SUFFIX.sub("", accession)
    return accession


def ncbi_query_id(accession: str) -> str:
    """Convert a datastore key into the ID string we send to NCBI.

    Parameters
    ----------
    accession : str
        Upper-case accession, e.g. ``"GI|61742777"``.

    Returns
    -------
    str
        The ID with any ``GI|``/``GI`` prefix removed, so GIs are sent as
        plain digits (which is what NCBI's own records list them as).
    """
    if classify_accession(accession) == GI_CODE:
        return accession.removeprefix("GI").removeprefix("|")
    return accession


def uniprot_query_accession(accession: str) -> str:
    """Convert a datastore key into the accession we send to UniProt.

    UniProt's REST API rejects an entire batch if any accession carries a
    version or is otherwise malformed, so we strip both versions and isoform
    suffixes.

    Parameters
    ----------
    accession : str
        Upper-case UniProt accession, e.g. ``"P42685.1"``.

    Returns
    -------
    str
        The bare accession, e.g. ``"P42685"``.
    """
    return strip_uniprot_isoform(strip_version(accession))
