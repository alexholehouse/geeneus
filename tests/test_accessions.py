"""Accession classification and normalisation."""

import pytest

from geeneus.backend.Accessions import (
    DDBJ_CODE,
    EMBL_CODE,
    GENBANK_CODE,
    GI_CODE,
    IPI_CODE,
    PDB_CODE,
    REFSEQ_CODE,
    UNIPROT_CODE,
    UNIPROT_IN_NCBI_CODE,
    UNKNOWN_CODE,
    ID_type,
    classify_accession,
    is_pdb_chain,
    is_uniprot_code,
    ncbi_query_id,
    strip_uniprot_isoform,
    strip_version,
    uniprot_query_accession,
)


@pytest.mark.parametrize(
    ("accession", "expected_code"),
    [
        # RefSeq, including the newer WP_ (non-redundant) prefix, with or without a version
        ("NP_002736", REFSEQ_CODE),
        ("XP_055766", REFSEQ_CODE),
        ("NP_002736.3", REFSEQ_CODE),
        ("WP_000001234", REFSEQ_CODE),
        # GIs, bare or with the gi| prefix (input is upper-cased before classification)
        ("1842230", GI_CODE),
        ("GI|61742777", GI_CODE),
        # UniProt accessions NCBI mirrors (6 characters, O/P/Q first) and those it may not
        ("P42685", UNIPROT_IN_NCBI_CODE),
        ("Q96QD8-1", UNIPROT_IN_NCBI_CODE),
        ("A6NC57", UNIPROT_CODE),
        ("A0A023GPI8", UNIPROT_CODE),
        # INSDC protein IDs, by first letter of the prefix, in both 3+5 and 3+7 formats
        ("AAB29246", GENBANK_CODE),
        ("QHD43415", GENBANK_CODE),
        ("BAG63611", DDBJ_CODE),
        ("CAA37887", EMBL_CODE),
        # PDB entries and chains
        ("2YMB", PDB_CODE),
        ("2YMB_A", PDB_CODE),
        # IPI is retired, so it's recognised but can't be looked up
        ("IPI00018195", IPI_CODE),
        # nonsense
        ("FAKETEST", UNKNOWN_CODE),
        ("SHOULDN'T WORK", UNKNOWN_CODE),
        ("PAXI_HUMAN", UNKNOWN_CODE),
        ("", UNKNOWN_CODE),
    ],
)
def test_classify_accession(accession: str, expected_code: int) -> None:
    assert classify_accession(accession) == expected_code


def test_ID_type_keeps_the_old_return_format() -> None:
    assert ID_type("P42685") == [UNIPROT_IN_NCBI_CODE, "UniProtKB/Swiss-Prot"]
    assert ID_type("NP_002736") == [REFSEQ_CODE, "RefSeq"]


def test_ID_type_rejects_non_strings() -> None:
    assert ID_type(None)[0] == UNKNOWN_CODE
    assert ID_type(["P42685"])[0] == UNKNOWN_CODE


def test_is_uniprot_code() -> None:
    assert is_uniprot_code(UNIPROT_CODE)
    assert is_uniprot_code(UNIPROT_IN_NCBI_CODE)
    assert not is_uniprot_code(REFSEQ_CODE)


def test_is_pdb_chain_only_accepts_unversioned_chain_ids() -> None:
    assert is_pdb_chain("2YMB_A")
    assert is_pdb_chain("2ymb_a")
    # esummary can't translate bare entry IDs or versioned chains
    assert not is_pdb_chain("2YMB")
    assert not is_pdb_chain("2YMB_A.1")
    assert not is_pdb_chain("NP_002736")
    assert not is_pdb_chain("1842230")


def test_strip_version() -> None:
    assert strip_version("NP_002736.3") == "NP_002736"
    assert strip_version("NP_002736") == "NP_002736"


def test_strip_uniprot_isoform_only_touches_uniprot_accessions() -> None:
    assert strip_uniprot_isoform("P42685-2") == "P42685"
    assert strip_uniprot_isoform("P42685") == "P42685"
    assert strip_uniprot_isoform("NP_002736") == "NP_002736"


def test_ncbi_query_id_drops_the_gi_prefix() -> None:
    assert ncbi_query_id("GI|61742777") == "61742777"
    assert ncbi_query_id("NP_002736") == "NP_002736"


def test_uniprot_query_accession_drops_isoform_and_version() -> None:
    assert uniprot_query_accession("P42685-2") == "P42685"
    assert uniprot_query_accession("P42685.1") == "P42685"
