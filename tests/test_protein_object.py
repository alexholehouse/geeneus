"""Building ProteinObjects from recorded NCBI records."""

import copy
from typing import Any

import pytest

from geeneus.backend.ProteinObject import (
    BadXMLException,
    ProteinObject,
    build_deletion,
    classify_mutation,
    ncbi_record_identifiers,
)
from tests.conftest import present

# Sequences whose isoforms NCBI describes with splice-variant regions
NCBI_ISOFORM_PROTEINS = ["P42685", "Q13480", "Q9UQB8", "P19020", "Q14814", "Q9UK53"]


def test_basic_fields(ncbi_records: dict[str, Any]) -> None:
    protein = ProteinObject("P42685", [ncbi_records["P42685"]])

    assert protein.exists() and not protein.error()
    assert protein.source() == "NCBI"
    assert present(protein.get_protein_name()).startswith("Tyrosine-protein kinase FRK")
    assert protein.get_gene_name() == "FRK"
    assert protein.get_geneID() == "2444"
    assert protein.get_protein_sequence_length() == 505
    sequence = present(protein.get_protein_sequence())
    assert sequence == sequence.lower()
    assert protein.get_species() == "Homo sapiens"
    assert present(protein.get_taxonomy())[0] == "eukaryota"
    assert protein.get_host() == "N/A"
    assert protein.get_version() == "1"


def test_versions_come_from_the_accession_version(ncbi_records: dict[str, Any]) -> None:
    assert ProteinObject("NP_002736", [ncbi_records["NP_002736"]]).get_version() == "3"


def test_other_accessions_are_typed_pairs(ncbi_records: dict[str, Any]) -> None:
    other = present(ProteinObject("P42685", [ncbi_records["P42685"]]).get_other_accessions())
    assert ("GI", "1169745") in other
    assert ("Swissprot-Locus", "FRK_HUMAN") in other
    assert ("UniProtKB/Swiss-Prot", "P42685") in other


def test_unrecognised_seqids_are_left_out(ncbi_records: dict[str, Any]) -> None:
    # AAB29246 also carries bbm|326947 and bbs|140979 (internal NCBI IDs)
    other = ProteinObject("AAB29246", [ncbi_records["AAB29246"]]).get_other_accessions()
    assert other == [("GI", "453135"), ("GenBank", "AAB29246"), ("GenBank", "AAB29246.1")]


def test_pfam_domains(ncbi_records: dict[str, Any]) -> None:
    domains = present(ProteinObject("AAC53040", [ncbi_records["AAC53040"]]).get_domains())
    assert [(domain["label"], domain["start"], domain["stop"]) for domain in domains] == [
        ("P53_TAD", 6, 30),
        ("P53_tetramer", 319, 357),
    ]
    assert all(domain["type"] == "pfam" for domain in domains)


def test_variants(ncbi_records: dict[str, Any]) -> None:
    variants = present(ProteinObject("P42685", [ncbi_records["P42685"]]).get_variants())
    first = variants[0]
    assert (first["location"], first["original"], first["mutant"], first["type"]) == (
        100,
        "I",
        "V",
        "Substitution (single)",
    )
    assert "VAR_041702" in first["notes"]


def test_double_substitution(ncbi_records: dict[str, Any]) -> None:
    variants = present(ProteinObject("P05923", [ncbi_records["P05923"]]).get_variants())
    assert variants[0]["original"] == "QI" and variants[0]["mutant"] == "IV"
    assert variants[0]["type"] == "Substitution (double)"


def test_viral_host(ncbi_records: dict[str, Any]) -> None:
    protein = ProteinObject("P05923", [ncbi_records["P05923"]])
    assert protein.get_host() == "Homo sapiens (Human)"
    assert protein.get_gene_name() == "vpu"


@pytest.mark.parametrize("accession", NCBI_ISOFORM_PROTEINS)
def test_isoforms_match_uniprots_own_sequences(
    accession: str, ncbi_records: dict[str, Any], uniprot_isoform_sequences: dict[str, str]
) -> None:
    isoforms = present(ProteinObject(accession, [ncbi_records[accession]]).get_isoforms())
    expected = {iso_id: seq for iso_id, seq in uniprot_isoform_sequences.items() if iso_id.startswith(accession + "-")}

    assert expected, "fixture should contain isoforms for this protein"
    assert {iso_id: seq for iso_id, (_name, seq) in isoforms.items()} == expected


def test_isoform_names_with_punctuation(ncbi_records: dict[str, Any]) -> None:
    # Q14814 isoform names contain apostrophes and P19020's contain brackets, both of which broke 0.1.x
    q14814 = present(ProteinObject("Q14814", [ncbi_records["Q14814"]]).get_isoforms())
    p19020 = present(ProteinObject("P19020", [ncbi_records["P19020"]]).get_isoforms())
    assert q14814["Q14814-2"][0] == "MEF2DA'B"
    assert p19020["P19020-2"][0] == "D3(TM3-del)"


def test_record_missing_a_required_field_is_bad_xml(ncbi_records: dict[str, Any]) -> None:
    broken = copy.deepcopy(ncbi_records["NP_002736"])
    del broken["GBSeq_sequence"]
    with pytest.raises(BadXMLException):
        ProteinObject("NP_002736", [broken])


def test_non_protein_records_dont_exist(ncbi_records: dict[str, Any]) -> None:
    nucleotide = copy.deepcopy(ncbi_records["NP_002736"])
    nucleotide["GBSeq_moltype"] = "mRNA"
    protein = ProteinObject("NP_002736", [nucleotide])
    assert not protein.exists()
    assert protein.get_raw_xml() is not None


def test_error_and_missing_records() -> None:
    error = ProteinObject.error_record("NP_002736")
    missing = ProteinObject.missing_record("NP_002736")
    assert error.error() and not error.exists()
    assert not missing.error() and not missing.exists()
    assert error.get_protein_sequence() is None
    assert missing.get_protein_sequence_length() is None


def test_record_identifiers(ncbi_records: dict[str, Any]) -> None:
    identifiers = ncbi_record_identifiers(ncbi_records["P42685"])
    assert {"P42685", "P42685.1", "1169745", "FRK_HUMAN"} <= identifiers


@pytest.mark.parametrize(
    ("original", "mutant", "expected"),
    [
        ("A", "V", "Substitution (single)"),
        ("AB", "VW", "Substitution (double)"),
        ("ABC", "VWX", "Substitution (3)"),
        ("A", "AV", "Insertion"),
        ("A", "VW", "Insertion & substitution"),
        ("AB", "V", "Deletion & substitution"),
    ],
)
def test_classify_mutation(original: str, mutant: str, expected: str) -> None:
    assert classify_mutation(original, mutant) == expected


def test_deletion_records_every_deleted_residue() -> None:
    deletion = build_deletion(3, 5, "mabcdef", "Missing")
    # 0.1.x only recorded the first deleted residue here
    assert deletion["original"] == "BCD"
    assert deletion["mutant"] == "-"
    assert deletion["type"] == "Deletion"
