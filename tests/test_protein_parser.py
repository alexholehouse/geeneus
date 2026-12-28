"""The datastore: routing, batching, matching, caching and persistence (offline)."""

import pickle
from pathlib import Path
from typing import Any

import pytest

from geeneus.backend import ProteinParser
from geeneus.backend.DataStructures import CaseInsensitiveDict
from geeneus.backend.ProteinObject import ProteinObject
from geeneus.backend.ProteinParser import ProteinRequestParser, match_ncbi_records
from geeneus.backend.UniprotAPI import UNIPROT_ACCESSIONS_URL, UNIPROT_SEARCH_URL
from tests.conftest import DATA_DIR, UNIPROT_FIXTURE, ReplayServer, present

# GenBank-format accession nobody has been assigned
UNASSIGNED_GENBANK = "ZZZ99999"


def make_parser(server: ReplayServer, **kwargs: Any) -> ProteinRequestParser:
    """A parser that talks to the replay server."""
    return ProteinRequestParser(None, http=server, **kwargs)


def ncbi_utilities_called(server: ReplayServer) -> list[str]:
    """The E-utilities the server was asked for, in order (e.g. ``["esummary.fcgi", "efetch.fcgi"]``)."""
    return [call.url.rsplit("/", 1)[-1] for call in server.calls_to("NCBI")]


def gene_lookups(server: ReplayServer) -> list[str]:
    """The GeneIDs sent in each NCBI Gene request, in order (e.g. ``["5594,4012"]``)."""
    return [call.fields["id"] for call in server.calls_to("NCBI") if call.fields.get("db") == "gene"]


# --------------------------------------------------------------------------
# Matching NCBI replies to requests


def test_match_ncbi_records_handles_dropped_and_repeated_ids(mixed_ncbi_reply: list[Any]) -> None:
    # the recorded reply: 9 IDs asked for, 8 records back (FAKETEST1 dropped, two repeated)
    requested = ["NP_002736", "P42685", "AAB29246", "1842230", "GI|61742777", "FAKETEST1", "Q13480", "AAB29246.1"]
    matched = match_ncbi_records(requested, mixed_ncbi_reply)

    assert set(matched) == set(requested) - {"FAKETEST1"}
    assert matched["1842230"]["GBSeq_primary-accession"] == "AAC53040"
    assert matched["GI|61742777"]["GBSeq_primary-accession"] == "NP_005566"
    assert matched["AAB29246.1"] is matched["AAB29246"]


def test_match_ncbi_records_prefers_the_newest_version() -> None:
    older = {"GBSeq_primary-accession": "NP_1", "GBSeq_accession-version": "NP_1.1", "GBSeq_other-seqids": []}
    newer = {"GBSeq_primary-accession": "NP_1", "GBSeq_accession-version": "NP_1.2", "GBSeq_other-seqids": []}

    matched = match_ncbi_records(["NP_1", "NP_1.1"], [older, newer])

    assert matched["NP_1"] is newer
    assert matched["NP_1.1"] is older


def test_match_ncbi_records_single_request_single_record() -> None:
    # e.g. a merged accession NCBI no longer lists on the record it returns
    record = {"GBSeq_primary-accession": "NP_9", "GBSeq_accession-version": "NP_9.1", "GBSeq_other-seqids": []}
    assert match_ncbi_records(["NP_OLD"], [record]) == {"NP_OLD": record}


# --------------------------------------------------------------------------
# Fetching


def test_batch_fetch_uses_one_request(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)
    ids = ["NP_002736", "AAB29246", "1842230", "GI|61742777", UNASSIGNED_GENBANK]

    sequences = parser.batchFetch(parser.get_sequence, ids)

    assert len(replay_server.calls) == 1
    assert {accession: len(sequence or "") for accession, sequence in sequences.items()} == {
        "NP_002736": 360,
        "AAB29246": 164,
        "1842230": 393,
        "GI|61742777": 1025,
        UNASSIGNED_GENBANK: 0,
    }
    assert not parser.protein_exists(UNASSIGNED_GENBANK)
    assert not parser.protein_error(UNASSIGNED_GENBANK)


def test_batch_fetch_returns_a_case_insensitive_dict(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)
    names = parser.batchFetch(parser.get_protein_name, ["NP_002736"])
    assert isinstance(names, CaseInsensitiveDict)
    assert names["np_002736"] == names["NP_002736"]


def test_large_batches_are_split(replay_server: ReplayServer, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(ProteinParser, "NCBI_BATCH_SIZE", 2)
    parser = make_parser(replay_server)

    parser.prefetch(["NP_002736", "AAB29246", "1842230", "NP_005566", "Q13480"])

    assert [len(call.fields["id"].split(",")) for call in replay_server.calls] == [2, 2, 1]
    assert parser.datastore_size() == 5


def test_invalid_accessions_never_reach_a_server(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)

    assert parser.get_sequence("SHOULDN'T WORK") is None
    assert parser.get_protein_sequence_length("FAKETEST") is None
    assert parser.protein_error("FAKETEST")

    assert replay_server.calls == []
    assert parser.datastore_size() == 0


def test_isoform_ids_share_the_canonical_record(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)
    parser.get_sequence("P42685-2")
    parser.get_sequence("P42685")
    assert len(replay_server.calls) == 1
    assert parser.keys() == ["P42685"]


def test_uniprot_shortcut_and_fallback_share_one_uniprot_request(replay_server: ReplayServer) -> None:
    # B4DY49 can only be a UniProt accession, so it goes straight there; NCBI
    # "doesn't have" Q9UQB8, so that falls back to UniProt in the same request.
    # B4DY49 has since been merged into P42685, so it's then found by a search.
    replay_server.hidden_from_ncbi = {"Q9UQB8"}
    parser = make_parser(replay_server)

    parser.prefetch(["B4DY49", "Q9UQB8", "NP_002736"])

    ncbi_calls = replay_server.calls_to("NCBI")
    uniprot_calls = replay_server.calls_to("UniProt")
    assert [call.fields["id"] for call in ncbi_calls] == ["Q9UQB8,NP_002736"]
    assert [call.url for call in uniprot_calls] == [UNIPROT_ACCESSIONS_URL, UNIPROT_SEARCH_URL]
    assert sorted(uniprot_calls[0].fields["accessions"].split(",")) == ["B4DY49", "Q9UQB8"]
    assert uniprot_calls[1].fields["query"] == "sec_acc:B4DY49"

    assert parser.get_protein_source("B4DY49") == "UniProt"
    assert parser.get_protein_source("Q9UQB8") == "UniProt"
    assert parser.get_protein_source("NP_002736") == "NCBI"


def test_shortcut_off_tries_ncbi_first(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server, shortcut=False)
    parser.get_sequence("B4DY49")
    # the second UniProt request is the search that finds merged accessions
    assert [call.service for call in replay_server.calls] == ["NCBI", "UniProt", "UniProt"]


def test_a_lone_unknown_id_is_missing_not_an_error(replay_server: ReplayServer) -> None:
    # NCBI answers this with HTTP 400 "failed to retrieve", which means "no such record"
    parser = make_parser(replay_server)

    assert parser.get_sequence(UNASSIGNED_GENBANK) is None
    assert not parser.protein_exists(UNASSIGNED_GENBANK)
    assert not parser.protein_error(UNASSIGNED_GENBANK)


def test_a_batch_of_unknown_ids_costs_one_request(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)
    parser.prefetch(["ZZZ99999", "ZZZ99998", "NP_999999999"])

    assert len(replay_server.calls) == 1
    assert not any(parser.protein_exists(key) or parser.protein_error(key) for key in parser.keys())


def test_unknown_uniprot_ids_at_ncbi_still_fall_back(replay_server: ReplayServer) -> None:
    replay_server.hidden_from_ncbi = {"P42685"}
    parser = make_parser(replay_server)
    assert parser.get_protein_source("P42685") == "UniProt"


def test_a_refused_request_fails_its_batch_without_splitting(replay_server: ReplayServer) -> None:
    replay_server.rejected_by_ncbi = {"NP_005566"}
    parser = make_parser(replay_server)

    parser.prefetch(["NP_002736", "NP_005566", "AAB29246"])

    assert len(replay_server.calls) == 1
    assert all(parser.protein_error(key) for key in ["NP_002736", "NP_005566", "AAB29246"])


def test_ncbi_outage_gives_error_records_and_uniprot_fallback(replay_server: ReplayServer) -> None:
    replay_server.ncbi_down = True
    parser = make_parser(replay_server)

    parser.prefetch(["NP_002736", "P42685"])

    assert parser.protein_error("NP_002736")
    assert parser.get_protein_source("P42685") == "UniProt"


def test_pdb_ids_are_translated_once(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)

    assert parser.get_gene_name("1ABC_A") == "FRK"
    assert parser.get_gene_name("1ABC_A") == "FRK"
    # an ambiguous PDB ID (several chains) can't be resolved
    assert parser.get_sequence("1ABC") is None

    esearches = [call for call in replay_server.calls if call.url.endswith("esearch.fcgi")]
    assert [call.fields["term"] for call in esearches] == ["1ABC_A", "1ABC"]


def test_batches_translate_pdb_chains_together(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)

    gene_names = parser.batchFetch(parser.get_gene_name, ["1ABC_A", "1ABC_B", "NP_005566"])

    assert dict(gene_names) == {"1ABC_A": "FRK", "1ABC_B": "MAPK1", "NP_005566": "LNPEP"}
    # one request to translate both chains, one to fetch all three records
    assert ncbi_utilities_called(replay_server) == ["esummary.fcgi", "efetch.fcgi"]
    assert replay_server.calls[0].fields["id"] == "1ABC_A,1ABC_B"


def test_batch_pdb_translations_are_cached(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)

    parser.batchFetch(parser.get_sequence, ["1ABC_A", "1ABC_B"])
    parser.batchFetch(parser.get_sequence, ["1ABC_A", "1ABC_B"])
    parser.get_sequence("1ABC_B")

    assert ncbi_utilities_called(replay_server) == ["esummary.fcgi", "efetch.fcgi"]
    assert parser.translate_Asc2GI("1ABC_B") == "66932916"


def test_pdb_chains_are_translated_in_batches_of_ncbi_batch_size(
    replay_server: ReplayServer, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(ProteinParser, "NCBI_BATCH_SIZE", 1)
    parser = make_parser(replay_server)

    parser.prefetch(["1ABC_A", "1ABC_B"])

    esummaries = [call.fields["id"] for call in replay_server.calls if call.url.endswith("esummary.fcgi")]
    assert esummaries == ["1ABC_A", "1ABC_B"]


def test_unknown_pdb_chains_in_a_batch_arent_searched_one_by_one(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)

    sequences = parser.batchFetch(parser.get_sequence, ["9ZZZ_Q", "9ZZZ_R"])

    assert dict(sequences) == {"9ZZZ_Q": None, "9ZZZ_R": None}
    assert ncbi_utilities_called(replay_server) == ["esummary.fcgi"]


def test_an_ncbi_outage_doesnt_send_pdb_chains_one_by_one(replay_server: ReplayServer) -> None:
    replay_server.ncbi_down = True
    parser = make_parser(replay_server)

    sequences = parser.batchFetch(parser.get_sequence, ["1ABC_A", "1ABC_B"])

    assert dict(sequences) == {"1ABC_A": None, "1ABC_B": None}
    assert ncbi_utilities_called(replay_server) == ["esummary.fcgi"]


def test_bare_pdb_ids_in_a_batch_are_searched_once(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)

    sequences = parser.batchFetch(parser.get_sequence, ["1ABC"])

    # esummary can't translate a bare entry ID, so it goes to esearch (which
    # finds two chains, so it can't be resolved), but only once
    assert sequences["1ABC"] is None
    assert ncbi_utilities_called(replay_server) == ["esearch.fcgi"]


def test_domains_for_uniprot_records_are_fetched_lazily(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)
    parser.get_sequence("B4DY49")
    assert replay_server.calls_to("InterPro") == []

    labels = [domain["label"] for domain in parser.get_domains("B4DY49") or []]

    assert labels == ["SH3_1", "SH2", "PK_Tyr_Ser-Thr"]
    assert len(replay_server.calls_to("InterPro")) == 1


# --------------------------------------------------------------------------
# Gene loci


def test_gene_locus_comes_from_ncbi_gene(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)

    locus = present(parser.get_gene_locus("NP_002736"))

    assert (locus["gene_id"], locus["chromosome"], locus["map_location"]) == ("5594", "22", "22q11.22")
    assert locus["locations"][0]["accession"] == "NC_000022.11"
    assert ncbi_utilities_called(replay_server) == ["efetch.fcgi", "esummary.fcgi"]


def test_gene_loci_are_cached_and_shared_by_a_genes_proteins(replay_server: ReplayServer) -> None:
    # FRK (GeneID 2444) twice: P42685 from UniProt (NCBI pretends not to have
    # it), and its GI from NCBI
    replay_server.hidden_from_ncbi = {"P42685"}
    parser = make_parser(replay_server)

    from_uniprot = parser.get_gene_locus("P42685")
    from_ncbi = parser.get_gene_locus("1169745")
    parser.get_gene_locus("P42685")

    assert (parser.get_protein_source("P42685"), parser.get_protein_source("1169745")) == ("UniProt", "NCBI")
    assert from_ncbi == from_uniprot
    assert present(from_ncbi)["chromosome"] == "6"
    assert gene_lookups(replay_server) == ["2444"]


def test_records_without_a_gene_id_have_no_locus(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)

    assert parser.get_gene_locus("AAB29246") is None
    assert parser.get_gene_locus("NOT AN ACCESSION") is None
    assert gene_lookups(replay_server) == []


def test_batches_look_up_every_gene_together(replay_server: ReplayServer) -> None:
    # P42685 comes from UniProt (NCBI pretends not to have it), the rest from NCBI
    replay_server.hidden_from_ncbi = {"P42685"}
    parser = make_parser(replay_server)

    loci = parser.batch_fetch_gene_loci(["NP_002736", "NP_005566", "P42685", "AAB29246"])

    chromosomes = {accession: locus["chromosome"] if locus else None for accession, locus in loci.items()}
    assert chromosomes == {"NP_002736": "22", "NP_005566": "5", "P42685": "6", "AAB29246": None}
    assert parser.get_protein_source("P42685") == "UniProt"
    assert isinstance(loci, CaseInsensitiveDict)
    assert gene_lookups(replay_server) == ["5594,4012,2444"]
    # one request for the records at each database, one for the genes
    assert len(replay_server.calls) == 3


def test_gene_loci_are_looked_up_in_batches_of_ncbi_batch_size(
    replay_server: ReplayServer, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(ProteinParser, "NCBI_BATCH_SIZE", 2)
    parser = make_parser(replay_server)

    parser.batch_fetch_gene_loci(["NP_002736", "NP_005566", "P42685"])

    assert gene_lookups(replay_server) == ["5594,4012", "2444"]


def test_unknown_gene_ids_in_a_batch_arent_looked_up_one_by_one(replay_server: ReplayServer) -> None:
    replay_server.hidden_from_ncbi_gene = {"5594", "4012"}
    parser = make_parser(replay_server)

    loci = parser.batch_fetch_gene_loci(["NP_002736", "NP_005566"])

    assert dict(loci) == {"NP_002736": None, "NP_005566": None}
    assert gene_lookups(replay_server) == ["5594,4012"]


def test_an_ncbi_gene_outage_gives_no_locus_and_asking_again_retries(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)
    parser.prefetch(["NP_002736"])

    replay_server.ncbi_down = True
    assert parser.get_gene_locus("NP_002736") is None
    replay_server.ncbi_down = False

    assert present(parser.get_gene_locus("NP_002736"))["chromosome"] == "22"
    assert gene_lookups(replay_server) == ["5594", "5594"]


def test_gene_loci_are_looked_up_again_when_caching_is_off(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server, cache=False)

    parser.get_gene_locus("NP_002736")
    parser.get_gene_locus("NP_002736")
    parser.batch_fetch_gene_loci(["NP_002736", "NP_002736"])

    assert gene_lookups(replay_server) == ["5594", "5594", "5594"]


def test_a_failed_lookup_with_caching_off_doesnt_give_an_old_locus(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server, cache=False)
    parser.get_gene_locus("NP_002736")

    replay_server.hidden_from_ncbi_gene = {"5594"}

    assert parser.get_gene_locus("NP_002736") is None


def test_changing_a_locus_doesnt_change_the_cache(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)

    # P42685 and its GI are separate records of the same gene, so they share a cached locus
    present(parser.get_gene_locus("P42685"))["locations"].clear()

    assert present(parser.get_gene_locus("1169745"))["locations"]


def test_purge_forgets_gene_loci(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)
    parser.get_gene_locus("NP_002736")

    parser.purge_data_store()
    parser.get_gene_locus("NP_002736")

    assert gene_lookups(replay_server) == ["5594", "5594"]


# --------------------------------------------------------------------------
# Caching


def test_cache_on_reuses_records(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server, cache=True)
    parser.get_sequence("NP_002736")
    parser.get_protein_name("NP_002736")
    assert len(replay_server.calls) == 1


def test_cache_off_refetches_but_batches_still_fetch_once(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server, cache=False)

    parser.batchFetch(parser.get_sequence, ["NP_002736", "AAB29246", "1842230"])
    assert len(replay_server.calls) == 1

    parser.get_sequence("NP_002736")
    assert len(replay_server.calls) == 2


def test_has_key_never_downloads(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)
    assert not parser.has_key("NP_002736")
    parser.get_sequence("NP_002736")
    assert parser.has_key("np_002736")
    assert len(replay_server.calls) == 1


def test_purge(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)
    parser.get_sequence("NP_002736")
    parser.purge_data_store()
    assert parser.datastore_size() == 0


def test_accession_classes() -> None:
    classes = ProteinRequestParser(None).accession_classes()
    assert "Unknown" not in classes
    assert len(classes) == len(set(classes))
    assert {"GI", "RefSeq", "UniProtKB/Swiss-Prot", "Swissprot-Locus"} <= set(classes)


# --------------------------------------------------------------------------
# Persistence


def test_save_and_load_roundtrip(replay_server: ReplayServer, tmp_path: Path) -> None:
    parser = make_parser(replay_server)
    parser.prefetch(["NP_002736", "AAB29246"])

    saved_path = parser.save_datastore(tmp_path / "store")
    assert saved_path.name == "store.pi"
    assert parser.save_datastore(tmp_path / "store.pi") == saved_path

    reloaded = make_parser(ReplayServer())
    reloaded.load_datastore(saved_path)
    assert sorted(reloaded.keys()) == ["AAB29246", "NP_002736"]
    assert reloaded.get_sequence("NP_002736") == parser.get_sequence("NP_002736")


def test_loading_something_else_fails_loudly(tmp_path: Path) -> None:
    not_a_datastore = tmp_path / "other.pi"
    not_a_datastore.write_bytes(pickle.dumps(["just", "a", "list"]))
    with pytest.raises(TypeError):
        ProteinRequestParser(None).load_datastore(not_a_datastore)


def test_legacy_placeholder_entry_is_dropped(tmp_path: Path) -> None:
    legacy = tmp_path / "legacy.pi"
    legacy.write_bytes(pickle.dumps({-1: -1, "NP_1": ProteinObject.missing_record("NP_1")}))

    parser = ProteinRequestParser(None)
    parser.load_datatore(legacy)

    assert parser.keys() == ["NP_1"]


def test_loadfile_reads_local_uniprot_xml(replay_server: ReplayServer) -> None:
    parser = make_parser(replay_server)
    assert parser.loadfile(DATA_DIR / UNIPROT_FIXTURE) == 7
    assert parser.get_gene_name("P05923") == "vpu"
    assert replay_server.calls == []
