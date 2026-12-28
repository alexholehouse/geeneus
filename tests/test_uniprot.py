"""Parsing recorded UniProt entries and InterPro replies."""

import xml.etree.ElementTree as ET
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import pytest
import requests

from geeneus.backend import Networking
from geeneus.backend.Networking import UNIPROT, HttpClient, RateLimiter
from geeneus.backend.ProteinObject import ProteinObject
from geeneus.backend.UniprotAPI import (
    NS,
    UNIPROT_ACCESSIONS_URL,
    UNIPROT_NAMESPACE,
    UNIPROT_SEARCH_PAGE_SIZE,
    UNIPROT_SEARCH_URL,
    UniprotAPI,
    UniprotAPIException,
    iter_uniprot_xml_entries,
    parse_interpro_pfam_domains,
    parse_uniprot_entry,
)
from tests.conftest import DATA_DIR, UNIPROT_FIXTURE, FakeSession, ReplayServer, make_response, present

UNIPROT_ISOFORM_PROTEINS = ["P42685", "Q13480", "Q9UQB8", "P19020", "Q14814", "Q9UK53"]

# fast enough that tests using the real HTTP client never wait on the rate limiter
INSTANT_REQUESTS_PER_SECOND = 1e6

# Two made-up, minimal entries that both list ubiquitin's old accession P62988
# as secondary, as the four entries it was split into really do (checked
# December 2026). They're never parsed, so they don't need any other fields.
DEMERGED_ENTRIES = [
    f"<entry><accession>{primary}</accession><accession>P62988</accession></entry>" for primary in ("P0CG47", "P0CG48")
]


@pytest.fixture
def instant_uniprot_limits(monkeypatch: pytest.MonkeyPatch) -> None:
    """Let UniProt requests from the real HTTP client through without waiting."""
    monkeypatch.setitem(Networking._RATE_LIMITERS, UNIPROT.name, RateLimiter(INSTANT_REQUESTS_PER_SECOND))


def queued_api(replies: list[requests.Response]) -> tuple[UniprotAPI, FakeSession]:
    """A UniprotAPI whose requests get ``replies``, in order, and are recorded."""
    session = FakeSession(list(replies))
    return UniprotAPI(HttpClient(max_retries=0, session=session)), session


def uniprot_xml(*entries: str, headers: Mapping[str, str] | None = None) -> requests.Response:
    """A UniProt XML reply holding the given ``<entry>`` elements."""
    body = f'<?xml version="1.0" encoding="UTF-8"?><uniprot xmlns="{UNIPROT_NAMESPACE}">{"".join(entries)}</uniprot>'
    return make_response(200, body.encode(), headers)


def _variant_keys(protein: ProteinObject) -> list[tuple[Any, ...]]:
    """Comparable (location, original, mutant, type) tuples for a record's variants."""
    return sorted((v["location"], v["original"], v["mutant"], v["type"]) for v in present(protein.get_variants()))


def test_basic_fields(uniprot_entries: dict[str, ET.Element]) -> None:
    protein = parse_uniprot_entry("P42685", uniprot_entries["P42685"])

    assert protein.exists() and not protein.error()
    assert protein.source() == "UniProt"
    assert protein.get_protein_name() == "Tyrosine-protein kinase FRK"
    assert protein.get_gene_name() == "FRK"
    assert protein.get_geneID() == "2444"
    assert protein.get_protein_sequence_length() == 505
    assert protein.get_species() == "Homo sapiens"
    # lower case, to match NCBI-derived lineages
    assert present(protein.get_taxonomy())[:2] == ["eukaryota", "metazoa"]
    assert protein.get_host() == "N/A"
    assert protein.uniprot_accession == "P42685"


def test_viral_host(uniprot_entries: dict[str, ET.Element]) -> None:
    protein = parse_uniprot_entry("P05923", uniprot_entries["P05923"])
    assert protein.get_host() == "Homo sapiens (Human)"
    assert protein.get_gene_name() == "vpu"


def test_other_accessions_use_type_value_order(uniprot_entries: dict[str, ET.Element]) -> None:
    # 0.1.x returned (value, type) here but (type, value) for NCBI records
    other = present(parse_uniprot_entry("P42685", uniprot_entries["P42685"]).get_other_accessions())
    assert ("Swissprot-Locus", "FRK_HUMAN") in other
    assert ("RefSeq", "NP_002022.1") in other
    assert ("UniProtKB/Swiss-Prot", "P42685") in other


@pytest.mark.parametrize("accession", UNIPROT_ISOFORM_PROTEINS)
def test_isoforms_match_uniprots_own_sequences(
    accession: str, uniprot_entries: dict[str, ET.Element], uniprot_isoform_sequences: dict[str, str]
) -> None:
    isoforms = present(parse_uniprot_entry(accession, uniprot_entries[accession]).get_isoforms())
    expected = {iso_id: seq for iso_id, seq in uniprot_isoform_sequences.items() if iso_id.startswith(accession + "-")}
    assert {iso_id: seq for iso_id, (_name, seq) in isoforms.items()} == expected


@pytest.mark.parametrize("accession", ["P42685", "Q13480", "Q9UQB8", "Q14814", "Q9UK53", "P05923"])
def test_variants_agree_with_ncbi(
    accession: str, uniprot_entries: dict[str, ET.Element], ncbi_records: dict[str, Any]
) -> None:
    from_uniprot = parse_uniprot_entry(accession, uniprot_entries[accession])
    from_ncbi = ProteinObject(accession, [ncbi_records[accession]])
    assert _variant_keys(from_uniprot) == _variant_keys(from_ncbi)


def test_entry_without_sequence_is_rejected(uniprot_entries: dict[str, ET.Element]) -> None:
    entry = ET.fromstring(ET.tostring(uniprot_entries["P42685"]))
    entry.remove(entry.find("u:sequence", NS))  # type: ignore[arg-type]
    with pytest.raises(UniprotAPIException):
        parse_uniprot_entry("P42685", entry)


def test_domains_wait_until_asked_for(uniprot_entries: dict[str, ET.Element]) -> None:
    protein = parse_uniprot_entry("P42685", uniprot_entries["P42685"])
    assert protein.domains_pending
    assert protein.get_domains() is None


def test_parse_interpro_domains_labels_with_pfam_short_names(interpro_payload: dict[str, Any]) -> None:
    short_names = {"PF00017": "SH2", "PF00018": "SH3_1", "PF07714": "PK_Tyr_Ser-Thr"}
    domains = parse_interpro_pfam_domains(interpro_payload, "P42685", short_names)
    domains.sort(key=lambda domain: domain["start"])

    assert [(d["label"], d["start"], d["stop"]) for d in domains] == [
        ("SH3_1", 48, 88),
        ("SH2", 116, 193),
        ("PK_Tyr_Ser-Thr", 234, 486),
    ]
    assert all(isinstance(d["start"], int) and d["accession"] == "P42685" for d in domains)


def test_parse_interpro_domains_falls_back_to_interpro_names(interpro_payload: dict[str, Any]) -> None:
    labels = {d["label"] for d in parse_interpro_pfam_domains(interpro_payload, "P42685", {})}
    assert "SH2 domain" in labels


def test_iter_uniprot_xml_entries_streams_every_entry() -> None:
    accessions = [
        entry.findtext("u:accession", namespaces=NS) for entry in iter_uniprot_xml_entries(DATA_DIR / UNIPROT_FIXTURE)
    ]
    assert accessions == ["P42685", "Q13480", "Q9UQB8", "P19020", "Q14814", "Q9UK53", "P05923"]


def test_fetch_records_matches_by_accession_not_position(replay_server: ReplayServer) -> None:
    # B4DY49 is a secondary accession of P42685 (so it's found by the search
    # that follows); Q9ZZZ9 is well formed but isn't a current entry
    result = UniprotAPI(replay_server).fetch_records(["Q9ZZZ9", "B4DY49", "P05923"])

    assert set(result.records) == {"B4DY49", "P05923"}
    assert result.records["B4DY49"].get_gene_name() == "FRK"
    assert result.records["P05923"].get_gene_name() == "vpu"
    assert not result.failed
    assert [call.url for call in replay_server.calls] == [UNIPROT_ACCESSIONS_URL, UNIPROT_SEARCH_URL]


def test_merged_accessions_are_found_by_searching_secondary_accessions(replay_server: ReplayServer) -> None:
    # B4DY49 was merged into P42685, so the accessions endpoint gives nothing back for it
    result = UniprotAPI(replay_server).fetch_records(["B4DY49"])

    record = result.records["B4DY49"]
    assert (record.get_gene_name(), record.uniprot_accession) == ("FRK", "P42685")
    assert [call.url for call in replay_server.calls] == [UNIPROT_ACCESSIONS_URL, UNIPROT_SEARCH_URL]
    assert replay_server.calls[1].fields["query"] == "sec_acc:B4DY49"


def test_secondary_accessions_are_only_searched_for_when_something_is_missing(replay_server: ReplayServer) -> None:
    result = UniprotAPI(replay_server).fetch_records(["P42685", "P05923"])

    assert set(result.records) == {"P42685", "P05923"}
    assert len(replay_server.calls) == 1


def test_secondary_accessions_in_the_first_reply_are_still_searched_for(replay_server: ReplayServer) -> None:
    # P42685's entry (which lists B4DY49) comes back for P42685, but other
    # entries might list B4DY49 too, and only the search can tell
    result = UniprotAPI(replay_server).fetch_records(["P42685", "B4DY49", "Q9ZZZ9"])

    assert set(result.records) == {"P42685", "B4DY49"}
    assert not result.failed
    assert [call.url for call in replay_server.calls] == [UNIPROT_ACCESSIONS_URL, UNIPROT_SEARCH_URL]
    assert replay_server.calls[1].fields["query"] == "sec_acc:B4DY49 OR sec_acc:Q9ZZZ9"


@pytest.mark.usefixtures("instant_uniprot_limits")
def test_demerged_accessions_arent_resolved_to_one_entry(caplog: pytest.LogCaptureFixture) -> None:
    api, _session = queued_api([uniprot_xml(), uniprot_xml(*DEMERGED_ENTRIES)])

    result = api.fetch_records(["P62988"])

    assert result.records == {}
    assert result.failed == set()
    assert "P62988 was split into 2 UniProt entries (P0CG47, P0CG48)" in caplog.text


@pytest.mark.usefixtures("instant_uniprot_limits")
def test_the_secondary_search_reads_every_page(uniprot_entries: dict[str, ET.Element]) -> None:
    next_page_url = f"{UNIPROT_SEARCH_URL}?query=sec_acc%3AB4DY49&cursor=abc123&format=xml&size=500"
    first_page = uniprot_xml(headers={"Link": f'<{next_page_url}>; rel="next"'})
    second_page = uniprot_xml(ET.tostring(uniprot_entries["P42685"], encoding="unicode"))
    api, session = queued_api([uniprot_xml(), first_page, second_page])

    result = api.fetch_records(["B4DY49"])

    assert result.records["B4DY49"].get_gene_name() == "FRK"
    assert [sent["url"] for sent in session.sent] == [UNIPROT_ACCESSIONS_URL, UNIPROT_SEARCH_URL, next_page_url]
    assert session.sent[1]["params"]["size"] == str(UNIPROT_SEARCH_PAGE_SIZE)
    # the next page's link already carries the query
    assert session.sent[2]["params"] is None


@pytest.mark.usefixtures("instant_uniprot_limits")
def test_a_failed_secondary_search_marks_its_accessions_failed() -> None:
    api, _session = queued_api([uniprot_xml(), make_response(500)])

    result = api.fetch_records(["B4DY49", "Q9ZZZ9"])

    assert result.records == {}
    assert result.failed == {"B4DY49", "Q9ZZZ9"}


def test_fetch_records_isolates_malformed_accessions(replay_server: ReplayServer) -> None:
    # UniProt rejects a whole request if any accession is malformed, so the batch is split
    result = UniprotAPI(replay_server).fetch_records(["P42685", "NOT-AN-ACCESSION", "P05923"])

    assert set(result.records) == {"P42685", "P05923"}
    assert result.failed == {"NOT-AN-ACCESSION"}


def test_pfam_domains_are_fetched_by_primary_accession(
    replay_server: ReplayServer, uniprot_entries: dict[str, ET.Element]
) -> None:
    # asked for under the secondary accession B4DY49, but InterPro is queried for P42685
    protein = parse_uniprot_entry("B4DY49", uniprot_entries["P42685"])
    api = UniprotAPI(replay_server)

    api.load_domains(protein)
    api.load_domains(protein)

    assert [d["label"] for d in present(protein.get_domains())] == ["SH3_1", "SH2", "PK_Tyr_Ser-Thr"]
    assert len(replay_server.calls) == 1
    assert replay_server.calls[0].url.endswith("/P42685/")


def test_protein_without_pfam_matches_gets_empty_domains(
    replay_server: ReplayServer, uniprot_entries: dict[str, ET.Element]
) -> None:
    protein = parse_uniprot_entry("P05923", uniprot_entries["P05923"])
    UniprotAPI(replay_server).load_domains(protein)
    assert protein.get_domains() == []
    assert not protein.domains_pending


def test_legacy_getProteinObjectFromUniProt(replay_server: ReplayServer) -> None:
    api = UniprotAPI(replay_server)
    datastore: dict[str, ProteinObject] = {}

    api.getProteinObjectFromUniProt(datastore, "P42685")
    api.getProteinObjectFromUniProt(datastore, "BAD_ID")

    assert list(datastore) == ["P42685"]
    # the legacy call fetched domains eagerly, as 0.1.x did
    assert datastore["P42685"].get_domains()


def test_iter_entries_from_a_file(tmp_path: Path) -> None:
    copy_path = tmp_path / "entries.xml"
    copy_path.write_bytes((DATA_DIR / UNIPROT_FIXTURE).read_bytes())
    assert sum(1 for _ in iter_uniprot_xml_entries(copy_path)) == 7
