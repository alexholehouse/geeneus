"""Shared fixtures for the offline test-suite.

The offline tests never touch the network. Instead, ``ReplayServer`` stands in
for NCBI, UniProt and InterPro, answering from responses recorded from the real
services (in ``tests/data``) and mimicking the behaviour that matters:

* NCBI efetch silently leaves out IDs it doesn't know and returns a record
  once per time it's requested, but answers HTTP 400 with an
  ``<eFetchResult><ERROR>`` document when *none* of the IDs can be retrieved;
* NCBI esummary flags each unknown ID with an ``<ERROR>`` but still returns
  the summaries it did find (on the gene database, an unknown GeneID gets a
  summary holding nothing but an ``<error>``);
* UniProt's accessions endpoint silently leaves out unknown accessions, but
  rejects the whole request (HTTP 400) if any accession is malformed. It only
  finds entries by their primary accession, so an old accession that's been
  merged into another entry gets nothing back; the search endpoint finds those
  (``sec_acc:`` queries);
* InterPro answers HTTP 204 when a protein has no Pfam matches.
"""

import json
import re
import xml.etree.ElementTree as ET
from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, TypeVar

import pytest
import requests
from Bio import SeqIO

from geeneus.backend.Networking import EUTILS_BASE_URL, HttpClient, NetworkError, Service
from geeneus.backend.UniprotAPI import (
    NS,
    UNIPROT_ACCESSIONS_URL,
    UNIPROT_NAMESPACE,
    UNIPROT_SEARCH_URL,
    entry_accessions,
)

T = TypeVar("T")

DATA_DIR = Path(__file__).parent / "data"

NCBI_FIXTURES = ("ncbi_efetch_mixed.xml", "ncbi_efetch_isoforms.xml")
NCBI_GENE_FIXTURE = "ncbi_gene_esummary.xml"
UNIPROT_FIXTURE = "uniprot_entries.xml"
UNIPROT_ISOFORM_FASTA = "uniprot_isoforms.fasta"
INTERPRO_FIXTURES = {"P42685": "interpro_pfam_P42685.json"}

# what UniProt considers a well-formed accession (anything else gets a 400)
# Source: https://www.uniprot.org/help/accession_numbers
UNIPROT_ACCESSION_SYNTAX = re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$")

# one "sec_acc:ACCESSION" term of a UniProt search for secondary accessions
UNIPROT_SECONDARY_SEARCH_TERM = re.compile(r"sec_acc:(\S+)")

# NCBI wraps efetch replies in this header; Bio.Entrez needs the DOCTYPE to
# pick the right DTD
GBSET_HEADER = (
    '<?xml version="1.0" encoding="UTF-8"  ?>\n'
    '<!DOCTYPE GBSet PUBLIC "-//NCBI//NCBI GBSeq/EN" "https://www.ncbi.nlm.nih.gov/dtd/NCBI_GBSeq.dtd">\n'
)
# shape of NCBI's reply when none of the requested IDs can be retrieved
NOTHING_RETRIEVED_REPLY = (
    '<?xml version="1.0" encoding="UTF-8" ?>\n'
    '<!DOCTYPE eEfetchResult PUBLIC "-//NLM//DTD efetch 20131226//EN" '
    '"https://eutils.ncbi.nlm.nih.gov/eutils/dtd/20131226/efetch.dtd">\n'
    "<eFetchResult>\n\t<ERROR> Error: CEFetchPApplication::proxy_stream(): Failed to retrieve sequence</ERROR>\n"
    "</eFetchResult>\n"
)
ESEARCH_TEMPLATE = (
    '<?xml version="1.0" encoding="UTF-8" ?>\n'
    '<!DOCTYPE eSearchResult PUBLIC "-//NLM//DTD esearch 20060628//EN" '
    '"https://eutils.ncbi.nlm.nih.gov/eutils/dtd/20060628/esearch.dtd">\n'
    "<eSearchResult><Count>{count}</Count><RetMax>{count}</RetMax><RetStart>0</RetStart>"
    "<IdList>{ids}</IdList><TranslationSet/><QueryTranslation>{term}</QueryTranslation></eSearchResult>"
)

# esearch answers used by the PDB-translation tests. The GI is a real one from
# the NCBI fixtures (P42685) so the follow-up efetch has something to return.
ESEARCH_ANSWERS = {"1ABC_A": ["1169745"], "1ABC": ["1169745", "66932916"]}

# esummary answers used by the batch PDB-translation tests: chain A of the
# made-up 1ABC is P42685 (as above) and chain B is NP_002736
ESUMMARY_ANSWERS = {"1ABC_A": "1169745", "1ABC_B": "66932916"}
ESUMMARY_HEADER = (
    '<?xml version="1.0" encoding="UTF-8" ?>\n'
    '<!DOCTYPE eSummaryResult PUBLIC "-//NLM//DTD esummary v1 20041029//EN" '
    '"https://eutils.ncbi.nlm.nih.gov/eutils/dtd/20041029/esummary-v1.dtd">\n'
)

# NCBI Gene's esummary replies: the header, and what it gives for a GeneID it
# doesn't know (both as recorded in NCBI_GENE_FIXTURE)
GENE_ESUMMARY_HEADER = (
    '<?xml version="1.0" encoding="UTF-8" ?>\n'
    '<!DOCTYPE eSummaryResult PUBLIC "-//NLM//DTD esummary gene 20150202//EN" '
    '"https://eutils.ncbi.nlm.nih.gov/eutils/dtd/20150202/esummary_gene.dtd">\n'
)
UNKNOWN_GENE_SUMMARY = '<DocumentSummary uid="{gene_id}"><error>cannot get document summary</error></DocumentSummary>'


def present(value: T | None) -> T:
    """Assert a getter returned something, and hand it back.

    Parameters
    ----------
    value : T or None
        Value from a getter that returns None for missing records.

    Returns
    -------
    T
        The same value, known not to be None.
    """
    assert value is not None
    return value


def make_response(
    status_code: int, content: bytes = b"", headers: Mapping[str, str] | None = None
) -> requests.Response:
    """Build a ``requests.Response`` without any network access.

    Parameters
    ----------
    status_code : int
        HTTP status.
    content : bytes, optional
        Response body.
    headers : mapping of str to str, optional
        Response headers.

    Returns
    -------
    requests.Response
        The response.
    """
    response = requests.Response()
    response.status_code = status_code
    response._content = content
    response.headers.update(headers or {})
    response.encoding = "utf-8"
    return response


def _gbseq_identifiers(gbseq: ET.Element) -> set[str]:
    """Every ID NCBI would recognise for one ``<GBSeq>`` element.

    Written independently of geeneus' own matching code, so the tests don't
    simply check that code against itself.

    Parameters
    ----------
    gbseq : Element
        A ``<GBSeq>`` element.

    Returns
    -------
    set of str
        Accession, accession.version, GI and each seqid component.
    """
    identifiers = {gbseq.findtext("GBSeq_primary-accession", ""), gbseq.findtext("GBSeq_accession-version", "")}
    for seqid in gbseq.findall("GBSeq_other-seqids/GBSeqid"):
        identifiers.update((seqid.text or "").split("|")[1:])
    return {identifier.upper() for identifier in identifiers if identifier}


@dataclass
class RecordedCall:
    """One request the replay server received."""

    service: str
    method: str
    url: str
    fields: dict[str, Any]


@dataclass
class ReplayServer(HttpClient):
    """Fake NCBI/UniProt/InterPro that answers from recorded responses.

    Attributes
    ----------
    hidden_from_ncbi : set of str
        IDs NCBI should pretend not to know (to exercise UniProt fallback).
    rejected_by_ncbi : set of str
        IDs that make NCBI refuse (HTTP 400, plain body) any request that
        contains them.
    hidden_from_ncbi_gene : set of str
        GeneIDs NCBI Gene should pretend not to know.
    ncbi_down : bool
        If True, every NCBI request fails as if retries were exhausted.
    calls : list of RecordedCall
        Every request received, in order.
    """

    hidden_from_ncbi: set[str] = field(default_factory=set)
    rejected_by_ncbi: set[str] = field(default_factory=set)
    hidden_from_ncbi_gene: set[str] = field(default_factory=set)
    ncbi_down: bool = False
    calls: list[RecordedCall] = field(default_factory=list)

    def __post_init__(self) -> None:
        super().__init__(max_retries=0)
        self._gbseqs = [gbseq for name in NCBI_FIXTURES for gbseq in ET.parse(DATA_DIR / name).getroot()]
        uniprot_root = ET.parse(DATA_DIR / UNIPROT_FIXTURE).getroot()
        self._uniprot_entries = uniprot_root.findall("u:entry", NS)

        # the recorded gene summaries NCBI Gene can give, keyed by GeneID
        gene_root = ET.parse(DATA_DIR / NCBI_GENE_FIXTURE).getroot()
        self._gene_summaries = {
            summary.get("uid", ""): summary
            for summary in gene_root.iter("DocumentSummary")
            if summary.find("error") is None
        }

    def calls_to(self, service_name: str) -> list[RecordedCall]:
        """Return the calls made to one service."""
        return [call for call in self.calls if call.service == service_name]

    def request(
        self,
        service: Service,
        method: str,
        url: str,
        params: Mapping[str, Any] | None = None,
        data: Mapping[str, Any] | None = None,
    ) -> requests.Response:
        """Answer one request from the recorded data (signature matches HttpClient)."""
        fields = dict(params or {}) | dict(data or {})
        self.calls.append(RecordedCall(service.name, method, url, fields))

        if url == EUTILS_BASE_URL + "efetch.fcgi":
            return self._efetch(fields["id"].split(","))
        if url == EUTILS_BASE_URL + "esearch.fcgi":
            return self._esearch(fields["term"])
        if url == EUTILS_BASE_URL + "esummary.fcgi" and fields["db"] == "gene":
            return self._gene_esummary(fields["id"].split(","))
        if url == EUTILS_BASE_URL + "esummary.fcgi":
            return self._esummary(fields["id"].split(","))
        if url == UNIPROT_ACCESSIONS_URL:
            return self._uniprot(fields["accessions"].split(","))
        if url == UNIPROT_SEARCH_URL:
            return self._uniprot_search(fields["query"])
        if "/interpro/api/entry/pfam/protein/uniprot/" in url:
            return self._interpro(url.rstrip("/").rsplit("/", 1)[-1])
        raise AssertionError(f"Unexpected request to {url}")

    def _efetch(self, ids: list[str]) -> requests.Response:
        """NCBI efetch: unknown IDs are dropped, repeats are repeated."""
        if self.ncbi_down:
            raise NetworkError("NCBI request failed after 4 attempt(s): HTTP 503", 503)
        if any(requested.upper() in self.rejected_by_ncbi for requested in ids):
            return make_response(400, b"Bad Request")

        matched = []
        for requested in ids:
            if requested.upper() in self.hidden_from_ncbi:
                continue
            for gbseq in self._gbseqs:
                if requested.upper() in _gbseq_identifiers(gbseq):
                    matched.append(ET.tostring(gbseq, encoding="unicode"))
                    break

        if not matched:
            return make_response(400, NOTHING_RETRIEVED_REPLY.encode())
        body = GBSET_HEADER + "<GBSet>" + "".join(matched) + "</GBSet>"
        return make_response(200, body.encode())

    def _esearch(self, term: str) -> requests.Response:
        """NCBI esearch with canned answers."""
        ids = ESEARCH_ANSWERS.get(term, [])
        id_elements = "".join(f"<Id>{uid}</Id>" for uid in ids)
        body = ESEARCH_TEMPLATE.format(count=len(ids), ids=id_elements, term=term)
        return make_response(200, body.encode())

    def _esummary(self, ids: list[str]) -> requests.Response:
        """NCBI esummary: an ``<ERROR>`` for each unknown ID, alongside the summaries it found."""
        if self.ncbi_down:
            raise NetworkError("NCBI request failed after 4 attempt(s): HTTP 503", 503)

        errors = []
        summaries = []
        # NCBI reports where each unknown ID starts in the comma-joined id list
        position = 0
        for requested in ids:
            uid = ESUMMARY_ANSWERS.get(requested.upper())
            if uid is None:
                errors.append(f"<ERROR>Invalid uid {requested} at position= {position}</ERROR>")
            else:
                accession_item = f'<Item Name="AccessionVersion" Type="String">{requested.upper()}</Item>'
                summaries.append(f"<DocSum><Id>{uid}</Id>{accession_item}</DocSum>")
            position += len(requested) + 1

        body = ESUMMARY_HEADER + "<eSummaryResult>" + "".join(errors + summaries) + "</eSummaryResult>"
        return make_response(200, body.encode())

    def _gene_esummary(self, gene_ids: list[str]) -> requests.Response:
        """NCBI Gene esummary: unknown GeneIDs get a summary holding only an ``<error>``."""
        if self.ncbi_down:
            raise NetworkError("NCBI request failed after 4 attempt(s): HTTP 503", 503)

        summaries = []
        for gene_id in gene_ids:
            summary = self._gene_summaries.get(gene_id)
            if summary is None or gene_id in self.hidden_from_ncbi_gene:
                summaries.append(UNKNOWN_GENE_SUMMARY.format(gene_id=gene_id))
            else:
                summaries.append(ET.tostring(summary, encoding="unicode"))

        summary_set = '<DocumentSummarySet status="OK">' + "".join(summaries) + "</DocumentSummarySet>"
        body = GENE_ESUMMARY_HEADER + "<eSummaryResult>" + summary_set + "</eSummaryResult>"
        return make_response(200, body.encode())

    def _uniprot(self, accessions: list[str]) -> requests.Response:
        """UniProt accessions endpoint: 400 if any accession is malformed, primary accessions only."""
        if not all(UNIPROT_ACCESSION_SYNTAX.match(accession) for accession in accessions):
            return make_response(400, b'{"messages":["Accession is invalid"]}')

        wanted = set(accessions)
        return self._uniprot_reply([entry for entry in self._uniprot_entries if entry_accessions(entry)[0] in wanted])

    def _uniprot_search(self, query: str) -> requests.Response:
        """UniProt search endpoint, for ``sec_acc:A OR sec_acc:B ...`` queries (one page)."""
        wanted = set(UNIPROT_SECONDARY_SEARCH_TERM.findall(query))
        assert wanted, f"Unexpected UniProt search: {query}"
        return self._uniprot_reply(
            [entry for entry in self._uniprot_entries if wanted & set(entry_accessions(entry)[1:])]
        )

    @staticmethod
    def _uniprot_reply(entries: list[ET.Element]) -> requests.Response:
        """Wrap UniProt entries in a ``<uniprot>`` document, as both endpoints do."""
        entry_xml = "".join(ET.tostring(entry, encoding="unicode") for entry in entries)
        body = f'<?xml version="1.0" encoding="UTF-8"?><uniprot xmlns="{UNIPROT_NAMESPACE}">{entry_xml}</uniprot>'
        return make_response(200, body.encode())

    def _interpro(self, accession: str) -> requests.Response:
        """InterPro Pfam-by-protein: 204 when there's nothing to report."""
        if accession not in INTERPRO_FIXTURES:
            return make_response(204)
        return make_response(200, (DATA_DIR / INTERPRO_FIXTURES[accession]).read_bytes())


@pytest.fixture
def replay_server() -> ReplayServer:
    """A fresh replay server for each test."""
    return ReplayServer()


@pytest.fixture(scope="session")
def ncbi_records() -> dict[str, Any]:
    """Recorded NCBI records keyed by primary accession."""
    from geeneus.backend.Networking import parse_entrez_xml

    records = {}
    for name in NCBI_FIXTURES:
        for record in parse_entrez_xml((DATA_DIR / name).read_bytes()):
            records[str(record["GBSeq_primary-accession"])] = record
    return records


@pytest.fixture(scope="session")
def mixed_ncbi_reply() -> list[Any]:
    """The raw (unmatched) record list from the recorded mixed efetch."""
    from geeneus.backend.Networking import parse_entrez_xml

    return list(parse_entrez_xml((DATA_DIR / "ncbi_efetch_mixed.xml").read_bytes()))


@pytest.fixture(scope="session")
def uniprot_entries() -> dict[str, ET.Element]:
    """Recorded UniProt ``<entry>`` elements keyed by primary accession."""
    root = ET.parse(DATA_DIR / UNIPROT_FIXTURE).getroot()
    return {entry_accessions(entry)[0]: entry for entry in root.findall("u:entry", NS)}


@pytest.fixture(scope="session")
def uniprot_isoform_sequences() -> dict[str, str]:
    """UniProt's own isoform sequences (lower case) keyed by isoform ID."""
    with open(DATA_DIR / UNIPROT_ISOFORM_FASTA) as handle:
        return {record.id.split("|")[1]: str(record.seq).lower() for record in SeqIO.parse(handle, "fasta")}


@pytest.fixture(scope="session")
def interpro_payload() -> dict[str, Any]:
    """Recorded InterPro Pfam reply for P42685."""
    payload: dict[str, Any] = json.loads((DATA_DIR / INTERPRO_FIXTURES["P42685"]).read_text())
    return payload


class FakeClock:
    """A clock whose ``sleep`` advances time instantly, recording each sleep."""

    def __init__(self) -> None:
        self.now_s = 1000.0
        self.sleeps: list[float] = []

    def time(self) -> float:
        """Current fake time in seconds."""
        return self.now_s

    def sleep(self, duration_s: float) -> None:
        """Advance the clock by ``duration_s`` without actually waiting."""
        self.sleeps.append(duration_s)
        self.now_s += duration_s


@pytest.fixture
def fake_clock() -> FakeClock:
    """A fresh fake clock."""
    return FakeClock()


class FakeSession(requests.Session):
    """A requests session that replays queued responses or exceptions."""

    def __init__(self, outcomes: list[requests.Response | Exception]) -> None:
        super().__init__()
        self.outcomes: Iterator[requests.Response | Exception] = iter(outcomes)
        self.sent: list[dict[str, Any]] = []

    def request(self, method: str | bytes, url: str | bytes, *args: Any, **kwargs: Any) -> requests.Response:
        """Return (or raise) the next queued outcome."""
        self.sent.append({"method": method, "url": url, **kwargs})
        outcome = next(self.outcomes)
        if isinstance(outcome, Exception):
            raise outcome
        return outcome
