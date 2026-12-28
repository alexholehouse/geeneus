"""Rate limiting, retries and NCBI request handling (all offline)."""

import threading
import time
from datetime import UTC, datetime, timedelta
from typing import Any

import pytest
import requests

from geeneus.backend import Networking
from geeneus.backend.Networking import (
    BACKOFF_MAX_S,
    NCBI,
    NCBI_MAX_REQUESTS_PER_SECOND,
    NCBI_MAX_REQUESTS_PER_SECOND_WITH_API_KEY,
    NCBI_WITH_API_KEY,
    USER_AGENT,
    HttpClient,
    NcbiClient,
    NetworkError,
    RateLimiter,
    Service,
    UnreadableResponseError,
    backoff_delay_s,
    get_rate_limiter,
    parse_entrez_xml,
    parse_esummary_accession_uids,
    parse_retry_after,
)
from tests.conftest import (
    DATA_DIR,
    ESEARCH_TEMPLATE,
    NOTHING_RETRIEVED_REPLY,
    FakeClock,
    FakeSession,
    make_response,
)

# a rate fast enough that tests using the real clock barely wait
FAST_REQUESTS_PER_SECOND = 50.0

# esummary's reply (recorded December 2026) for 2YMB_A, 4HHB_A, 4HHB_B, 1UBQ (a
# bare entry ID, which esummary can't take) and 9ZZZ_Q (no such chain)
ESUMMARY_REPLY = (DATA_DIR / "ncbi_esummary_pdb.xml").read_bytes()
ESUMMARY_UIDS = {"2YMB_A": "409973655", "4HHB_A": "231022", "4HHB_B": "231023"}

# cuts the recorded esummary reply off partway through its first summary
ESUMMARY_TRUNCATED_LENGTH = 400


@pytest.fixture
def test_service(fake_clock: FakeClock, monkeypatch: pytest.MonkeyPatch) -> Service:
    """A service whose shared rate limiter runs on the fake clock."""
    service = Service("TEST", 1.0)
    limiter = RateLimiter(service.max_requests_per_second, clock=fake_clock.time, sleep=fake_clock.sleep)
    monkeypatch.setitem(Networking._RATE_LIMITERS, service.name, limiter)
    return service


# --------------------------------------------------------------------------
# Rate limits


def test_ncbi_limits_stay_below_the_published_ones() -> None:
    # Source: https://www.ncbi.nlm.nih.gov/books/NBK25497/ (3/s without a key, 10/s with one)
    assert NCBI.max_requests_per_second < NCBI_MAX_REQUESTS_PER_SECOND == 3.0
    assert NCBI_WITH_API_KEY.max_requests_per_second < NCBI_MAX_REQUESTS_PER_SECOND_WITH_API_KEY == 10.0


def test_rate_limiter_spaces_requests(fake_clock: FakeClock) -> None:
    limiter = RateLimiter(2.0, clock=fake_clock.time, sleep=fake_clock.sleep)
    send_times_s = []
    for _ in range(5):
        limiter.wait()
        send_times_s.append(fake_clock.time())

    gaps_s = [later - earlier for earlier, later in zip(send_times_s, send_times_s[1:], strict=False)]
    assert gaps_s == pytest.approx([0.5] * 4)


def test_rate_limiter_does_not_wait_after_a_quiet_spell(fake_clock: FakeClock) -> None:
    limiter = RateLimiter(2.0, clock=fake_clock.time, sleep=fake_clock.sleep)
    limiter.wait()
    fake_clock.now_s += 10
    limiter.wait()
    assert fake_clock.sleeps == []


def test_rate_limiter_pause_holds_everyone_back(fake_clock: FakeClock) -> None:
    limiter = RateLimiter(2.0, clock=fake_clock.time, sleep=fake_clock.sleep)
    limiter.pause(30.0)
    limiter.wait()
    assert fake_clock.sleeps == [pytest.approx(30.0)]


def test_rate_limiter_is_shared_across_threads() -> None:
    requests_per_thread = 5
    thread_count = 4
    limiter = RateLimiter(FAST_REQUESTS_PER_SECOND)

    def worker() -> None:
        for _ in range(requests_per_thread):
            limiter.wait()

    threads = [threading.Thread(target=worker) for _ in range(thread_count)]
    start_s = time.monotonic()
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    elapsed_s = time.monotonic() - start_s

    # n requests need at least (n - 1) intervals, however the threads interleave
    total_requests = requests_per_thread * thread_count
    assert elapsed_s >= (total_requests - 1) / FAST_REQUESTS_PER_SECOND


def test_rate_limiters_are_process_wide() -> None:
    assert get_rate_limiter(NCBI) is get_rate_limiter(NCBI)


def test_ncbi_client_picks_the_limit_for_its_key() -> None:
    http = HttpClient(session=FakeSession([]))
    assert NcbiClient(http, email=None).service is NCBI
    assert NcbiClient(http, email=None, api_key="KEY").service is NCBI_WITH_API_KEY


# --------------------------------------------------------------------------
# Retries


def test_backoff_doubles_and_is_capped() -> None:
    assert [backoff_delay_s(retry) for retry in (1, 2, 3)] == [2.0, 4.0, 8.0]
    assert backoff_delay_s(50) == BACKOFF_MAX_S


def test_parse_retry_after() -> None:
    now = datetime(2026, 12, 27, 12, 0, tzinfo=UTC)
    in_thirty_s = (now + timedelta(seconds=30)).strftime("%a, %d %b %Y %H:%M:%S GMT")
    an_hour_ago = (now - timedelta(hours=1)).strftime("%a, %d %b %Y %H:%M:%S GMT")

    assert parse_retry_after("120") == 120.0
    assert parse_retry_after(in_thirty_s, now=now) == pytest.approx(30.0)
    assert parse_retry_after(an_hour_ago, now=now) == 0.0
    assert parse_retry_after(None) is None
    assert parse_retry_after("soon") is None


def test_http_client_retries_server_errors_with_backoff(test_service: Service, fake_clock: FakeClock) -> None:
    session = FakeSession([make_response(503), make_response(502), make_response(200, b"ok")])
    client = HttpClient(max_retries=3, session=session, sleep=fake_clock.sleep)

    response = client.request(test_service, "GET", "https://example.org")

    assert response.content == b"ok"
    assert len(session.sent) == 3
    # backoff waits of 2 s and 4 s, plus the 1 s spacing the limiter enforces for each request
    assert 2.0 in fake_clock.sleeps
    assert 4.0 in fake_clock.sleeps


def test_http_client_honours_retry_after(test_service: Service, fake_clock: FakeClock) -> None:
    session = FakeSession([make_response(429, headers={"Retry-After": "7"}), make_response(200)])
    client = HttpClient(max_retries=3, session=session, sleep=fake_clock.sleep)

    client.request(test_service, "GET", "https://example.org")

    assert fake_clock.sleeps == [7.0]


def test_http_client_gives_up_loudly(test_service: Service, fake_clock: FakeClock) -> None:
    session = FakeSession([make_response(503)] * 3)
    client = HttpClient(max_retries=2, session=session, sleep=fake_clock.sleep)

    with pytest.raises(NetworkError) as raised:
        client.request(test_service, "GET", "https://example.org")

    assert raised.value.status_code == 503
    assert len(session.sent) == 3


def test_http_client_retries_connection_errors(test_service: Service, fake_clock: FakeClock) -> None:
    session = FakeSession([requests.ConnectionError("reset"), make_response(200)])
    client = HttpClient(max_retries=1, session=session, sleep=fake_clock.sleep)

    assert client.request(test_service, "GET", "https://example.org").status_code == 200


def test_http_client_does_not_retry_client_errors(test_service: Service, fake_clock: FakeClock) -> None:
    session = FakeSession([make_response(404)])
    client = HttpClient(max_retries=3, session=session, sleep=fake_clock.sleep)

    assert client.request(test_service, "GET", "https://example.org").status_code == 404
    assert len(session.sent) == 1


def test_http_client_sets_timeouts_and_user_agent(test_service: Service, fake_clock: FakeClock) -> None:
    session = FakeSession([make_response(200)])
    client = HttpClient(session=session, sleep=fake_clock.sleep)

    client.request(test_service, "GET", "https://example.org")

    assert session.sent[0]["timeout"] is not None
    assert session.headers["User-Agent"] == USER_AGENT


# --------------------------------------------------------------------------
# NCBI replies


ESEARCH_REPLY = ESEARCH_TEMPLATE.format(count=1, ids="<Id>1169745</Id>", term="P42685").encode()


def test_parse_entrez_xml_flags_truncated_replies_as_unreadable() -> None:
    with pytest.raises(UnreadableResponseError):
        parse_entrez_xml(ESEARCH_REPLY[:150])


def test_parse_entrez_xml_flags_ncbi_error_messages() -> None:
    error_reply = ESEARCH_REPLY.replace(b"<Count>", b"<ERROR>Invalid query</ERROR><Count>")
    with pytest.raises(NetworkError, match="Invalid query"):
        parse_entrez_xml(error_reply)


class QueuedHttp(HttpClient):
    """HttpClient stand-in that returns queued responses and records the fields sent."""

    def __init__(self, responses: list[requests.Response]) -> None:
        super().__init__(max_retries=1, session=FakeSession([]))
        self.responses = iter(responses)
        self.sent_fields: list[dict[str, Any]] = []

    def request(
        self,
        service: Service,
        method: str,
        url: str,
        params: Any = None,
        data: Any = None,
    ) -> requests.Response:
        self.sent_fields.append(dict(params or {}) | dict(data or {}))
        return next(self.responses)


def test_ncbi_client_retries_a_truncated_reply() -> None:
    http = QueuedHttp([make_response(200, ESEARCH_REPLY[:150]), make_response(200, ESEARCH_REPLY)])
    assert NcbiClient(http, email=None).esearch_protein_ids("P42685") == ["1169745"]
    assert len(http.sent_fields) == 2


def test_ncbi_client_identifies_itself() -> None:
    http = QueuedHttp([make_response(200, ESEARCH_REPLY), make_response(200, ESEARCH_REPLY)])

    NcbiClient(http, email=None).esearch_protein_ids("P42685")
    NcbiClient(http, email="someone@example.com", api_key="KEY").esearch_protein_ids("P42685")

    anonymous, identified = http.sent_fields
    assert anonymous["tool"] == "geeneus"
    assert "email" not in anonymous and "api_key" not in anonymous
    assert identified["email"] == "someone@example.com"
    assert identified["api_key"] == "KEY"


def test_ncbi_client_reads_nothing_retrieved_as_no_records() -> None:
    http = QueuedHttp([make_response(400, NOTHING_RETRIEVED_REPLY.encode())])
    assert NcbiClient(http, email=None).efetch_protein_records(["NP_999999999"]) == []


def test_parse_esummary_reads_past_unknown_ids() -> None:
    assert parse_esummary_accession_uids(ESUMMARY_REPLY) == ESUMMARY_UIDS


def test_parse_esummary_flags_truncated_replies_as_unreadable() -> None:
    with pytest.raises(UnreadableResponseError):
        parse_esummary_accession_uids(ESUMMARY_REPLY[:ESUMMARY_TRUNCATED_LENGTH])


def test_parse_esummary_raises_on_other_ncbi_errors() -> None:
    error_reply = ESUMMARY_REPLY.replace(b"Invalid uid 1UBQ", b"Database is not supported")
    with pytest.raises(NetworkError, match="Database is not supported") as raised:
        parse_esummary_accession_uids(error_reply)
    # a definite answer from NCBI, so not something to retry
    assert not isinstance(raised.value, UnreadableResponseError)


def test_ncbi_client_sends_esummary_ids_together_and_retries_truncated_replies() -> None:
    truncated = make_response(200, ESUMMARY_REPLY[:ESUMMARY_TRUNCATED_LENGTH])
    http = QueuedHttp([truncated, make_response(200, ESUMMARY_REPLY)])

    uids = NcbiClient(http, email=None).esummary_protein_uids(["2YMB_A", "4HHB_A", "4HHB_B", "1UBQ", "9ZZZ_Q"])

    assert uids == ESUMMARY_UIDS
    assert [fields["id"] for fields in http.sent_fields] == ["2YMB_A,4HHB_A,4HHB_B,1UBQ,9ZZZ_Q"] * 2


def test_ncbi_client_skips_empty_esummary_requests() -> None:
    http = QueuedHttp([])
    assert NcbiClient(http, email=None).esummary_protein_uids([]) == {}
    assert http.sent_fields == []


def test_ncbi_client_raises_on_http_errors() -> None:
    http = QueuedHttp([make_response(400, b"Bad Request")])
    with pytest.raises(NetworkError) as raised:
        NcbiClient(http, email=None).efetch_protein_records(["NP_002736"])
    assert raised.value.status_code == 400
