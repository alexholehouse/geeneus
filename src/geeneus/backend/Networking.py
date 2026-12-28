# Networking: rate limiting, retries and NCBI E-utilities access (private)
#
# Copyright 2012-2026 by Alex Holehouse - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu

"""Everything that talks to a remote server goes through this module.

Three things live here:

* ``RateLimiter`` - a thread-safe "minimum gap between requests" limiter.
  There's exactly one limiter per remote service *per process*, so however
  many ProteinManager objects you create they share one request budget.
* ``HttpClient`` - a ``requests.Session`` wrapper that applies the rate limit,
  sets timeouts, and retries transient failures with exponential backoff
  (honouring any ``Retry-After`` header the server sends).
* ``NcbiClient`` - the NCBI E-utilities calls geeneus needs (efetch, esearch
  and esummary on the protein database, and esummary on the gene database).
"""

import email.utils
import io
import logging
import math
import threading
import time
import xml.etree.ElementTree as ET
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from typing import Any, Final, TypeVar

import requests
from Bio import Entrez
from Bio.Entrez.Parser import CorruptedXMLError, NotXMLError

from .._version import __version__

logger = logging.getLogger(__name__)

T = TypeVar("T")

# ---------------------------------------------------------------------------
# Rate limits

# NCBI allows at most 3 requests/second without an API key and 10 with one.
# Source: https://www.ncbi.nlm.nih.gov/books/NBK25497/
NCBI_MAX_REQUESTS_PER_SECOND: Final = 3.0
NCBI_MAX_REQUESTS_PER_SECOND_WITH_API_KEY: Final = 10.0

# Spacing requests at exactly 1/3 s sometimes still trips NCBI's limiter;
# Biopython found 0.37 s (~1.1x) reliable, so we leave the same margin.
# Source: comment in Bio.Entrez._open (Biopython 1.88)
NCBI_RATE_SAFETY_FACTOR: Final = 1.1

# Neither UniProt nor InterPro publish a per-second limit (UniProt only says
# it returns HTTP 429 when overloaded), so we use a conservative 5/s. In
# practice request latency keeps geeneus well under this.
# Source: https://www.uniprot.org/help/api_queries (Stream limitations)
UNIPROT_MAX_REQUESTS_PER_SECOND: Final = 5.0
INTERPRO_MAX_REQUESTS_PER_SECOND: Final = 5.0

# ---------------------------------------------------------------------------
# Timeouts and retries

# requests timeouts are (connect, read) in seconds. InterPro moves queries
# that take longer than ~60 s into the background and answers 408, so the
# read timeout must comfortably exceed that.
# Source: https://interpro-documentation.readthedocs.io/en/latest/api.html
CONNECT_TIMEOUT_S: Final = 10.0
READ_TIMEOUT_S: Final = 90.0

# Responses worth retrying: timeouts/background jobs (408), rate limiting
# (429) and server-side failures (5xx). UniProt recommends retrying exactly
# these 5xx codes. Source: https://www.uniprot.org/help/api_queries
RETRYABLE_STATUS_CODES: Final = frozenset({408, 429, 500, 502, 503, 504})

# Default number of retries after the first attempt
DEFAULT_MAX_RETRIES: Final = 3

# Exponential backoff between retries when the server doesn't say how long
# to wait: 2 s, 4 s, 8 s ... capped at 60 s
BACKOFF_INITIAL_S: Final = 2.0
BACKOFF_MAX_S: Final = 60.0

# Upper bound on how long we'll honour a Retry-After header for, so a garbled
# header can't stall a script indefinitely
RETRY_AFTER_MAX_S: Final = 900.0

USER_AGENT: Final = f"geeneus/{__version__} (+https://github.com/alexholehouse/geeneus)"

# ---------------------------------------------------------------------------
# NCBI E-utilities

EUTILS_BASE_URL: Final = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

# NCBI asks every E-utilities request to identify the tool and a contact
# email. Source: https://www.ncbi.nlm.nih.gov/books/NBK25497/
NCBI_TOOL_NAME: Final = "geeneus"

# efetch leaves unknown IDs out of its reply, except when *none* of the IDs in
# a request can be retrieved: then it answers HTTP 400 with an
# <eFetchResult><ERROR> document instead (observed December 2026).
NCBI_NOTHING_RETRIEVED_MARKERS: Final = (b"<eFetchResult>", b"<ERROR>")

# esummary flags each ID it doesn't recognise with "<ERROR>Invalid uid 1UBQ at
# position= 20</ERROR>", alongside the summaries for the IDs it did recognise,
# and still answers HTTP 200 (observed December 2026)
NCBI_UNKNOWN_ID_ERROR_PREFIX: Final = "Invalid uid"

# NCBI Gene's esummary gives gene coordinates 0-based, and back to front
# (ChrStart > ChrStop) for genes on the minus strand. Checked against the
# Gene record's own annotation: MAPK1 (GeneID 5594) has ChrStart 21867679 and
# ChrStop 21759656, which NCBI shows as "NC_000022.11 (21759657..21867680,
# complement)" (December 2026).
NCBI_GENE_COORDINATE_OFFSET: Final = 1

# Status NCBI Gene gives a live record. Any other status means the GeneID is
# no longer current, and the summary's CurrentID names what replaced it (0 if
# nothing did).
NCBI_GENE_LIVE_STATUS: Final = "0"


@dataclass(frozen=True)
class Service:
    """A remote service and how fast we're allowed to query it.

    Attributes
    ----------
    name : str
        Name used in log messages and to look up the shared rate limiter.
    max_requests_per_second : float
        Sustained request rate we keep below.
    """

    name: str
    max_requests_per_second: float


NCBI: Final = Service("NCBI", NCBI_MAX_REQUESTS_PER_SECOND / NCBI_RATE_SAFETY_FACTOR)
NCBI_WITH_API_KEY: Final = Service(
    "NCBI (API key)", NCBI_MAX_REQUESTS_PER_SECOND_WITH_API_KEY / NCBI_RATE_SAFETY_FACTOR
)
UNIPROT: Final = Service("UniProt", UNIPROT_MAX_REQUESTS_PER_SECOND)
INTERPRO: Final = Service("InterPro", INTERPRO_MAX_REQUESTS_PER_SECOND)


class NetworkError(Exception):
    """Raised when a request fails and retrying hasn't helped.

    Attributes
    ----------
    status_code : int or None
        HTTP status of the last response, or None if we never got one
        (e.g. connection refused or timed out).
    """

    def __init__(self, message: str, status_code: int | None = None) -> None:
        super().__init__(message)
        self.status_code = status_code


class UnreadableResponseError(NetworkError):
    """Raised when a response arrives but its body can't be parsed.

    This usually means the download was cut short, so it's worth retrying.
    """


class NcbiNothingRetrievedError(NetworkError):
    """Raised when NCBI says none of the requested IDs could be retrieved.

    That's NCBI's answer for IDs it doesn't have, so it means "no records"
    rather than a failure.
    """


class RateLimiter:
    """Thread-safe limiter that keeps a minimum gap between requests.

    Each call to ``wait()`` reserves the next free time slot and sleeps until
    it arrives, so concurrent callers queue up rather than bunching together.

    Parameters
    ----------
    max_requests_per_second : float
        Sustained rate to stay under. Must be positive.
    clock : callable, optional
        Monotonic clock returning seconds. Injectable for testing.
    sleep : callable, optional
        Function that sleeps for a number of seconds. Injectable for testing.
    """

    def __init__(
        self,
        max_requests_per_second: float,
        clock: Callable[[], float] = time.monotonic,
        sleep: Callable[[float], None] = time.sleep,
    ) -> None:
        if max_requests_per_second <= 0:
            raise ValueError(f"max_requests_per_second must be positive, not {max_requests_per_second}")

        self.min_interval_s = 1.0 / max_requests_per_second
        self._clock = clock
        self._sleep = sleep
        self._next_free_slot_s = -math.inf
        self._lock = threading.Lock()

    def wait(self) -> None:
        """Block until we're allowed to send the next request."""
        with self._lock:
            now_s = self._clock()
            slot_s = max(now_s, self._next_free_slot_s)
            self._next_free_slot_s = slot_s + self.min_interval_s

        delay_s = slot_s - now_s
        if delay_s > 0:
            self._sleep(delay_s)

    def pause(self, duration_s: float) -> None:
        """Hold back every caller for at least ``duration_s`` seconds.

        Used when a server tells us to back off, so that *all* requests to
        that service wait, not just the one that got the 429.

        Parameters
        ----------
        duration_s : float
            How long from now no request may be sent, in seconds.
        """
        with self._lock:
            self._next_free_slot_s = max(self._next_free_slot_s, self._clock() + duration_s)


_RATE_LIMITERS: dict[str, RateLimiter] = {}
_RATE_LIMITERS_LOCK = threading.Lock()


def get_rate_limiter(service: Service) -> RateLimiter:
    """Return the process-wide rate limiter for a service, creating it if needed.

    Parameters
    ----------
    service : Service
        The remote service.

    Returns
    -------
    RateLimiter
        The limiter shared by every geeneus client in this process.
    """
    with _RATE_LIMITERS_LOCK:
        if service.name not in _RATE_LIMITERS:
            _RATE_LIMITERS[service.name] = RateLimiter(service.max_requests_per_second)
        return _RATE_LIMITERS[service.name]


def parse_retry_after(header_value: str | None, now: datetime | None = None) -> float | None:
    """Convert a ``Retry-After`` header into a number of seconds to wait.

    Parameters
    ----------
    header_value : str or None
        Header value, either delay-seconds (``"120"``) or an HTTP date.
    now : datetime, optional
        Current time (timezone aware), used for HTTP dates. Defaults to now.

    Returns
    -------
    float or None
        Seconds to wait (never negative), or None if there's no usable header.
    """
    if not header_value:
        return None

    header_value = header_value.strip()
    if header_value.isdigit():
        return float(header_value)

    try:
        retry_at = email.utils.parsedate_to_datetime(header_value)
    except (TypeError, ValueError):
        logger.warning("Ignoring unreadable Retry-After header: %r", header_value)
        return None

    if retry_at.tzinfo is None:
        retry_at = retry_at.replace(tzinfo=UTC)
    now = now or datetime.now(UTC)
    return max(0.0, (retry_at - now).total_seconds())


def backoff_delay_s(retry_number: int) -> float:
    """Exponential backoff delay before a given retry.

    Parameters
    ----------
    retry_number : int
        1 for the first retry, 2 for the second, and so on.

    Returns
    -------
    float
        Seconds to wait, doubling from ``BACKOFF_INITIAL_S`` and capped at
        ``BACKOFF_MAX_S``.
    """
    return min(BACKOFF_MAX_S, BACKOFF_INITIAL_S * 2.0 ** (retry_number - 1))


class HttpClient:
    """Rate-limited, retrying HTTP client shared by all geeneus services.

    Parameters
    ----------
    max_retries : int, optional
        How many times to retry a request after the first attempt fails with
        a transient error (connection problem, timeout, 408, 429 or 5xx).
    session : requests.Session, optional
        Session to use. A new one (with connection keep-alive) is created by
        default; tests pass in a fake.
    sleep : callable, optional
        Function used to wait between retries. Injectable for testing.
    """

    def __init__(
        self,
        max_retries: int = DEFAULT_MAX_RETRIES,
        session: requests.Session | None = None,
        sleep: Callable[[float], None] = time.sleep,
    ) -> None:
        if max_retries < 0:
            raise ValueError(f"max_retries can't be negative (got {max_retries})")

        self.max_retries = max_retries
        self._sleep = sleep
        self._session = session if session is not None else requests.Session()
        self._session.headers.update({"User-Agent": USER_AGENT})

    def request(
        self,
        service: Service,
        method: str,
        url: str,
        params: Mapping[str, Any] | None = None,
        data: Mapping[str, Any] | None = None,
    ) -> requests.Response:
        """Send a request, retrying transient failures.

        Every attempt (including retries) waits for the service's shared rate
        limiter first.

        Parameters
        ----------
        service : Service
            Which service is being queried (sets the rate limit).
        method : str
            HTTP method, ``"GET"`` or ``"POST"``.
        url : str
            Full URL.
        params : mapping, optional
            Query-string parameters.
        data : mapping, optional
            Form-encoded body (for POST).

        Returns
        -------
        requests.Response
            The response. Any non-retryable status (2xx, 3xx, 400, 404 ...)
            is returned as-is for the caller to interpret.

        Raises
        ------
        NetworkError
            If every attempt failed with a transient error.
        """
        rate_limiter = get_rate_limiter(service)
        total_attempts = self.max_retries + 1

        for attempt in range(1, total_attempts + 1):
            rate_limiter.wait()

            try:
                response = self._session.request(
                    method, url, params=params, data=data, timeout=(CONNECT_TIMEOUT_S, READ_TIMEOUT_S)
                )
            except requests.RequestException as error:
                failure = f"{type(error).__name__}: {error}"
                status_code = None
                server_delay_s = None
            else:
                if response.status_code not in RETRYABLE_STATUS_CODES:
                    return response
                failure = f"HTTP {response.status_code}"
                status_code = response.status_code
                server_delay_s = parse_retry_after(response.headers.get("Retry-After"))

            if attempt == total_attempts:
                raise NetworkError(
                    f"{service.name} request failed after {total_attempts} attempt(s): {failure} [{url}]",
                    status_code,
                )

            delay_s = backoff_delay_s(attempt) if server_delay_s is None else min(server_delay_s, RETRY_AFTER_MAX_S)
            if server_delay_s is not None:
                # the server asked everyone to back off, so make every request
                # to this service wait rather than just this one
                rate_limiter.pause(delay_s)

            logger.warning(
                "%s request failed (%s); retrying in %.1f s (attempt %d of %d)",
                service.name,
                failure,
                delay_s,
                attempt + 1,
                total_attempts,
            )
            self._sleep(delay_s)

        # the loop always returns or raises; this keeps type checkers happy
        raise AssertionError("unreachable")


def is_nothing_retrieved_reply(content: bytes) -> bool:
    """Check whether an efetch body is NCBI's "couldn't retrieve anything" reply.

    Parameters
    ----------
    content : bytes
        Response body.

    Returns
    -------
    bool
        True for an ``<eFetchResult>`` document carrying an ``<ERROR>``.
    """
    return all(marker in content for marker in NCBI_NOTHING_RETRIEVED_MARKERS)


def parse_entrez_xml(content: bytes) -> Any:
    """Parse an E-utilities XML response with Biopython's Entrez parser.

    Parameters
    ----------
    content : bytes
        Raw response body.

    Returns
    -------
    Any
        Biopython's parsed structure (lists/dicts of Entrez elements).

    Raises
    ------
    UnreadableResponseError
        If the body isn't valid E-utilities XML (e.g. a truncated download).
    NetworkError
        If NCBI answered with an explicit ``<ERROR>`` message.
    """
    try:
        # validate=False so a new tag added by NCBI doesn't break every lookup;
        # we only read fields we know about
        return Entrez.read(io.BytesIO(content), validate=False)
    except (CorruptedXMLError, NotXMLError) as error:
        raise UnreadableResponseError(f"NCBI returned unreadable XML: {error}") from error
    except RuntimeError as error:
        # Biopython raises RuntimeError for NCBI's own <ERROR> replies, which
        # are a definitive answer rather than a transient failure
        raise NetworkError(f"NCBI reported an error: {error}") from error


def parse_esummary_accession_uids(content: bytes) -> dict[str, str]:
    """Read the accession -> UID pairs out of an esummary XML reply.

    We can't use Biopython's parser here. esummary flags each unknown ID with
    an ``<ERROR>`` next to the summaries it did find, and Biopython raises as
    soon as it meets one, throwing the good summaries away with it.

    Parameters
    ----------
    content : bytes
        Raw esummary (version 1.0) response body.

    Returns
    -------
    dict of str to str
        Upper-case accession.version (as NCBI gives it, e.g. ``"2YMB_A"``)
        -> UID (GI). IDs NCBI didn't recognise are left out.

    Raises
    ------
    UnreadableResponseError
        If the body isn't an esummary XML document (e.g. a truncated download).
    NetworkError
        If NCBI reports any error other than an unknown ID.
    """
    root = _esummary_root(content)

    accession_uids = {}
    for summary in root.iter("DocSum"):
        uid = (summary.findtext("Id") or "").strip()
        accession = (summary.findtext("Item[@Name='AccessionVersion']") or "").strip().upper()
        if uid and accession:
            accession_uids[accession] = uid
    return accession_uids


def parse_gene_esummary_loci(content: bytes) -> dict[str, dict[str, Any]]:
    """Read gene loci out of an NCBI Gene esummary XML reply.

    Parameters
    ----------
    content : bytes
        Raw esummary response body from the gene database.

    Returns
    -------
    dict of str to dict
        GeneID -> locus, in the order NCBI gave them. Each locus has the
        keys ``gene_id``, ``chromosome``, ``map_location`` and
        ``locations`` (see ``ProteinManager.get_gene_locus``). GeneIDs NCBI
        has no summary for are left out.

    Raises
    ------
    UnreadableResponseError
        If the body isn't an esummary XML document (e.g. a truncated download).
    NetworkError
        If NCBI reports an error, or gives a location we can't read.
    """
    root = _esummary_root(content)

    loci = {}
    for summary in root.iter("DocumentSummary"):
        gene_id = summary.get("uid", "").strip()
        # a GeneID NCBI doesn't know gets "<error>cannot get document summary</error>"
        if not gene_id or summary.find("error") is not None:
            continue
        _warn_if_gene_not_live(gene_id, summary)
        loci[gene_id] = _gene_locus(gene_id, summary)
    return loci


def _esummary_root(content: bytes) -> ET.Element:
    """Parse an esummary reply, checking it's one and that NCBI didn't report a real error.

    Parameters
    ----------
    content : bytes
        Raw esummary response body.

    Returns
    -------
    Element
        The ``<eSummaryResult>`` element.

    Raises
    ------
    UnreadableResponseError
        If the body isn't an esummary XML document (e.g. a truncated download).
    NetworkError
        If NCBI reports any ``<ERROR>`` other than an unknown ID.
    """
    try:
        root = ET.fromstring(content)
    except ET.ParseError as error:
        raise UnreadableResponseError(f"NCBI returned unreadable XML: {error}") from error
    if root.tag != "eSummaryResult":
        raise UnreadableResponseError(f"Expected an eSummaryResult from NCBI, got <{root.tag}>")

    error_messages = [(element.text or "").strip() for element in root.iter("ERROR")]
    unexpected_errors = [message for message in error_messages if not message.startswith(NCBI_UNKNOWN_ID_ERROR_PREFIX)]
    if unexpected_errors:
        raise NetworkError(f"NCBI reported an error: {'; '.join(unexpected_errors)}")
    return root


def _child_text(element: ET.Element, path: str) -> str:
    """Return the stripped text at ``path`` under an element (``""`` if it's missing or empty).

    Parameters
    ----------
    element : Element
        Element to search under.
    path : str
        ElementTree path, e.g. ``"ChrStart"``.

    Returns
    -------
    str
        The text, without surrounding whitespace.
    """
    return (element.findtext(path) or "").strip()


def _warn_if_gene_not_live(gene_id: str, summary: ET.Element) -> None:
    """Warn if NCBI Gene says a GeneID has been replaced or withdrawn.

    The summary is still used: it's NCBI's own answer for that GeneID, but its
    locus may well be missing or out of date.

    Parameters
    ----------
    gene_id : str
        The GeneID the summary is for.
    summary : Element
        Its ``<DocumentSummary>`` element.
    """
    status = _child_text(summary, "Status")
    if status == NCBI_GENE_LIVE_STATUS:
        return
    logger.warning(
        "GeneID %s isn't a live NCBI Gene record (status %s, current ID %s), so its locus may be missing or outdated",
        gene_id,
        status,
        _child_text(summary, "CurrentID"),
    )


def _gene_locus(gene_id: str, summary: ET.Element) -> dict[str, Any]:
    """Build a locus dictionary from one NCBI Gene summary.

    Parameters
    ----------
    gene_id : str
        The GeneID the summary is for.
    summary : Element
        Its ``<DocumentSummary>`` element.

    Returns
    -------
    dict
        ``gene_id``, ``chromosome``, ``map_location`` and ``locations``.

    Raises
    ------
    NetworkError
        If one of the gene's locations can't be read.
    """
    locations = [_genomic_location(gene_id, info) for info in summary.findall("GenomicInfo/GenomicInfoType")]
    return {
        "gene_id": gene_id,
        "chromosome": _child_text(summary, "Chromosome"),
        "map_location": _child_text(summary, "MapLocation"),
        "locations": locations,
    }


def _genomic_location(gene_id: str, info: ET.Element) -> dict[str, Any]:
    """Turn one ``<GenomicInfoType>`` into 1-based coordinates and a strand.

    Parameters
    ----------
    gene_id : str
        The GeneID it belongs to (for error messages).
    info : Element
        The ``<GenomicInfoType>`` element.

    Returns
    -------
    dict
        ``chromosome``, ``accession``, ``start`` and ``stop`` (1-based,
        inclusive, start <= stop), ``strand`` (``"+"`` or ``"-"``) and
        ``exon_count``.

    Raises
    ------
    NetworkError
        If the coordinates or exon count aren't integers.
    """
    try:
        first_base_0 = int(_child_text(info, "ChrStart"))
        last_base_0 = int(_child_text(info, "ChrStop"))
        exon_count = int(_child_text(info, "ExonCount"))
    except ValueError as error:
        raise NetworkError(f"NCBI Gene gave an unreadable location for GeneID {gene_id}: {error}") from error

    # minus-strand genes are given back to front (see NCBI_GENE_COORDINATE_OFFSET)
    on_minus_strand = first_base_0 > last_base_0
    lower_0, upper_0 = sorted((first_base_0, last_base_0))
    return {
        "chromosome": _child_text(info, "ChrLoc"),
        "accession": _child_text(info, "ChrAccVer"),
        "start": lower_0 + NCBI_GENE_COORDINATE_OFFSET,
        "stop": upper_0 + NCBI_GENE_COORDINATE_OFFSET,
        "strand": "-" if on_minus_strand else "+",
        "exon_count": exon_count,
    }


class NcbiClient:
    """NCBI E-utilities access for the protein database.

    Parameters
    ----------
    http : HttpClient
        Client used for all requests.
    email : str or None
        Contact email sent with every request, as NCBI asks.
    api_key : str or None, optional
        NCBI API key. Raises the rate limit from 3 to 10 requests/second.
    """

    def __init__(self, http: HttpClient, email: str | None, api_key: str | None = None) -> None:
        self.http = http
        self.email = email
        self.api_key = api_key
        self.service = NCBI_WITH_API_KEY if api_key else NCBI

    def _identification_params(self) -> dict[str, str]:
        """Return the tool/email/api_key parameters NCBI wants on every call.

        Returns
        -------
        dict of str to str
            Parameters to merge into the request.
        """
        params = {"tool": NCBI_TOOL_NAME}
        if self.email:
            params["email"] = self.email
        if self.api_key:
            params["api_key"] = self.api_key
        return params

    def _request(self, method: str, utility: str, fields: Mapping[str, str]) -> bytes:
        """Call an E-utility and return the raw response body.

        Parameters
        ----------
        method : str
            ``"GET"`` or ``"POST"``. POST is used for efetch because NCBI asks
            for it whenever more than ~200 IDs are sent.
        utility : str
            E-utility name, e.g. ``"efetch.fcgi"``.
        fields : mapping of str to str
            Utility-specific parameters.

        Returns
        -------
        bytes
            The response body.

        Raises
        ------
        NetworkError
            If the request fails or returns anything other than HTTP 200.
        """
        url = EUTILS_BASE_URL + utility
        payload = {**fields, **self._identification_params()}

        if method == "POST":
            response = self.http.request(self.service, "POST", url, data=payload)
        else:
            response = self.http.request(self.service, "GET", url, params=payload)

        if response.status_code == requests.codes.bad_request and is_nothing_retrieved_reply(response.content):
            raise NcbiNothingRetrievedError(f"NCBI {utility} couldn't retrieve any of the requested IDs", 400)
        if response.status_code != requests.codes.ok:
            raise NetworkError(
                f"NCBI {utility} returned HTTP {response.status_code}: {response.text[:200]}",
                response.status_code,
            )
        return response.content

    def _parsed_request(self, method: str, utility: str, fields: Mapping[str, str], parse: Callable[[bytes], T]) -> T:
        """Call an E-utility and parse the XML reply, retrying unreadable replies.

        Parameters
        ----------
        method : str
            ``"GET"`` or ``"POST"``.
        utility : str
            E-utility name, e.g. ``"efetch.fcgi"``.
        fields : mapping of str to str
            Utility-specific parameters.
        parse : callable
            Turns the raw body into a result, raising ``UnreadableResponseError``
            for a body that might come through intact if we ask again (e.g.
            ``parse_entrez_xml``).

        Returns
        -------
        T
            Whatever ``parse`` returns.

        Raises
        ------
        NetworkError
            If the request fails, NCBI reports an error, or the reply is still
            unreadable after every retry.
        """
        total_attempts = self.http.max_retries + 1

        for attempt in range(1, total_attempts + 1):
            content = self._request(method, utility, fields)
            try:
                return parse(content)
            except UnreadableResponseError as error:
                # a truncated body is a transient failure, so it's worth asking again
                if attempt == total_attempts:
                    raise
                logger.warning("%s (attempt %d of %d); retrying", error, attempt, total_attempts)

        raise AssertionError("unreachable")

    def efetch_protein_xml(self, ids: Sequence[str]) -> bytes:
        """Fetch raw GenPept XML for a set of protein IDs in one request.

        Parameters
        ----------
        ids : sequence of str
            IDs in the form NCBI accepts (see ``Accessions.ncbi_query_id``).

        Returns
        -------
        bytes
            The unparsed XML.

        Raises
        ------
        NetworkError
            If the request fails.
        """
        return self._request("POST", "efetch.fcgi", self._efetch_fields(ids))

    @staticmethod
    def _efetch_fields(ids: Sequence[str]) -> dict[str, str]:
        """Build the efetch parameters for a set of protein IDs.

        Parameters
        ----------
        ids : sequence of str
            IDs to fetch.

        Returns
        -------
        dict of str to str
            efetch parameters (without the identification fields).
        """
        return {"db": "protein", "id": ",".join(ids), "retmode": "xml"}

    def efetch_protein_records(self, ids: Sequence[str]) -> list[Any]:
        """Fetch GenPept XML records for a set of protein IDs in one request.

        Parameters
        ----------
        ids : sequence of str
            IDs in the form NCBI accepts (see ``Accessions.ncbi_query_id``).

        Returns
        -------
        list
            One parsed ``GBSeq`` record per record NCBI returned. NCBI silently
            leaves out IDs it doesn't know and repeats records for repeated
            IDs, so this is *not* guaranteed to line up with ``ids``.

        Raises
        ------
        NetworkError
            If the request fails.
        """
        if not ids:
            return []
        try:
            records = self._parsed_request("POST", "efetch.fcgi", self._efetch_fields(ids), parse_entrez_xml)
        except NcbiNothingRetrievedError:
            # same meaning as unknown IDs being left out of a normal reply
            return []
        return list(records)

    def esearch_protein_ids(self, term: str) -> list[str]:
        """Search the protein database and return the matching UIDs (GIs).

        Parameters
        ----------
        term : str
            Search term, e.g. a PDB chain ID like ``"2YMB_A"``.

        Returns
        -------
        list of str
            Matching UIDs.

        Raises
        ------
        NetworkError
            If the request fails.
        """
        result = self._parsed_request("GET", "esearch.fcgi", {"db": "protein", "term": term}, parse_entrez_xml)
        return [str(uid) for uid in result["IdList"]]

    def esummary_protein_uids(self, accessions: Sequence[str]) -> dict[str, str]:
        """Look up the UIDs (GIs) of a set of protein accessions in one request.

        This is how a batch of PDB chains gets translated with one request
        instead of an esearch each. Note that esummary only takes exact
        accession.versions: bare PDB entry IDs and versioned PDB chains come
        back as unknown.

        Parameters
        ----------
        accessions : sequence of str
            Accessions, e.g. ``["2YMB_A", "4HHB_B"]``. Sent by POST, so keep
            each request to a couple of hundred at most.

        Returns
        -------
        dict of str to str
            Upper-case accession.version, as NCBI writes it -> UID. Accessions
            NCBI doesn't recognise are left out.

        Raises
        ------
        NetworkError
            If the request fails or NCBI reports anything other than unknown IDs.
        """
        if not accessions:
            return {}
        fields = {"db": "protein", "id": ",".join(accessions)}
        return self._parsed_request("POST", "esummary.fcgi", fields, parse_esummary_accession_uids)

    def esummary_gene_loci(self, gene_ids: Sequence[str]) -> dict[str, dict[str, Any]]:
        """Look up where a set of genes sit in the genome, in one NCBI Gene request.

        Parameters
        ----------
        gene_ids : sequence of str
            NCBI GeneIDs, e.g. ``["5594", "2444"]``. Sent by POST, so keep each
            request to a couple of hundred at most.

        Returns
        -------
        dict of str to dict
            GeneID -> locus (see ``parse_gene_esummary_loci``). GeneIDs NCBI
            Gene doesn't know are left out.

        Raises
        ------
        NetworkError
            If the request fails, NCBI reports an error, or a location can't be
            read.
        """
        if not gene_ids:
            return {}
        fields = {"db": "gene", "id": ",".join(gene_ids)}
        return self._parsed_request("POST", "esummary.fcgi", fields, parse_gene_esummary_loci)


class Networking:
    """Backwards-compatible stand-in for the geeneus <= 0.1.9 Networking class.

    Only ``efetchProtein`` is provided, because it's the only method code
    outside geeneus (including the original test suite) relied on. The
    contact email is taken from ``Bio.Entrez.email``, as it was before.

    Parameters
    ----------
    timeout : float, optional
        Ignored; kept so ``Networking(30)`` still works. Timeouts are now set
        by ``CONNECT_TIMEOUT_S`` and ``READ_TIMEOUT_S``.
    """

    def __init__(self, timeout: float | None = None) -> None:
        self._ncbi = NcbiClient(HttpClient(), email=Entrez.email, api_key=Entrez.api_key)

    def efetchProtein(self, ProteinID: str | Sequence[str]) -> io.BytesIO | int:
        """Fetch raw GenPept XML for one or more IDs.

        Parameters
        ----------
        ProteinID : str or sequence of str
            One ID or a list of IDs.

        Returns
        -------
        io.BytesIO or int
            A handle on the raw XML (suitable for ``Bio.Entrez.read``), or -1
            if the request failed.
        """
        ids = [ProteinID] if isinstance(ProteinID, str) else list(ProteinID)
        try:
            return io.BytesIO(self._ncbi.efetch_protein_xml(ids))
        except NetworkError as error:
            logger.warning("Problem getting protein data for ID(s) %s: %s", ids, error)
            return -1
