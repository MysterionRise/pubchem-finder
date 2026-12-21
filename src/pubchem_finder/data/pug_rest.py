"""Client for PubChem's PUG REST and PUG View web services.

PubChem asks for no more than 5 requests per second and returns HTTP 503
("ServerBusy") when it is overloaded; its gateway answers 502 or 504 when the
service behind it does not respond. This client throttles and retries those.
Successful responses can be cached on disk (see :mod:`.cache`).
"""

import json
import logging
import re
import sqlite3
import threading
import time
import zlib
from collections.abc import Callable, Mapping, Sequence
from http.cookiejar import CookieJar, DefaultCookiePolicy
from typing import Any, Literal, get_args
from urllib.parse import quote

import httpx

from .. import __version__
from ..core.exceptions import PubChemFinderError
from ..models import CompoundRecord
from .cache import ResponseCache

logger = logging.getLogger(__name__)

# What a damaged or unwritable cache raises; the cache is an optimization, so these
# fall back to the network instead of failing the request.
CACHE_ERRORS = (sqlite3.Error, zlib.error, OSError, ValueError)

DEFAULT_BASE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
DEFAULT_VIEW_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view"

# PubChem renamed CanonicalSMILES -> ConnectivitySMILES and IsomericSMILES -> SMILES
# in 2025; the old names are still accepted as aliases but echoed under the new ones.
PROPERTIES: tuple[str, ...] = (
    "Title",
    "IUPACName",
    "SMILES",
    "ConnectivitySMILES",
    "InChIKey",
    "MolecularFormula",
    "MolecularWeight",
    "XLogP",
    "HBondDonorCount",
    "HBondAcceptorCount",
    "TPSA",
)

# PUG REST property name -> CompoundRecord field
FIELD_MAP: dict[str, str] = {
    "CID": "cid",
    "Title": "title",
    "IUPACName": "iupac_name",
    "SMILES": "smiles",
    "ConnectivitySMILES": "connectivity_smiles",
    "InChIKey": "inchikey",
    "MolecularFormula": "molecular_formula",
    "MolecularWeight": "molecular_weight",
    "XLogP": "xlogp",
    "HBondDonorCount": "h_bond_donors",
    "HBondAcceptorCount": "h_bond_acceptors",
    "TPSA": "tpsa",
}

Namespace = Literal["name", "cid", "smiles", "inchikey"]
NAMESPACES: tuple[str, ...] = get_args(Namespace)

IdentityType = Literal[
    "same_stereo_isotope",
    "same_stereo",
    "same_isotope",
    "same_connectivity",
    "same_tautomer",
    "nonconflicting_stereo",
]
IDENTITY_TYPES: tuple[str, ...] = get_args(IdentityType)

XREF_TYPES: tuple[str, ...] = ("RegistryID", "PubMedID", "PatentID")

# Compound page sections offered to the assistant. These are PubChem TOC headings;
# requesting a parent heading returns all of its subsections.
AnnotationHeading = Literal[
    "GHS Classification",
    "Hazards Identification",
    "Pharmacology and Biochemistry",
    "Mechanism of Action",
    "Drug and Medication Information",
    "Experimental Properties",
    "Toxicity",
    "Use and Manufacturing",
    "Food Additives and Ingredients",
]
ANNOTATION_HEADINGS: tuple[str, ...] = get_args(AnnotationHeading)

RETRY_STATUSES = frozenset({429, 502, 503, 504})
RETRY_ERRORS = (httpx.ConnectError, httpx.ReadError, httpx.RemoteProtocolError)
MAX_SEARCH_RECORDS = 200

# Parses a response body and raises if the caller cannot use it. Only bodies that
# pass are cached, so a 200 that PubChem did not mean as an answer is never replayed.
Check = Callable[[dict[str, Any]], object]


class PubChemError(PubChemFinderError):
    """PubChem returned an error or an unexpected response."""


def no_cookies() -> CookieJar:
    """A cookie jar that accepts nothing.

    NCBI sets a session cookie (``ncbi_sid``) on its answers. A long-running
    server shares one client, so returning it would tie every later request,
    of every user of that server, to one session ID.
    """
    return CookieJar(DefaultCookiePolicy(allowed_domains=[]))


class CompoundNotFound(PubChemError):
    """No compound matches the query."""


class BadQuery(PubChemError):
    """PubChem rejected the query (malformed identifier)."""


class PubChemUnavailable(PubChemError):
    """PubChem is busy or down and retries were exhausted."""


class PubChemTimeout(PubChemError):
    """PubChem ran past its time limit, or did not answer within the client timeout."""


class AnnotationNotFound(PubChemError):
    """The compound page has no section with the requested heading."""

    def __init__(self, message: str, available: Sequence[str] = ()) -> None:
        super().__init__(message)
        self.available = list(available)


class PubChemClient:
    """
    Synchronous PUG REST client.

    Args:
        base_url: PUG REST root.
        timeout: Per-request timeout in seconds.
        client: Optional preconfigured ``httpx.Client`` (tests, custom proxies).
        min_interval: Minimum seconds between requests (PubChem allows 5/s).
        max_retries: Maximum attempts on transient connection, read or server-protocol
            failures, or on 429, 502, 503 or a gateway 504.
        cache: Optional on-disk cache for successful responses.
        view_url: PUG View root.
    """

    def __init__(
        self,
        base_url: str = DEFAULT_BASE_URL,
        timeout: float = 30.0,
        client: httpx.Client | None = None,
        min_interval: float = 0.2,
        max_retries: int = 3,
        cache: ResponseCache | None = None,
        view_url: str = DEFAULT_VIEW_URL,
    ) -> None:
        self.base_url = base_url.rstrip("/")
        self.view_url = view_url.rstrip("/")
        self.cache = cache
        self._cache_warned = False
        self.min_interval = min_interval
        self.max_retries = max_retries
        self._owns_client = client is None
        self._client = client or httpx.Client(
            timeout=timeout,
            headers={"User-Agent": f"pubchem-finder/{__version__}"},
            cookies=no_cookies(),
        )
        self._last_request: float | None = None
        # MCP tools run on worker threads and share one client, so the throttle
        # must serialize them; the wait happens inside the lock on purpose.
        self._throttle_lock = threading.Lock()

    def close(self) -> None:
        if self._owns_client:
            self._client.close()

    def __enter__(self) -> "PubChemClient":
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    def lookup(
        self, query: str, by: Namespace = "name", limit: int = 5
    ) -> list[CompoundRecord]:
        """
        Look up compounds and return their property records.

        Args:
            query: Name, CID (or comma-separated CIDs), SMILES or InChIKey.
            by: Which identifier namespace ``query`` is in.
            limit: Maximum number of records to return.

        Raises:
            BadQuery: empty query, malformed InChIKey, unknown namespace, or PubChem rejected it.
            CompoundNotFound: nothing matched.
            PubChemUnavailable: PubChem kept answering 429, 502 or 503.
            PubChemError: any other failure.
        """
        query = query.strip()
        if not query:
            raise BadQuery("Query must not be empty")
        if by not in NAMESPACES:
            raise BadQuery(f"Unknown namespace {by!r}; use one of {NAMESPACES}")
        if limit < 1:
            raise BadQuery("limit must be >= 1")

        if by == "inchikey":
            if query.lower().startswith("inchikey="):
                query = query[9:].strip()
            if query.lower().startswith("inchi="):
                raise BadQuery(
                    "This is an InChI, not an InChIKey. Supply its InChIKey instead."
                )
            # InChI Trust's technical FAQ defines the 14-10-1 ASCII-letter form.
            # Retain PubChem connectivity searches with the first 14-letter block.
            if (
                re.fullmatch(
                    r"[A-Z]{14}(?:-[A-Z]{10}-[A-Z])?", query, re.ASCII | re.IGNORECASE
                )
                is None
            ):
                raise BadQuery(
                    "Expected a 27-character InChIKey (14-10-1 letters) "
                    "or its 14-letter connectivity block."
                )
            query = query.upper()

        props = ",".join(PROPERTIES)
        if by == "smiles":
            # SMILES can contain '/' and '#', which do not survive in a URL path.
            url = f"{self.base_url}/compound/smiles/property/{props}/JSON"
            payload = self.request(
                "POST", url, data={"smiles": query}, check=_check_properties
            )
        else:
            url = f"{self.base_url}/compound/{by}/{quote(query, safe='')}/property/{props}/JSON"
            payload = self.request("GET", url, check=_check_properties)

        rows = _property_rows(payload)
        if not rows:
            raise CompoundNotFound(f"No PubChem compound found for {by}={query!r}")
        return [_to_record(row) for row in rows[:limit]]

    # ------------------------------------------------------------------ #
    # Structure searches over all of PubChem
    # ------------------------------------------------------------------ #

    def structure_search(
        self,
        kind: Literal["fastsimilarity_2d", "fastsubstructure", "fastidentity"],
        smiles: str,
        max_records: int | None = 25,
        **params: Any,
    ) -> list[CompoundRecord]:
        """
        Run one of PubChem's synchronous ("fast") structure searches and return
        property records for the hits, in PubChem's order. No hits -> ``[]``.

        Raises:
            BadQuery: empty SMILES or out-of-range ``max_records``.
            PubChemTimeout: the search hit PubChem's time limit.
        """
        smiles = smiles.strip()
        if not smiles:
            raise BadQuery("SMILES must not be empty")
        if max_records is not None and not 1 <= max_records <= MAX_SEARCH_RECORDS:
            raise BadQuery(f"max_records must be between 1 and {MAX_SEARCH_RECORDS}")
        props = ",".join(PROPERTIES)
        url = f"{self.base_url}/compound/{kind}/smiles/property/{props}/JSON"
        query = dict(params)
        if kind != "fastidentity" and max_records is not None:
            query["MaxRecords"] = max_records
        try:
            payload = self.request(
                "POST",
                url,
                params=query,
                data={"smiles": smiles},
                check=_check_properties,
            )
        except CompoundNotFound:
            return []
        return [_to_record(row) for row in _property_rows(payload)[:max_records]]

    def similarity_search(
        self, smiles: str, threshold: int = 90, max_records: int = 25
    ) -> list[CompoundRecord]:
        """Compounds with PubChem fingerprint Tanimoto >= ``threshold`` percent."""
        if not 0 <= threshold <= 100:
            raise BadQuery("threshold must be between 0 and 100")
        return self.structure_search(
            "fastsimilarity_2d", smiles, max_records, Threshold=threshold
        )

    def substructure_search(
        self, smiles: str, max_records: int = 25, **options: str
    ) -> list[CompoundRecord]:
        """Compounds that contain ``smiles`` as a substructure.

        PubChem ignores stereo and isotope labels unless ``options`` asks for them,
        e.g. ``Stereo="exact"`` or ``MatchIsotopes="true"``.
        """
        return self.structure_search("fastsubstructure", smiles, max_records, **options)

    def exact_match(
        self,
        smiles: str,
        identity_type: IdentityType = "same_stereo_isotope",
        max_records: int | None = 25,
    ) -> list[CompoundRecord]:
        """Compounds identical to ``smiles`` under ``identity_type``.

        PubChem returns all identity matches. Pass ``None`` to keep them all.
        """
        if identity_type not in IDENTITY_TYPES:
            raise BadQuery(f"identity_type must be one of {IDENTITY_TYPES}")
        return self.structure_search(
            "fastidentity", smiles, max_records, identity_type=identity_type
        )

    # ------------------------------------------------------------------ #
    # Per-compound information
    # ------------------------------------------------------------------ #

    def compound_json(
        self, cid: int, operation: str, check: Check | None = None
    ) -> dict[str, Any]:
        """``GET /compound/cid/{cid}/{operation}/JSON``."""
        if cid < 1:
            raise BadQuery("CID must be a positive integer")
        return self.request(
            "GET",
            f"{self.base_url}/compound/cid/{cid}/{operation}/JSON",
            check=check,
        )

    def view_data(
        self, cid: int, heading: str, check: Check | None = None
    ) -> dict[str, Any]:
        """PUG View record for one heading of a compound page."""
        if cid < 1:
            raise BadQuery("CID must be a positive integer")
        return self.request(
            "GET",
            f"{self.view_url}/data/compound/{cid}/JSON",
            params={"heading": heading},
            check=check,
        )

    def view_index(self, cid: int, check: Check | None = None) -> dict[str, Any]:
        """PUG View table of contents of a compound page."""
        if cid < 1:
            raise BadQuery("CID must be a positive integer")
        return self.request(
            "GET", f"{self.view_url}/index/compound/{cid}/JSON", check=check
        )

    # ------------------------------------------------------------------ #
    # Transport
    # ------------------------------------------------------------------ #

    def request(
        self,
        method: str,
        url: str,
        params: Mapping[str, Any] | None = None,
        data: Mapping[str, Any] | None = None,
        check: Check | None = None,
    ) -> dict[str, Any]:
        """Send a request (or answer it from the cache) and return the JSON body.

        ``check`` runs on the body before it is cached; if it raises, the body is
        not cached and the error propagates. A cached body that fails ``check`` is
        ignored and the request goes to PubChem, which replaces the entry.
        """
        key = ResponseCache.key(method, url, params, data) if self.cache else ""
        cached = self._cache_get(key)
        if cached is not None and (check is None or _passes(check, cached)):
            return cached
        response = self._send(method, url, params, data)
        payload = self._handle(response)
        if check is not None:
            check(payload)
        if isinstance(
            payload, dict
        ):  # PubChem answers with an object; cache only those
            self._cache_put(key, response.content)
        return payload

    def _cache_get(self, key: str) -> dict[str, Any] | None:
        if self.cache is None:
            return None
        try:
            body = self.cache.get(key)
            value = json.loads(body) if body is not None else None
        except CACHE_ERRORS as exc:
            self._cache_failed("read", exc)
            return None
        return value if isinstance(value, dict) else None

    def _cache_put(self, key: str, body: bytes) -> None:
        if self.cache is None:
            return
        try:
            self.cache.put(key, body)
        except CACHE_ERRORS as exc:
            self._cache_failed("write", exc)

    def _cache_failed(self, action: str, exc: Exception) -> None:
        log = logger.debug if self._cache_warned else logger.warning
        self._cache_warned = True
        log(
            "could not %s the PubChem response cache (%s: %s); using the network",
            action,
            type(exc).__name__,
            exc,
        )

    def _send(
        self,
        method: str,
        url: str,
        params: Mapping[str, Any] | None,
        data: Mapping[str, Any] | None,
    ) -> httpx.Response:
        delay = 0.5
        for attempt in range(1, self.max_retries + 1):
            self._throttle()
            try:
                response = self._client.request(
                    method,
                    url,
                    params=dict(params) if params else None,
                    data=dict(data) if data else None,
                )
            except httpx.TimeoutException as exc:
                raise PubChemTimeout(f"PubChem did not answer in time: {exc}") from exc
            except httpx.HTTPError as exc:
                if not isinstance(exc, RETRY_ERRORS) or attempt == self.max_retries:
                    raise PubChemError(f"Request to PubChem failed: {exc}") from exc
                logger.warning(
                    "PubChem request failed with %s (attempt %d/%d), retrying in %.1fs",
                    type(exc).__name__,
                    attempt,
                    self.max_retries,
                    delay,
                )
                time.sleep(delay)
                delay *= 2
                continue

            if (
                response.status_code in RETRY_STATUSES
                and attempt < self.max_retries
                and not _is_timeout(response)
            ):
                logger.warning(
                    "PubChem answered %s (attempt %d/%d), retrying in %.1fs",
                    response.status_code,
                    attempt,
                    self.max_retries,
                    delay,
                )
                time.sleep(delay)
                delay *= 2
                continue
            return response
        raise AssertionError("unreachable")  # pragma: no cover

    def _throttle(self) -> None:
        with self._throttle_lock:
            now = time.monotonic()
            if self._last_request is not None:
                wait = self.min_interval - (now - self._last_request)
                if wait > 0:
                    time.sleep(wait)
            self._last_request = time.monotonic()

    @staticmethod
    def _handle(response: httpx.Response) -> dict[str, Any]:
        status = response.status_code
        if status == 200:
            try:
                data: dict[str, Any] = response.json()
            except ValueError as exc:
                raise PubChemError(f"PubChem returned invalid JSON: {exc}") from exc
            return data
        message = _fault_message(response)
        if status == 504 or _is_timeout(response):
            raise PubChemTimeout(f"PubChem timed out: {message}")
        if status == 404:
            raise CompoundNotFound(message)
        if status == 400:
            raise BadQuery(message)
        if status in RETRY_STATUSES:
            raise PubChemUnavailable(f"PubChem is busy ({status}): {message}")
        raise PubChemError(f"PubChem returned HTTP {status}: {message}")


def _passes(check: Check, payload: dict[str, Any]) -> bool:
    try:
        check(payload)
    except Exception:  # any parse failure means "not usable"; the caller refetches
        return False
    return True


def _check_properties(payload: dict[str, Any]) -> None:
    for row in _property_rows(payload):
        _to_record(row)


def _property_rows(payload: dict[str, Any]) -> list[dict[str, Any]]:
    try:
        rows: list[dict[str, Any]] = list(payload["PropertyTable"]["Properties"])
    except (KeyError, TypeError) as exc:
        raise PubChemError(f"Unexpected PubChem response shape: {exc}") from exc
    # For a CID it does not have, PubChem answers 200 with a row that holds only
    # the CID: no compound, not a compound without properties.
    return [row for row in rows if row.keys() - {"CID"}]


def _is_timeout(response: httpx.Response) -> bool:
    try:
        code = str(response.json()["Fault"].get("Code", ""))
    except (ValueError, KeyError, TypeError, AttributeError):
        return False
    return "timeout" in code.lower()


def _to_record(row: dict[str, Any]) -> CompoundRecord:
    data = {FIELD_MAP[key]: value for key, value in row.items() if key in FIELD_MAP}
    try:
        return CompoundRecord.model_validate(data)
    except ValueError as exc:
        raise PubChemError(f"Unexpected PubChem property values: {exc}") from exc


def _fault_message(response: httpx.Response) -> str:
    try:
        fault = response.json()["Fault"]
    except (ValueError, KeyError, TypeError):
        return response.text.strip()[:200] or f"HTTP {response.status_code}"
    parts = [str(fault.get("Message", "")).strip()]
    parts.extend(str(d) for d in fault.get("Details", []) if d)
    return "; ".join(p for p in parts if p) or str(fault.get("Code", "unknown fault"))
