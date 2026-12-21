"""Tests for the PUG REST client (all HTTP mocked with respx)."""

import os
import time

import httpx
import pytest
import respx

from pubchem_finder.data.pug_rest import (
    PROPERTIES,
    BadQuery,
    CompoundNotFound,
    PubChemClient,
    PubChemError,
    PubChemTimeout,
    PubChemUnavailable,
)
from tests.conftest import ASPIRIN_ROW, CAFFEINE_ROW, fault, property_table


def test_lookup_by_name(pubchem_api, fast_client):
    records = fast_client.lookup("caffeine")
    assert len(records) == 1
    rec = records[0]
    assert rec.cid == 2519
    assert rec.title == "Caffeine"
    assert rec.molecular_weight == pytest.approx(194.19)  # coerced from string
    assert rec.smiles == "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"
    assert rec.inchikey == "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
    assert rec.pubchem_url == "https://pubchem.ncbi.nlm.nih.gov/compound/2519"
    request = pubchem_api.calls.last.request
    assert request.method == "GET"
    assert "/compound/name/caffeine/property/" in str(request.url)
    assert ",".join(PROPERTIES) in str(request.url)
    assert request.headers["user-agent"].startswith("pubchem-finder/")


def test_lookup_by_cid_and_limit(pubchem_api, fast_client):
    records = fast_client.lookup("2244,2519", by="cid", limit=1)
    assert [r.cid for r in records] == [2244]
    records = fast_client.lookup("2244,2519", by="cid", limit=5)
    assert [r.cid for r in records] == [2244, 2519]


@pytest.mark.parametrize(
    "query",
    [
        "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
        "bsynrymutxbxsq-uhfffaoysa-n",
        " InChIKey=BSYNRYMUTXBXSQ-UHFFFAOYSA-N ",
        "inchikey= bsynrymutxbxsq-uhfffaoysa-n",
    ],
)
def test_lookup_by_inchikey(pubchem_api, fast_client, query):
    records = fast_client.lookup(query, by="inchikey")
    assert records[0].cid == 2244
    assert "/inchikey/BSYNRYMUTXBXSQ-UHFFFAOYSA-N/" in str(
        pubchem_api.calls.last.request.url
    )


@pytest.mark.parametrize(
    "query", ["BSYNRYMUTXBXSQ", "bsynrymutxbxsq", "InChIKey=BSYNRYMUTXBXSQ"]
)
def test_lookup_by_connectivity_block(fast_client, query):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        route = router.get(path__regex=r"/compound/inchikey/BSYNRYMUTXBXSQ/property/.*")
        route.respond(200, json=property_table(ASPIRIN_ROW))
        assert fast_client.lookup(query, by="inchikey")[0].cid == 2244
        assert route.call_count == 1


@pytest.mark.parametrize(
    "query",
    [
        "InChI=1S/H2O/h1H2",
        "inchi=1S/H2O/h1H2",
        "InChIKey=InChI=1S/H2O/h1H2",
        "",
        "InChIKey=",
        "BSYNRYMUTXBXS",
        "BSYNRYMUTXBXSQ-UHFFFAOYSA",
        "BSYNRYMUTXBXSQ-UHFFFAOYSA-1",
        "BSYNRYMUTXBXSQ-UHFFFAOYSA-N,BSYNRYMUTXBXSQ",
        "BSYNRYMUTXBXSQ UHFFFAOYSA N",
        "BßYNRYMUTXBXSQ-UHFFFAOYSA-N",
    ],
)
def test_lookup_rejects_malformed_inchikey_before_request(fast_client, query):
    with respx.mock(assert_all_called=False) as router:
        router.route().respond(200, json=property_table(CAFFEINE_ROW))
        with pytest.raises(BadQuery):
            fast_client.lookup(query, by="inchikey")
        assert router.calls.call_count == 0


def test_lookup_by_smiles_uses_post_form(pubchem_api, fast_client):
    records = fast_client.lookup("CC(=O)Oc1ccccc1C(=O)O", by="smiles")
    assert records[0].cid == 2244
    request = pubchem_api.calls.last.request
    assert request.method == "POST"
    assert request.content == b"smiles=CC%28%3DO%29Oc1ccccc1C%28%3DO%29O"


def test_name_with_spaces_is_url_quoted(fast_client):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        route = router.get(
            path__regex=r"/compound/name/acetylsalicylic acid/property/.*"
        )
        route.respond(200, json=property_table(CAFFEINE_ROW))
        fast_client.lookup("acetylsalicylic acid")
        assert route.called
        assert "/name/acetylsalicylic%20acid/" in str(route.calls.last.request.url)


def test_not_found_raises(pubchem_api, fast_client):
    with pytest.raises(CompoundNotFound, match="No CID found"):
        fast_client.lookup("notacompound")


def test_bad_request_raises(pubchem_api, fast_client):
    with pytest.raises(BadQuery, match="Invalid CID"):
        fast_client.lookup("abc", by="cid")


@pytest.mark.parametrize(
    ("query", "by", "limit"), [("", "name", 5), ("x", "bogus", 5), ("x", "name", 0)]
)
def test_argument_validation(fast_client, query, by, limit):
    with pytest.raises(BadQuery):
        fast_client.lookup(query, by=by, limit=limit)  # type: ignore[arg-type]


def test_retries_on_503_then_succeeds(fast_client):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        route = router.get(path__regex=r"/compound/name/caffeine/property/.*")
        route.side_effect = [
            httpx.Response(503, json=fault("PUGREST.ServerBusy", "Too many requests")),
            httpx.Response(200, json=property_table(CAFFEINE_ROW)),
        ]
        assert fast_client.lookup("caffeine")[0].cid == 2519
        assert route.call_count == 2


def test_retries_on_gateway_502_then_succeeds(fast_client):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        route = router.get(path__regex=r"/compound/name/caffeine/property/.*")
        route.side_effect = [
            httpx.Response(502, text="<html>502 Bad Gateway</html>"),
            httpx.Response(200, json=property_table(CAFFEINE_ROW)),
        ]
        assert fast_client.lookup("caffeine")[0].cid == 2519
        assert route.call_count == 2


def test_retries_on_gateway_504_then_succeeds(fast_client):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        route = router.get(path__regex=r"/compound/name/caffeine/property/.*")
        route.side_effect = [
            httpx.Response(504, text="<html>504 Gateway Time-out</html>"),
            httpx.Response(200, json=property_table(CAFFEINE_ROW)),
        ]
        assert fast_client.lookup("caffeine")[0].cid == 2519
        assert route.call_count == 2


def test_retries_exhausted_raises_unavailable(fast_client):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        route = router.get(path__regex=r"/compound/name/caffeine/property/.*")
        route.respond(503, json=fault("PUGREST.ServerBusy", "Too many requests"))
        with pytest.raises(PubChemUnavailable, match="busy"):
            fast_client.lookup("caffeine")
        assert route.call_count == fast_client.max_retries


def test_unexpected_status_and_non_json_body(fast_client):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        router.get(path__regex=r"/compound/name/x/property/.*").respond(
            500, text="<html>boom</html>"
        )
        with pytest.raises(PubChemError, match="HTTP 500"):
            fast_client.lookup("x")


def test_unexpected_payload_shape(fast_client):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        router.get(path__regex=r"/compound/name/x/property/.*").respond(
            200, json={"Something": "else"}
        )
        with pytest.raises(PubChemError, match="Unexpected"):
            fast_client.lookup("x")


def test_empty_property_table_is_not_found(fast_client):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        router.get(path__regex=r"/compound/name/x/property/.*").respond(
            200, json=property_table()
        )
        with pytest.raises(CompoundNotFound):
            fast_client.lookup("x")


def test_transport_error_is_wrapped(fast_client):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        router.get(path__regex=r"/compound/name/x/property/.*").mock(
            side_effect=httpx.ConnectError("no route")
        )
        with pytest.raises(PubChemError, match="failed"):
            fast_client.lookup("x")


def test_throttle_spaces_requests(monkeypatch):
    sleeps: list[float] = []
    monkeypatch.setattr("pubchem_finder.data.pug_rest.time.sleep", sleeps.append)
    clock = iter([0.0, 0.0, 0.05, 0.05, 10.0, 10.0])
    monkeypatch.setattr(
        "pubchem_finder.data.pug_rest.time.monotonic", lambda: next(clock)
    )
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        router.get(path__regex=r"/compound/name/caffeine/property/.*").respond(
            200, json=property_table(CAFFEINE_ROW)
        )
        client = PubChemClient(min_interval=0.2)
        client.lookup("caffeine")
        client.lookup("caffeine")
        client.lookup("caffeine")
    # second call came 0.05s after the first -> sleep 0.15; third came 10s later -> no sleep
    assert sleeps == pytest.approx([0.15])


def test_throttle_serializes_threads():
    """Two threads can't both pass the throttle within min_interval: the MCP
    server calls the shared client from worker threads."""
    import threading

    client = PubChemClient(min_interval=0.2)
    client._throttle()  # prime _last_request so both threads have to wait
    barrier = threading.Barrier(2)
    passed: list[float] = []

    def go() -> None:
        barrier.wait()
        client._throttle()
        passed.append(time.monotonic())

    threads = [threading.Thread(target=go) for _ in range(2)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    client.close()
    assert len(passed) == 2
    # Without the lock both threads sleep at once and pass together. 30 ms of
    # slack covers Windows' timer granularity.
    assert abs(passed[1] - passed[0]) >= 0.2 - 0.03


def test_injected_httpx_client_is_not_closed():
    http = httpx.Client()
    client = PubChemClient(client=http)
    client.close()
    assert not http.is_closed
    http.close()


@pytest.mark.live
@pytest.mark.skipif(not os.environ.get("PUBCHEM_LIVE"), reason="set PUBCHEM_LIVE=1")
def test_live_lookup_caffeine():
    with PubChemClient() as client:
        rec = client.lookup("caffeine")[0]
    assert rec.cid == 2519
    assert rec.molecular_formula == "C8H10N4O2"


def test_unknown_properties_are_ignored_and_bad_values_rejected(fast_client):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        router.get(path__regex=r"/compound/name/x/property/.*").respond(
            200, json=property_table({**CAFFEINE_ROW, "NewProperty": 1})
        )
        assert fast_client.lookup("x")[0].cid == 2519
        router.get(path__regex=r"/compound/name/y/property/.*").respond(
            200, json=property_table({**CAFFEINE_ROW, "CID": "not-a-number"})
        )
        with pytest.raises(PubChemError, match="property values"):
            fast_client.lookup("y")


def test_rows_that_hold_only_a_cid_are_not_compounds(fast_client):
    """PubChem's answer for a CID it does not have: HTTP 200 and ``{"CID": n}``."""
    with respx.mock() as router:
        router.get(url__regex=r".*/compound/cid/999999999/property/.*").respond(
            200, json={"PropertyTable": {"Properties": [{"CID": 999999999}]}}
        )
        router.get(url__regex=r".*/compound/cid/2244%2C999999999/property/.*").respond(
            200,
            json={
                "PropertyTable": {
                    "Properties": [
                        {"CID": 2244, "Title": "Aspirin"},
                        {"CID": 999999999},
                    ]
                }
            },
        )
        with pytest.raises(CompoundNotFound, match="999999999"):
            fast_client.lookup("999999999", by="cid")
        both = fast_client.lookup("2244,999999999", by="cid")
    assert [record.cid for record in both] == [2244]


def test_no_cookies_are_kept_or_sent_back(monkeypatch):
    """NCBI sets a session cookie; one client serves a whole server run, so sending
    it back tied every later request, of every user, to one session ID."""
    import httpx

    # With a proxy in the environment httpx routes https:// through it, ahead of
    # the transport swapped in below, and this test would call the real PubChem.
    for name in ("HTTPS_PROXY", "HTTP_PROXY", "ALL_PROXY"):
        monkeypatch.delenv(name, raising=False)
        monkeypatch.delenv(name.lower(), raising=False)

    from pubchem_finder.data.pug_rest import PubChemClient

    seen: list[str | None] = []

    def handler(request: httpx.Request) -> httpx.Response:
        seen.append(request.headers.get("cookie"))
        return httpx.Response(
            200,
            headers={"set-cookie": "ncbi_sid=ABC123; domain=.nih.gov; path=/"},
            json={"InformationList": {"Information": [{"CID": 2244, "Synonym": []}]}},
        )

    client = PubChemClient(min_interval=0)
    client._client._transport = httpx.MockTransport(handler)
    try:
        for _ in range(3):
            client._client.get(
                "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/synonyms/JSON"
            )
    finally:
        client.close()
    assert seen == [None, None, None]
    assert len(client._client.cookies.jar) == 0


@pytest.mark.parametrize(
    "error", [httpx.ConnectError, httpx.ReadError, httpx.RemoteProtocolError]
)
@pytest.mark.parametrize("method", ["GET", "POST"])
def test_transient_transport_failure_then_success(fast_client, error, method):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        route = router.route(method=method, path__regex=r"/compound/.*/property/.*")
        route.side_effect = [
            error("temporary connection failure"),
            httpx.Response(200, json=property_table(CAFFEINE_ROW)),
        ]
        records = (
            fast_client.lookup("caffeine")
            if method == "GET"
            else fast_client.lookup("CCO", by="smiles")
        )
        assert records[0].cid == 2519
        assert route.call_count == 2
        if method == "POST":
            assert (
                route.calls[0].request.content
                == route.calls[1].request.content
                == b"smiles=CCO"
            )


@pytest.mark.parametrize(
    "error", [httpx.ConnectError, httpx.ReadError, httpx.RemoteProtocolError]
)
def test_transient_transport_failure_exhausts_budget(fast_client, error):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        route = router.get(path__regex=r"/compound/name/x/property/.*")
        route.side_effect = error("still unavailable")
        with pytest.raises(PubChemError, match="Request to PubChem failed") as caught:
            fast_client.lookup("x")
        assert route.call_count == fast_client.max_retries
        assert isinstance(caught.value.__cause__, error)


@pytest.mark.parametrize(
    "error",
    [
        httpx.ReadTimeout,
        httpx.ConnectTimeout,
        httpx.LocalProtocolError,
        httpx.WriteError,
    ],
)
def test_nonretryable_transport_failures_remain_single_attempt(fast_client, error):
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        route = router.get(path__regex=r"/compound/name/x/property/.*")
        route.side_effect = error("not retryable")
        expected = (
            PubChemTimeout
            if issubclass(error, httpx.TimeoutException)
            else PubChemError
        )
        with pytest.raises(expected):
            fast_client.lookup("x")
        assert route.call_count == 1


@pytest.mark.parametrize("succeeds", [True, False])
def test_transport_and_http_retries_share_budget_and_backoff(
    fast_client, monkeypatch, succeeds
):
    sleeps = []
    monkeypatch.setattr("pubchem_finder.data.pug_rest.time.sleep", sleeps.append)
    with respx.mock(base_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug") as router:
        route = router.get(path__regex=r"/compound/name/x/property/.*")
        route.side_effect = [
            httpx.ConnectError("temporary failure"),
            httpx.Response(503),
            httpx.Response(200, json=property_table(CAFFEINE_ROW))
            if succeeds
            else httpx.ReadError("still unavailable"),
        ]
        if succeeds:
            assert fast_client.lookup("x")[0].cid == 2519
        else:
            with pytest.raises(PubChemError, match="still unavailable"):
                fast_client.lookup("x")
        assert route.call_count == fast_client.max_retries == 3
        assert sleeps == [0.5, 1.0]
