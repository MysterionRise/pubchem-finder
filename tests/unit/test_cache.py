"""Tests for the on-disk PubChem response cache."""

import json

import httpx
import pytest
import respx

from pubchem_finder import service
from pubchem_finder.data import parsers
from pubchem_finder.data.cache import ResponseCache
from pubchem_finder.data.pug_rest import CompoundNotFound, PubChemClient, PubChemError
from tests import pubchem_fixtures as fx


class Clock:
    def __init__(self):
        self.now = 1_000_000.0

    def __call__(self):
        return self.now


def test_put_get_and_ttl(tmp_path):
    clock = Clock()
    cache = ResponseCache(tmp_path / "c" / "cache.sqlite", ttl_seconds=60, clock=clock)
    cache.put("k", b'{"a": 1}')
    assert cache.get("k") == b'{"a": 1}'
    assert cache.get("missing") is None
    clock.now += 61
    assert cache.get("k") is None  # expired
    cache.put("k", b"new")
    assert cache.get("k") == b"new"


def test_key_is_stable_and_order_independent():
    a = ResponseCache.key("get", "https://x", {"b": 2, "a": 1}, None)
    b = ResponseCache.key("GET", "https://x", {"a": 1, "b": 2}, {})
    assert a == b
    assert a != ResponseCache.key("POST", "https://x", {"a": 1, "b": 2}, None)
    assert a != ResponseCache.key("GET", "https://x", {"a": 1, "b": 3}, None)


def test_stats_and_clear(tmp_path):
    cache = ResponseCache(tmp_path / "cache.sqlite")
    cache.put("a", b"x" * 1000)
    cache.put("b", b"y")
    stats = cache.stats()
    assert stats.entries == 2
    assert stats.size_bytes > 0
    assert cache.clear() == 2
    assert cache.stats().entries == 0


def test_shared_between_instances(tmp_path):
    ResponseCache(tmp_path / "cache.sqlite").put("k", b"v")
    assert ResponseCache(tmp_path / "cache.sqlite").get("k") == b"v"


@pytest.fixture
def cached_client(tmp_path, monkeypatch):
    monkeypatch.setattr("pubchem_finder.data.pug_rest.time.sleep", lambda s: None)
    with PubChemClient(
        min_interval=0, cache=ResponseCache(tmp_path / "cache.sqlite")
    ) as c:
        yield c


def test_client_serves_repeats_from_cache(cached_client):
    with respx.mock() as router:
        route = router.get(fx.REST + "/compound/cid/2244/synonyms/JSON").respond(
            200, json=fx.SYNONYMS
        )
        first = cached_client.compound_json(2244, "synonyms")
        second = cached_client.compound_json(2244, "synonyms")
    assert first == second == fx.SYNONYMS
    assert route.call_count == 1


def test_post_body_is_part_of_the_key(cached_client):
    url = fx.REST + "/compound/fastidentity/smiles/property/X/JSON"
    with respx.mock() as router:
        route = router.post(url__regex=r".*fastidentity.*").respond(
            200, json=fx.table(fx.ASPIRIN)
        )
        cached_client.request("POST", url, data={"smiles": "CCO"})
        cached_client.request("POST", url, data={"smiles": "CCO"})
        cached_client.request("POST", url, data={"smiles": "CCN"})
    assert route.call_count == 2


def test_errors_are_not_cached(cached_client):
    with respx.mock() as router:
        route = router.get(fx.REST + "/compound/cid/2244/synonyms/JSON")
        route.side_effect = [
            httpx.Response(404, json=fx.NOT_FOUND),
            httpx.Response(200, json=fx.SYNONYMS),
        ]
        with pytest.raises(CompoundNotFound):
            cached_client.compound_json(2244, "synonyms")
        assert cached_client.compound_json(2244, "synonyms") == fx.SYNONYMS
    assert route.call_count == 2


# --- A damaged or unwritable cache falls back to the network ------------------

SYN_URL = fx.REST + "/compound/cid/2244/synonyms/JSON"


def test_cache_failures_fall_back_to_network(cached_client, monkeypatch):
    import sqlite3

    def broken(*args):
        raise sqlite3.OperationalError("database is locked")

    monkeypatch.setattr(cached_client.cache, "get", broken)
    monkeypatch.setattr(cached_client.cache, "put", broken)
    with respx.mock() as router:
        route = router.get(SYN_URL).respond(200, json=fx.SYNONYMS)
        assert cached_client.compound_json(2244, "synonyms") == fx.SYNONYMS
        assert cached_client.compound_json(2244, "synonyms") == fx.SYNONYMS
    assert route.call_count == 2


def test_corrupt_cache_entry_is_refetched(cached_client):
    import sqlite3
    import zlib

    with respx.mock() as router:
        route = router.get(SYN_URL).respond(200, json=fx.SYNONYMS)
        cached_client.compound_json(2244, "synonyms")
        with sqlite3.connect(cached_client.cache.path) as con:
            con.execute("UPDATE responses SET body = ?", (zlib.compress(b"\xffjunk"),))
        assert cached_client.compound_json(2244, "synonyms") == fx.SYNONYMS
        assert cached_client.compound_json(2244, "synonyms") == fx.SYNONYMS
    assert route.call_count == 2  # refetched once, then served from the cache again


def test_damaged_cache_file_falls_back_to_network(cached_client):
    cached_client.cache.path.write_bytes(b"this is not a database" * 100)
    with respx.mock() as router:
        router.get(SYN_URL).respond(200, json=fx.SYNONYMS)
        assert cached_client.compound_json(2244, "synonyms") == fx.SYNONYMS


def test_only_json_objects_are_cached(cached_client):
    with respx.mock() as router:
        route = router.get(SYN_URL).respond(200, json=[])
        assert cached_client.request("GET", SYN_URL) == []
        assert cached_client.request("GET", SYN_URL) == []
    assert route.call_count == 2


def test_unreadable_200_is_not_cached(cached_client):
    # A 200 the client cannot read must not be stored: the next call asks PubChem again.
    with respx.mock() as router:
        route = router.get(url__regex=r".*compound/name/caffeine/property/.*")
        route.side_effect = [
            httpx.Response(200, json={"status": "maintenance"}),
            httpx.Response(200, json=fx.table(fx.ASPIRIN)),
        ]
        with pytest.raises(PubChemError):
            cached_client.lookup("caffeine")
        assert cached_client.lookup("caffeine")[0].cid == 2244
    assert route.call_count == 2


def test_unreadable_description_is_not_cached_through_the_service(
    cached_client, monkeypatch
):
    monkeypatch.setattr(service, "get_client", lambda home=None: cached_client)
    with respx.mock() as router:
        route = router.get(fx.REST + "/compound/cid/2244/description/JSON")
        route.side_effect = [
            httpx.Response(200, json={"status": "maintenance"}),
            httpx.Response(200, json=fx.DESCRIPTION),
        ]
        with pytest.raises(PubChemError, match="Unexpected description response"):
            service.pubchem_description(2244)
        assert service.pubchem_description(2244).title == "Aspirin"
    assert route.call_count == 2


def test_cached_body_that_fails_check_is_refetched_and_replaced(cached_client):
    url = cached_client.base_url + "/compound/cid/2244/description/JSON"
    key = ResponseCache.key("GET", url, None, None)
    cached_client.cache.put(key, json.dumps({"status": "maintenance"}).encode())
    with respx.mock() as router:
        route = router.get(url).respond(200, json=fx.DESCRIPTION)
        payload = cached_client.compound_json(
            2244, "description", check=parsers.parse_descriptions
        )
    assert route.call_count == 1
    assert parsers.parse_descriptions(payload)[0] == "Aspirin"
    assert json.loads(cached_client.cache.get(key)) == fx.DESCRIPTION
