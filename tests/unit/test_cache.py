"""Tests for the on-disk PubChem response cache."""

import json
import logging
import math
import sqlite3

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


def test_expired_entries_are_removed_when_opened(tmp_path):
    clock = Clock()
    path = tmp_path / "cache.sqlite"
    ResponseCache(path, ttl_seconds=60, clock=clock).put("k", b"v")
    clock.now += 61
    reopened = ResponseCache(path, ttl_seconds=60, clock=clock)
    assert reopened.stats().entries == 0  # pruned on open, not just ignored


def test_size_limit_drops_the_oldest_first(tmp_path):
    import os

    clock = Clock()
    path = tmp_path / "cache.sqlite"
    bodies = {f"k{i}": os.urandom(4_000) for i in range(6)}  # incompressible
    cache = ResponseCache(path, max_bytes=30_000, clock=clock)
    for key, body in bodies.items():
        clock.now += 1
        cache.put(key, body)
    # Reopening trims to the cap, keeping the newest entries.
    trimmed = ResponseCache(path, max_bytes=30_000, clock=clock)
    stats = trimmed.stats()
    assert stats.max_bytes == 30_000
    assert trimmed.get("k0") is None  # oldest evicted
    assert trimmed.get("k5") == bodies["k5"]  # newest kept
    # An empty cache file already uses about 16 KB (schema, table and index
    # pages), so only a few 4 KB bodies fit under 30 KB.
    assert stats.entries <= 3
    assert stats.size_bytes <= 30_000


def test_maintenance_runs_while_the_cache_is_used(tmp_path):
    from pubchem_finder.data import cache as cache_mod

    clock = Clock()
    cache = ResponseCache(tmp_path / "cache.sqlite", ttl_seconds=60, clock=clock)
    cache.put("old", b"v")
    clock.now += 61  # "old" is now expired
    for i in range(cache_mod._MAINTAIN_EVERY):
        cache.put(f"k{i}", b"v")
    # The periodic sweep deleted the expired entry, not only hid it.
    assert cache.get("old") is None
    assert cache.stats().entries == cache_mod._MAINTAIN_EVERY


def test_cache_max_bytes_from_the_environment(monkeypatch):
    from pubchem_finder.config import cache_max_bytes
    from pubchem_finder.data.cache import DEFAULT_MAX_BYTES

    monkeypatch.delenv("PUBCHEM_FINDER_CACHE_MAX_MB", raising=False)
    assert cache_max_bytes() == DEFAULT_MAX_BYTES
    monkeypatch.setenv("PUBCHEM_FINDER_CACHE_MAX_MB", "10")
    assert cache_max_bytes() == 10_000_000
    monkeypatch.setenv("PUBCHEM_FINDER_CACHE_MAX_MB", "nonsense")
    assert cache_max_bytes() == DEFAULT_MAX_BYTES


def test_cache_max_bytes_inf_means_no_limit(monkeypatch):
    import math

    from pubchem_finder.config import cache_max_bytes

    # "inf" used to crash in round(float("inf") * 1_000_000); it now means no limit.
    for value in ("inf", "Infinity"):
        monkeypatch.setenv("PUBCHEM_FINDER_CACHE_MAX_MB", value)
        assert cache_max_bytes() == math.inf


def test_no_limit_keeps_every_entry(tmp_path):
    import math
    import os

    clock = Clock()
    cache = ResponseCache(tmp_path / "cache.sqlite", max_bytes=math.inf, clock=clock)
    for i in range(6):
        clock.now += 1
        cache.put(f"k{i}", os.urandom(4_000))  # would blow a small byte cap
    assert cache.stats().entries == 6  # nothing evicted when there is no limit


def test_the_file_shrinks_after_a_large_eviction(tmp_path, monkeypatch):
    import os

    from pubchem_finder.data import cache as cache_mod

    monkeypatch.setattr(cache_mod, "_VACUUM_MIN_FREE_BYTES", 50_000)
    clock = Clock()
    path = tmp_path / "cache.sqlite"
    # Fill past a small cap with incompressible bodies, then measure.
    big = ResponseCache(path, max_bytes=math.inf, clock=clock)
    for i in range(40):
        clock.now += 1
        big.put(f"k{i}", os.urandom(20_000))  # ~800 KB of bodies
    peak = path.stat().st_size
    # Reopen with a far smaller cap: the trim pass drops the oldest and the
    # freed pages are reclaimed, so the file on disk actually gets smaller.
    trimmed = ResponseCache(path, max_bytes=400_000, clock=clock)
    assert path.stat().st_size < peak
    assert trimmed.stats().size_bytes <= trimmed.max_bytes
    assert trimmed.get("k0") is None  # oldest gone
    assert trimmed.get("k39") is not None  # newest kept


def test_put_never_vacuums(tmp_path, monkeypatch):
    import os

    from pubchem_finder.data import cache as cache_mod

    monkeypatch.setattr(cache_mod, "_VACUUM_MIN_FREE_BYTES", 1)
    clock = Clock()
    cache = ResponseCache(tmp_path / "cache.sqlite", max_bytes=50_000, clock=clock)
    vacuums = []
    monkeypatch.setattr(cache, "_vacuum", lambda: vacuums.append(1))
    for i in range(cache_mod._MAINTAIN_EVERY * 2):
        clock.now += 1
        cache.put(f"k{i}", os.urandom(2_000))
    # The periodic pass during writes trimmed the cache but left VACUUM to the
    # next open, so no write paid for rewriting the whole file.
    assert cache.stats().entries < cache_mod._MAINTAIN_EVERY * 2
    assert vacuums == []


@pytest.mark.parametrize(
    "error", [sqlite3.OperationalError("locked"), OSError(28, "full")]
)
def test_a_failing_maintenance_pass_does_not_stop_the_cache(
    tmp_path, monkeypatch, caplog, error
):
    def broken(self, con):
        raise error

    monkeypatch.setattr(ResponseCache, "_maintain", broken)
    with caplog.at_level(logging.WARNING, logger="pubchem_finder.data.cache"):
        cache = ResponseCache(tmp_path / "cache.sqlite")
    assert "maintenance skipped" in caplog.text
    cache.put("k", b"v")
    assert cache.get("k") == b"v"


def test_a_failing_vacuum_does_not_stop_the_cache(tmp_path, monkeypatch):
    def broken(self):
        raise sqlite3.OperationalError("database or disk is full")

    monkeypatch.setattr(ResponseCache, "_maintain", lambda self, con: True)
    monkeypatch.setattr(ResponseCache, "_vacuum", broken)
    cache = ResponseCache(tmp_path / "cache.sqlite")
    cache.put("k", b"v")
    assert cache.get("k") == b"v"


def test_negative_cache_max_mb_falls_back_to_the_default(monkeypatch):
    from pubchem_finder.config import cache_max_bytes
    from pubchem_finder.data.cache import DEFAULT_MAX_BYTES

    for value in ("-5", "-inf"):
        monkeypatch.setenv("PUBCHEM_FINDER_CACHE_MAX_MB", value)
        assert cache_max_bytes() == DEFAULT_MAX_BYTES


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
