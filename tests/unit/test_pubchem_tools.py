"""Tests for the PubChem knowledge tools (client endpoints + service layer)."""

import os

import httpx
import pytest
import respx

from pubchem_finder import service
from pubchem_finder.core.exceptions import MoleculeValidationError
from pubchem_finder.data.pug_rest import (
    PROPERTIES,
    AnnotationNotFound,
    BadQuery,
    CompoundNotFound,
    PubChemClient,
    PubChemTimeout,
)
from tests import pubchem_fixtures as fx

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"


# --------------------------------------------------------------------------- #
# Remote structure searches
# --------------------------------------------------------------------------- #


def test_similarity_search_request_and_ranking(pubchem_knowledge_api):
    result = service.pubchem_similarity_search(ASPIRIN, threshold=85, max_records=10)
    request = pubchem_knowledge_api.calls.last.request
    assert request.method == "POST"
    assert "/compound/fastsimilarity_2d/smiles/property/" + ",".join(PROPERTIES) in str(
        request.url
    )
    assert request.url.params["Threshold"] == "85"
    assert request.url.params["MaxRecords"] == "200"  # the candidate cap, not 10
    assert b"smiles=" in request.content

    assert result.search == "similarity"
    assert result.threshold == 85
    assert result.truncated is False
    cids = [h.cid for h in result.hits]
    assert cids[0] == 2244  # identical to the query: ECFP4 similarity 1.0
    assert result.hits[0].ecfp4_similarity == 1.0
    assert cids[-1] == 99999  # unparseable SMILES: no score, sorted last
    assert result.hits[-1].ecfp4_similarity is None
    scores = [h.ecfp4_similarity for h in result.hits[:-1]]
    assert scores == sorted(scores, reverse=True)
    assert "881-bit" in result.note
    assert result.hits[0].pubchem_url.endswith("/2244")


def test_remote_scores_match_the_local_index(built_home, aspirin_smiles):
    """PubChem hits are re-scored with the index's default fingerprint, so the
    numbers are comparable with similarity_search."""
    from rdkit import Chem

    from pubchem_finder.models import CompoundRecord
    from tests.conftest import CHUNK_A, CHUNK_B

    local = {
        hit.cid: hit.similarity
        for hit in service.similarity_search(
            aspirin_smiles, threshold=0.01, top_k=50, home=built_home
        ).hits
    }
    records = [
        CompoundRecord(cid=cid, smiles=smi) for cid, smi, *_ in CHUNK_A + CHUNK_B
    ]
    remote = {
        hit.cid: hit.ecfp4_similarity
        for hit in service._rank(Chem.MolFromSmiles(aspirin_smiles), records)
    }
    assert len(local) > 3
    for cid, score in local.items():
        assert remote[cid] == pytest.approx(score, abs=1e-4)


def test_similarity_keeps_the_closest_candidates_not_the_first_listed(
    pubchem_knowledge_api,
):
    # PubChem lists aspirin (identical, score 1.0) after two less similar hits.
    result = service.pubchem_similarity_search(ASPIRIN, threshold=85, max_records=2)
    assert result.hits[0].cid == 2244
    assert result.hits[0].ecfp4_similarity == 1.0
    assert len(result.hits) == 2
    assert "Ranked 4 PubChem candidates" in result.note


def test_not_truncated_below_candidate_cap(pubchem_knowledge_api):
    result = service.pubchem_similarity_search(ASPIRIN, max_records=4)
    assert result.truncated is False
    assert "cap" not in result.note


def test_substructure_and_exact(pubchem_knowledge_api):
    sub = service.pubchem_substructure_search("c1ccccc1O", max_records=5)
    assert sub.search == "substructure"
    assert {h.cid for h in sub.hits} == {2244, 4133}
    exact = service.pubchem_exact_match(ASPIRIN, identity_type="same_connectivity")
    assert [h.cid for h in exact.hits] == [2244]
    assert pubchem_knowledge_api.calls.last.request.url.params["identity_type"] == (
        "same_connectivity"
    )
    assert "same_connectivity" in exact.note


def test_substructure_sends_label_options_for_stereo_and_isotopes(
    pubchem_knowledge_api,
):
    calls = pubchem_knowledge_api.calls
    stereo = service.pubchem_substructure_search(
        "C1CC(=O)NC(=O)[C@H]1N2C(=O)C3=CC=CC=C3C2=O"
    )
    params = calls.last.request.url.params
    assert params.get("Stereo") == "exact"
    assert "MatchIsotopes" not in params
    assert "matched as drawn" in stereo.note

    labelled = service.pubchem_substructure_search("[2H]C([2H])([2H])CO")
    params = calls.last.request.url.params
    assert params.get("MatchIsotopes") == "true"
    assert "Stereo" not in params
    assert "matched as drawn" in labelled.note

    plain = service.pubchem_substructure_search("c1ccccc1O")
    params = calls.last.request.url.params
    assert "Stereo" not in params
    assert "MatchIsotopes" not in params
    assert "matched as drawn" not in plain.note


def test_no_hits_is_an_empty_result(monkeypatch):
    monkeypatch.setattr("pubchem_finder.data.pug_rest.time.sleep", lambda s: None)
    with respx.mock() as router:
        router.post(url__regex=r".*fastsubstructure.*").respond(404, json=fx.NOT_FOUND)
        result = service.pubchem_substructure_search("C1CCCCC1")
    assert result.hits == []
    assert result.truncated is False


def test_invalid_query_rejected_before_any_request():
    with respx.mock() as router:
        with pytest.raises(MoleculeValidationError):
            service.pubchem_similarity_search("not smiles(")
        assert not router.calls


@pytest.mark.parametrize(
    ("call", "match"),
    [
        (lambda c: c.similarity_search(ASPIRIN, threshold=101), "threshold"),
        (lambda c: c.substructure_search(ASPIRIN, max_records=0), "max_records"),
        (lambda c: c.substructure_search(ASPIRIN, max_records=201), "max_records"),
        (lambda c: c.substructure_search("  "), "empty"),
        (lambda c: c.exact_match(ASPIRIN, identity_type="bogus"), "identity_type"),
        (lambda c: c.compound_json(0, "synonyms"), "positive"),
        (lambda c: c.view_data(0, "Toxicity"), "positive"),
        (lambda c: c.view_index(-1), "positive"),
    ],
)
def test_client_argument_validation(call, match):
    with PubChemClient(min_interval=0) as client, pytest.raises(BadQuery, match=match):
        call(client)


@pytest.mark.parametrize(
    ("response", "retries"),
    [
        (httpx.Response(504, text="Gateway Timeout"), True),
        (
            httpx.Response(504, json=fx.fault("PUGREST.Timeout", "Request timed out")),
            False,
        ),
        (
            httpx.Response(503, json=fx.fault("PUGREST.Timeout", "Request timed out")),
            False,
        ),
        (
            httpx.Response(500, json=fx.fault("PUGREST.Timeout", "Request timed out")),
            False,
        ),
    ],
)
def test_search_timeouts(response, retries, monkeypatch, fast_client):
    monkeypatch.setattr(service, "get_client", lambda home=None: fast_client)
    with respx.mock() as router:
        route = router.post(url__regex=r".*fastsubstructure.*").mock(
            return_value=response
        )
        with pytest.raises(PubChemTimeout):
            service.pubchem_substructure_search("c1ccccc1")
    assert route.call_count == (fast_client.max_retries if retries else 1)


def test_transport_timeout(monkeypatch):
    monkeypatch.setattr("pubchem_finder.data.pug_rest.time.sleep", lambda s: None)
    with respx.mock() as router:
        router.post(url__regex=r".*fastsimilarity.*").mock(
            side_effect=httpx.ReadTimeout("slow")
        )
        with pytest.raises(PubChemTimeout, match="in time"):
            service.pubchem_similarity_search(ASPIRIN)


def test_invalid_json_body(monkeypatch):
    monkeypatch.setattr("pubchem_finder.data.pug_rest.time.sleep", lambda s: None)
    with respx.mock() as router:
        router.get(url__regex=r".*synonyms.*").respond(200, text="<html>")
        with pytest.raises(service.PubChemError, match="invalid JSON"):
            service.pubchem_synonyms(2244)


# --------------------------------------------------------------------------- #
# Per-compound information
# --------------------------------------------------------------------------- #


def test_synonyms(pubchem_knowledge_api):
    result = service.pubchem_synonyms(2244, limit=3)
    assert result.synonyms == ["aspirin", "ACETYLSALICYLIC ACID", "50-78-2"]
    assert result.cas_numbers == ["50-78-2"]
    assert result.total == 6
    with pytest.raises(BadQuery):
        service.pubchem_synonyms(2244, limit=0)
    assert service.pubchem_synonyms(5).synonyms == []


@pytest.mark.parametrize("exists", [False, True])
def test_synonyms_distinguishes_no_names_from_no_compound(
    pubchem_knowledge_api, tmp_path, exists
):
    cid = 10
    pubchem_knowledge_api.get(f"{fx.REST}/compound/cid/{cid}/synonyms/JSON").respond(
        404, json=fx.NOT_FOUND
    )
    properties = pubchem_knowledge_api.get(
        url__regex=rf"{fx.REST}/compound/cid/{cid}/property/.*"
    ).respond(
        200 if exists else 404,
        json=fx.table(fx.row(cid, "Example", "C", "CH4", "16.04"))
        if exists
        else fx.NOT_FOUND,
    )
    if exists:
        found = service.pubchem_synonyms(cid, home=tmp_path)
        assert found.cid == cid
        assert found.synonyms == []
        assert found.cas_numbers == []
        assert found.total == 0
    else:
        with pytest.raises(CompoundNotFound):
            service.pubchem_synonyms(cid, home=tmp_path)
    assert properties.call_count == 1


def test_xrefs(pubchem_knowledge_api):
    result = service.pubchem_xrefs(2244, sample=1)
    assert result.counts == {"RegistryID": 3, "PubMedID": 2, "PatentID": 2}
    assert result.samples["RegistryID"] == ["50-78-2"]
    assert result.samples["PatentID"] == ["US-1234567-A"]
    assert result.pubmed_urls == ["https://pubmed.ncbi.nlm.nih.gov/123/"]
    assert result.unavailable == []
    assert result.note is None
    none = service.pubchem_xrefs(5)
    assert none.counts == {"RegistryID": 0, "PubMedID": 0, "PatentID": 0}
    with pytest.raises(BadQuery):
        service.pubchem_xrefs(2244, sample=0)


SLOW_PATENTS = [
    httpx.Response(503, json=fx.fault("PUGREST.Timeout", "Request timed out")),
    httpx.Response(504, text="Gateway Timeout"),
    httpx.ReadTimeout("slow"),
    httpx.Response(503, json=fx.fault("PUGREST.ServerBusy", "Too many requests")),
    # Not only timeouts: 2.2.1 lost the identifiers it already had on any of these.
    httpx.Response(500, json=fx.fault("PUGREST.ServerError", "Internal error")),
    httpx.Response(502, text="Bad Gateway"),
    httpx.RemoteProtocolError("Server disconnected"),
    httpx.ReadError("Connection reset"),
    httpx.Response(200, text='{"InformationList": {"Information": [{"CID": 2244, "Pat'),
    httpx.Response(200, json={"Fault": "not the shape we expect"}),
]


@pytest.mark.parametrize("answer", SLOW_PATENTS)
def test_xrefs_without_patents_when_pubchem_cannot_list_them(
    pubchem_knowledge_api, answer
):
    # Issue #90: PubChem timed out listing aspirin's patents (3.1 of its 3.6 MB of
    # cross-references), and the whole tool failed with it.
    route = pubchem_knowledge_api["xrefs_patents"]
    if isinstance(answer, Exception):
        route.mock(side_effect=answer)
    else:
        route.mock(return_value=answer)
    result = service.pubchem_xrefs(2244)
    assert result.counts == {"RegistryID": 3, "PubMedID": 2}
    assert "PatentID" not in result.samples
    assert result.unavailable == ["PatentID"]
    assert result.note is not None
    assert "patent" in result.note
    assert "The other identifiers are complete." in result.note


@pytest.mark.parametrize(
    ("answer", "says"),
    [
        (httpx.Response(504, text="Gateway Timeout"), "stops after 30 seconds"),
        (
            httpx.Response(503, json=fx.fault("PUGREST.ServerBusy", "Too many")),
            "too busy",
        ),
        (
            httpx.Response(502, text="Bad Gateway"),
            "too busy",
        ),
    ],
)
def test_xrefs_note_says_why_patents_are_missing(pubchem_knowledge_api, answer, says):
    pubchem_knowledge_api["xrefs_patents"].mock(return_value=answer)
    assert says in service.pubchem_xrefs(2244).note


def test_xrefs_still_fail_on_a_request_pubchem_rejects(pubchem_knowledge_api):
    pubchem_knowledge_api["xrefs_patents"].mock(
        return_value=httpx.Response(400, json=fx.fault("PUGREST.BadRequest", "Bad"))
    )
    with pytest.raises(BadQuery):
        service.pubchem_xrefs(2244)


def test_xrefs_fail_when_pubchem_cannot_list_the_identifiers(pubchem_knowledge_api):
    pubchem_knowledge_api["xrefs_ids"].mock(
        return_value=httpx.Response(504, text="Gateway Timeout")
    )
    with pytest.raises(PubChemTimeout, match="PubChem timed out"):
        service.pubchem_xrefs(2244)
    assert pubchem_knowledge_api["xrefs_patents"].call_count == 0


def test_description(pubchem_knowledge_api):
    result = service.pubchem_description(2244)
    assert result.title == "Aspirin"
    assert result.descriptions[0].source == "ChEBI"
    assert len(result.descriptions[1].text) <= 1500


def test_bioactivity(pubchem_knowledge_api):
    result = service.pubchem_bioactivity(2244)
    assert result.tested is True
    assert result.n_assays == 6
    assert result.outcomes == {"Active": 4, "Inactive": 1, "Inconclusive": 1}
    assert result.top_targets[0].target_accession == "P23219"
    untested = service.pubchem_bioactivity(5)
    assert untested.tested is False
    assert untested.outcomes == {}


def test_a_cid_pubchem_does_not_have_is_not_found_rather_than_empty(
    pubchem_knowledge_api,
):
    """PubChem answers "no assay data" and "no such compound" with the same 404, and
    a property request for a missing CID with 200 and a row holding only the CID. An
    assistant was told "not tested" and "no references" about compounds that do not
    exist."""
    with pytest.raises(CompoundNotFound):
        service.pubchem_bioactivity(fx.MISSING_CID)
    with pytest.raises(CompoundNotFound):
        service.pubchem_xrefs(fx.MISSING_CID)
    with pytest.raises(CompoundNotFound, match="cid='8'"):
        service.lookup(str(fx.MISSING_CID), by="cid")
    assert service.pubchem_xrefs(5).counts["PubMedID"] == 0  # real, just unlinked


def test_annotations(pubchem_knowledge_api):
    result = service.pubchem_annotations(2244, "GHS Classification")
    request = pubchem_knowledge_api.calls.last.request
    assert request.url.params["heading"] == "GHS Classification"
    assert result.title == "Aspirin"
    assert result.n_total == 5
    assert result.truncated is False
    assert result.sources == ["European Chemicals Agency (ECHA)", "Some Depositor"]
    assert any(a.text == "Irritant" for a in result.annotations)

    trimmed = service.pubchem_annotations(2244, "GHS Classification", max_chars=500)
    assert trimmed.n_total == 5
    assert trimmed.truncated is True
    assert 1 <= len(trimmed.annotations) < 5

    numbers = service.pubchem_annotations(2244, "Experimental Properties")
    assert numbers.annotations[0].text == "135 °C"


def test_annotations_missing_section_lists_available(pubchem_knowledge_api):
    with pytest.raises(AnnotationNotFound, match="no 'Toxicity' section") as info:
        service.pubchem_annotations(2244, "Toxicity")
    assert "GHS Classification" in info.value.available
    assert "Safety and Hazards" in str(info.value)


def test_annotations_unknown_compound(pubchem_knowledge_api):
    with pytest.raises(CompoundNotFound, match="CID 7"):
        service.pubchem_annotations(7, "Toxicity")


def test_annotations_budget_validation():
    with pytest.raises(BadQuery):
        service.pubchem_annotations(2244, "Toxicity", max_chars=100)


@pytest.mark.parametrize(
    ("fn", "payload"),
    [
        (lambda: service.pubchem_synonyms(2244), {"x": 1}),
        (lambda: service.pubchem_xrefs(2244), {"x": 1}),
        (lambda: service.pubchem_description(2244), {"x": 1}),
        (lambda: service.pubchem_bioactivity(2244), {"x": 1}),
        (lambda: service.pubchem_annotations(2244, "Toxicity"), {"x": 1}),
    ],
)
def test_unexpected_payloads_become_pubchem_errors(fn, payload, monkeypatch):
    monkeypatch.setattr("pubchem_finder.data.pug_rest.time.sleep", lambda s: None)
    with respx.mock() as router:
        router.route().respond(200, json=payload)
        with pytest.raises(service.PubChemError, match="Unexpected"):
            fn()


# --------------------------------------------------------------------------- #
# Cache wiring in the shared client
# --------------------------------------------------------------------------- #


def test_shared_client_uses_cache_when_enabled(tmp_path, monkeypatch):
    monkeypatch.setenv("PUBCHEM_FINDER_HOME", str(tmp_path))
    monkeypatch.setenv("PUBCHEM_FINDER_CACHE", "1")
    monkeypatch.setattr(service, "_clients", {})
    client = service.get_client()
    assert client.cache is not None
    assert client.cache.path == tmp_path / "cache" / "pubchem-http.sqlite"
    client.cache.put("k", b"{}")
    stats = service.cache_stats(tmp_path)
    assert stats is not None
    assert stats.entries == 1
    assert service.cache_clear(tmp_path) == 1
    monkeypatch.setattr(service, "_clients", {})


def test_shared_client_without_cache(monkeypatch, tmp_path):
    monkeypatch.setattr(service, "_clients", {})
    assert service.get_client().cache is None  # PUBCHEM_FINDER_CACHE=0 in tests
    assert service.cache_stats(tmp_path / "none") is None
    assert service.cache_clear(tmp_path / "none") == 0
    monkeypatch.setattr(service, "_clients", {})


def test_unwritable_cache_falls_back(monkeypatch, tmp_path):
    blocker = tmp_path / "file"
    blocker.write_text("not a directory")
    monkeypatch.setenv("PUBCHEM_FINDER_HOME", str(blocker))
    monkeypatch.setenv("PUBCHEM_FINDER_CACHE", "1")
    monkeypatch.setattr(service, "_clients", {})
    assert service.get_client().cache is None
    monkeypatch.setattr(service, "_clients", {})


# --------------------------------------------------------------------------- #
# Live checks (PUBCHEM_LIVE=1)
# --------------------------------------------------------------------------- #

live = pytest.mark.skipif(
    not os.environ.get("PUBCHEM_LIVE"), reason="set PUBCHEM_LIVE=1"
)


@pytest.mark.live
@live
def test_live_structure_searches():
    with PubChemClient() as client:
        similar = client.similarity_search(ASPIRIN, threshold=95, max_records=10)
        exact = client.exact_match(ASPIRIN)
        sub = client.substructure_search("CC(=O)Oc1ccccc1C(=O)O", max_records=5)
    assert 2244 in [r.cid for r in similar]
    assert [r.cid for r in exact][:1] == [2244]
    assert sub


@pytest.mark.live
@live
def test_live_labelled_substructure_hits_match_isotopes():
    d5 = "[2H]C([2H])([2H])C([2H])([2H])OC1=CC=CC=C1C(=O)O"
    result = service.pubchem_substructure_search(d5, max_records=10)
    query = service.parse_smiles(d5)
    assert result.hits
    for hit in result.hits:
        assert hit.smiles, f"CID {hit.cid} has no isomeric SMILES"
        assert service.parse_smiles(hit.smiles).HasSubstructMatch(query), hit.cid


@pytest.mark.live
@live
def test_live_compound_information(monkeypatch):
    monkeypatch.setattr(
        service, "_clients", {service.resolve_home(None): PubChemClient()}
    )
    assert "50-78-2" in service.pubchem_synonyms(2244).cas_numbers
    assert service.pubchem_xrefs(2244).counts["PubMedID"] > 0
    assert service.pubchem_description(2244).title == "Aspirin"
    bio = service.pubchem_bioactivity(2244)
    assert bio.tested
    assert bio.n_assays > 0
    ghs = service.pubchem_annotations(2244, "GHS Classification")
    assert ghs.annotations
    assert ghs.sources
    monkeypatch.setattr(service, "_clients", {})
