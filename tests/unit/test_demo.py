"""The built-in demo index of FDA-approved drugs."""

import threading

import pytest
from typer.testing import CliRunner

from pubchem_finder import hints, service
from pubchem_finder.cli import app
from pubchem_finder.core.exceptions import IndexBuildError, PubChemFinderError
from pubchem_finder.index import builder, demo
from pubchem_finder.index.layout import IndexPaths

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
runner = CliRunner()


@pytest.fixture(scope="module")
def demo_built(tmp_path_factory):
    """A data directory whose demo index is built (and nothing else)."""
    home = tmp_path_factory.mktemp("demo")
    demo.ensure_built(home)
    return home


def test_demo_index_holds_the_shipped_set_with_substructure_search(demo_built):
    manifest = demo.manifest(demo_built)
    assert manifest is not None
    assert manifest.n_compounds == demo.provenance()["n_compounds"]
    assert manifest.substructure is not None
    assert manifest.substructure.n_compounds == manifest.n_compounds
    assert demo.demo_home(demo_built).parent == demo_built / "demo"
    assert not IndexPaths(demo_built).manifest.exists()  # the main index is untouched


def test_demo_index_searches_like_any_index(demo_built):
    home = demo.demo_home(demo_built)
    found = service.similarity_search(ASPIRIN, threshold=0.4, home=home)
    assert found.hits[0].cid == 2244
    assert found.hits[0].iupac_name == "2-acetyloxybenzoic acid"
    indoles = service.substructure_search("c1ccc2[nH]ccc2c1", home=home, max_hits=5)
    assert len(indoles.hits) == 5


def test_built_demo_index_is_reused(demo_built, monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError("rebuilt")

    monkeypatch.setattr(demo, "_build", fail)
    assert demo.ensure_built(demo_built) == demo.demo_home(demo_built)


def test_key_changes_with_rdkit(monkeypatch):
    import rdkit

    before = demo.key()
    monkeypatch.setattr(rdkit, "__version__", "2000.01.1")
    assert demo.key() != before


def test_threads_build_it_once(tmp_path, monkeypatch):
    calls = []
    real = demo._build

    def counting(home, on_event):
        calls.append(home)
        real(home, on_event)

    monkeypatch.setattr(demo, "_build", counting)
    results = []
    threads = [
        threading.Thread(target=lambda: results.append(demo.ensure_built(tmp_path)))
        for _ in range(4)
    ]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert len(calls) == 1
    assert set(results) == {demo.demo_home(tmp_path)}


def test_losing_a_race_with_another_process_uses_its_index(tmp_path, monkeypatch):
    import os
    import shutil

    real_rename = os.rename

    def other_process_first(src, dst):
        shutil.copytree(src, dst)  # the other process's finished index
        real_rename(src, dst)  # now fails: the target exists

    monkeypatch.setattr(os, "rename", other_process_first)
    home = demo.ensure_built(tmp_path)
    assert IndexPaths(home).load_manifest() is not None
    assert [p.name for p in (tmp_path / "demo").iterdir()] == [home.name]


def test_a_finished_index_from_another_process_is_not_deleted(tmp_path, monkeypatch):
    """The losing build used to remove the index that won the race: the winner's
    index is complete, so it is kept and used, and only a half-moved one is cleared.

    The sibling test above installs the competitor while `os.rename` runs, which
    closes the window this covers: the competitor here finishes first, before the
    losing build looks at the target at all.
    """
    import shutil

    real = demo._build
    target = demo.demo_home(tmp_path)
    sentinel = target / "built-by-the-winner"

    def build_then_lose(home, on_event):
        real(home, on_event)
        shutil.copytree(home, target)  # the other process finished first
        sentinel.write_text("winner")

    monkeypatch.setattr(demo, "_build", build_then_lose)
    assert demo.ensure_built(tmp_path) == target
    assert sentinel.exists(), "the winner's index was replaced"
    assert sentinel.read_text() == "winner"
    assert IndexPaths(target).load_manifest() is not None
    assert [p.name for p in (tmp_path / "demo").iterdir()] == [target.name]


def test_a_half_moved_index_is_cleared_before_the_rename(tmp_path, monkeypatch):
    """What the removal is for: a build stopped while moving in leaves a directory
    with no manifest, which no reader can use and the next build replaces."""
    import shutil

    real = demo._build
    target = demo.demo_home(tmp_path)

    def build_over_a_stopped_move(home, on_event):
        real(home, on_event)
        shutil.copytree(home, target)
        IndexPaths(target).manifest.unlink()  # stopped before the manifest landed

    monkeypatch.setattr(demo, "_build", build_over_a_stopped_move)
    assert demo.ensure_built(tmp_path) == target
    assert IndexPaths(target).load_manifest() is not None
    assert [p.name for p in (tmp_path / "demo").iterdir()] == [target.name]


def test_failed_build_leaves_nothing_behind(tmp_path, monkeypatch):
    def broken(*args, **kwargs):
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(demo, "write_chunk", broken)
    with pytest.raises(IndexBuildError, match="No space left"):
        demo.ensure_built(tmp_path)
    assert list((tmp_path / "demo").iterdir()) == []


def test_an_uncreatable_data_directory_is_reported(tmp_path):
    blocker = tmp_path / "blocker"
    blocker.write_text("a file where the data directory should be")
    with pytest.raises(PubChemFinderError, match="cannot create the data directory"):
        demo.ensure_built(blocker / "home")


def test_explicit_home_does_not_blame_the_env_var(tmp_path, monkeypatch):
    # The directory came from an explicit path, so the error must not name
    # PUBCHEM_FINDER_HOME just because it happens to be set elsewhere.
    monkeypatch.setenv("PUBCHEM_FINDER_HOME", str(tmp_path / "elsewhere"))
    blocker = tmp_path / "blocker"
    blocker.write_text("a file where the data directory should be")
    with pytest.raises(PubChemFinderError) as excinfo:
        demo.ensure_built(blocker / "home")
    assert "PUBCHEM_FINDER_HOME" not in str(excinfo.value)


def test_half_moved_index_is_replaced(tmp_path):
    target = demo.demo_home(tmp_path)
    (target / "chunks").mkdir(parents=True)  # no manifest: not a finished index
    assert demo.ensure_built(tmp_path) == target
    assert demo.manifest(tmp_path) is not None


def test_build_keeps_stdout_clean(tmp_path, capfd, monkeypatch):
    """Over stdio, stdout is the MCP transport."""
    real = builder.finalize

    def noisy(*args, **kwargs):
        print("FPSim2 says hello")
        return real(*args, **kwargs)

    monkeypatch.setattr(demo, "finalize", noisy)
    demo.ensure_built(tmp_path)
    out, err = capfd.readouterr()
    assert out == ""
    assert "FPSim2 says hello" in err


def test_tsv_reader_skips_unparsable_rows():
    text = (
        "cid\tsmiles\tinchikey\tiupac_name\tmolecular_formula\tmolecular_weight\n"
        "702\tCCO\t\t\t\t\n"
        "1\tC(C)(C)(C)(C)C\t\t\t\t1.0\n"
    )
    reader = demo.TsvReader(text)
    records = list(reader)
    assert [(r.cid, r.molecular_weight, r.iupac_name) for r in records] == [
        (702, None, None)
    ]
    assert (reader.n_ok, reader.n_failed) == (1, 1)


def test_cli_builds_the_demo_index(tmp_path):
    result = runner.invoke(app, ["index", "build", "--demo", "--home", str(tmp_path)])
    assert result.exit_code == 0, result.output
    n = demo.provenance()["n_compounds"]
    assert f"Demo index ready: {n:,} FDA-approved drugs" in result.output
    assert demo.manifest(tmp_path) is not None


@pytest.mark.parametrize("extra", [["--limit", "1"], ["--with-substructure"]])
def test_cli_demo_is_exclusive(tmp_path, extra):
    result = runner.invoke(
        app, ["index", "build", "--demo", *extra, "--home", str(tmp_path)]
    )
    assert result.exit_code == 2
    assert "--demo" in result.output


def test_cli_reports_a_failed_demo_build(tmp_path, monkeypatch):
    def broken(*args, **kwargs):
        raise OSError(13, "Permission denied")

    monkeypatch.setattr(demo, "write_chunk", broken)
    result = runner.invoke(app, ["index", "build", "--demo", "--home", str(tmp_path)])
    assert result.exit_code == 1
    assert "Permission denied" in result.output


def test_demo_switch(monkeypatch):
    from pubchem_finder.config import demo_enabled

    monkeypatch.delenv("PUBCHEM_FINDER_DEMO")
    assert demo_enabled()
    for off in ("0", "false", "OFF", " no "):
        monkeypatch.setenv("PUBCHEM_FINDER_DEMO", off)
        assert not demo_enabled()


# --- Searches fall back to the demo index ------------------------------------


@pytest.fixture
def demo_on(monkeypatch):
    monkeypatch.setenv("PUBCHEM_FINDER_DEMO", "1")


def test_similarity_search_without_an_index_searches_the_demo_set(demo_built, demo_on):
    found = service.similarity_search(ASPIRIN, threshold=0.4, home=demo_built)
    n = demo.provenance()["n_compounds"]
    assert found.search_scope == "demo"
    assert found.note is not None
    assert len(found.note) <= 120
    assert "`" not in found.note
    assert found.hint is not None
    assert found.n_indexed == n
    assert found.hits[0].cid == 2244
    assert f"demo set of {n:,} FDA-approved drugs, not PubChem" in found.note
    assert "index build --limit 1 --with-substructure" in found.hint
    assert "pubchem_similarity_search" in found.hint
    # Through the search itself, not by formatting the hint in the test: the
    # command is one that runs from any terminal, for the search that ran.
    assert f"`{hints.command('pubchem similarity SMILES')}`" in found.hint
    assert "`pubchem-finder pubchem" not in found.hint.replace(
        hints.command("pubchem similarity SMILES"), ""
    )
    # Spelled out: the two lines above build their text with the function under
    # test, and passed when it printed a command only an installed copy can run.
    assert "(`uvx --python 3.14 pubchem-finder==" in found.hint


def _demo_similarities(smiles):
    """ECFP4 Tanimoto of ``smiles`` to every drug of the demo set, by brute force."""
    import csv
    import io

    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    morgan = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    query = morgan.GetFingerprint(Chem.MolFromSmiles(smiles))
    best: dict[str, float] = {}
    rows = csv.DictReader(io.StringIO(demo.data().decode("utf-8")), delimiter="\t")
    for row in rows:
        mol = Chem.MolFromSmiles(row["smiles"])
        score = DataStructs.TanimotoSimilarity(query, morgan.GetFingerprint(mol))
        best[row["cid"]] = max(score, best.get(row["cid"], 0.0))
    return best


def test_similarity_search_says_when_more_compounds_reach_the_threshold(
    demo_built, demo_on
):
    """Issue #191: a list cut at top_k looked like the whole answer, so models
    reported "17 hits in 4 series" where 44 hits in 17 series reach the threshold."""
    scores = _demo_similarities(ASPIRIN)
    cut = service.similarity_search(
        ASPIRIN, threshold=0.1, top_k=3, home=demo_built, group_by_scaffold=True
    )
    assert len(cut.hits) == 3 < sum(score >= 0.1 for score in scores.values())
    assert cut.truncated is True
    assert "than the 3 returned" in cut.note
    assert "demo set" in cut.note  # the demo caveat stays, as the first sentence
    assert sum(len(group.cids) for group in cut.scaffolds) == 3

    # A threshold no ratio of bit counts equals, so both sides cut at the same place.
    whole = service.similarity_search(
        ASPIRIN, threshold=0.2999, top_k=1000, home=demo_built
    )
    expected = sum(score >= 0.2999 for score in scores.values())
    assert 3 < expected < 1000
    assert len(whole.hits) == expected
    assert whole.truncated is False
    assert "returned" not in whole.note

    exact = service.similarity_search(
        ASPIRIN, threshold=0.2999, top_k=expected, home=demo_built
    )
    assert len(exact.hits) == expected  # exactly top_k hits exist: nothing was cut
    assert exact.truncated is False
    one_short = service.similarity_search(
        ASPIRIN, threshold=0.2999, top_k=expected - 1, home=demo_built
    )
    assert one_short.truncated is True
    assert "Ask for more (up to 1000)" in one_short.note

    # At the longest list there is no more to ask for: the note says what helps.
    assert sum(score >= 0.05 for score in scores.values()) > 1000
    longest = service.similarity_search(
        ASPIRIN, threshold=0.05, top_k=1000, home=demo_built
    )
    assert longest.truncated is True
    assert "than the 1000 returned" in longest.note
    assert "Ask for more" not in longest.note
    assert "raise the threshold" in longest.note


def test_substructure_search_without_an_index_searches_the_demo_set(
    demo_built, demo_on
):
    found = service.substructure_search("c1ccc2[nH]ccc2c1", home=demo_built)
    assert found.search_scope == "demo"
    assert found.note is not None
    assert len(found.note) <= 120
    assert "`" not in found.note
    assert found.hint is not None
    assert found.hits
    assert f"`{hints.command('pubchem substructure SMILES')}`" in found.hint
    assert "pubchem similarity SMILES" not in found.hint


def test_status_says_searches_use_the_demo_set(demo_built, demo_on):
    status = service.index_status(demo_built)
    n = demo.provenance()["n_compounds"]
    assert (status.state, status.search_scope, status.demo_compounds) == (
        "not_built",
        "demo",
        n,
    )
    assert f"demo set of {n:,} FDA-approved drugs" in status.hint


def test_status_with_the_demo_off(tmp_path):
    status = service.index_status(tmp_path)
    assert (status.search_scope, status.demo_compounds) == ("none", 0)
    assert "demo set" not in status.hint


def test_a_built_index_takes_over_without_a_restart(tmp_path, sample_sdfs, demo_on):
    from pubchem_finder.index.builder import SdfSource, build_chunks, finalize
    from pubchem_finder.index.layout import chunk_name

    before = service.similarity_search(ASPIRIN, threshold=0.4, home=tmp_path)
    assert before.search_scope == "demo"
    paths = IndexPaths(tmp_path)
    build_chunks(paths, [SdfSource(chunk_name(p), local_path=p) for p in sample_sdfs])
    finalize(paths)
    after = service.similarity_search(ASPIRIN, threshold=0.4, home=tmp_path)
    assert (after.search_scope, after.note, after.hint) == ("index", None, None)
    assert after.n_indexed == 11
    assert service.index_status(tmp_path).search_scope == "index"


def test_no_demo_fallback_for_substructure_on_an_index_without_it(built_home, demo_on):
    from pubchem_finder.core.exceptions import IndexNotBuilt

    with pytest.raises(IndexNotBuilt, match="no substructure search"):
        service.substructure_search("c1ccccc1", home=built_home)


def test_with_the_demo_off_searches_say_how_to_build_an_index(tmp_path):
    from pubchem_finder.core.exceptions import IndexNotBuilt

    with pytest.raises(IndexNotBuilt, match="index build --limit 1"):
        service.similarity_search(ASPIRIN, home=tmp_path)
    assert not (tmp_path / "demo").exists()


@pytest.mark.anyio
async def test_mcp_search_reports_the_demo_scope(demo_built, demo_on, monkeypatch):
    from mcp.client.client import Client

    from pubchem_finder.mcp_server import mcp

    monkeypatch.setenv("PUBCHEM_FINDER_HOME", str(demo_built))
    async with Client(mcp) as client:
        status = await client.call_tool("index_status", {})
        result = await client.call_tool(
            "similarity_search", {"smiles": ASPIRIN, "threshold": 0.4}
        )
    assert status.structured_content["search_scope"] == "demo"
    assert result.is_error is False
    assert result.structured_content["search_scope"] == "demo"
    assert result.structured_content["hits"][0]["cid"] == 2244
    assert "FDA-approved drugs" in result.structured_content["note"]
    assert len(result.structured_content["note"]) <= 120
    assert result.structured_content["truncated"] is False
    assert "index build" in result.structured_content["hint"]


def _demo_smiles(cid):
    import csv
    import io

    rows = csv.DictReader(io.StringIO(demo.data().decode()), delimiter="\t")
    return next(row["smiles"] for row in rows if int(row["cid"]) == cid)


@pytest.mark.anyio
async def test_find_analogues_asks_for_a_result_that_fits_what_the_tool_declares(
    demo_built, demo_on, monkeypatch
):
    """Peptide-sized hits take about 2,000 characters each with their names and
    scaffolds. At top_k=100 the prompt's own call returned 137,000 characters for
    oxytocin at 0.2, past the 100,000 similarity_search declares, and at 50 the
    largest peptides of the demo set still passed it."""
    from mcp.client.client import Client

    from pubchem_finder import mcp_server

    largest = _demo_smiles(156588324)  # C225H348N48O68, the worst of 1,932 queries
    limit = mcp_server.LARGE_RESULTS["anthropic/maxResultSizeChars"]
    monkeypatch.setenv("PUBCHEM_FINDER_HOME", str(demo_built))
    asked = {"smiles": largest, "threshold": 0.2, "group_by_scaffold": True}
    async with Client(mcp_server.mcp) as client:
        result = await client.call_tool(
            "similarity_search", {**asked, "top_k": mcp_server.ANALOGUES}
        )
        more = await client.call_tool(
            "similarity_search", {**asked, "top_k": mcp_server.ANALOGUES + 10}
        )
    assert result.is_error is False
    assert len(result.structured_content["hits"]) == mcp_server.ANALOGUES
    assert result.structured_content["truncated"] is True
    assert sum(len(block.text) for block in result.content) < limit
    # The query is a fair test: ten more of its hits do not fit.
    assert sum(len(block.text) for block in more.content) > limit


def test_batch_search_says_which_lists_were_cut_and_what_helps(
    tmp_path, demo_built, demo_on
):
    """Issue #191 for a file of queries. The note names the inputs, and at the
    longest list it does not say to ask for more."""
    queries = tmp_path / "queries.smi"
    queries.write_text(
        f"{ASPIRIN} aspirin\nCC(C)Cc1ccc(cc1)C(C)C(=O)O ibuprofen\n"
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine\nCC(=O)Nc1ccc(O)cc1 paracetamol\n"
    )
    out = tmp_path / "hits.csv"

    def search(*options):
        args = ["search", "-i", str(queries), "-o", str(out), "--home", str(demo_built)]
        result = runner.invoke(app, [*args, *options])
        assert result.exit_code == 0, result.output
        return result.stderr.replace("\n", " ")

    cut = search("--threshold", "0.1", "--top", "2")
    assert (
        "note: 4 input(s) have more hits than --top 2 (aspirin, ibuprofen, caffeine "
        "and 1 more): their rows are the best 2, not all; raise --top (up to 1000) "
        "or --threshold for complete lists"
    ) in cut
    longest = search("--threshold", "0.05", "--top", "1000")
    assert "have more hits than --top 1000 (" in longest
    assert "raise --threshold for complete lists" in longest
    assert "raise --top" not in longest


def test_cli_search_prints_the_demo_note(demo_built, demo_on):
    sim = runner.invoke(app, ["search", ASPIRIN, "--home", str(demo_built)])
    assert sim.exit_code == 0, sim.output
    assert "note: Searched the built-in demo set" in sim.output
    assert "hint:" in sim.output
    assert "index build" in sim.output
    assert "CID 2244" in sim.output
    sub = runner.invoke(
        app, ["substructure", "c1ccc2[nH]ccc2c1", "--home", str(demo_built)]
    )
    assert sub.exit_code == 0, sub.output
    assert "note: Searched the built-in demo set" in sub.output
    assert "hint:" in sub.output
    assert "index build" in sub.output
