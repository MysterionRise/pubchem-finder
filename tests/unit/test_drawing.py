"""Tests for molecule drawing and highlighting."""

import io

import pytest
from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem

from pubchem_finder import drawing
from pubchem_finder.core.exceptions import InvalidInput, MoleculeValidationError

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
SALICYLIC = "O=C(O)c1ccccc1O"
METHYL_SALICYLATE = "COC(=O)c1ccccc1O"
PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def image(png: bytes) -> Image.Image:
    assert png.startswith(PNG_MAGIC)
    return Image.open(io.BytesIO(png))


def test_plain_grid_size():
    img = image(drawing.draw_grid([ASPIRIN, SALICYLIC, "CCO"], size=200, per_row=2))
    assert img.size == (400, 400)  # 2 columns x 2 rows of 200 px


def test_single_row_uses_actual_count():
    img = image(drawing.draw_grid([ASPIRIN, SALICYLIC], size=200, per_row=4))
    assert img.size == (400, 200)


@pytest.mark.parametrize(
    ("mode", "kwargs"),
    [
        ("smarts", {"smarts": "c1ccccc1C(=O)[OX2H1]"}),
        ("diff", {"reference": ASPIRIN}),
        ("similarity_map", {"reference": ASPIRIN}),
    ],
)
def test_highlight_modes_render(mode, kwargs):
    png = drawing.draw_grid(
        [ASPIRIN, METHYL_SALICYLATE],
        ["aspirin", "methyl salicylate"],
        highlight=mode,
        **kwargs,
    )
    assert image(png).size[0] > 0


def test_smarts_highlights_match_atoms():
    mols = [Chem.MolFromSmiles(s) for s in (SALICYLIC, "CCO")]
    atoms, bonds = drawing.smarts_highlights(mols, "[OX2H]")
    assert len(atoms[0]) == 2  # the phenol and the acid OH
    assert atoms[1] == [2]
    assert bonds[1] == []  # a single atom has no internal bonds


def test_diff_highlights_show_added_atoms_only():
    ref = Chem.MolFromSmiles(ASPIRIN)
    mols = [
        Chem.MolFromSmiles(s)
        for s in (ASPIRIN, SALICYLIC, METHYL_SALICYLATE, "C1CCCCC1")
    ]
    atoms, _, not_computed = drawing.diff_highlights(mols, ref)
    assert atoms[0] == []  # identical to the reference
    assert atoms[1] == []  # a substructure of the reference adds nothing
    assert len(atoms[2]) == 1  # the ester methyl
    assert mols[2].GetAtomWithIdx(atoms[2][0]).GetSymbol() == "C"
    # Nothing in common: all of it differs. It used to be drawn without a
    # highlight, exactly like the identical molecule in the first panel.
    assert atoms[3] == [0, 1, 2, 3, 4, 5]
    assert not_computed == []


def test_an_aromatic_ring_is_not_a_saturated_one():
    """An aromatic bond matches a single one in the search, so that a reduced ring
    keeps its place; nothing then said that it had changed. A phenyl that became
    cyclohexyl was drawn as no change at all (0 of 15 atoms)."""
    ref = Chem.MolFromSmiles("O=C(Nc1ccccc1)c1ccccc1")
    mol = Chem.MolFromSmiles("O=C(Nc1ccccc1)C1CCCCC1")
    atoms, _, not_computed = drawing.diff_highlights([mol], ref)
    assert set(atoms[0]) == set(mol.GetSubstructMatch(Chem.MolFromSmarts("C1CCCCC1")))
    assert not_computed == []
    benzene, cyclohexane = (
        Chem.MolFromSmiles("c1ccccc1"),
        Chem.MolFromSmiles("C1CCCCC1"),
    )
    assert drawing.diff_highlights([cyclohexane], benzene)[0] == [[0, 1, 2, 3, 4, 5]]


def test_the_picture_does_not_depend_on_how_the_reference_is_written():
    """The reference's core was laid on its first match, so cyclohexylbenzene
    written with the phenyl first drew benzene as all new and toluene's ring as
    new, while the other spelling drew only the methyl. Both must agree."""
    mols = [Chem.MolFromSmiles(s) for s in ("c1ccccc1", "Cc1ccccc1", "Clc1ccccc1")]
    results = [
        drawing.diff_highlights(mols, Chem.MolFromSmiles(ref))[0]
        for ref in ("C1CCCCC1c1ccccc1", "c1ccccc1C1CCCCC1")
    ]
    assert results == [[[], [0], [0]], [[], [0], [0]]]


def test_a_drug_is_not_all_new_against_a_reference_written_either_way():
    """Drug scale of the same bug: atorvastatin against cyclohexylbenzene. The
    phenyl of atorvastatin is shared with the reference, so its six atoms must
    not be highlighted, whichever way the reference is written."""
    atorvastatin = Chem.MolFromSmiles(
        "CC(C)C1=C(C(=C(N1CCC(CC(CC(=O)O)O)O)C2=CC=C(C=C2)F)C3=CC=CC=C3)C(=O)NC4=CC=CC=C4"
    )
    for ref in ("C1CCC(CC1)c1ccccc1", "c1ccccc1C1CCCCC1"):
        diff = drawing.diff_highlights([atorvastatin], Chem.MolFromSmiles(ref))
        highlighted = diff[0][0]
        assert not set(highlighted) & set(range(19, 25)), ref
        assert len(highlighted) < atorvastatin.GetNumAtoms(), ref


def test_a_ring_fused_on_does_not_mark_the_rings_next_to_it():
    """Requiring every bond order to match exactly was tried first: diazepam
    against alprazolam then had 15 of 22 atoms highlighted, both benzene rings
    among them, because the seven-ring they are fused to gained an aromatic bond.
    What changed is the triazole and its methyl."""
    diazepam = Chem.MolFromSmiles("CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc12")
    alprazolam = Chem.MolFromSmiles("Cc1nnc2CN=C(c3ccccc3)c3cc(Cl)ccc3-n12")
    atoms, _, not_computed = drawing.diff_highlights([alprazolam], diazepam)
    triazole = set(alprazolam.GetSubstructMatch(Chem.MolFromSmarts("Cc1nncn1")))
    assert set(atoms[0]) == triazole
    assert not_computed == []


def test_a_ring_is_not_swapped_with_one_that_only_differs_in_aromaticity():
    """The core of trihexyphenidyl and procyclidine holds a phenyl and a
    cyclohexyl, and its ring bonds match either. Laid onto each molecule
    separately, it could put one's phenyl on the other's cyclohexyl: 16 of 21
    atoms highlighted for one way of writing procyclidine and 4 for another,
    where the pyrrolidine is all that differs."""
    trihexyphenidyl = Chem.MolFromSmiles("C1CCC(CC1)C(CCN2CCCCC2)(C3=CC=CC=C3)O")
    for written in (
        "OC(c1ccccc1)(CCN1CCCC1)C1CCCCC1",
        "C1CCC(CC1)C(CCN2CCCC2)(C3=CC=CC=C3)O",
        "OC(CCN1CCCC1)(C1CCCCC1)c1ccccc1",
    ):
        procyclidine = Chem.MolFromSmiles(written)
        atoms, _, not_computed = drawing.diff_highlights(
            [procyclidine], trihexyphenidyl
        )
        ring = set(procyclidine.GetSubstructMatch(Chem.MolFromSmarts("N1CCCC1")))
        assert len(atoms[0]) == 4, written
        assert set(atoms[0]) < ring, written
        assert not_computed == []
    tetralin = Chem.MolFromSmiles("c1ccc2CCCCc2c1")
    tetralol = Chem.MolFromSmiles("OC1CCCc2ccccc12")
    atoms, _, _ = drawing.diff_highlights([tetralol], tetralin)
    assert [tetralol.GetAtomWithIdx(a).GetSymbol() for a in atoms[0]] == ["O"]


def test_the_same_atoms_and_bonds_need_no_search(monkeypatch):
    """Stereoisomers, the molecule itself, a charged form: nothing to search for,
    so nothing that can time out. (RASCAL, asked about citalopram against
    escitalopram, marked 10 of 24 atoms that are the same.)"""
    monkeypatch.setattr(
        drawing.rdFMCS, "FindMCS", lambda *a, **k: pytest.fail("no search is needed")
    )
    citalopram = "CN(C)CCC[C@@]1(OCc2cc(C#N)ccc21)c1ccc(F)cc1"
    mols = [
        Chem.MolFromSmiles(s)
        for s in (citalopram, citalopram.replace("[C@@]", "[C@]"), DOLUTEGRAVIR)
    ]
    refs = [mols[0], mols[0], Chem.MolFromSmiles(DOLUTEGRAVIR)]
    for mol, ref in zip(mols, refs, strict=True):
        assert drawing.diff_highlights([mol], ref) == ([[]], [[]], [])


# FindMCS returns whatever it has when its 2 s run out, and the code took that for
# the maximum common substructure: dolutegravir against cabotegravir came back with
# a 2-atom "core" and 28 of 30 atoms highlighted as changed. About one analogue pair
# in eleven (Tanimoto >= 0.5 in the demo set) hits the limit.

DOLUTEGRAVIR = "C[C@@H]1CCO[C@@H]2N1C(=O)C3=C(C(=O)C(=CN3C2)C(=O)NCC4=C(C=C(C=C4)F)F)O"
CABOTEGRAVIR = "C[C@H]1CO[C@H]2N1C(=O)C3=C(C(=O)C(=CN3C2)C(=O)NCC4=C(C=C(C=C4)F)F)O"


class _CutShort:
    """What FindMCS returned for the pair above after 2 s."""

    canceled = True
    numAtoms = 2
    smartsString = "[#6]-[#6]"


def _cut_short(monkeypatch, worked=True):
    """Make every FindMCS call end cancelled: after working through its time
    limit, or (``worked=False``) without having had the processor."""
    import itertools

    clock = itertools.count(step=drawing.MCS_TIMEOUT_S if worked else 0)
    monkeypatch.setattr(drawing, "_thread_seconds", lambda: next(clock))
    calls = []
    monkeypatch.setattr(
        drawing.rdFMCS, "FindMCS", lambda *a, **k: calls.append(a) or _CutShort()
    )
    return calls


# RDKit 2024.09 cannot run the fallback the way FindMCS answers (see drawing.py).
needs_fallback = pytest.mark.skipif(
    not drawing._RASCAL_USABLE, reason="this RDKit has no completeSmallestRings"
)


@needs_fallback
def test_a_search_that_timed_out_is_not_taken_for_the_answer(monkeypatch):
    _cut_short(monkeypatch)
    mol = Chem.MolFromSmiles(DOLUTEGRAVIR)
    atoms, bonds, not_computed = drawing.diff_highlights(
        [mol], Chem.MolFromSmiles(CABOTEGRAVIR)
    )
    # The ring that has one more atom than cabotegravir's, and its methyl: the 5
    # atoms the search finds when it is left to finish (30 s), not 28.
    assert sorted(mol.GetAtomWithIdx(a).GetSymbol() for a in atoms[0]) == [
        "C",
        "C",
        "C",
        "C",
        "O",
    ]
    assert bonds[0]
    assert not_computed == []


@needs_fallback
def test_the_fallback_agrees_with_a_search_that_finishes(monkeypatch):
    """Close analogues the 2 s search does finish: both give the same atoms."""
    pairs = [
        (ASPIRIN, METHYL_SALICYLATE),
        ("CC(C)Cc1ccc(cc1)C(C)C(=O)O", "CC(C)Cc1ccc(cc1)C(C)C(=O)OC"),
        ("c1ccc2ccccc2c1CCN", "c1ccc2ccccc2c1CCNC(C)=O"),
        ("O=C(O)c1ccccc1O", "O=C(O)c1ccc(Cl)cc1O"),
    ]
    finished = [
        drawing.diff_highlights([Chem.MolFromSmiles(b)], Chem.MolFromSmiles(a))[0]
        for a, b in pairs
    ]
    _cut_short(monkeypatch)
    fallback = [
        drawing.diff_highlights([Chem.MolFromSmiles(b)], Chem.MolFromSmiles(a))[0]
        for a, b in pairs
    ]
    assert fallback == finished
    assert all(len(atoms[0]) >= 1 for atoms in finished)


def test_a_search_stopped_before_it_could_work_is_run_again(monkeypatch):
    """The 2 s limit is wall-clock time. Under load it passed after 0.06 s of
    work on a pair the search answers at once, and the fallback is weakest on
    exactly such pairs. A search stopped without having worked is repeated; only
    one that used its time is handed to the fallback."""
    real = drawing.rdFMCS.FindMCS
    mol, ref = Chem.MolFromSmiles(METHYL_SALICYLATE), Chem.MolFromSmiles(ASPIRIN)
    expected = drawing.diff_highlights([mol], ref)
    monkeypatch.setattr(
        drawing.rdRascalMCES,
        "FindMCES",
        lambda *a, **k: pytest.fail("the fallback is for searches that worked"),
    )
    answers = [_CutShort()]
    monkeypatch.setattr(drawing, "_thread_seconds", lambda: 0.0)
    monkeypatch.setattr(
        drawing.rdFMCS,
        "FindMCS",
        lambda *a, **k: answers.pop() if answers else real(*a, **k),
    )
    assert drawing.diff_highlights([mol], ref) == expected
    assert answers == []
    # Stopped again without working: not computed, after two tries and no more.
    calls = _cut_short(monkeypatch, worked=False)
    assert drawing.diff_highlights([mol], ref) == ([[]], [[]], [0])
    assert len(calls) == 2


def _not_computed(reference, smiles):
    mol = Chem.MolFromSmiles(smiles)
    return drawing.diff_highlights([mol], Chem.MolFromSmiles(reference)) == (
        [[]],
        [[]],
        [0],
    )


def test_without_a_usable_fallback_a_cut_short_search_is_not_computed(monkeypatch):
    """RDKit's option objects accept names they do not know: on 2024.09, which has
    no completeSmallestRings, the fallback shared part of a ring and highlighted 2
    atoms where 5 differ."""
    _cut_short(monkeypatch)
    monkeypatch.setattr(drawing, "_RASCAL_USABLE", False)
    monkeypatch.setattr(
        drawing.rdRascalMCES,
        "FindMCES",
        lambda *a, **k: pytest.fail("the fallback must not run"),
    )
    assert _not_computed(CABOTEGRAVIR, DOLUTEGRAVIR)


class _Found:
    def __init__(self, pairs, timed_out=False):
        self.timedOut = timed_out
        self._pairs = pairs

    def atomMatches(self):
        return self._pairs


@needs_fallback
def test_a_fallback_that_timed_out_is_not_used_either(monkeypatch):
    _cut_short(monkeypatch)
    found = _Found([(i, i) for i in range(25)], timed_out=True)
    monkeypatch.setattr(drawing.rdRascalMCES, "FindMCES", lambda *a, **k: [found])
    assert _not_computed(CABOTEGRAVIR, DOLUTEGRAVIR)


@needs_fallback
@pytest.mark.parametrize("n_shared", [1, 14])
def test_a_fallback_answer_too_small_to_be_the_core_is_not_used(monkeypatch, n_shared):
    """RASCAL gives up on some pairs without saying so: for one 65-atom macrolide
    against its stereoisomer it returned 12 atoms, not flagged as timed out, and
    53 atoms were highlighted as changed. Smaller than what FindMCS had when it
    was stopped (2 atoms here), or than half of the smaller molecule (29 atoms):
    not the common substructure."""
    _cut_short(monkeypatch)
    found = _Found([(i, i) for i in range(n_shared)])
    monkeypatch.setattr(drawing.rdRascalMCES, "FindMCES", lambda *a, **k: [found])
    assert _not_computed(CABOTEGRAVIR, DOLUTEGRAVIR)


@needs_fallback
def test_the_fallback_is_not_tried_on_macrocycles(monkeypatch):
    _cut_short(monkeypatch)
    monkeypatch.setattr(
        drawing.rdRascalMCES,
        "FindMCES",
        lambda *a, **k: pytest.fail("the fallback must not run"),
    )
    lactone = "O=C1CCCCCCCCCCCCCO1"
    assert _not_computed(lactone, lactone.replace("O=C1CC", "O=C1C(C)C"))
    assert _not_computed("CCO", lactone)
    assert not drawing._has_macrocycle(Chem.MolFromSmiles("C1CCCCCCCCCC1"))  # 11


@needs_fallback
def test_the_fallback_compares_molecules_that_are_not_alike(monkeypatch):
    """RASCAL's own default skips pairs below 0.7 similarity; the caller chose the
    pair, so a distant analogue still gets its difference."""
    _cut_short(monkeypatch)
    mol = Chem.MolFromSmiles(ASPIRIN)
    atoms, _, not_computed = drawing.diff_highlights(
        [mol], Chem.MolFromSmiles("c1ccccc1")
    )
    assert not_computed == []
    assert len(atoms[0]) == mol.GetNumAtoms() - 6


def test_a_difference_that_cannot_be_computed_is_labelled(monkeypatch):
    _cut_short(monkeypatch)
    monkeypatch.setattr(drawing.rdRascalMCES, "FindMCES", lambda *a, **k: [])
    seen = {}
    real = drawing.Draw.MolsToGridImage

    def spy(mols, **kwargs):
        seen.update(kwargs)
        return real(mols, **kwargs)

    monkeypatch.setattr(drawing.Draw, "MolsToGridImage", spy)
    drawn_text = []
    real_text = ImageDraw.ImageDraw.text

    def record_text(self, xy, text, **kwargs):
        drawn_text.append(text)
        return real_text(self, xy, text, **kwargs)

    monkeypatch.setattr(ImageDraw.ImageDraw, "text", record_text)
    png = drawing.draw_grid(
        [DOLUTEGRAVIR, DOLUTEGRAVIR],
        legends=["dolutegravir " * 500, ""],
        highlight="diff",
        reference=CABOTEGRAVIR,
    )
    assert png.startswith(b"\x89PNG")
    assert seen["legends"] == ["", ""]  # Pillow captions keep a readable font.
    assert drawn_text.count("difference not computed") == 2
    assert any(text.endswith("…") for text in drawn_text)
    assert seen["highlightAtomLists"] == [[], []]  # not the whole molecule


def test_atom_contributions_identical_molecule_is_all_non_negative():
    mol = Chem.MolFromSmiles(ASPIRIN)
    weights = drawing.atom_contributions(mol, mol)
    assert len(weights) == mol.GetNumAtoms()
    assert all(w >= 0 for w in weights)
    assert any(w > 0 for w in weights)


def test_symmetric_atoms_share_their_weight():
    # Biphenyl and toluene share ring bits that the symmetric ring CH atoms also set;
    # each atom must still get its own positive share, not zero.
    biphenyl = Chem.MolFromSmiles("c1ccc(cc1)-c1ccccc1")
    toluene = Chem.MolFromSmiles("Cc1ccccc1")
    weights = drawing.atom_contributions(toluene, biphenyl)
    zero_or_less = [i for i, w in enumerate(weights) if w <= 0]
    assert not zero_or_less, f"atoms without a positive weight: {zero_or_less}"


def test_symmetric_atoms_share_their_weight_matches_rdkit():
    # Same weights as RDKit's GetAtomicWeightsForFingerprintGenerator with Tanimoto.
    from rdkit import DataStructs
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.Chem.Draw import SimilarityMaps

    # Added after RDKit 2024.9, the oldest version pyproject.toml allows (the lowest job).
    if not hasattr(SimilarityMaps, "GetAtomicWeightsForFingerprintGenerator"):
        pytest.skip("RDKit lacks GetAtomicWeightsForFingerprintGenerator")

    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    toluene = Chem.MolFromSmiles("Cc1ccccc1")
    for smiles in ("c1ccc(cc1)-c1ccccc1", "c1ccccc1", "Cc1ccccc1"):
        probe = Chem.MolFromSmiles(smiles)
        expected = SimilarityMaps.GetAtomicWeightsForFingerprintGenerator(
            toluene, probe, generator, metric=DataStructs.TanimotoSimilarity
        )
        assert drawing.atom_contributions(toluene, probe) == pytest.approx(expected)


def test_toluene_against_itself_colours_every_atom():
    toluene = Chem.MolFromSmiles("Cc1ccccc1")
    weights = drawing.atom_contributions(toluene, toluene)
    zero_or_less = [i for i, w in enumerate(weights) if w <= 0]
    assert not zero_or_less, f"atoms without a positive weight: {zero_or_less}"


@pytest.mark.parametrize(
    ("kwargs", "error", "match"),
    [
        ({"smiles": []}, InvalidInput, "between 1 and 24"),
        ({"smiles": ["C"] * 25}, InvalidInput, "between 1 and 24"),
        ({"smiles": ["C"], "size": 100}, InvalidInput, "size"),
        ({"smiles": ["C"], "per_row": 9}, InvalidInput, "per_row"),
        ({"smiles": ["C", "CC"], "legends": ["one"]}, InvalidInput, "one legend"),
        ({"smiles": ["C"], "highlight": "diff"}, InvalidInput, "reference"),
        ({"smiles": ["C"], "highlight": "similarity_map"}, InvalidInput, "reference"),
        ({"smiles": ["C"], "highlight": "smarts"}, InvalidInput, "SMARTS"),
        (
            {"smiles": ["C"], "highlight": "smarts", "smarts": "[[["},
            InvalidInput,
            "Invalid SMARTS",
        ),
        ({"smiles": ["C"], "highlight": "sparkles"}, InvalidInput, "Unknown highlight"),
        ({"smiles": ["C", "nope("]}, MoleculeValidationError, "position 2"),
        (
            {"smiles": ["C"], "highlight": "diff", "reference": "nope("},
            MoleculeValidationError,
            "Invalid SMILES",
        ),
    ],
)
def test_validation(kwargs, error, match):
    with pytest.raises(error, match=match):
        drawing.draw_grid(**kwargs)


def test_oversized_molecules_and_patterns_are_refused():
    with pytest.raises(MoleculeValidationError, match="position 2 has 1,001 atoms"):
        drawing.draw_grid(["CCO", "C" * 1_001])
    with pytest.raises(MoleculeValidationError, match="position 1 is 10,001"):
        drawing.draw_grid(["C" * 10_001])
    with pytest.raises(MoleculeValidationError, match="SMARTS has 1,001 atoms"):
        drawing.draw_grid(["CCO"], highlight="smarts", smarts="[#6]" * 1_001)


def test_similarity_maps_are_bounded(monkeypatch):
    # Hardening audit C3: aligning a 606-atom chain to the core made its similarity
    # map take 41 s with the GIL held, freezing an HTTP server for every client.
    big = "c1ccccc1" + "CCO" * 150  # 456 atoms
    aligned: list[int] = []
    real = drawing.diff_highlights

    def spy(mols, reference):
        aligned.extend(m.GetNumAtoms() for m in mols)
        return real(mols, reference)

    monkeypatch.setattr(drawing, "diff_highlights", spy)
    png = drawing.draw_grid(
        ["c1ccccc1CCO", big], highlight="similarity_map", reference="c1ccccc1CO"
    )
    assert png.startswith(b"\x89PNG")
    assert aligned == [9]  # the long chain keeps RDKit's own layout
    with pytest.raises(InvalidInput, match="2,700 atoms in one request"):
        drawing.draw_grid(["C" * 900] * 3, highlight="similarity_map", reference="CCO")


def _dark_row_bands(img):
    rows = [
        y
        for y in range(img.height)
        if any(max(img.getpixel((x, y))) < 128 for x in range(img.width))
    ]
    bands = []
    for y in rows:
        if not bands or y > bands[-1][-1] + 1:
            bands.append([y])
        else:
            bands[-1].append(y)
    return bands


@pytest.mark.parametrize("mode", ["none", "similarity_map"])
@pytest.mark.parametrize(
    "legend",
    [
        "ene_rhod_A(235) [PAINS]; rhodanine [NIH]; Michael_acceptor_1, Thiocarbonyl_group [Brenk]; two more alerts",
        "W" * 100,
        "W" * 5000,
    ],
)
def test_long_captions_render_readable_rows_without_clipping(mode, legend):
    img = image(
        drawing.draw_grid([ASPIRIN], [legend], highlight=mode, reference=SALICYLIC)
    ).convert("RGB")
    assert img.size == (300, 300)
    caption = img.crop((0, 232, 300, 300))
    # A band of one or two rows is an underscore or descender of the line above,
    # which some TrueType fonts draw apart from the rest of the line.
    bands = [band for band in _dark_row_bands(caption) if len(band) > 2]
    assert len(bands) == 3
    assert all(len(band) >= 10 for band in bands)
    # A clipped single line reaches a panel edge; wrapped captions leave padding.
    assert all(
        max(caption.getpixel((x, y))) >= 128 for x in [0, 299] for y in range(68)
    )


@pytest.mark.parametrize("size", [150, 300, 600])
@pytest.mark.parametrize(
    "legend", ["short caption", "W" * 5000, "first\nsecond\nthird\nfourth"]
)
def test_legend_layout_is_bounded_in_pixels(size, legend):
    lines = drawing._legend_lines(legend, size)
    font = drawing._caption_font()
    assert 1 <= len(lines) <= 3
    assert all(font.getlength(line) <= size - 16 for line in lines)
    if len(legend) > 100 or "fourth" in legend:
        assert lines[-1].endswith("…")
    else:
        assert lines == [legend]


@pytest.mark.parametrize("mode", ["none", "similarity_map"])
def test_unicode_caption_uses_the_caption_font(mode):
    legend = "IC50 5 µM"
    img = image(
        drawing.draw_grid([ASPIRIN], [legend], highlight=mode, reference=SALICYLIC)
    )
    caption = img.convert("RGB").crop((0, 272, 300, 300))
    expected = Image.new("RGB", (300, 28), "white")
    ImageDraw.Draw(expected).text(
        (150, 6),
        legend,
        fill="black",
        font=drawing._caption_font(),
        anchor="mt",
    )
    assert caption.tobytes() == expected.tobytes()


@pytest.mark.parametrize("mode", ["none", "similarity_map"])
def test_mixed_captions_keep_grid_rows_and_empty_cells(mode):
    img = image(
        drawing.draw_grid(
            [ASPIRIN, SALICYLIC, "CCO"],
            ["short", "W" * 100, ""],
            highlight=mode,
            reference=ASPIRIN,
            per_row=2,
            size=150,
        )
    ).convert("RGB")
    assert img.size == (300, 300)
    assert img.crop((150, 150, 300, 300)).getextrema() == ((255, 255),) * 3


def test_similarity_map_captions_draw_non_ascii_characters():
    def caption(text: str) -> bytes:
        return drawing.draw_grid(
            ["CCO"], legends=[text], highlight="similarity_map", reference="CCN"
        )

    # A private-use character has no glyph in any font, so it is drawn as the
    # missing-glyph box; the micro sign must not be drawn as that box either.
    assert caption("IC50 5 µM") != caption("IC50 5 M"), (
        "micro sign is drawn as a missing-glyph box"
    )


def test_caption_font_falls_back_without_truetype_fonts(monkeypatch):
    real_truetype = ImageFont.truetype

    def no_named_font(font, *args, **kwargs):
        if isinstance(font, str):
            raise OSError("no TrueType font installed")
        return real_truetype(font, *args, **kwargs)

    monkeypatch.setattr(drawing.ImageFont, "truetype", no_named_font)
    drawing._caption_font.cache_clear()
    try:
        png = drawing.draw_grid(
            ["CCO"], legends=["IC50 5 µM"], highlight="similarity_map", reference="CCN"
        )
        assert drawing._caption_font() is not None
    finally:
        drawing._caption_font.cache_clear()
    assert png.startswith(b"\x89PNG")


@pytest.mark.parametrize("smiles", ["O", "[Na+]", "C", "Cl"])
@pytest.mark.parametrize("mixed", [False, True])
def test_single_atom_similarity_map_keeps_the_drawing(smiles, mixed, monkeypatch):
    rendered_atoms = []
    render_map = drawing.SimilarityMaps.GetSimilarityMapFromWeights

    def record_map(mol, *args, **kwargs):
        rendered_atoms.append(mol.GetNumAtoms())
        return render_map(mol, *args, **kwargs)

    monkeypatch.setattr(
        drawing.SimilarityMaps, "GetSimilarityMapFromWeights", record_map
    )
    mols = [smiles, "CCO"] if mixed else [smiles]
    labels = ["single atom", "ethanol"] if mixed else ["single atom"]
    img = image(
        drawing.draw_grid(
            mols, labels, size=200, highlight="similarity_map", reference=ASPIRIN
        )
    ).convert("RGB")
    assert img.size == (200 * len(mols), 200)
    assert rendered_atoms == ([3] if mixed else [])
    for x in range(len(mols)):
        # The molecule and its caption both render; a blank fallback would pass a PNG-only check.
        assert (
            min(img.crop((x * 200, 0, (x + 1) * 200, 172)).convert("L").getextrema())
            < 128
        )
        assert (
            min(img.crop((x * 200, 172, (x + 1) * 200, 200)).convert("L").getextrema())
            < 128
        )
