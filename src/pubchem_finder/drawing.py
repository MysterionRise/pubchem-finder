"""Render molecules to PNG with RDKit, optionally highlighting what matters.

Highlight modes:

- ``smarts``: atoms and bonds matching a SMARTS pattern (e.g. a pharmacophore).
- ``diff``: for each molecule, the atoms that are *not* part of its maximum
  common substructure with a reference: "what changed in this analogue".
  Depictions are aligned to the shared core so the changes line up visually.
  Rings are shared whole or not at all; a ring that went from aromatic to
  saturated (or back) is lined up with its counterpart and highlighted. A
  molecule that shares nothing with the reference is highlighted whole. A panel
  whose common substructure could not be found in time is drawn without
  highlights and says so in its caption.
- ``similarity_map``: atom contributions to ECFP4 similarity with a reference
  (green raises similarity, pink lowers it).
"""

import functools
import io
import time
from collections.abc import Sequence
from itertools import product
from typing import Literal

from PIL import Image as PILImage
from PIL import ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import (
    Draw,
    rdDepictor,
    rdFingerprintGenerator,
    rdFMCS,
    rdRascalMCES,
)
from rdkit.Chem.Draw import SimilarityMaps, rdMolDraw2D

from .core.exceptions import InvalidInput, MoleculeValidationError
from .core.limits import (
    check_atoms,
    check_length,
    check_one_structure,
    check_smiles_atoms,
)
from .core.smiles import parse_user_smiles

Highlight = Literal["none", "smarts", "diff", "similarity_map"]
MAX_MOLECULES = 24
MCS_TIMEOUT_S = 2
NOT_COMPUTED = "difference not computed"
MACROCYCLE_ATOMS = 12
# Ways of laying the common core onto a molecule that are looked at (see
# _shared_atoms); a symmetric molecule has very many.
MAX_CORE_WAYS = 2000
# The fallback search, when FindMCS runs out of time (see _shared_atoms).
_RASCAL_OPTIONS: dict[str, object] = {
    "similarityThreshold": 0.0,  # the caller chose the pair; compare any two
    "ringMatchesRingOnly": True,
    "completeAromaticRings": True,
    "completeSmallestRings": True,  # as FindMCS's completeRingsOnly
    "singleLargestFrag": True,
    "timeout": MCS_TIMEOUT_S,
}
# RDKit's option objects take any attribute name without complaint, and RDKit
# 2024.09 has no completeSmallestRings: RASCAL then shares part of a ring, which
# FindMCS never does, so with such an RDKit the fallback is not used at all.
_RASCAL_USABLE = all(
    hasattr(rdRascalMCES.RascalOptions, name) for name in _RASCAL_OPTIONS
)
# Laying a long chain out along the shared core makes its similarity map cost grow
# with the cube of its size while holding the GIL (18 s at 456 atoms, 0.8 s with
# RDKit's own layout); larger molecules keep their own layout.
ALIGN_MAX_ATOMS = 100
# Even unaligned, a map costs about the square of a molecule's size (5 s at 1,000
# atoms), so one similarity-map request draws at most this many atoms in total.
MAX_SIMILARITY_MAP_ATOMS = 2_500


def _parse(smiles: Sequence[str]) -> list[Chem.Mol]:
    mols: list[Chem.Mol] = []
    for i, s in enumerate(smiles):
        check_length(s.strip(), f"SMILES at position {i + 1}")
        check_one_structure(s.strip(), f"SMILES at position {i + 1}")
        check_smiles_atoms(s.strip(), f"SMILES at position {i + 1}")
        mol = parse_user_smiles(s.strip()) if s.strip() else None
        if mol is None:
            raise MoleculeValidationError(f"Invalid SMILES at position {i + 1}: {s!r}")
        mols.append(check_atoms(mol, f"The molecule at position {i + 1}"))
    return mols


def _bonds_between(mol: Chem.Mol, atoms: set[int]) -> list[int]:
    return [
        b.GetIdx()
        for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms
    ]


def _bonds_touching(mol: Chem.Mol, atoms: set[int]) -> list[int]:
    return [
        b.GetIdx()
        for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in atoms or b.GetEndAtomIdx() in atoms
    ]


def smarts_highlights(
    mols: Sequence[Chem.Mol], smarts: str
) -> tuple[list[list[int]], list[list[int]]]:
    """Atoms and bonds of every match of ``smarts`` in each molecule."""
    check_length(smarts, "SMARTS")
    check_one_structure(smarts.strip(), "SMARTS")
    pattern = Chem.MolFromSmarts(smarts)
    if pattern is None:
        raise InvalidInput(f"Invalid SMARTS: {smarts!r}")
    check_atoms(pattern, "SMARTS")
    atom_lists: list[list[int]] = []
    bond_lists: list[list[int]] = []
    for mol in mols:
        atoms = {a for match in mol.GetSubstructMatches(pattern) for a in match}
        atom_lists.append(sorted(atoms))
        bond_lists.append(_bonds_between(mol, atoms))
    return atom_lists, bond_lists


def diff_highlights(
    mols: Sequence[Chem.Mol], reference: Chem.Mol
) -> tuple[list[list[int]], list[list[int]], list[int]]:
    """Atoms outside each molecule's MCS with ``reference``, and their bonds.

    Also aligns each depiction to the shared core of the reference. A molecule
    that shares nothing with the reference has every atom highlighted. The third
    list holds the positions of molecules whose common substructure could not be
    found in time: they get no highlights, which must not be read as "the same".
    """
    rdDepictor.Compute2DCoords(reference)
    atom_lists: list[list[int]] = []
    bond_lists: list[list[int]] = []
    not_computed: list[int] = []
    for position, mol in enumerate(mols):
        shared = _shared_atoms(reference, mol)
        if shared is None:
            not_computed.append(position)
            atom_lists.append([])
            bond_lists.append([])
            continue
        if shared:
            try:
                rdDepictor.GenerateDepictionMatching2DStructure(
                    mol, reference, atomMap=shared
                )
            except ValueError:
                rdDepictor.Compute2DCoords(mol)
        changed = {a.GetIdx() for a in mol.GetAtoms()} - {m for _, m in shared}
        # The search lets an aromatic bond stand for a single or double one, so
        # that a ring keeps its place when it is reduced; such atoms did change.
        changed |= {
            m
            for r, m in shared
            if reference.GetAtomWithIdx(r).GetIsAromatic()
            != mol.GetAtomWithIdx(m).GetIsAromatic()
        }
        atom_lists.append(sorted(changed))
        bond_lists.append(_bonds_touching(mol, changed))
    return atom_lists, bond_lists, not_computed


# Processor time of this thread: FindMCS stops by the wall clock.
_thread_seconds = time.thread_time


def _shared_atoms(reference: Chem.Mol, mol: Chem.Mol) -> list[tuple[int, int]] | None:
    """(reference atom, molecule atom) pairs of the maximum common substructure;
    empty when the two share none, None when it was not found in time.

    FindMCS stops at its time limit with whatever it has: for fused-ring analogues
    such as dolutegravir and cabotegravir that is 2 atoms of a 25-atom core, and
    about one drug-like analogue pair in eleven runs into the limit. A search
    that was cut short is therefore never used; RASCAL is asked instead.

    The limit is wall-clock time. On a busy machine it can pass before the search
    has had the processor at all, for a pair it answers in milliseconds, and those
    are pairs RASCAL can get badly wrong. So a search that was stopped without
    having worked for half its limit is run once more, and is "not found in time"
    if that happens again; RASCAL is asked only about pairs that are hard.
    """
    same = _same_graph(reference, mol)
    if same is not None:
        return same
    for _ in range(2):
        started = _thread_seconds()
        result = rdFMCS.FindMCS(
            [reference, mol],
            timeout=MCS_TIMEOUT_S,
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
        )
        if not result.canceled:
            break
        if _thread_seconds() - started >= MCS_TIMEOUT_S / 2:
            return _rascal_atoms(reference, mol, at_least=result.numAtoms)
    else:
        return None
    core = Chem.MolFromSmarts(result.smartsString) if result.numAtoms else None
    if core is None:
        return []
    ref_match = reference.GetSubstructMatch(core)
    mol_match = mol.GetSubstructMatch(core)
    if not ref_match or not mol_match:
        return []

    if _flips(reference, ref_match, mol, mol_match):
        # The core can lie on either molecule in more than one way, and since its ring
        # bonds stand for aromatic and saturated alike, the first way found may put
        # a phenyl on the reference's cyclohexyl and the cyclohexyl on its phenyl:
        # both would then count as changed. Take the pair of ways that changes least;
        # the reference's way matters as much as the molecule's.
        ref_ways = _distinct_ways(reference, core)
        mol_ways = _distinct_ways(mol, core)
        best_ref, best_mol = min(
            product(ref_ways.items(), mol_ways.items()),
            key=lambda pair: (pair[0][0] ^ pair[1][0]).bit_count(),
        )
        ref_match, mol_match = best_ref[1], best_mol[1]
    return list(zip(ref_match, mol_match, strict=True))


def _flips(
    reference: Chem.Mol,
    ref_match: Sequence[int],
    mol: Chem.Mol,
    mol_match: Sequence[int],
) -> int:
    """How many core atoms are aromatic in one molecule and saturated in the other."""
    return (
        _aromatic_pattern(reference, ref_match) ^ _aromatic_pattern(mol, mol_match)
    ).bit_count()


def _aromatic_pattern(mol: Chem.Mol, match: Sequence[int]) -> int:
    """One bit per core atom, set where the matched atom is aromatic."""
    return sum(
        1 << i
        for i, atom in enumerate(match)
        if mol.GetAtomWithIdx(atom).GetIsAromatic()
    )


def _distinct_ways(mol: Chem.Mol, core: Chem.Mol) -> dict[int, tuple[int, ...]]:
    """One way of laying the core on ``mol`` for each aromatic pattern it can take."""
    ways: dict[int, tuple[int, ...]] = {}
    for match in mol.GetSubstructMatches(
        core, uniquify=False, maxMatches=MAX_CORE_WAYS
    ):
        ways.setdefault(_aromatic_pattern(mol, match), match)
    return ways


def _same_graph(reference: Chem.Mol, mol: Chem.Mol) -> list[tuple[int, int]] | None:
    """The atom pairs when the two are the same atoms and bonds (stereoisomers,
    isotopologues, the molecule itself): no search is needed, and none can time
    out or go wrong. None when they are not."""
    if (reference.GetNumAtoms(), reference.GetNumBonds()) != (
        mol.GetNumAtoms(),
        mol.GetNumBonds(),
    ):
        return None
    match = mol.GetSubstructMatch(reference)
    if len(match) != reference.GetNumAtoms():
        return None
    return list(enumerate(match))


def _rascal_atoms(
    reference: Chem.Mol, mol: Chem.Mol, at_least: int
) -> list[tuple[int, int]] | None:
    """The common substructure by RASCAL, or None when its answer cannot be relied
    on. ``at_least`` is the size FindMCS had reached when it was stopped.

    For close analogues without large rings RASCAL finds FindMCS's core in
    milliseconds (of 21 analogue pairs FindMCS needed more than its limit for, 17
    gave the same atoms and 2 differed by one). It also gives up without saying
    so: on a macrocycle it returned 12 atoms of a 65-atom core, not flagged as
    timed out, after several seconds. So no macrocycles, and no answer smaller
    than FindMCS's partial one or than half of the smaller molecule.
    """
    if not _RASCAL_USABLE or _has_macrocycle(reference) or _has_macrocycle(mol):
        return None
    # RDKit's stubs type every option as RascalOptions, hence setattr.
    options = rdRascalMCES.RascalOptions()
    for name, value in _RASCAL_OPTIONS.items():
        setattr(options, name, value)
    found = rdRascalMCES.FindMCES(reference, mol, options)
    if not found or found[0].timedOut:
        return None
    pairs = [(int(r), int(m)) for r, m in found[0].atomMatches()]
    smaller = min(reference.GetNumAtoms(), mol.GetNumAtoms())
    if len(pairs) < at_least or 2 * len(pairs) < smaller:
        return None
    return pairs


def _has_macrocycle(mol: Chem.Mol) -> bool:
    return any(len(ring) >= MACROCYCLE_ATOMS for ring in mol.GetRingInfo().AtomRings())


_MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def atom_contributions(reference: Chem.Mol, probe: Chem.Mol) -> list[float]:
    """How much each probe atom adds to its ECFP4 Tanimoto similarity with
    ``reference``: similarity minus similarity without the bits whose environment
    contains the atom (as in RDKit's GetAtomicWeightsForFingerprint).

    Symmetry-equivalent atoms share bits, so removing only the environments centred
    on the atom would leave those bits set and its weight at exactly 0.
    """
    ref_bits = set(_MORGAN.GetFingerprint(reference).GetOnBits())
    info = rdFingerprintGenerator.AdditionalOutput()
    info.AllocateBitInfoMap()
    probe_bits = set(_MORGAN.GetFingerprint(probe, additionalOutput=info).GetOnBits())

    # Every atom of every environment behind a bit (AtomToBits and AtomsPerBit are
    # not both available across the supported RDKit versions, so use BitInfoMap).
    bits_of_atom: list[set[int]] = [set() for _ in range(probe.GetNumAtoms())]
    for bit, occurrences in info.GetBitInfoMap().items():
        for center, radius in occurrences:
            atoms = {center}
            for bond in Chem.FindAtomEnvironmentOfRadiusN(probe, radius, center):
                b = probe.GetBondWithIdx(bond)
                atoms.update((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
            for atom in atoms:
                bits_of_atom[atom].add(bit)

    def tanimoto(bits: set[int]) -> float:
        union = len(bits | ref_bits)
        return len(bits & ref_bits) / union if union else 0.0

    full = tanimoto(probe_bits)
    return [
        full - tanimoto(probe_bits - bits_of_atom[atom])
        for atom in range(probe.GetNumAtoms())
    ]


LEGEND_HEIGHT = 28
LEGEND_FONT_SIZE = 16
LEGEND_LINE_HEIGHT = 20
MAX_LEGEND_LINES = 3
LEGEND_PADDING = 8
# RDKit shrinks atom labels along with the molecule, down to 6 px by default,
# which makes drug-sized molecules unreadable in a 300 px panel.
MIN_FONT_SIZE = 13


def _draw_options() -> Draw.MolDrawOptions:
    options = Draw.MolDrawOptions()
    options.minFontSize = MIN_FONT_SIZE  # type: ignore[assignment]  # stub says MolDrawOptions
    return options


# Pillow's built-in font has no glyph for characters such as µ and draws a box
# instead, so captions use the first of these that is installed.
_CAPTION_FONTS = (
    "DejaVuSans.ttf",
    "Arial.ttf",
    "arial.ttf",
    "LiberationSans-Regular.ttf",
)


@functools.cache
def _caption_font() -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    for name in _CAPTION_FONTS:
        try:
            return ImageFont.truetype(name, LEGEND_FONT_SIZE)
        except OSError:
            continue
    return ImageFont.load_default(size=LEGEND_FONT_SIZE)


def _legend_lines(legend: str, size: int) -> list[str]:
    """Wrap to the caption's pixel width, keeping a fixed font and at most three lines."""
    font = _caption_font()
    width = size - 2 * LEGEND_PADDING
    paragraphs = [" ".join(p.split()) for p in legend.splitlines() if p.strip()]
    lines: list[str] = []
    for index, text in enumerate(paragraphs):
        while text:
            low, high = 0, len(text)
            while low < high:
                mid = (low + high + 1) // 2
                if font.getlength(text[:mid]) <= width:
                    low = mid
                else:
                    high = mid - 1
            end = low
            if end < len(text) and (space := text.rfind(" ", 0, end + 1)) > 0:
                end = space
            lines.append(text[:end].rstrip())
            text = text[end:].lstrip()
            if len(lines) == MAX_LEGEND_LINES:
                if text or index < len(paragraphs) - 1:
                    while font.getlength(lines[-1] + "…") > width:
                        lines[-1] = lines[-1][:-1].rstrip()
                    lines[-1] += "…"
                return lines
    return lines


def _legend_height(lines: Sequence[str]) -> int:
    return LEGEND_HEIGHT + (len(lines) - 1) * LEGEND_LINE_HEIGHT if lines else 0


def _draw_legend(
    panel: PILImage.Image, lines: Sequence[str], size: int, x: int, y: int
) -> None:
    font = _caption_font()
    draw = ImageDraw.Draw(panel)
    for i, line in enumerate(lines):
        draw.text(
            (x + size / 2, y + 6 + i * LEGEND_LINE_HEIGHT),
            line,
            fill="black",
            font=font,
            anchor="mt",
        )


def _similarity_map_png(
    reference: Chem.Mol,
    probe: Chem.Mol,
    size: int,
    lines: Sequence[str],
    caption_height: int,
) -> bytes:
    map_height = size - caption_height
    drawer = rdMolDraw2D.MolDraw2DCairo(size, map_height)
    drawer.drawOptions().minFontSize = MIN_FONT_SIZE  # type: ignore[assignment]
    if probe.GetNumAtoms() < 2:
        # RDKit's contour renderer requires at least two atoms.
        drawer.DrawMolecule(probe)
    else:
        weights = atom_contributions(reference, probe)
        if any(weights):
            weights, _ = SimilarityMaps.GetStandardizedWeights(weights)  # type: ignore[no-untyped-call]
        SimilarityMaps.GetSimilarityMapFromWeights(probe, weights, draw2d=drawer)  # type: ignore[no-untyped-call]
    drawer.FinishDrawing()
    panel = PILImage.new("RGB", (size, size), "white")
    panel.paste(
        PILImage.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB"), (0, 0)
    )
    _draw_legend(panel, lines, size, 0, map_height)
    out = io.BytesIO()
    panel.save(out, format="PNG")
    return out.getvalue()


def _tile(pngs: Sequence[bytes], per_row: int, size: int) -> bytes:
    rows = (len(pngs) + per_row - 1) // per_row
    cols = min(per_row, len(pngs))
    canvas = PILImage.new("RGB", (cols * size, rows * size), "white")
    for i, data in enumerate(pngs):
        tile = PILImage.open(io.BytesIO(data)).convert("RGB")
        canvas.paste(tile, ((i % per_row) * size, (i // per_row) * size))
    out = io.BytesIO()
    canvas.save(out, format="PNG", optimize=True)
    return out.getvalue()


def draw_grid(
    smiles: Sequence[str],
    legends: Sequence[str] | None = None,
    highlight: Highlight = "none",
    smarts: str | None = None,
    reference: str | None = None,
    size: int = 300,
    per_row: int = 4,
) -> bytes:
    """
    Draw up to 24 molecules as one PNG grid.

    Args:
        smiles: Molecules to draw.
        legends: One caption per molecule (defaults to none). Captions wrap to
            three lines at a fixed font size; longer text ends in an ellipsis.
        highlight: ``none``, ``smarts`` (needs ``smarts``), ``diff`` or
            ``similarity_map`` (both need ``reference``).
        smarts: Pattern to highlight in ``smarts`` mode.
        reference: SMILES to compare against in ``diff`` / ``similarity_map``.
        size: Pixel width and height of each molecule panel (150-600).
        per_row: Panels per row (1-8).

    Returns:
        PNG bytes.
    """
    if not 1 <= len(smiles) <= MAX_MOLECULES:
        raise InvalidInput(f"Draw between 1 and {MAX_MOLECULES} molecules")
    if not 150 <= size <= 600:
        raise InvalidInput("size must be between 150 and 600 pixels")
    if not 1 <= per_row <= 8:
        raise InvalidInput("per_row must be between 1 and 8")
    if legends is not None and len(legends) != len(smiles):
        raise InvalidInput("Give one legend per molecule, or none")
    mols = _parse(smiles)
    labels = list(legends) if legends is not None else [""] * len(mols)

    if highlight in ("diff", "similarity_map"):
        if not reference:
            raise InvalidInput(f"highlight={highlight!r} needs a reference SMILES")
        (ref,) = _parse([reference])
    if highlight == "smarts" and not smarts:
        raise InvalidInput("highlight='smarts' needs a SMARTS pattern")
    if smarts and highlight != "smarts":
        raise InvalidInput(
            "smarts is only used with highlight='smarts'; set that or drop smarts"
        )

    if highlight == "similarity_map":
        total = sum(m.GetNumAtoms() for m in mols)
        if total > MAX_SIMILARITY_MAP_ATOMS:
            raise InvalidInput(
                f"Similarity maps of {total:,} atoms in one request; the limit is "
                f"{MAX_SIMILARITY_MAP_ATOMS:,}. Draw fewer or smaller molecules."
            )
        # Only to align depictions to the shared core.
        diff_highlights([m for m in mols if m.GetNumAtoms() <= ALIGN_MAX_ATOMS], ref)
        captions = [_legend_lines(label, size) for label in labels]
        caption_height = max(map(_legend_height, captions))
        panels = [
            _similarity_map_png(ref, mol, size, lines, caption_height)
            for mol, lines in zip(mols, captions, strict=True)
        ]
        return _tile(panels, per_row, size)

    atom_lists: list[list[int]] | None = None
    bond_lists: list[list[int]] | None = None
    if highlight == "smarts":
        atom_lists, bond_lists = smarts_highlights(mols, smarts or "")
    elif highlight == "diff":
        atom_lists, bond_lists, not_computed = diff_highlights(mols, ref)
        for position in not_computed:
            label = labels[position]
            # Keep the scientific warning visible even when the user's caption is cut.
            labels[position] = f"{NOT_COMPUTED}\n{label}" if label else NOT_COMPUTED
    elif highlight != "none":
        raise InvalidInput(f"Unknown highlight mode {highlight!r}")

    captions = [_legend_lines(label, size) for label in labels]
    caption_height = max(map(_legend_height, captions))
    molecule_height = size - caption_height
    cols = min(per_row, len(mols))
    png = Draw.MolsToGridImage(  # type: ignore[no-untyped-call]
        mols,
        molsPerRow=cols,
        subImgSize=(size, molecule_height),
        legends=[""] * len(mols),
        highlightAtomLists=atom_lists,
        highlightBondLists=bond_lists,
        returnPNG=True,
        drawOptions=_draw_options(),
    )
    if not caption_height:
        return bytes(png)
    molecules = PILImage.open(io.BytesIO(png)).convert("RGB")
    rows = (len(mols) + cols - 1) // cols
    canvas = PILImage.new("RGB", (cols * size, rows * size), "white")
    for i, lines in enumerate(captions):
        x, row = (i % cols) * size, i // cols
        molecule = molecules.crop(
            (x, row * molecule_height, x + size, (row + 1) * molecule_height)
        )
        canvas.paste(molecule, (x, row * size))
        _draw_legend(canvas, lines, size, x, row * size + molecule_height)
    out = io.BytesIO()
    canvas.save(out, format="PNG", optimize=True)
    return out.getvalue()
