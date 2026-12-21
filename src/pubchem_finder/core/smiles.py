"""Parsing of SMILES that users type, with the explicit hydrogens kept as input."""

from rdkit import Chem


def parse_user_smiles(smiles: str) -> Chem.Mol | None:
    """Parse SMILES and return ``None`` when RDKit refuses it.

    RDKit's default parse drops explicit hydrogens while it removes them, and in
    RDKit 2026.09.1 that moves the direction of a removed H bond onto the
    neighbouring ring bond with the wrong sense: ``[H]/C1=C(/[H])CCCCCC1`` comes out
    as the Z isomer. So hydrogens are removed here, and the bond directions are
    rebuilt from the double-bond stereo.
    """
    params = Chem.SmilesParserParams()
    params.removeHs = False  # type: ignore[assignment]
    parsed: Chem.Mol | None = Chem.MolFromSmiles(smiles, params)
    if parsed is None:
        return None
    mol = Chem.RemoveHs(parsed)
    for bond in mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.SINGLE:
            bond.SetBondDir(Chem.BondDir.NONE)
    Chem.SetDoubleBondNeighborDirections(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol
