# -*- coding: utf-8 -*-

"""check_structure and hypervalent species whose SMILES RDKit's valence rules
refuse (FBr(F)F, FBr(F)(F)(F)F, Cl[Cl-]Cl): checked as written, not failed
(halogen H4, ChemAI 6103: BrF3 and BrF5 "changed while optimized")."""

import pytest

from seamm_thermochemistry.fragment_store import check_structure

pytest.importorskip("rdkit")


def brf3():
    """T-shaped BrF3: two axial F at 1.81 Å, one equatorial at 1.72 Å."""
    return ["Br", "F", "F", "F"], [
        [0.0, 0.0, 0.0],
        [1.81, 0.0, 0.0],
        [-1.81, 0.0, 0.0],
        [0.0, 1.72, 0.0],
    ]


def brf5(collapsed=False):
    """Square-pyramidal BrF5: apical F at 1.69 Å, four basal at 1.78 Å."""
    xyz = [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.69],
        [1.77, 0.0, -0.15],
        [-1.77, 0.0, -0.15],
        [0.0, 1.77, -0.15],
        [0.0, -1.77, -0.15],
    ]
    if collapsed:  # two basal fluorines almost on top of each other
        xyz[3] = [1.60, 0.30, -0.15]
    return ["Br", "F", "F", "F", "F", "F"], xyz


def test_hypervalent_targets_are_checked_as_written():
    for (symbols, xyz), species in (
        (brf3(), "FBr(F)F"),
        (brf5(), "FBr(F)(F)(F)F"),
    ):
        notes = []
        assert check_structure(symbols, xyz, species, 0, 1, notes=notes) is None
        assert len(notes) == 1 and "relaxed" in notes[0]


def test_an_anion_with_a_hypervalent_centre():
    symbols = ["Cl", "Cl", "Cl"]
    xyz = [[0.0, 0.0, 0.0], [2.30, 0.0, 0.0], [-2.30, 0.0, 0.0]]
    notes = []
    assert check_structure(symbols, xyz, "Cl[Cl-]Cl", -1, 1, notes=notes) is None
    assert notes
    # the charge is still checked
    assert "charge" in check_structure(symbols, xyz, "Cl[Cl-]Cl", 0, 1)


def test_ligands_on_top_of_each_other_are_still_caught():
    symbols, xyz = brf5(collapsed=True)
    problem = check_structure(symbols, xyz, "FBr(F)(F)(F)F", 0, 1)
    assert problem is not None


def test_wrong_atoms_or_a_garbled_smiles_are_still_problems():
    symbols, xyz = brf3()
    assert "atoms" in check_structure(symbols, xyz, "FBr(F)(F)(F)F", 0, 1)
    assert "cannot" not in (check_structure(symbols, xyz, "FBr(F)F", 0, 1) or "")
    assert "read" in check_structure(symbols, xyz, "F[Br(F", 0, 1)


def test_a_hypervalent_radical_needs_an_even_multiplicity():
    """ClF2 (F[Cl]F, 35 electrons) is a doublet: RDKit perceives no radical on
    the hypervalent Cl, so the parity comes from the electrons."""
    from seamm_thermochemistry import cbh

    assert cbh.ground_state_multiplicity("F[Cl]F") == 2
    assert cbh.ground_state_multiplicity("FBr(F)F") == 1  # 62 electrons
    assert cbh.ground_state_multiplicity("[CH3]") == 2  # unchanged
    assert cbh.ground_state_multiplicity("C") == 1
    symbols = ["Cl", "F", "F"]
    xyz = [[0.0, 0.0, 0.0], [1.70, 0.0, 0.0], [-1.70, 0.0, 0.0]]
    assert check_structure(symbols, xyz, "F[Cl]F", 0, 2) is None
    assert "multiplicity" in check_structure(symbols, xyz, "F[Cl]F", 0, 1)


@pytest.mark.parametrize(
    "smiles, multiplicity",
    [
        # forms the structure's SMILES may take after ORCA (no radical dot)
        ("FClF", 2),
        ("F[Cl]F", 2),
        ("O=Cl=O", 2),  # ClO2
        ("[O][Cl+][O-]", 2),
        ("O=Cl(=O)=O", 2),  # ClO3
        ("[F-].O=Cl=O", 2),  # FClO2-
        ("FBr(F)F", 1),
        ("FI(F)(F)(F)(F)(F)F", 1),
        # carbynes: doublet ground states (X 2Pi), written with three dots
        ("[C]F", 2),
        ("[C]Cl", 2),
        ("[CH]", 2),
    ],
)
def test_ground_state_multiplicity_of_hypervalent_and_carbyne_forms(
    smiles, multiplicity
):
    from seamm_thermochemistry import cbh

    assert cbh.ground_state_multiplicity(smiles) == multiplicity
    assert (cbh.electron_count(smiles) - (multiplicity - 1)) % 2 == 0
