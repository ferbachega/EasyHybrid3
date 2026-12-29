"""
DYFF-G2LJ-1.0 (src/ehbackend/dyff_g2lj.py, 2026-11-25): a Lennard-Jones model derived
entirely from a system's own GFN2-xTB calculation (sigma from alpha(0), epsilon from
C6, no UFF value anywhere), built on top of -- but kept deliberately OUT of -- the
src/dyff-1.0eh submodule: a separate, independently versioned potential, so a
DYFF-1.0-EH correction never has to wait on this (or vice versa).

Uses pdynamo.subsystem.pdynamo_system + pdynamo.dyff_edits.dyff_model (both from
src/dyff-1.0eh) only to BUILD the test system -- no fraglib/RDKit dependency, unlike
the DYFF-1.0-EH submodule's own LJ tests (src/dyff-1.0eh/tests/test_dyff_bond_edits.py),
which keeps this test runnable without that extra environment.
"""
import os
import sys

import pytest

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for p in (os.path.join(_REPO, "src"), os.path.join(_REPO, "src", "graphics_engine", "src"),
          os.path.join(_REPO, "src", "dyff-1.0eh")):
    if p not in sys.path:
        sys.path.insert(0, p)
pytest.importorskip("pBabel")


def _methanol_system():
    """ C(0) O(1) H(2,3,4 on C) H(5 on O) -- covers C:Tet, O:Tet, H~C, H~O. """
    import pBabel  # noqa: F401 -- pDynamo import order
    from pdynamo.subsystem import pdynamo_system
    from pdynamo.dyff_edits import dyff_model
    Z = [6, 8, 1, 1, 1, 1]
    bonds = [(0, 1, 1, False), (0, 2, 1, False), (0, 3, 1, False), (0, 4, 1, False), (1, 5, 1, False)]
    xyz = [[0, 0, 0], [1.43, 0, 0], [-0.5, 0.9, 0], [-0.5, -0.9, 0], [-0.5, 0, 1.0], [2.0, 0.9, 0]]
    system = pdynamo_system(Z, bonds, xyz, [0] * len(Z))
    system.DefineMMModel(dyff_model("dyff-1.0"), log=None)
    for i in range(len(Z)):
        system.mmState.charges[i] = 0.0
    return system, Z


def test_dyff_g2lj_label_reads_version_from_the_data_file():
    from ehbackend.dyff_g2lj import dyff_g2lj_label, dyff_g2lj_data
    data = dyff_g2lj_data()
    assert dyff_g2lj_label() == "{}-{}".format(data["label"], data["version"])
    assert dyff_g2lj_label() == "DYFF-G2LJ-1.0"


def test_apply_dyff_g2lj_covers_organic_atoms_with_correct_values():
    from ehbackend.dyff_g2lj import apply_dyff_g2lj, dyff_g2lj_table, DYFF_G2LJ_PREFIX
    system, Z = _methanol_system()
    n = apply_dyff_g2lj(system)
    assert n == len(Z)                      # methanol: every atom is in one of the 39 classes
    assert apply_dyff_g2lj(system) == 0      # idempotent: a second call changes nothing
    table = dyff_g2lj_table()
    state = system.mmState
    full = state.ljParameters.__getstate__()
    carbon = next(i for i, z in enumerate(Z) if z == 6)
    oxygen = next(i for i, z in enumerate(Z) if z == 8)
    h_on_c = next(i for i, z in enumerate(Z) if z == 1 and i != 5)
    h_on_o = 5
    for atom, expected_class in ((carbon, "C:Tet"), (oxygen, "O:Tet"), (h_on_c, "H~C"), (h_on_o, "H~O")):
        key = full["parameterKeys"][state.ljTypeIndices[atom]]
        assert key == DYFF_G2LJ_PREFIX + expected_class
        assert full["sigmas"][state.ljTypeIndices[atom]] == pytest.approx(table[expected_class]["sigma_A"])
        assert full["epsilons"][state.ljTypeIndices[atom]] == pytest.approx(table[expected_class]["epsilon_kcal"] * 4.184)


def test_apply_dyff_g2lj_uncovered_class_keeps_native(monkeypatch):
    """ An atom whose class the table does not cover (simulated by dropping one class)
        is left on its original DYFF-1.0-EH (native, UFF-derived) LJ key. """
    from ehbackend import dyff_g2lj as G

    system, Z = _methanol_system()
    original_key = system.mmState.ljParameters.__getstate__()["parameterKeys"][
        system.mmState.ljTypeIndices[next(i for i, z in enumerate(Z) if z == 8)]]

    table = dict(G.dyff_g2lj_table())
    table.pop("O:Tet")
    data = dict(G.dyff_g2lj_data())
    data["classes"] = table
    monkeypatch.setattr(G, "_DYFF_G2LJ_DATA", data)

    n = G.apply_dyff_g2lj(system)
    oxygen = next(i for i, z in enumerate(Z) if z == 8)
    assert n == len(Z) - 1                   # every atom except the oxygen
    key = system.mmState.ljParameters.__getstate__()["parameterKeys"][system.mmState.ljTypeIndices[oxygen]]
    assert key == original_key
