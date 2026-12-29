"""
pdynamo.dyff_eh_toolkit.prepare_system() (src/ehbackend/dyff_eh_toolkit.py, 2026-11-25):
the thin EasyHybrid-side wrapper around pdynamo.dyff_toolkit.prepare_system()
(src/dyff-1.0eh, no EasyHybrid dependency) that adds the optional DYFF-G2LJ-1.0
non-bonded model (pdynamo.dyff_g2lj, also src/ehbackend/).

Methanol (not in the residue library): exercises the real residue_library.
rest_parameters() path (gas-phase xTB CM5 + Hessian) exactly once, shared by both
lj_model values -- only the non-bonded model differs.
"""
import os
import sys

import pytest

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for p in (os.path.join(_REPO, "src"), os.path.join(_REPO, "src", "dyff-1.0eh"),
          os.path.join(_REPO, "src", "graphics_engine", "src")):
    if p not in sys.path:
        sys.path.insert(0, p)
pytest.importorskip("pBabel")


def _methanol():
    import pBabel  # noqa: F401 -- pDynamo import order
    from pdynamo.subsystem import pdynamo_system
    Z = [6, 8, 1, 1, 1, 1]
    bonds = [(0, 1, 1, False), (0, 2, 1, False), (0, 3, 1, False), (0, 4, 1, False), (1, 5, 1, False)]
    xyz = [[0, 0, 0], [1.43, 0, 0], [-0.5, 0.9, 0], [-0.5, -0.9, 0], [-0.5, 0, 1.0], [2.0, 0.9, 0]]
    return pdynamo_system(Z, bonds, xyz, [0] * len(Z)), Z


def test_prepare_system_native_default():
    from ehbackend.dyff_eh_toolkit import prepare_system
    system, Z = _methanol()
    report = prepare_system(system, solvent=None)
    assert report["lj_model"] == "native"
    assert "n_g2lj" not in report
    full = system.mmState.ljParameters.__getstate__()
    assert "H.polar" in full["parameterKeys"]


def test_prepare_system_g2lj():
    from ehbackend.dyff_eh_toolkit import prepare_system
    system, Z = _methanol()
    report = prepare_system(system, lj_model="g2lj", solvent=None)
    assert report["lj_model"] == "g2lj"
    assert report["n_g2lj"] == len(Z)
    assert report["g2lj_label"] == "DYFF-G2LJ-1.0"
    state = system.mmState
    full = state.ljParameters.__getstate__()
    carbon = next(i for i, z in enumerate(Z) if z == 6)
    key = full["parameterKeys"][state.ljTypeIndices[carbon]]
    assert key == "g2lj:C:Tet"
    system.Energy(log=None)


def test_prepare_system_invalid_lj_model():
    from ehbackend.dyff_eh_toolkit import prepare_system
    system, _ = _methanol()
    with pytest.raises(ValueError):
        prepare_system(system, lj_model="bogus", solvent=None)
