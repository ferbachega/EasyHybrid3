""" Pruning and merging systems that carry pDynamo restraints (pMolecule.Restraint in pdynamo3-eh).

    Every Prune, and some Merge, used to call the constructor with positional arguments, which
    AttributableObject does not take: pruning a restrained system raised TypeError.
    Runs in a separate process, so that it always tests the pDynamo of this repository. """
import os
import subprocess
import sys

import pytest

ROOT    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PDYNAMO = os.path.join(ROOT, "src", "pdynamo3-eh")

CHECK = r"""
import math
import pBabel
from pCore import Clone, Selection
from pMolecule import Restraint as R, RestraintModel, RestraintEnergyModel as E, System
from pMolecule.Restraint import *
from pScientific.Geometry3 import Coordinates3, Vector3
from pSimulation import MergeByAtom, PruneByAtom

assert R.__file__.startswith(PDYNAMO), R.__file__
N = 8
def make():
    s = System.FromAtoms([6] * N)
    s.coordinates3 = Coordinates3.WithExtent(N)
    for i in range(N):
        for j, x in enumerate((1.3 * i, math.sin(2.0 * i), math.cos(3.0 * i))): s.coordinates3[i, j] = x
    ref = Clone(s.coordinates3)
    for i in range(N): ref[i, 0] += 0.1 * (i + 1)
    origin = Vector3.Null()
    h, a = E.Harmonic(1.0, 50.0), E.Harmonic(10.0, 5.0, 360.0)
    new = {
        "distance": RestraintDistance.WithOptions(energyModel=h, point1=2, point2=5),
        "multiple": RestraintMultipleDistance.WithOptions(energyModel=h, distances=[[2, 5, 1.0], [5, 6, -1.0]]),
        "dot":      RestraintAngleDotProduct.WithOptions(energyModel=E.Harmonic(0.2, 5.0), point1=2, point2=5, point3=6),
        "dihedral": RestraintDihedral.WithOptions(energyModel=a, point1=2, point2=4, point3=5, point4=6),
        "oop":      RestraintOutOfPlaneBend.WithOptions(energyModel=h, point1=2, point2=4, point3=5, point4=6),
        "tether":   RestraintTether.WithOptions(energyModel=h, origin=origin, point=4),
        "tethers":  RestraintMultipleTether.WithOptions(energyModel=E.Harmonic(0.0, 9.0), reference=ref,
                                                        selection=Selection.FromIterable([2, 6])),
        "mcec":     RestraintMCEC.WithOptions(energyModel=E.Harmonic(0.3, 5.0), donor=2, acceptor=6,
                                              weights={2: 2.0, 6: 2.0, 5: 0.1}, groups=[(4, 6)]),
    }
    m = RestraintModel()
    s.DefineRestraintModel(m)
    for k, v in new.items(): m[k] = v
    return s

def terms(s):
    g = Coordinates3.WithExtent(len(s.atoms)); g.Set(0.0)
    return {k: v.Energy(s.coordinates3, g)[0] for k, v in s.restraintModel.restraints.items()}

s = make(); old = terms(s)
assert all(abs(e) > 1e-8 for e in old.values()), old

# . all the restrained atoms survive, with other indices: same energies
p = PruneByAtom(s, Selection.FromIterable([1, 2, 4, 5, 6]))
new = terms(p)
assert set(new) == set(old), new
for k in old: assert abs(new[k] - old[k]) < 1e-8, (k, old[k], new[k])
assert (p.restraintModel["distance"].point1, p.restraintModel["distance"].point2) == (1, 3)
assert abs(p.Energy(log=None) - sum(old.values())) < 1e-6

# . the original is untouched
assert terms(s) == old and s.restraintModel["distance"].point2 == 5

# . atom 5 is gone: what needs it goes, the rest stays
p = PruneByAtom(s, Selection.FromIterable([2, 4, 6]))
assert set(p.restraintModel.restraints) == {"tether", "tethers"}, p.restraintModel.restraints

# . nothing restrained survives
p = PruneByAtom(s, Selection.FromIterable([0, 1]))
assert p.restraintModel is None

# . merging: a plain system first, so that the restrained atoms are shifted
plain = System.FromAtoms([6] * 3); plain.coordinates3 = Coordinates3.WithExtent(3); plain.coordinates3.Set(9.0)
m = MergeByAtom(plain, s)
new = terms(m)
assert set(new) == set(old)
for k in old: assert abs(new[k] - old[k]) < 1e-8, (k, old[k], new[k])
assert m.restraintModel["distance"].point1 == 5
print("CHECKED")
"""


def test_restraints_survive_prune_and_merge():
    if not os.path.isdir(PDYNAMO):
        pytest.skip("pdynamo3-eh submodule not present")
    env = dict(os.environ, PYTHONPATH=PDYNAMO, PDYNAMO3_HOME=PDYNAMO,
               PDYNAMO3_PARAMETERS=os.path.join(PDYNAMO, "parameters"))
    run = subprocess.run([sys.executable, "-c", "PDYNAMO = {!r}\n".format(PDYNAMO) + CHECK],
                         env=env, capture_output=True, text=True, timeout=120)
    if "ModuleNotFoundError" in run.stderr or "ImportError" in run.stderr:
        pytest.skip("pdynamo3-eh is not compiled")
    assert "CHECKED" in run.stdout, run.stderr[-3000:]
