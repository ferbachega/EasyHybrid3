"""Continuing a run from its checkpoint must give the same numbers as running it in one go."""
from pathlib import Path

import numpy
import pytest

pytest.importorskip("pCore.BooleanBlock", reason="needs a compiled pDynamo3")
from pBabel import ImportCoordinates3, ImportSystem
# Exercise the checkout even if the shell points at a different pDynamo.
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/pdynamo3-eh/addOns"))
import pBabel  # initialize the pDynamo readers before pMolecule
from pyFENEB import FENEBCoordinate, FENEB_Optimize, LoadResume, FENEBAnalysis

INPUTS = Path(__file__).resolve().parents[1] / "examples" / "tutorials" / "13_feneb_validation" / "inputs"


def _setup(kind):
    if kind == "cartesian":
        system = ImportSystem(str(INPUTS / "cyclohexane" / "cyclohexane_DYFF.pkl"), log=None)
        reference = ImportCoordinates3(str(INPUTS / "cyclohexane" / "chair.pkl"), log=None)
        end = ImportCoordinates3(str(INPUTS / "cyclohexane" / "twistboat.pkl"), log=None)
        coordinates = [FENEBCoordinate.MultipleTether("RC1", [0, 3, 6, 9, 12, 15], 1000.0, reference)]
        a, b = coordinates[0].ValueFromCoordinates(reference), coordinates[0].ValueFromCoordinates(end)
        images = [list(numpy.array(a) + f * (numpy.array(b) - numpy.array(a))) for f in numpy.linspace(0, 1, 5)]
    else:
        system = ImportSystem(str(INPUTS / "alanine_dipeptide_opls" / "ALAD_OPLS_vacuum.pkl"), log=None)
        system.coordinates3 = ImportCoordinates3(str(INPUTS / "alanine_dipeptide_opls" / "C7eq.pkl"), log=None)
        coordinates = [FENEBCoordinate.Dihedral("phi", 4, 6, 8, 14, 0.05), FENEBCoordinate.Dihedral("psi", 6, 8, 14, 16, 0.05)]
        images = [[-90.0 + 20.0 * i, 70.0 - 20.0 * i] for i in range(5)]
    return system, coordinates, images


@pytest.mark.parametrize("kind,remove", [("cartesian", True), ("dihedral", True), ("cartesian", False)])
def test_resume_equals_one_run(tmp_path, kind, remove):
    options = dict(equilibrationSteps=20, productionSteps=60, forceTolerance=1e-9, seed=7,
                   removeRotationTranslation=remove)
    system, coordinates, images = _setup(kind)
    full = FENEB_Optimize(system, coordinates, images, maxIterations=4, restartFile=str(tmp_path / "full.restart"),
                          trajectoryDirectory=str(tmp_path / "full"), **options)
    system, coordinates, images = _setup(kind)
    FENEB_Optimize(system, coordinates, images, maxIterations=2, restartFile=str(tmp_path / "part.restart"),
                   trajectoryDirectory=str(tmp_path / "part"), **options)
    system, _, _ = _setup(kind)
    coordinates, resumed, info = LoadResume(str(tmp_path / "part.restart"))
    assert resumed.get("removeRotationTranslation", True) is remove
    if not remove:
        with pytest.raises(ValueError, match="Incompatible"):
            FENEB_Optimize(system, coordinates, None, maxIterations=2,
                           resumeFrom=str(tmp_path / "part.restart"),
                           **dict(resumed, removeRotationTranslation=True))
    assert info["nextIteration"] == 2 and info["numberOfImages"] == 5
    second = FENEB_Optimize(system, coordinates, None, maxIterations=2, forceTolerance=1e-9,
                            resumeFrom=str(tmp_path / "part.restart"), restartFile=str(tmp_path / "part.restart"),
                            trajectoryDirectory=str(tmp_path / "part"), **resumed)
    numpy.testing.assert_allclose(second["band"].images, full["band"].images, rtol=0, atol=1e-8)
    run = FENEBAnalysis.LoadRun(str(tmp_path / "part"))
    assert list(run.iterations) == [0, 1, 2, 3]


@pytest.mark.parametrize("projection,spacing", [("full", "per_atom"), ("per_atom", "full")])
def test_mixed_spacing_checkpoint(tmp_path, projection, spacing):
    system, coordinates, images = _setup("cartesian")
    path = str(tmp_path / "mixed.restart")
    report = FENEB_Optimize(system, coordinates, images, optimizer="paper",
                            projection=projection, spacingMode=spacing, maxIterations=2,
                            seed=7, equilibrationSteps=20, productionSteps=60, forceTolerance=0.,
                            spacingTolerance=0.001, spacingIterations=50000,
                            restartFile=path, progress=True, log=None)
    assert report["history"][-1]["displacement"] is not None
    assert not report["converged"]
    _, options, _ = LoadResume(path)
    assert options["projection"] == projection
    assert options["spacingMode"] == spacing


@pytest.mark.parametrize("align", [False, True])
def test_alignment_respects_fixed_atoms_on_start_and_resume(tmp_path, align):
    from pCore import Selection

    system, _, _ = _setup("dihedral")  # OPLS alanine dipeptide
    tether = FENEBCoordinate.MultipleTether("rcs", [4, 6, 8, 14, 16], 500., system.coordinates3)
    z = numpy.array(tether.ValueFromCoordinates(system.coordinates3))
    images = [z + shift for shift in (0., .02, .04)]
    path = tmp_path / "aligned.restart"
    opts = dict(maxIterations=1, equilibrationSteps=10, productionSteps=20, seed=5,
                alignImages=align, restartFile=str(path), log=None)
    all_atoms = range(len(system.atoms))
    subset = Selection.FromIterable(all_atoms[:-1])  # Fixed atom outside the RCS.
    if align:
        system.freeAtoms = subset
        original = system.restraintModel
        with pytest.raises(ValueError, match="alignImages.*fixed atoms"):
            FENEB_Optimize(system, [tether], images, **opts)
        assert system.restraintModel is original and not path.exists()

    # An explicit selection containing every atom is unrestricted.
    system.freeAtoms = Selection.FromIterable(all_atoms) if align else subset
    FENEB_Optimize(system, [tether], images, **opts)
    coordinates, resumed, _ = LoadResume(str(path))
    assert resumed["alignImages"] is align
    system, _, _ = _setup("dihedral")
    system.freeAtoms = subset
    kwargs = dict(maxIterations=1, resumeFrom=str(path), restartFile=str(path), log=None, **resumed)
    if align:
        saved = path.read_bytes()
        original = system.restraintModel
        with pytest.raises(ValueError, match="alignImages.*fixed atoms"):
            FENEB_Optimize(system, coordinates, None, **kwargs)
        assert path.read_bytes() == saved and system.restraintModel is original
        system.freeAtoms = None
    result = FENEB_Optimize(system, coordinates, None, **kwargs)
    assert result["history"][-1]["iteration"] == 1
    assert ("alignment" in result["history"][-1]) is align
