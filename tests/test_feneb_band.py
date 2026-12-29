"""Tests for addOns.pyFENEB (src/pdynamo3-eh/addOns/pyFENEB/ -- the vanilla-
pDynamo3 FENEB add-on; see the plan for the full design/context).

Two layers:
  - Pure numpy tests of Band/FIREOptimizer/MeanForce: no pDynamo3 import,
    fast, always run.
  - A small end-to-end smoke test against a real pDynamo3 MM system (the
    same bAla structure used by pDynamo3's own examples/bAlaPhiPsiPMF/),
    skipped if pDynamo3 is not importable.

Because this module lives physically inside src/pdynamo3-eh/addOns/pyFENEB/
-- the vendored pDynamo3 tree -- and that package only ever imports from
pCore/pMolecule/pSimulation + numpy, this test also doubles as the
"portability to vanilla pDynamo3" proof: it adds that same directory's
*parent* (src/pdynamo3-eh/addOns/) to sys.path exactly as it would be added
for a plain pDynamo3 checkout's addOns/ folder, and never imports anything
from EasyHybrid.
"""
import os
import sys

import numpy
import pytest

_TESTS_DIR  = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT  = os.path.dirname(_TESTS_DIR)
_PDYNAMO    = os.environ.get("PDYNAMO3_HOME", os.path.expanduser("~/programs/pDynamo3"))
_VENDORED   = os.path.join(_REPO_ROOT, "src", "pdynamo3-eh")

# Import the add-on under test directly from the checkout, even if another
# test already imported addOns.pyFENEB from an external pDynamo installation.
for _p in (_PDYNAMO, _VENDORED, os.path.join(_VENDORED, "addOns")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

if not os.getenv("PDYNAMO3_PARAMETERS"):
    os.environ["PDYNAMO3_PARAMETERS"] = os.path.join(_VENDORED, "parameters")
if not os.getenv("PDYNAMO3_SCRATCH"):
    os.environ["PDYNAMO3_SCRATCH"] = os.path.join(_VENDORED, "scratch")

pytest.importorskip("pCore")

# . pBabel must be imported before pMolecule (hence before anything in
# . addOns.pyFENEB, which imports pMolecule) to avoid a circular import --
# . same convention as this project's other raw-pDynamo3 tests.
import pBabel                                                           # noqa: E402,F401

from pyFENEB.Band import FENEBBand                               # noqa: E402
from pyFENEB.FENEBCoordinate import (                            # noqa: E402
    FENEBCoordinate, FlattenCoordinateDimensions, FlattenPeriods)
from pyFENEB.FIREOptimizer import FIREOptimizer                  # noqa: E402
from pyFENEB.MeanForce import Drift, Mean, MannKendall           # noqa: E402

#=======================================================================================
# . Pure numpy tests (no pDynamo3 needed).
#=======================================================================================
def test_tangent_matches_straight_line_direction():
    # . A perfectly straight, evenly spaced 1D band: the tangent at the
    # . middle image must point exactly along the line.
    images = [ [0.0], [1.0], [2.0], [3.0] ]
    band   = FENEBBand(images)
    t      = band.Tangent(1)
    assert numpy.allclose(t, [1.0])
    t2 = band.Tangent(2)
    assert numpy.allclose(t2, [1.0])


def test_image_force_removes_parallel_component_on_straight_band():
    # . On a straight band, a force purely along the tangent must be fully
    # . removed by the perpendicular projection (with zero spring constant
    # . and equal spacing, the residual force is exactly zero).
    images = [ [0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0] ]
    band   = FENEBBand(images, springForceConstant=0.0)
    g = band.ImageForce(1, force=[5.0, 0.0])
    assert numpy.allclose(g, [0.0, 0.0], atol=1e-10)
    # . A purely perpendicular force must survive unchanged.
    g2 = band.ImageForce(1, force=[0.0, 3.0])
    assert numpy.allclose(g2, [0.0, 3.0], atol=1e-10)


def test_spring_force_pulls_toward_equal_spacing():
    # . Image 1 is closer to image 0 than image 2 is to image 1 -- the
    # . Henkelman-Jonsson spring correction must push image 1 in the
    # . direction that would equalize the spacing (i.e. away from image 0,
    # . along +tangent), with zero "real" force.
    images = [ [0.0], [1.0], [4.0], [7.0] ]  # . distances1 = [1, 3, 3, 0]
    band   = FENEBBand(images, springForceConstant=1.0)
    g = band.ImageForce(1, force=[0.0])
    # . distances1[1] - distances1[0] = 3 - 1 = 2 > 0 -> image 1 must be
    # . pushed FORWARD (+tangent): g is a force, so g[0] > 0.
    assert g[0] > 0.0


#=======================================================================================
# . Periodic coordinates (see FENEBBand.__init__'s own docstring): found
# . live validating this project's FENEB wiring on alanine dipeptide's Phi/
# . Psi dihedrals -- the band's Distances/Tangent did raw subtraction with
# . no period awareness, so an image pushed across its own +/-180 degree
# . wrap boundary looked ~360 degrees away from its neighbour instead of a
# . few degrees, corrupting that image's (and then its neighbours') spring
# . force/tangent every subsequent iteration.
#=======================================================================================
def test_distances_wraps_a_periodic_coordinate_across_the_boundary():
    # . Images at 179 and -179 degrees are 2 degrees apart on a period-360
    # . coordinate, not 358.
    images = [ [179.0], [-179.0] ]
    band   = FENEBBand(images, periods=[360.0])
    d = band.Distances()
    assert d[0] == pytest.approx(2.0)


def test_distances_matches_plain_subtraction_without_periods():
    images = [ [179.0], [-179.0] ]
    band   = FENEBBand(images, periods=None)
    d = band.Distances()
    assert d[0] == pytest.approx(358.0)


def test_tangent_wraps_a_periodic_coordinate_across_the_boundary():
    # . A straight, evenly-spaced band that happens to cross the +/-180
    # . wrap: 170 -> 179 -> -172 (i.e. ... 170, 179, 188 unwrapped, each 9
    # . degrees apart) -- the tangent at the middle image must still point
    # . along the true (short, 9-degree) direction, not get thrown off by
    # . the wrap.
    images = [ [170.0], [179.0], [-172.0] ]
    band   = FENEBBand(images, periods=[360.0])
    t = band.Tangent(1)
    assert numpy.allclose(t, [1.0], atol=1e-9)


def test_image_force_on_a_periodic_coordinate_matches_the_unwrapped_case():
    # . Same geometry as test_spring_force_pulls_toward_equal_spacing, just
    # . shifted so it straddles the wrap boundary -- the force must come out
    # . identical either way once periods correctly unwraps it.
    plain  = FENEBBand([ [0.0], [1.0], [4.0], [7.0] ], springForceConstant=1.0)
    gPlain = plain.ImageForce(1, force=[0.0])

    wrapped = FENEBBand([ [176.0], [177.0], [180.0], [-177.0] ], springForceConstant=1.0, periods=[360.0])
    gWrapped = wrapped.ImageForce(1, force=[0.0])
    assert gWrapped[0] == pytest.approx(gPlain[0])


def test_periods_of_all_zero_or_none_behaves_like_no_periods():
    images = [ [0.0, 1.0], [1.0, 2.0], [2.0, 3.0] ]
    plain    = FENEBBand(images)
    noPeriod = FENEBBand(images, periods=[None, 0.0])
    assert numpy.allclose(plain.Distances(), noPeriod.Distances())
    assert numpy.allclose(plain.Tangent(1), noPeriod.Tangent(1))


def test_mixed_periodic_and_non_periodic_coordinates():
    # . Coordinate 0 periodic (e.g. a dihedral), coordinate 1 not (e.g. a
    # . distance) -- only the periodic component should ever be unwrapped.
    images = [ [179.0, 2.0], [-179.0, 5.0] ]
    band   = FENEBBand(images, periods=[360.0, None])
    d = band.Distances()
    # . sqrt(2^2 + 3^2), not sqrt(358^2 + 3^2).
    assert d[0] == pytest.approx((2.0 ** 2 + 3.0 ** 2) ** 0.5)


def test_terminal_images_are_frozen_by_default():
    images = [ [0.0], [1.0], [2.0] ]
    band   = FENEBBand(images, fixedTerminalImages=True)
    assert numpy.allclose(band.ImageForce(0, force=[9.0]), [0.0])
    assert numpy.allclose(band.ImageForce(2, force=[9.0]), [0.0])
    assert band.ActiveImages() == [1]


def test_fire_optimizer_moves_in_force_direction_and_converges_quadratic():
    # . Minimize a simple quadratic bowl f(x) = 0.5*k*(x - x*)^2 with
    # . force = -grad = -k*(x - x*): FIRE should drive the RMS force to
    # . (near) zero within a modest number of steps.
    target     = numpy.array([3.0, -2.0])
    k          = 1.0
    optimizer  = FIREOptimizer(maximumStep=0.1)
    state      = optimizer.NewState([0.0, 0.0])
    rms        = None
    for _ in range(500):
        g   = -k * (state.x - target)
        rms = numpy.sqrt(numpy.mean(g ** 2))
        optimizer.Step(state, g)
    assert rms < 1.0e-3
    assert numpy.allclose(state.x, target, atol=1.0e-2)


def test_mean_force_diagnostics():
    assert Mean([1.0, 2.0, 3.0]) == pytest.approx(2.0)
    # . A clear upward drift: second half mean well above first half.
    series = [0.0] * 10 + [10.0] * 10
    assert Drift(series) == pytest.approx(10.0)
    # . Flat/noisy series: Mann-Kendall |z| should be small.
    flat = list(numpy.random.RandomState(0).normal(0.0, 1.0, 200))
    assert abs(MannKendall(flat)) < 4.0
    # . Strictly increasing series: Mann-Kendall |z| should be large.
    increasing = list(range(100))
    assert abs(MannKendall(increasing)) > 4.0


#=======================================================================================
# . End-to-end smoke test against a real pDynamo3 MM system.
#=======================================================================================
from pMolecule         import RestraintModel, System                   # noqa: E402
from pMolecule.MMModel import MMModelOPLS                              # noqa: E402
from pMolecule.NBModel import NBModelFull                              # noqa: E402
from pBabel            import ImportSystem                             # noqa: E402
from pSimulation       import ConjugateGradientMinimize_SystemGeometry  # noqa: E402

from pyFENEB import FENEB_Optimize, FENEBCoordinate              # noqa: E402

_BALA_MOL = os.path.join(_PDYNAMO, "examples", "bAlaPhiPsiPMF", "data", "bala_c7eq.mol")


def _make_bala_system():
    system  = ImportSystem(_BALA_MOL)
    system.DefineMMModel(MMModelOPLS.WithParameterSet("bookSmallExamples"))
    system.DefineNBModel(NBModelFull.WithDefaults())
    system.Energy(doGradients=True)
    ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=500,
                                              logFrequency=0, rmsGradientTolerance=0.5,
                                              log=None)
    return system


@pytest.mark.skipif(not os.path.exists(_BALA_MOL), reason="pDynamo3 example data not found")
def test_feneb_optimize_smoke():
    system = _make_bala_system()
    phiAtomIndices = (4, 6, 8, 14)
    phi0 = system.coordinates3.Dihedral(*phiAtomIndices)

    coordinate = FENEBCoordinate.Dihedral("Phi", *phiAtomIndices, forceConstant=0.05,
                                           referenceValue=phi0)
    # . A tiny 3-image band spanning a modest +/-20 degree range around the
    # . minimized structure's own Phi value -- this is a smoke test of the
    # . mechanics (runs end-to-end, produces finite numbers, the active
    # . image's RMS force is not pathologically huge), not a converged PMF.
    images = [ [phi0 - 20.0], [phi0], [phi0 + 20.0] ]

    # . With a single collective variable the "perpendicular" NEB force is
    # . always exactly zero (there is no direction orthogonal to a 1D
    # . tangent), so this band would trivially "converge" after iteration 0
    # . under any forceTolerance >= 0 -- use a negative one so all 3
    # . iterations actually run and exercise the sampling pipeline.
    report = FENEB_Optimize(system, [coordinate], images, maxIterations=3,
                             equilibrationSteps=200, productionSteps=300,
                             timeStep=0.001, temperature=300.0,
                             forceTolerance=-1.0,
                             restartFile=None, log=None)

    assert len(report["history"]) == 3
    for entry in report["history"]:
        rms = entry["rmsForce"]
        assert numpy.isfinite(rms)
        for imageData in entry["images"].values():
            for perCoordinate in imageData["sampled"].values():
                assert numpy.isfinite(perCoordinate["mean"])
                assert numpy.isfinite(perCoordinate["dedvMean"])
                assert perCoordinate["n"] >= 300  # . integrator logs step 0 too


@pytest.mark.skipif(not os.path.exists(_BALA_MOL), reason="pDynamo3 example data not found")
def test_feneb_optimize_writes_trajectories(tmp_path):
    from pBabel import ImportTrajectory, SystemRestraintTrajectoryDataHandler  # noqa: E402

    system = _make_bala_system()
    phiAtomIndices = (4, 6, 8, 14)
    psiAtomIndices = (6, 8, 14, 16)
    phi0 = system.coordinates3.Dihedral(*phiAtomIndices)
    psi0 = system.coordinates3.Dihedral(*psiAtomIndices)

    phiCoordinate = FENEBCoordinate.Dihedral("Phi", *phiAtomIndices, forceConstant=0.05, referenceValue=phi0)
    psiCoordinate = FENEBCoordinate.Dihedral("Psi", *psiAtomIndices, forceConstant=0.05, referenceValue=psi0)
    # . A genuine 2D band, so the active image actually has something to
    # . sample on both coordinates.
    images = [ [phi0 - 20.0, psi0 - 10.0], [phi0, psi0], [phi0 + 20.0, psi0 + 10.0] ]

    trajectoryDirectory = str(tmp_path / "feneb_traj")
    report = FENEB_Optimize(system, [phiCoordinate, psiCoordinate], images, maxIterations=2,
                             equilibrationSteps=50, productionSteps=100, timeStep=0.001,
                             forceTolerance=-1.0, restartFile=None,
                             trajectoryDirectory=trajectoryDirectory,
                             writeTrajectoriesEveryIteration=True, log=None)

    # . "Latest" files (overwritten each iteration) plus per-iteration ones.
    # . Images 0 and 2 are the fixed terminal images: FENEB_Optimize samples
    # . them too (for full WHAM window coverage along the whole path) once
    # . trajectoryDirectory is set, even though they are never moved by the
    # . band optimizer itself. band.ptGeo stays at the top level (no
    # . Umbrella-Sampling analogue); .ptRes/.ptGeo per-window data lives in
    # . "data_collection"/"data_collection_traj" as "window<N>.ptRes"/".ptGeo",
    # . the same folder name and file naming Umbrella Sampling's own windows
    # . use, so this folder can be opened directly in the Umbrella Sampling
    # . Browser.
    assert { "band.ptGeo", "band_iter_000.ptGeo", "band_iter_001.ptGeo",
             "data_collection", "data_collection_traj" } <= set(os.listdir(trajectoryDirectory))

    dataCollectionDirectory     = os.path.join(trajectoryDirectory, "data_collection")
    dataCollectionTrajDirectory = os.path.join(trajectoryDirectory, "data_collection_traj")
    expectedRes = { "window0.ptRes", "window1.ptRes", "window2.ptRes" }
    assert expectedRes <= set(os.listdir(dataCollectionDirectory))
    assert { "window1_iter_000.ptRes", "window1_iter_001.ptRes" } <= set(
        os.listdir(os.path.join(dataCollectionDirectory, "iterations")))
    expectedGeo = { "window0.ptGeo", "window1.ptGeo", "window2.ptGeo" }
    assert expectedGeo <= set(os.listdir(dataCollectionTrajDirectory))
    assert { "window1_iter_000.ptGeo", "window1_iter_001.ptGeo" } <= set(
        os.listdir(os.path.join(dataCollectionTrajDirectory, "iterations")))

    # . All three windows' restraint trajectories are WHAM-ready together.
    handlerAll = SystemRestraintTrajectoryDataHandler.FromTrajectoryPaths([
        os.path.join(dataCollectionDirectory, "window{:d}.ptRes".format(i)) for i in range(3) ])
    assert handlerAll.numberOfWindows == 3
    assert handlerAll.windowPoints == [ 101, 101, 101 ]

    # . The companion geometry trajectory (default ptGeoFrequency=100, 100
    # . production steps -> a couple of frames) is readable.
    geoTrajectory = ImportTrajectory(os.path.join(dataCollectionTrajDirectory, "window1.ptGeo"), system)
    assert len(geoTrajectory) >= 1

    # . band.ptGeo: one frame per image, readable, in the right ballpark.
    # . (Not an exact match to band.images[1]: that frame is the structure
    # . actually sampled during the *last* iteration's restrained MD, which
    # . both fluctuates thermally around its target and was recorded before
    # . that same iteration's FIRE step moved the target for next time.)
    geometryTrajectory = ImportTrajectory(os.path.join(trajectoryDirectory, "band.ptGeo"), system)
    assert len(geometryTrajectory) == len(images)
    geometryTrajectory.RestoreOwnerData(index=1)
    assert numpy.isfinite(system.coordinates3.Dihedral(*phiAtomIndices))
    assert numpy.isfinite(system.coordinates3.Dihedral(*psiAtomIndices))
    assert abs(system.coordinates3.Dihedral(*phiAtomIndices) - phi0) < 90.0
    assert abs(system.coordinates3.Dihedral(*psiAtomIndices) - psi0) < 90.0

    # . window1.ptRes (under data_collection/): WHAM-ready, readable,
    # . with both labels and finite data -- already proven to exist via
    # . handlerAll above; this just checks the single-window read path too.
    handler = SystemRestraintTrajectoryDataHandler.FromTrajectoryPaths(
        [ os.path.join(dataCollectionDirectory, "window1.ptRes") ])
    assert handler.labels == [ "Phi", "Psi" ]
    assert handler.windowPoints == [ 101 ]  # . 100 production steps + step 0.
    assert all(numpy.isfinite(handler.data))


def _record_worker_setup(imageSystem, image):
    """Module-level (picklable) workerSetup callback for the parallel test
    below -- records which image it ran for by appending to a plain text
    file (the one way to observe a call made inside a forked worker
    process from the parent's own assertions afterwards)."""
    with open(_WorkerSetupLogPath[0], "a") as handle:
        handle.write("{:d}\n".format(image))


_WorkerSetupLogPath = [ None ]  # . set by the test below before FENEB_Optimize runs.


@pytest.mark.skipif(not os.path.exists(_BALA_MOL), reason="pDynamo3 example data not found")
def test_feneb_optimize_parallel_matches_sequential_shape(tmp_path):
    """numberOfProcesses=2 must produce the exact same folder/file layout
    as the sequential path (same naming, same frame counts) and must call
    workerSetup once per sampled image per iteration -- the actual sampled
    *values* are not compared to a sequential run bit-for-bit: restrained
    MD draws thermal velocities every segment, so two runs (parallel or
    not) are never bit-identical to begin with; what parallelization must
    not change is the band's bookkeeping."""
    from pBabel import SystemRestraintTrajectoryDataHandler  # noqa: E402

    system = _make_bala_system()
    phiAtomIndices = (4, 6, 8, 14)
    phi0 = system.coordinates3.Dihedral(*phiAtomIndices)
    phiCoordinate = FENEBCoordinate.Dihedral("Phi", *phiAtomIndices, forceConstant=0.05, referenceValue=phi0)
    images = [ [phi0 - 20.0], [phi0], [phi0 + 20.0] ]

    trajectoryDirectory = str(tmp_path / "feneb_parallel_traj")
    _WorkerSetupLogPath[0] = str(tmp_path / "worker_setup.log")

    report = FENEB_Optimize(system, [phiCoordinate], images, maxIterations=2,
                             equilibrationSteps=20, productionSteps=40, timeStep=0.001,
                             forceTolerance=-1.0, restartFile=None,
                             trajectoryDirectory=trajectoryDirectory,
                             numberOfProcesses=2, workerSetup=_record_worker_setup, log=None)

    assert report["band"].numberOfImages == 3
    # . Every image is sampled (trajectoryDirectory is set -> fixed
    # . terminal images are sampled too, for WHAM coverage) on both of the
    # . 2 iterations -- 6 calls total, regardless of which of the 2 worker
    # . processes actually ran each one.
    with open(_WorkerSetupLogPath[0]) as handle:
        calls = sorted(int(line) for line in handle if line.strip())
    assert calls == sorted([0, 1, 2] * 2)

    dataCollectionDirectory     = os.path.join(trajectoryDirectory, "data_collection")
    dataCollectionTrajDirectory = os.path.join(trajectoryDirectory, "data_collection_traj")
    assert { "window0.ptRes", "window1.ptRes", "window2.ptRes" } <= set(os.listdir(dataCollectionDirectory))
    assert { "window0.ptGeo", "window1.ptGeo", "window2.ptGeo" } <= set(os.listdir(dataCollectionTrajDirectory))

    handler = SystemRestraintTrajectoryDataHandler.FromTrajectoryPaths(
        [ os.path.join(dataCollectionDirectory, "window{:d}.ptRes".format(i)) for i in range(3) ])
    assert handler.numberOfWindows == 3
    assert handler.windowPoints == [ 41, 41, 41 ]  # . 40 production steps + step 0, each window.
    assert all(numpy.isfinite(handler.data))


#=======================================================================================
# . MultipleTether: the paper's own literal RCS (a subset of the system's raw
# . Cartesian coordinates, not a derived scalar collective variable -- see
# . FENEBCoordinate.MultipleTether's own docstring). A FENEBCoordinate of
# . this kind has dimension = 3*len(atomIndices) instead of 1, so every
# . flat per-image vector built from a mix of ordinary (scalar) and
# . MultipleTether coordinates needs FlattenCoordinateDimensions/
# . FlattenPeriods instead of one slot per coordinate.
#=======================================================================================
def test_flatten_coordinate_dimensions_mixed_sizes():
    system = _make_bala_system()
    phiAtomIndices = (4, 6, 8, 14)
    phi0 = system.coordinates3.Dihedral(*phiAtomIndices)
    phiCoordinate = FENEBCoordinate.Dihedral("Phi", *phiAtomIndices, forceConstant=0.05, referenceValue=phi0)
    tetherCoordinate = FENEBCoordinate.MultipleTether("Tether", [0, 1], 10.0, system.coordinates3)

    slices = FlattenCoordinateDimensions([phiCoordinate, tetherCoordinate])
    assert slices == [slice(0, 1), slice(1, 7)]  # . 1 (dihedral) + 3*2 (two tethered atoms)


def test_flatten_periods_mixed():
    system = _make_bala_system()
    phiAtomIndices = (4, 6, 8, 14)
    phiCoordinate = FENEBCoordinate.Dihedral("Phi", *phiAtomIndices, forceConstant=0.05)
    tetherCoordinate = FENEBCoordinate.MultipleTether("Tether", [0, 1], 10.0, system.coordinates3)

    periods = FlattenPeriods([phiCoordinate, tetherCoordinate])
    assert periods == [360.0] + [None] * 6


def test_multiple_tether_dimension_and_value():
    system = _make_bala_system()
    coordinate = FENEBCoordinate.MultipleTether("Tether", [0, 1], 10.0, system.coordinates3)
    assert coordinate.dimension == 6  # . 3 * 2 atoms

    expected = [ system.coordinates3[i, k] for i in (0, 1) for k in range(3) ]
    assert coordinate.Value(system) == pytest.approx(expected)
    assert coordinate.ValueFromCoordinates(system.coordinates3) == pytest.approx(expected)


def test_multiple_tether_set_and_get_reference_round_trip():
    system = _make_bala_system()
    coordinate = FENEBCoordinate.MultipleTether("Tether", [0, 1], 10.0, system.coordinates3)
    restraintModel = RestraintModel()
    restraintModel["Tether"] = coordinate.restraint
    system.DefineRestraintModel(restraintModel)

    newReference = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
    coordinate.SetReference(system, newReference)
    assert coordinate.GetReference(system) == pytest.approx(newReference)


def test_multiple_tether_dedv_matches_harmonic_gradient_against_live_reference():
    """Dedv for a MultipleTether coordinate must use THIS image's own live
    reference (as every coordinate now does), with pDynamo3's Harmonic
    convention E = k r^2, i.e. dE/dx = 2 k dx."""
    system = _make_bala_system()
    coordinate = FENEBCoordinate.MultipleTether("Tether", [0, 1], 10.0, system.coordinates3)
    restraintModel = RestraintModel()
    restraintModel["Tether"] = coordinate.restraint
    system.DefineRestraintModel(restraintModel)

    target = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
    coordinate.SetReference(system, target)
    value = [1.5, 2.0, 3.0, 4.0, 5.0, 7.0]
    dedv = coordinate.Dedv(value, system=system)
    expected = [2.0 * 10.0 * (v - t) for v, t in zip(value, target)]
    assert dedv == pytest.approx(expected)


def test_multiple_tether_dedv_requires_system():
    system = _make_bala_system()
    coordinate = FENEBCoordinate.MultipleTether("Tether", [0, 1], 10.0, system.coordinates3)
    with pytest.raises(ValueError):
        coordinate.Dedv([1.0] * 6)


@pytest.mark.skipif(not os.path.exists(_BALA_MOL), reason="pDynamo3 example data not found")
def test_feneb_optimize_smoke_with_multiple_tether_coordinate():
    """A band mixing an ordinary scalar coordinate (Dihedral) with the
    paper's own literal Cartesian-RCS coordinate (MultipleTether) must run
    end to end through the exact same FENEB_Optimize/ImageSampler/
    FlattenCoordinateDimensions/FlattenPeriods machinery as an all-scalar
    band, producing finite per-component (not just per-coordinate) values
    and gradients."""
    system = _make_bala_system()
    phiAtomIndices = (4, 6, 8, 14)
    phi0 = system.coordinates3.Dihedral(*phiAtomIndices)
    phiCoordinate = FENEBCoordinate.Dihedral("Phi", *phiAtomIndices, forceConstant=0.05, referenceValue=phi0)
    tetherAtoms = [0, 1]
    tetherCoordinate = FENEBCoordinate.MultipleTether("Tether", tetherAtoms, 20.0, system.coordinates3)
    tetherValue0 = tetherCoordinate.Value(system)

    coordinates = [phiCoordinate, tetherCoordinate]
    images = [
        [phi0 - 10.0] + tetherValue0,
        [phi0]        + tetherValue0,
        [phi0 + 10.0] + tetherValue0,
    ]

    report = FENEB_Optimize(system, coordinates, images, maxIterations=3,
                             equilibrationSteps=200, productionSteps=300,
                             timeStep=0.001, temperature=300.0,
                             forceTolerance=-1.0,
                             restartFile=None, log=None)

    assert report["band"].dimension == 1 + 3 * len(tetherAtoms)
    assert len(report["history"]) == 3
    # . improved tangent (default) samples every image -> averaged profile
    profile = report["profile"]
    assert profile is not None and profile["iterations"] == 3
    assert len(profile["A"]) == len(images) and profile["A"][0] == 0.0
    assert all(numpy.isfinite(profile["AStd"]))
    assert all(numpy.isfinite(h["noise"]) and h["noise"] > 0.0 for h in report["history"])
    for entry in report["history"]:
        assert numpy.isfinite(entry["rmsForce"])
        for imageData in entry["images"].values():
            for label, perCoordinate in imageData["sampled"].items():
                assert all(numpy.isfinite(perCoordinate["mean"]))
                assert all(numpy.isfinite(perCoordinate["dedvMean"]))
                dimension = 1 if label == "Phi" else 3 * len(tetherAtoms)
                assert len(perCoordinate["mean"]) == dimension
                assert len(perCoordinate["dedvMean"]) == dimension
                assert perCoordinate["n"] >= 300


#=======================================================================================
# . Regressions (2026-11-25): sign/units/indexing bugs found investigating the
# . non-converging cyclohexane (cartesian_tether) runs.
#=======================================================================================
class _FakeSystem:
    def __init__(self, label, restraint):
        self.restraintModel = { label: restraint }


def test_multiple_tether_reference_is_indexed_by_atom():
    # . RestraintMultipleTether.Energy reads reference[atomIndex] -- the
    # . target of atom 3 must land in row 3, not in row 1.
    from pScientific.Geometry3 import Coordinates3                      # noqa: E402
    ref = Coordinates3.WithExtent(6); ref.Set(0.0)
    c = FENEBCoordinate.MultipleTether("T", [0, 3, 5], 100.0, ref)
    s = _FakeSystem("T", c.restraint)
    c.SetReference(s, [1, 1, 1, 3, 3, 3, 5, 5, 5])
    assert [ c.restraint.reference[3, k] for k in range(3) ] == [3.0, 3.0, 3.0]
    assert [ c.restraint.reference[5, k] for k in range(3) ] == [5.0, 5.0, 5.0]
    assert [ c.restraint.reference[1, k] for k in range(3) ] == [0.0, 0.0, 0.0]
    assert c.GetReference(s) == [1, 1, 1, 3, 3, 3, 5, 5, 5]


def test_multiple_tether_dedv_matches_restraint_gradient():
    # . pDynamo3's Harmonic is E = k r^2 (no 1/2): dE/dx = 2 k dx.
    from pScientific.Geometry3 import Coordinates3                      # noqa: E402
    ref = Coordinates3.WithExtent(1); ref.Set(0.0)
    c = FENEBCoordinate.MultipleTether("T", [0], 100.0, ref)
    s = _FakeSystem("T", c.restraint)
    x = Coordinates3.WithExtent(1); x.Set(0.0); x[0, 0] = 0.1
    g = Coordinates3.WithExtent(1); g.Set(0.0)
    c.restraint.Energy(x, g)
    assert c.Dedv(c.ValueFromCoordinates(x), system=s)[0] == pytest.approx(g[0, 0])


def test_scalar_dedv_uses_the_images_live_target():
    c = FENEBCoordinate.Distance("D", 0, 1, 10.0, referenceValue=1.0)   # . template target 1.0
    live = c.restraint.__class__.WithOptions(point1=0, point2=1, energyModel=c.restraint.energyModel.__class__.Harmonic(2.0, 10.0))
    s = _FakeSystem("D", live)
    # . At the image's own target the restraint derivative is zero.
    assert c.Dedv([2.0], system=s)[0] == pytest.approx(0.0)


def test_descent_force_sign_moves_band_downhill_on_a_toy_surface():
    # . Stiff-umbrella limit: dedvMean = -dU/dz. FENEB_Optimize uses
    # . descentForce = +dedvMean; a band relaxed with it must lower its energy.
    U  = lambda p: (p[0] ** 2 - 1.0) ** 2 + 4.0 * (p[1] - 0.3 * p[0] ** 2) ** 2
    dU = lambda p: numpy.array([ 4 * p[0] * (p[0] ** 2 - 1) - 4.8 * p[0] * (p[1] - 0.3 * p[0] ** 2),
                                 8.0 * (p[1] - 0.3 * p[0] ** 2) ])
    images = [ [x, 0.8] for x in numpy.linspace(-1.0, 1.0, 9) ]
    images[0] = [-1.0, 0.3]; images[-1] = [1.0, 0.3]
    band = FENEBBand(images, springForceConstant=5.0)
    opt  = { i: FIREOptimizer(maximumStep=0.05) for i in band.ActiveImages() }
    st   = { i: opt[i].NewState(band.images[i]) for i in opt }
    e0 = sum(U(p) for p in band.images)
    for _ in range(500):
        d = band.Distances()
        for i in band.ActiveImages():
            dedvMean = -dU(band.images[i])
            band.images[i] = opt[i].Step(st[i], band.ImageForce(i, dedvMean, distances=d))
    assert sum(U(p) for p in band.images) < e0
    assert band.RMSForce() < 1e-2


def test_improved_tangent_uses_uphill_secant():
    band = FENEBBand([ [0.0, 0.0], [1.0, 0.0], [1.0, 1.0] ])
    # . monotonically increasing -> forward secant (+y)
    assert numpy.allclose(band.ImprovedTangent(1, [0.0, 1.0, 2.0]), [0.0, 1.0])
    # . monotonically decreasing -> backward secant (+x)
    assert numpy.allclose(band.ImprovedTangent(1, [2.0, 1.0, 0.0]), [1.0, 0.0])


def test_free_energy_profile_integrates_linear_force_exactly():
    # . A(z) = z^2 / 2 -> F = -z; trapezoid is exact for a linear force.
    z = numpy.linspace(0.0, 2.0, 5)
    band = FENEBBand([ [v] for v in z ])
    A = band.FreeEnergyProfile([ [-v] for v in z ])
    assert numpy.allclose(A, 0.5 * z ** 2)


def test_block_standard_error_matches_white_noise():
    from pyFENEB.MeanForce import BlockStandardError             # noqa: E402
    rng = numpy.random.default_rng(1)
    x = rng.normal(0.0, 2.0, size=(40000, 2))
    se = BlockStandardError(x)
    assert numpy.allclose(se, 2.0 / numpy.sqrt(40000), rtol=0.5)


def test_automatic_fire_options_stability_and_thermal_width():
    from pyFENEB.FENEBOptimize import AutomaticFIREOptions       # noqa: E402
    class C: pass
    c = C(); c.forceConstant = 1000.0
    o = AutomaticFIREOptions([c], springForceConstant=300.0, temperature=300.0)
    lam = 2 * 1000.0 + 4 * 300.0
    assert o["maximumTimeStep"] * numpy.sqrt(lam) < 2.0
    assert o["timeStep"] < o["maximumTimeStep"]
    assert o["maximumStep"] == pytest.approx(0.5 * numpy.sqrt(8.314462618e-3 * 300.0 / 2000.0))


def test_redistribute_gives_equal_arc_length_and_keeps_path():
    band = FENEBBand([ [0.0, 0.0], [0.2, 0.0], [1.0, 0.0], [1.0, 0.3], [1.0, 1.0] ])
    band.Redistribute()
    d = band.Distances()[:-1]
    assert numpy.allclose(d, d[0], atol=1e-12) or numpy.allclose(numpy.sum(d), 2.0)
    # . arc length 2.0 split in 4: image 2 at the corner (1,0)
    assert numpy.allclose(band.images[2], [1.0, 0.0])
    assert numpy.allclose(band.images[0], [0.0, 0.0]) and numpy.allclose(band.images[-1], [1.0, 1.0])


def test_redistribute_wraps_periodic_coordinates():
    band = FENEBBand([ [170.0], [175.0], [-170.0] ], periods=[360.0])
    band.Redistribute()
    assert band._Diff(band.images[1], numpy.array([-180.0]))[0] == pytest.approx(0.0)


def test_fire_minimum_time_step_floor():
    opt = FIREOptimizer(timeStep=0.1, minimumTimeStep=0.05)
    st  = opt.NewState([0.0])
    for g in ([1.0], [-1.0], [1.0], [-1.0], [1.0], [-1.0]):   # . alternating -> repeated resets
        opt.Step(st, g)
    assert st.timeStep == pytest.approx(0.05)


def test_paper_metrics_and_step_rule():
    from pyFENEB.FENEBOptimize import AtomGroups, PerAtomRMS, PerAtomMaximum, PaperStepLength  # noqa: E402
    class C: pass
    t = C(); t.dimension = 6          # . a 2-atom tether
    d = C(); d.dimension = 1          # . a scalar coordinate
    groups = AtomGroups([t, d])
    assert groups == [ [0, 1, 2], [3, 4, 5], [6] ]
    v = [3.0, 4.0, 0.0, 0.0, 0.0, 0.0, 0.0]          # . atom 1 |f| = 5, others 0
    assert PerAtomRMS(v, groups) == pytest.approx(numpy.sqrt(25.0 / 3.0))
    assert PerAtomMaximum(v, groups) == pytest.approx(5.0)
    kcal = 4.184
    assert PaperStepLength(6.0 * kcal) == 0.005
    assert PaperStepLength(3.0 * kcal) == 0.002
    assert PaperStepLength(1.0 * kcal) == 0.0001


@pytest.mark.skipif(not os.path.exists(_BALA_MOL), reason="pDynamo3 example data not found")
def test_feneb_optimize_paper_optimizer_smoke():
    system = _make_bala_system()
    atoms  = [4, 6, 8, 14, 16]
    tether = FENEBCoordinate.MultipleTether("RCS", atoms, 1000.0, system.coordinates3)
    z0 = numpy.array(tether.ValueFromCoordinates(system.coordinates3))
    images = [ z0 + s * 0.05 for s in (0.0, 1.0, 2.0) ]
    report = FENEB_Optimize(system, [tether], images, maxIterations=2, equilibrationSteps=50,
                             productionSteps=100, optimizer="paper", forceTolerance=-1.0,
                             restartFile=None, log=None)
    assert len(report["history"]) == 2
    assert all(h["paperStep"] in (0.005, 0.002, 0.0001) for h in report["history"])
    assert report["profile"] is not None and numpy.isfinite(report["profile"]["A"]).all()


@pytest.mark.parametrize("stage", ["Equilibration", "Production"])
def test_failed_md_preserves_checkpoint(tmp_path, monkeypatch, stage):
    from pyFENEB import ImageSampler
    system = _make_bala_system()
    rc = FENEBCoordinate.Distance("d", 0, 1, 12)
    path = tmp_path / "feneb.restart"
    options = dict(maxIterations=1, equilibrationSteps=2, productionSteps=3,
                   seed=42, restartFile=path, log=None)
    FENEB_Optimize(system, [rc], [[1.0], [1.1], [1.2]], **options)
    previous = path.read_bytes()
    dynamics = ImageSampler.LangevinDynamics_SystemGeometry

    def interrupted(*args, **kwargs):
        if kwargs["steps"] == (2 if stage == "Equilibration" else 3):
            return {"Iterations": 1, "Error": "SCF failure"}
        return dynamics(*args, **kwargs)

    monkeypatch.setattr(ImageSampler, "LangevinDynamics_SystemGeometry", interrupted)
    with pytest.raises(RuntimeError, match=f"image 0, iteration 1: {stage} dynamics.*SCF failure"):
        FENEB_Optimize(system, [rc], None, resumeFrom=path, **options)
    assert path.read_bytes() == previous


@pytest.mark.parametrize("optimizer", ["fire", "paper"])
def test_seeded_serial_parallel_restart(tmp_path, optimizer):
    from pCore import Clone
    system = _make_bala_system()
    rc = FENEBCoordinate.MultipleTether("xyz", [0, 1], 25., system.coordinates3)
    z = numpy.array(rc.Value(system))
    images = [z.copy() for _ in range(3)]
    path = tmp_path / "feneb.restart"
    options = dict(equilibrationSteps=3, productionSteps=8, optimizer=optimizer,
                   seed=16, forceTolerance=-1, convergenceWindow=2, log=None)
    def run(n, workers, **extra):
        return FENEB_Optimize(Clone(system), [rc], images, maxIterations=n,
                              numberOfProcesses=workers, **options, **extra)
    serial = run(3, 1, restartFile=None)
    first = run(1, 2, restartFile=path)
    continued = run(2, 2, restartFile=None, resumeFrom=path)
    samples = first["history"][0]["images"]
    assert samples[0]["sampled"]["xyz"]["mean"] != samples[1]["sampled"]["xyz"]["mean"]
    for actual, expected in zip(continued["history"], serial["history"]):
        assert actual["iteration"] == expected["iteration"]
        numpy.testing.assert_allclose(actual["bandImages"], expected["bandImages"], atol=1e-11, rtol=0)
        numpy.testing.assert_allclose(actual["freeEnergies"], expected["freeEnergies"], atol=1e-10, rtol=0)
    assert continued["profile"]["A"] == pytest.approx(serial["profile"]["A"], abs=1e-10)


def test_reference_profile_tangent_and_spacing():
    band = FENEBBand([[0,0,0,0,0,0], [1,0,0,1,0,0], [4,0,0,2,0,0]])
    force = [3,0,0,0,0,0]
    assert band.FreeEnergyProfile([force]*3).tolist() == [0, -3, -12]
    curve = FENEBBand([[0,0], [3,0], [3,1]])
    assert curve.Direction(1, "central") == pytest.approx(numpy.array([3,1])/numpy.sqrt(10))
    assert curve.Direction(1, "bisector") == pytest.approx(numpy.array([1,1])/numpy.sqrt(2))
    assert curve.Direction(1, "improved", [0,1,2]) == pytest.approx([0,1])
    assert curve.RelaxSpacing(1e-4, 1000)["converged"]
    assert abs(numpy.diff(curve.Distances()[:-1])[0]) <= 1e-4
    numpy.testing.assert_array_equal(curve.images[[0,-1]], [[0,0],[3,1]])


@pytest.mark.parametrize("metric, expected, converges", [
    ("atom_max", 3., False), ("atom_rms", numpy.sqrt(4.5), False),
    ("component_rms", numpy.sqrt(1.5), True)])
def test_deterministic_paper_iteration(monkeypatch, metric, expected, converges):
    import importlib
    driver = importlib.import_module("pyFENEB.FENEBOptimize")
    system = _make_bala_system()
    rc = FENEBCoordinate.MultipleTether("r", [0, 1], 10., system.coordinates3)
    images = numpy.zeros((3, 6))
    images[:, 1] = [0., 1., 2.]

    def sample(job):
        image, system, _, reference = job[:4]
        force = [3., 4., 0., 0., 0., 0.]
        return image, {"r": {"mean": reference.tolist(), "dedvMean": force,
                             "dedvSE": [0.] * 6}}, system.coordinates3, None

    monkeypatch.setattr(driver, "_SampleImageJob", sample)
    result = FENEB_Optimize(system, [rc], images, maxIterations=1, optimizer="paper",
                            forceMetric=metric, forceTolerance=2., log=None, restartFile=None)
    entry = result["history"][0]
    assert entry["rmsForce"] == pytest.approx(expected)
    assert entry["averagedForce"] == pytest.approx(expected)
    assert result["converged"] == converges
    assert entry["freeEnergies"] == pytest.approx([0., -4., -8.])
    assert entry["imageForces"][1] == pytest.approx([3., 0., 0., 0., 0., 0.])
    assert entry["bandImages"][1] == pytest.approx([0.0001, 1., 0., 0., 0., 0.])
    assert entry["spacing"]["converged"]


def test_window_statistics_wrap_before_averaging(monkeypatch):
    from pMolecule import RestraintModel
    from pyFENEB import ImageSampler
    system = _make_bala_system()
    rc = FENEBCoordinate.Dihedral("phi", 4, 6, 8, 14, 0.05)
    system.DefineRestraintModel(RestraintModel())
    system.restraintModel["phi"] = rc.restraint

    def sample(system, trajectories, **kwargs):
        collector = trajectories[0][0]
        for value in [179., -179., 179., -179.]:
            collector.values["phi"].append([value])
            collector.dedvs["phi"].append(rc.Dedv([value], system=system))
        return {"Iterations": 3}

    monkeypatch.setattr(ImageSampler, "LangevinDynamics_SystemGeometry", sample)
    result = ImageSampler.SampleImage(system, [rc], [180.], equilibrationSteps=0, productionSteps=3)["phi"]
    assert result["mean"] == [180.]
    assert result["std"] == [1.]
    assert result["drift"] == [0.]
    assert numpy.isnan(result["dedvSE"][0])


def test_legacy_checkpoint_starts_new_sampling_state(tmp_path):
    from pCore import Pickle
    system = _make_bala_system()
    rc = FENEBCoordinate.Distance("d", 0, 1, 12.)
    path = tmp_path / "legacy.restart"
    Pickle(path, {"iteration": 4, "images": [[1.0], [1.1], [1.2]],
                  "coordinates": [system.coordinates3] * 3})
    report = FENEB_Optimize(system, [rc], None, resumeFrom=path, restartFile=None,
                            seed=19, maxIterations=1, equilibrationSteps=1, productionSteps=3, log=None)
    assert [entry["iteration"] for entry in report["history"]] == [5]
    assert report["profile"]["iterations"] == 1


def test_align_image_removes_rigid_motion_and_moves_structure_rigidly():
    from pCore import Clone
    from pyFENEB.FENEBOptimize import _AlignImage, _TetherSlices
    system = _make_bala_system()
    atoms  = [4, 6, 8, 14, 16]
    tether = FENEBCoordinate.MultipleTether("rcs", atoms, 100.0, system.coordinates3)
    z0 = numpy.array(tether.ValueFromCoordinates(system.coordinates3))
    angle = 0.3
    R = numpy.array([[numpy.cos(angle), -numpy.sin(angle), 0.0], [numpy.sin(angle), numpy.cos(angle), 0.0], [0.0, 0.0, 1.0]])
    shift = numpy.array([0.4, -0.2, 0.1])
    moved = Clone(system)
    X = numpy.array([[moved.coordinates3[i, k] for k in range(3)] for i in range(len(system.atoms))]) @ R.T + shift
    for i in range(len(system.atoms)):
        for k in range(3):
            moved.coordinates3[i, k] = float(X[i, k])
    band = FENEBBand([z0, numpy.array(tether.ValueFromCoordinates(moved.coordinates3))])
    rms = _AlignImage(1, band.images[0], _TetherSlices([tether]), band, imageSystem=moved)
    assert rms > 0.1
    assert band.images[1] == pytest.approx(z0, abs=1e-8)
    for i in range(len(system.atoms)):
        for k in range(3):
            assert moved.coordinates3[i, k] == pytest.approx(system.coordinates3[i, k], abs=1e-8)


@pytest.mark.parametrize("optimizer", ["fire", "paper"])
def test_feneb_optimize_align_images_smoke(optimizer):
    system = _make_bala_system()
    tether = FENEBCoordinate.MultipleTether("rcs", [4, 6, 8, 14, 16], 500.0, system.coordinates3)
    z0 = numpy.array(tether.ValueFromCoordinates(system.coordinates3))
    images = [ z0 + s * 0.02 for s in (0.0, 1.0, 2.0) ]
    report = FENEB_Optimize(system, [tether], images, maxIterations=2, equilibrationSteps=20, productionSteps=50,
                             optimizer=optimizer, alignImages=True, seed=5, forceTolerance=-1.0,
                             restartFile=None, log=None)
    assert all("alignment" in h and numpy.isfinite(h["alignment"]) for h in report["history"])
    assert numpy.isfinite(report["profile"]["A"]).all()


# . Values below come from the authors' own Fortran (MALBECC feneb f1ff54f,
# . gettang/getnebforce compiled and run on this band, see
# . examples/validation/feneb_estrin2023/reference_code_comparison/).
_MALBECC_BAND = [[0,0,0, 0,0,0], [3,0,0, 0,1,0], [3,1,0, 0,3,0]]
_GROUPS = [[0, 1, 2], [3, 4, 5]]


def test_per_atom_tangent_and_projection_match_malbecc():
    band = FENEBBand(_MALBECC_BAND)
    assert band.PerAtomTangent(1, _GROUPS, "central") == pytest.approx([0.94868, 0.31623, 0, 0, 1, 0], abs=1e-5)
    assert band.PerAtomTangent(1, _GROUPS, "bisector") == pytest.approx([0.70711, 0.70711, 0, 0, 1, 0], abs=1e-5)
    perp = band.PerAtomPerpendicular(1, [1, 2, 0, 2, 0, 1], _GROUPS, "central")
    assert perp == pytest.approx([-0.5, 1.5, 0, 2, 0, 1], abs=1e-12)


def test_per_atom_spacing_equalizes_every_atom():
    band = FENEBBand(_MALBECC_BAND)
    result = band.RelaxSpacingPerAtom(_GROUPS, tolerance=1e-3, maximumIterations=50000, step=1e-3)
    assert result["converged"]
    for g in _GROUPS:
        left  = numpy.linalg.norm(band.images[1][g] - band.images[0][g])
        right = numpy.linalg.norm(band.images[2][g] - band.images[1][g])
        assert abs(right - left) < 1e-3
    numpy.testing.assert_array_equal(band.images[[0, -1]], numpy.array(_MALBECC_BAND)[[0, -1]])


def test_malbecc_step_rule():
    from pyFENEB.FENEBOptimize import MalbeccStepRule, PaperStepLength
    kcal = 4.184
    assert [PaperStepLength(x * kcal, MalbeccStepRule) for x in (12.0, 5.0, 1.0, 0.1)] == [0.005, 0.002, 0.001, 0.0001]


def test_per_atom_projection_rejects_unsupported_setups():
    system = _make_bala_system()
    tether = FENEBCoordinate.MultipleTether("rcs", [4, 6], 100.0, system.coordinates3)
    z0 = numpy.array(tether.ValueFromCoordinates(system.coordinates3))
    with pytest.raises(ValueError, match="optimizer='paper'"):
        FENEB_Optimize(system, [tether], [z0, z0 + 0.1, z0 + 0.2], projection="per_atom", optimizer="fire",
                       maxIterations=1, restartFile=None, log=None)
    distance = FENEBCoordinate.Distance("d", 0, 1, 12.0)
    with pytest.raises(ValueError, match="Cartesian"):
        FENEB_Optimize(system, [distance], [[1.0], [1.1], [1.2]], projection="per_atom", optimizer="paper",
                       maxIterations=1, restartFile=None, log=None)


def test_feneb_optimize_per_atom_smoke():
    from pyFENEB.FENEBOptimize import MalbeccStepRule
    system = _make_bala_system()
    tether = FENEBCoordinate.MultipleTether("rcs", [4, 6, 8, 14, 16], 500.0, system.coordinates3)
    z0 = numpy.array(tether.ValueFromCoordinates(system.coordinates3))
    images = [ z0 + s * 0.02 for s in (0.0, 1.0, 2.0) ]
    report = FENEB_Optimize(system, [tether], images, maxIterations=2, equilibrationSteps=20, productionSteps=50,
                             optimizer="paper", projection="per_atom", tangent="central", stepRule=MalbeccStepRule,
                             forceMetric="atom_max", spacingTolerance=1e-3, spacingIterations=50000,
                             seed=7, forceTolerance=-1.0, restartFile=None, log=None)
    assert all(h["spacing"]["converged"] for h in report["history"])
    assert all(h["paperStep"] in (0.005, 0.002, 0.001, 0.0001) for h in report["history"])


@pytest.mark.parametrize("name,tangent,projection,metric", [
    ("semelak_paper", "central", "full", "atom_rms"),
    ("semelak_fortran", "bisector", "per_atom", "atom_max"),
    ("semelak_historical", "central", "per_atom", "atom_max"),
    ("feneb_fire", "improved", "full", "component_rms"),
])
def test_cartesian_reference_protocols(name, tangent, projection, metric):
    from pyFENEB import FENEBProtocol, MalbeccStepRule, PaperStepRule
    options = FENEBProtocol(name)
    assert options["tangent"] == tangent
    assert options["projection"] == projection
    assert options["forceMetric"] == metric
    if name == "feneb_fire":
        assert options["optimizer"] == "fire"
    else:
        assert options["optimizer"] == "paper"
        assert options["stepRule"] == (PaperStepRule if projection == "full" else MalbeccStepRule)
    options.clear()
    assert FENEBProtocol(name)
    with pytest.raises(ValueError):
        FENEBProtocol("unknown")


def test_reference_band_global_and_atomic_projection_differ():
    # Same two-atom input as the archived MALBECC driver.
    band = FENEBBand(_MALBECC_BAND)
    force = numpy.array([1., 2., 0., 2., 0., 1.])
    chord = numpy.array([3., 1., 0., 0., 3., 0.])
    direction = band.Direction(1, "central")
    global_force = force - numpy.dot(force, direction) * direction
    assert global_force == pytest.approx(force - (5. / 19.) * chord)
    atomic = band.PerAtomPerpendicular(1, force, _GROUPS, "central")
    assert not numpy.allclose(global_force, atomic)
    for group in _GROUPS:
        assert numpy.dot(atomic[group], chord[group]) == pytest.approx(0.)
    # Direct work along each segment, with a constant force.
    assert band.FreeEnergyProfile([force] * 3) == pytest.approx([0., -3., -5.])


def test_fortran_exact_thresholds():
    from pyFENEB.FENEBOptimize import MalbeccStepRule, PaperStepLength
    for bound, step in zip((0.23, 2.3, 11.5), (0.001, 0.002, 0.005)):
        assert PaperStepLength(bound * 4.184, MalbeccStepRule) == step
        assert PaperStepLength((bound - 1.e-8) * 4.184, MalbeccStepRule) < step
    assert PaperStepLength(5.0 * 4.184) == 0.002
