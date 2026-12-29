from pathlib import Path
import json
import numpy
import pytest

pytest.importorskip("pCore.BooleanBlock", reason="needs a compiled pDynamo3")
# Exercise the checkout even if the shell points at a different pDynamo.
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/pdynamo3-eh/addOns"))
import pBabel  # initialize the pDynamo readers before pMolecule
from pyFENEB import FENEBAnalysis as FA


def _ar1(n, phi, seed=0):
    rng = numpy.random.default_rng(seed)
    x = numpy.zeros(n)
    for i in range(1, n): x[i] = phi * x[i - 1] + rng.normal()
    return x


def test_autocorrelation_time_of_ar1():
    # . tau = (1 + phi) / (1 - phi) = 9 for phi = 0.8
    assert FA.AutocorrelationTime(_ar1(20000, 0.8)) == pytest.approx(9.0, rel=0.25)
    assert FA.AutocorrelationTime(_ar1(5000, 0.0)) == pytest.approx(1.0, abs=0.4)


def _write(path, iterations, nimages=7, noise=0.05, duplicate=False, k=1000.0):
    rng = numpy.random.default_rng(1)
    s = numpy.linspace(0, 1, nimages)
    with open(path, "w") as f:
        f.write(json.dumps({"type": "header", "forceConstants": [k, k], "temperature": 300.0, "forceTolerance": 1.0,
                            "periods": [0.0, 0.0], "forceMetric": "component_rms"}) + "\n")
        for it in range(iterations):
            A = 20 * numpy.sin(numpy.pi * s) + rng.normal(0, noise, nimages); A[0] = 0
            images = numpy.stack([s * 0.5, numpy.zeros(nimages)], axis=1)
            record = {"iteration": it, "rmsForce": 1.0 / (1 + it), "averagedForce": 1.0 / (1 + it), "noise": 0.01,
                      "bandLength": 1.0, "arcLength": s.tolist(), "freeEnergies": A.tolist(), "images": images.tolist(),
                      "displacement": None}
            f.write(json.dumps(record) + "\n")
            if duplicate and it == 3: f.write(json.dumps(dict(record, rmsForce=99.0)) + "\n")
        f.write('{"iteration": 99, "rms')           # . a line being written must be ignored


def test_load_and_statistics(tmp_path):
    _write(tmp_path / FA.HistoryFileName, 60, duplicate=True)
    run = FA.LoadRun(str(tmp_path))
    assert len(run) == 60 and run.rmsForce[3] == 99.0       # . the repeated iteration keeps the last record
    assert run.numberOfImages == 7 and run.hasProfiles
    stats = FA.ProfileStatistics(run, 20, 59, repeats=300)
    assert stats["barrier"]["mean"] == pytest.approx(20.0, abs=0.2)
    assert stats["barrier"]["low"] <= stats["barrier"]["mean"] <= stats["barrier"]["high"]
    assert stats["ASE"][0] == 0.0 and stats["ASE"][3] > 0
    assert stats["barrierImage"] == 3
    assert "Barrier" in FA.Report(run)


def test_overlap_and_geometry(tmp_path):
    _write(tmp_path / FA.HistoryFileName, 5)
    run = FA.LoadRun(str(tmp_path))
    path = FA.PathGeometry(run)
    assert path["steps"] == pytest.approx([0.5 / 6] * 6)
    # . sigma = sqrt(kT / 2k) = sqrt(2.494 / 2000) = 0.0353 A
    overlap = FA.WindowOverlap(run)
    assert overlap["ratio"][0] == pytest.approx(0.5 / 6 / numpy.sqrt(8.314462618e-3 * 300 / 2000), rel=1e-6)


def test_periodic_step(tmp_path):
    _write(tmp_path / FA.HistoryFileName, 3)
    run = FA.LoadRun(str(tmp_path))
    run.images[-1] = numpy.array([[179.0, 0.0], [-179.0, 0.0]])
    assert FA.PathGeometry(run, periods=[360.0, 0.0])["steps"][0] == pytest.approx(2.0)


def test_drift_detected(tmp_path):
    _write(tmp_path / FA.HistoryFileName, 80, noise=0.02)
    run = FA.LoadRun(str(tmp_path))
    for k, (s, A) in enumerate(run.profiles):          # . a linear barrier drift
        run.profiles[k] = (s, A * (1 + 0.01 * k))
    drift = FA.DriftTest(run)
    assert drift["difference"] > 0 and abs(drift["z"]) > 2
    levels = [l for l, _ in FA.ConvergenceDiagnostics(run, window=40)]
    assert "warning" in levels


def test_suggest_start_skips_transient(tmp_path):
    _write(tmp_path / FA.HistoryFileName, 120, noise=0.02)
    run = FA.LoadRun(str(tmp_path))
    for k, (s, A) in enumerate(run.profiles):          # . relaxation over the first 40 iterations
        run.profiles[k] = (s, A * (1 + 0.5 * numpy.exp(-k / 10.0)))
    start, found = FA.SuggestAveragingWindow(run)
    assert found and start >= 20


def test_image_structures(tmp_path):
    from pCore import Pickle
    from pScientific.Geometry3 import Coordinates3
    for folder, n in (("band.ptGeo", 4), ("data_collection_traj/window1.ptGeo", 3), ("data_collection_traj/window2.ptGeo", 3)):
        d = tmp_path / folder
        d.mkdir(parents=True)
        for k in range(n):
            c = Coordinates3.WithExtent(5); c.Set(float(k + 10 * ("window2" in folder)))
            Pickle(str(d / "frame{}.pkl".format(k)), c)
    folders = FA.TrajectoryFolders(str(tmp_path))
    assert sorted(folders["windows"]) == [1, 2] and folders["band"] is not None
    frames, labels = FA.ImageStructures(str(tmp_path), [2, 0], "band")
    assert frames.shape == (2, 5, 3) and frames[1, 0, 0] == 2.0 and labels == ["image 0", "image 2"]
    frames, labels = FA.ImageStructures(str(tmp_path), [1, 2], "window", stride=2)
    assert frames.shape == (4, 5, 3) and labels == ["image 1"] * 2 + ["image 2"] * 2
    assert FA.ImageStructures(str(tmp_path), [2], "windows_last")[0][0, 0, 0] == 12.0
    with pytest.raises(FileNotFoundError):
        FA.ImageStructures(str(tmp_path), [3], "window")


def test_profile_bootstrap_uses_correlated_barrier():
    class Profiles:
        def ProfileMatrix(self, first, last):
            series = _ar1(400, 0.88) + 30
            return numpy.arange(400), numpy.ones((400, 2)), numpy.column_stack((numpy.zeros(400), series))

    stats = FA.ProfileStatistics(Profiles(), repeats=40)
    assert stats["blockLength"] == round(2 * stats["tau"]) > 2
    fixed = FA.ProfileStatistics(Profiles(), repeats=40, blockLength=3)
    assert fixed["blockLength"] == 3
    assert stats["barrier"]["mean"] == fixed["barrier"]["mean"]
    assert stats["barrier"]["se"] != fixed["barrier"]["se"]
    for bad in (0, 1.2, 400):
        with pytest.raises(ValueError):
            FA.ProfileStatistics(Profiles(), blockLength=bad)
