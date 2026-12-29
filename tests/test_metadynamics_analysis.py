"""Tests for util/metadynamics_analysis.py: the analysis of a finished metadynamics run."""

import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from util import metadynamics_analysis as ma  # noqa: E402


def _write_run(folder, cv="distance", hills=None, fes=None, info=None):
    os.makedirs(folder, exist_ok=True)
    info = dict(info or {})
    info.setdefault("cv", cv)
    info.setdefault("unit", "A" if cv == "distance" else "")
    info.setdefault("scale", 1.0)
    info.setdefault("periodic", False)
    info.setdefault("nonnegative", True)
    info.setdefault("sigma", 0.1)
    info.setdefault("height", 1.0)
    info.setdefault("pace", 10)
    info.setdefault("gamma", None)
    info.setdefault("time_step", 0.001)
    info.setdefault("steps", 1000)
    info.setdefault("trajectory", os.path.join(os.path.dirname(folder), os.path.basename(folder) + ".ptGeo"))
    with open(os.path.join(folder, "run.json"), "w") as fh:
        json.dump(info, fh)
    if hills is not None:
        np.savetxt(os.path.join(folder, "hills.dat"), hills, header="step cv bias height")
    if fes is not None:
        np.savetxt(os.path.join(folder, "fes.dat"), fes, header="cv F")
    return folder


@pytest.fixture
def synthetic_run(tmp_path):
    """A run whose hills sit in one well at 2.5 A, with a recognisable bias."""
    rng = np.random.default_rng(1)
    n = 120
    steps = np.arange(n) * 10
    centres = 2.5 + 0.1 * rng.standard_normal(n)
    bias = np.linspace(0.0, 30.0, n)
    heights = np.full(n, 1.0)
    hills = np.column_stack([steps, centres, bias, heights])
    info = {"steps": 1200, "atoms": [1, 4], "temperature": 300.0}
    return _write_run(str(tmp_path / "synthetic"), hills=hills, info=info)


def test_load_run_reads_info_and_hills(synthetic_run):
    run = ma.load_run(synthetic_run)
    assert run.cv == "distance"
    assert len(run.hills) == 120
    assert run.dt == pytest.approx(0.001)
    assert run.times_ps.shape == (120,)


def test_load_run_without_run_json_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        ma.load_run(str(tmp_path))


def test_free_energy_matches_fes_dat_of_the_example(tmp_path):
    folder = os.path.join(ROOT, "examples", "metadynamics", "results", "distance")
    if not os.path.exists(os.path.join(folder, "run.json")):
        pytest.skip("example run not generated (run examples/metadynamics/01_distance.py)")
    run = ma.load_run(folder)
    fes = np.loadtxt(os.path.join(folder, "fes.dat"))
    F = ma.free_energy(run)
    assert np.max(np.abs(F - fes[:, 1])) < 1e-2


def test_convergence_returns_one_profile_per_fraction(synthetic_run):
    run = ma.load_run(synthetic_run)
    conv = ma.convergence(run)
    assert len(conv["fractions"]) == len(conv["profiles"]) == len(conv["hills"]) == 10
    assert conv["hills"][-1] == len(run.hills)
    assert len(conv["rms_change"]) == len(conv["profiles"]) - 1
    assert all(r >= 0.0 for r in conv["rms_change"])


def test_basins_finds_two_minima_and_the_barrier():
    x = np.linspace(0.0, 4.0, 401)
    # two wells, at 1 and 3, a ridge at 2 (height 4); the tilt makes the well at 3 the global minimum
    F = (x - 1.0) ** 2 * (x - 3.0) ** 2 * 4.0 - 0.5 * x
    F = F - F.min()
    minima = ma.basins(x, F)
    positions = sorted(round(m["x"], 1) for m in minima)
    assert positions == [1.0, 3.0]
    global_min = [m for m in minima if abs(m["x"] - 3.0) < 0.1][0]
    other = [m for m in minima if abs(m["x"] - 1.0) < 0.1][0]
    assert global_min["barrier"] == pytest.approx(0.0)
    assert other["barrier"] > 0.0


def test_hill_statistics_keys(synthetic_run):
    stats = ma.hill_statistics(ma.load_run(synthetic_run))
    for key in ("last_bias", "cv_min", "cv_max", "cv_mean", "cv_std", "bias_growth_last_quarter"):
        assert key in stats
    assert stats["last_bias"] == pytest.approx(30.0)


def test_occupancy_shape_and_total(synthetic_run):
    run = ma.load_run(synthetic_run)
    H, ev, et = ma.occupancy(run.hills[:, 1], run.times_ps, bins=20, blocks=6)
    assert H.shape == (20, 6)
    assert H.sum() == len(run.hills)
    assert len(ev) == 21 and len(et) == 7


def test_trajectory_data_on_a_real_short_run(tmp_path):
    """Run a short metadynamics on cyclohexane (as the examples do) and check the per-frame values."""
    pytest.importorskip("pCore.BooleanBlock", reason="needs a compiled pDynamo3")
    from pBabel import ImportSystem
    from ehbackend.p_methods.metadynamics import MetadynamicsRun

    system_path = os.path.join(ROOT, "examples", "tutorials", "13_feneb_validation", "inputs",
                               "cyclohexane", "cyclohexane_DYFF.pkl")
    if not os.path.exists(system_path):
        pytest.skip("cyclohexane system not available")
    system = ImportSystem(system_path, log=None)
    system.e_id, system.e_tag, system.e_step_counter = 0, "m", 0
    params = {"system": system, "folder": str(tmp_path), "trajectory_name": "short",
              "trajectory_format": ".ptGeo", "trajectory_frequency": 100,
              "logfile": str(tmp_path / "short.log"), "steps": 2000, "timeStep": 0.001,
              "temperature": 300.0, "temperatureStart": 300.0, "collisionFrequency": 25.0,
              "logFrequency": 500, "seed": 2024, "integrator": "Langevin",
              "bias_cv": "distance", "bias_atoms": (1, 4), "bias_sigma": 0.08, "bias_height": 0.5,
              "bias_pace": 50, "bias_factor": None,
              "bias_cv_options": {"r0": 3.0, "n": 6, "m": 12, "axis": "z"}}
    bias = MetadynamicsRun().run(params)
    run_folders = [os.path.join(str(tmp_path), d) for d in os.listdir(str(tmp_path))
                   if os.path.exists(os.path.join(str(tmp_path), d, "run.json"))]
    assert len(run_folders) == 1
    run = ma.load_run(run_folders[0])
    data = ma.trajectory_data(run, system)
    frames = len(data["step"])
    assert frames > 5
    assert data["displacement"].shape == (system.atoms.__len__(), frames)
    assert data["displacement"][:, 0].max() == pytest.approx(0.0, abs=1e-9)
    assert np.all(np.diff(data["step"]) > 0)
    assert np.all(data["rmsd"] >= -1e-9)
    assert np.all(data["rg"] > 0)
    assert len(bias.hills) == len(run.hills)


def test_summary_has_the_keys_the_window_uses(synthetic_run):
    run = ma.load_run(synthetic_run)
    s = ma.summary(run)
    for key in ("cv", "hill_statistics", "minima", "convergence_rms_last", "verdict"):
        assert key in s
    assert isinstance(s["verdict"], list) and s["verdict"]
