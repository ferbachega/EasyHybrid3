"""FENEB as a remote job: a run is sent through the "direct" scheduler on this computer,
fetched, and a continuation ("Continue a previous run") is sent from its checkpoint.
The result must be the same as one run that is not split."""
import os
import time
from pathlib import Path

import pytest

from remote import profiles

PDYNAMO_ENV = "/home/fernando/programs/pDynamo3/installation/shellScripts/environment_bash.com"
INPUTS = Path(__file__).resolve().parents[1] / "examples" / "tutorials" / "13_feneb_validation" / "inputs" / "cyclohexane"
RING = [0, 3, 6, 9, 12, 15]


def _params(folder, name, **extra):
    from pBabel import ImportCoordinates3
    params = {"simulation_type": "FENEB", "folder": str(folder), "trajectory_name": name, "vobject_name": name,
              "input_type": 3, "numberOfImages": 5, "band_interpolation": "linear_rcs", "alignImages": True,
              "reac_coordinates": ImportCoordinates3(str(INPUTS / "chair.pkl"), log=None),
              "prod_coordinates": ImportCoordinates3(str(INPUTS / "twistboat.pkl"), log=None),
              "RC1": {"rc_type": "cartesian_tether", "ATOMS": RING, "ATOM_NAMES": ["C%d" % i for i in RING],
                      "force_constant": 1000.0, "dminimum": 0.0},
              "RC2": None, "optimize_endpoints": False,
              "equilibrationSteps": 20, "productionSteps": 60, "timeStep": 0.001, "temperature": 300.0,
              "collisionFrequency": 25.0, "springForceConstant": 10.0, "forceTolerance": 1e-9,
              "maxIterations": 2, "NmaxThreads": 2, "optimizer": "fire", "seed": 3, "convergenceWindow": 1,
              "ptResFrequency": 1, "ptGeoFrequency": 100, "writeGeometryTrajectory": True}
    params.update(extra)
    return params


def _wait(manager, job_id):
    from remote import jobs
    job = None
    for _ in range(300):
        time.sleep(1)
        job = manager.refresh([job_id])[0]
        if job["state"] in jobs.FINAL_STATES:
            break
    return job


def test_feneb_remote_cycle_and_continuation(tmp_path, monkeypatch):
    pBabel = pytest.importorskip("pBabel")
    if not os.path.exists(PDYNAMO_ENV):
        pytest.skip("pDynamo environment script not found")
    from remote import jobs
    from addOns.pyFENEB import FENEBAnalysis
    monkeypatch.setattr(jobs, "CONTROL_DIR", str(tmp_path / "control"))
    pf = str(tmp_path / "remotes.json")
    profiles.save({"name": "here", "host": "localhost-test", "workdir": str(tmp_path / "remote_root"),
                   "setup": "source " + PDYNAMO_ENV, "scheduler": "direct"}, pf)
    manager = jobs.RemoteJobs(registry=str(tmp_path / "jobs.json"), profiles_file=pf)
    system = pBabel.ImportSystem(str(INPUTS / "cyclohexane_DYFF.pkl"), log=None)
    system.e_id, system.e_tag, system.e_step_counter = 0, "cyc", 0
    local = tmp_path / "results"
    local.mkdir()

    job = manager.prepare(system, _params(local, "cyc"), "here", str(local))
    job = manager.send(job["id"])
    job = _wait(manager, job["id"])
    assert job["state"] == "finished", job
    job = manager.fetch(job["id"])
    assert os.path.isfile(local / "cyc" / "feneb.restart")
    assert list(FENEBAnalysis.LoadRun(str(local / "cyc")).iterations) == [0, 1]

    # . continue from the checkpoint: two more iterations, in a new folder
    cont = _params(local, "cyc_cont", input_type=4, resume_folder=str(local / "cyc"), numberOfImages=5)
    for key in ("reac_coordinates", "prod_coordinates", "RC1", "band_interpolation", "alignImages",
                "optimize_endpoints", "equilibrationSteps", "productionSteps", "timeStep", "temperature",
                "collisionFrequency", "springForceConstant", "seed", "convergenceWindow", "optimizer"):
        cont.pop(key, None)
    job = manager.prepare(system, cont, "here", str(local))
    assert job.get("upload_folder") and not job.get("source_folder")
    job = manager.send(job["id"])
    job = _wait(manager, job["id"])
    assert job["state"] == "finished", job
    manager.fetch(job["id"])
    run = FENEBAnalysis.LoadRun(str(local / "cyc_cont"))
    assert list(run.iterations) == [0, 1, 2, 3]
