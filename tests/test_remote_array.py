"""
Umbrella windows split over SLURM array tasks (src/remote/umbrella_array.py,
schedulers.Slurm array jobs). No SLURM and no pDynamo here: the scheduler
commands go to a fake transport, and the collect step runs on folders built
by hand.
"""
import os
import pickle

import pytest

from remote import profiles, schedulers, umbrella_array as ua


class FakeTransport:
    """ Records the shell commands; sbatch answers 1001, 1002, ... """
    def __init__(self):
        self.commands, self.next_id = [], 1001

    def run(self, command, timeout=120, check=True, stdin=None):
        self.commands.append(command)
        if "sbatch" in command:
            self.next_id += 1
            return 0, str(self.next_id - 1) + "\n", ""
        return 0, "", ""


def _slurm_profile():
    return profiles._merge({"name": "hpc", "host": "hpc", "workdir": "/s", "scheduler": "slurm",
                            "python": "python3", "slurm": {"partition": "acomputeq", "mem": "4G"}})


def _array_job():
    return {"id": "j1", "name": "us", "cpus": 2, "array_tasks": 15, "array_cpus": 2, "processes": 1}


def test_array_scripts_chain_and_commands():
    files = schedulers.get("slurm").files(_slurm_profile(), _array_job(), "/s/jobs/j1", "/s/easyhybrid/src")
    assert sorted(files) == ["array.slurm", "collect.slurm", "setup.slurm"]
    assert "#SBATCH --array=0-14" in files["array.slurm"]
    assert "#SBATCH --cpus-per-task=2" in files["array.slurm"]
    assert "#SBATCH --cpus-per-task=1" in files["setup.slurm"]
    for name in files:
        assert "#SBATCH --kill-on-invalid-dep=yes" in files[name], name
        assert "#SBATCH --partition=acomputeq" in files[name], name
    assert "-m remote.umbrella_array make /s/jobs/j1 15 2" in files["setup.slurm"]
    assert "-m remote.umbrella_array run /s/jobs/j1 $SLURM_ARRAY_TASK_ID" in files["array.slurm"]
    assert "-m remote.umbrella_array collect /s/jobs/j1" in files["collect.slurm"]
    assert "remote.runner" not in "".join(files.values())


def test_plain_job_still_one_script():
    files = schedulers.get("slurm").files(_slurm_profile(), {"id": "p", "cpus": 4}, "/s/jobs/p", "/s/src")
    assert list(files) == ["job.slurm"]
    assert "-m remote.runner /s/jobs/p" in files["job.slurm"]


def test_array_submit_chains_dependencies_and_records_ids(tmp_path):
    transport, job = FakeTransport(), _array_job()
    last = schedulers.get("slurm").submit(transport, str(tmp_path), job)
    sbatch = [c for c in transport.commands if "sbatch" in c]
    assert "setup.slurm" in sbatch[0] and "--dependency" not in sbatch[0]
    assert "--dependency=afterok:1001" in sbatch[1] and "array.slurm" in sbatch[1]
    assert "--dependency=afterany:1002" in sbatch[2] and "collect.slurm" in sbatch[2]
    assert job["array_ids"] == ["1001", "1002", "1003"]
    assert last == "1003"


def test_array_cancel_cancels_the_whole_chain():
    transport = FakeTransport()
    job = {"scheduler_id": "1004", "array_ids": ["1002", "1003", "1004"]}
    schedulers.get("slurm").cancel(transport, "1004", job)
    assert transport.commands[-1] == "scancel 1002 1003 1004"


def test_plain_cancel_unchanged():
    transport = FakeTransport()
    schedulers.get("slurm").cancel(transport, "77", {"scheduler_id": "77"})
    assert transport.commands[-1] == "scancel 77"


def _job_dir(tmp_path, windows=4, traj="US"):
    """ A job folder as the setup job leaves it: frame<i>.pkl names and parameters. """
    job_dir = tmp_path / "job"
    (job_dir / "input" / "windows").mkdir(parents=True)
    for i in range(windows):
        (job_dir / "input" / "windows" / "frame{}.pkl".format(i)).write_bytes(b"")
    with open(job_dir / "parameters.pkl", "wb") as f:
        pickle.dump({"traj_folder_name": traj, "source_folder": "input/windows"}, f)
    return job_dir


def _task(job_dir, k, traj, windows):
    """ A finished window task that wrote data_collection for its windows. """
    folder = job_dir / "tasks" / "task_{}".format(k)
    (folder / "output" / traj / "data_collection").mkdir(parents=True)
    for i in windows:
        (folder / "output" / traj / "data_collection" / "window{}.ptRes".format(i)).write_text("x")
    (folder / "output" / traj / "output.log").write_text("log of task {}\n".format(k))
    with open(folder / "status.json", "w") as f:
        f.write('{"state": "finished"}')


def test_collect_all_tasks_finished(tmp_path):
    job_dir = _job_dir(tmp_path, windows=4)
    _task(job_dir, 0, "US", [0, 2])
    _task(job_dir, 1, "US", [1, 3])
    assert ua.collect(str(job_dir)) == []
    merged = job_dir / "output" / "US" / "data_collection"
    assert sorted(os.listdir(merged)) == ["window0.ptRes", "window1.ptRes", "window2.ptRes", "window3.ptRes"]
    assert "===== task 1" in (job_dir / "output" / "US" / "output.log").read_text()


def test_collect_partial_failure_lists_missing_windows(tmp_path):
    job_dir = _job_dir(tmp_path, windows=4)
    _task(job_dir, 0, "US", [0, 2])
    # . task 1 died: no status.json, no output
    (job_dir / "tasks" / "task_1").mkdir(parents=True)
    problems = ua.collect(str(job_dir))
    assert any(p.startswith("task 1:") for p in problems)
    assert any("2 window(s) have no data: 1, 3" in p for p in problems)
    with open(job_dir / "status.json") as f:
        status = __import__("json").load(f)
    assert status["state"] == "error" and status["failed_tasks"] == 1 and status["missing_windows"] == [1, 3]
    # . the windows that finished are kept
    assert os.path.isfile(job_dir / "output" / "US" / "data_collection" / "window0.ptRes")


def test_collect_without_tasks_is_an_error(tmp_path):
    job_dir = _job_dir(tmp_path, windows=4)
    problems = ua.collect(str(job_dir))
    assert problems == ["the setup job created no window tasks"]
    with open(job_dir / "status.json") as f:
        assert __import__("json").load(f)["state"] == "error"


def test_assign_round_robin():
    tasks = ua.assign(["frame{}.pkl".format(i) for i in range(5)], 2)
    assert tasks[0] == ["frame0.pkl", "frame2.pkl", "frame4.pkl"]
    assert tasks[1] == ["frame1.pkl", "frame3.pkl"]


def _prepare_case(tmp_path, monkeypatch, scheduler, **params):
    """ prepare() of a 2-window umbrella with array_tasks on a profile of the given scheduler. """
    pBabel = pytest.importorskip("pBabel")
    from remote import jobs
    monkeypatch.setattr(jobs, "CONTROL_DIR", str(tmp_path / "control"))
    inputs = os.path.join(os.path.dirname(__file__), "..", "examples", "tutorials", "13_feneb_validation",
                          "inputs", "cyclohexane")
    system = pBabel.ImportSystem(os.path.join(inputs, "cyclohexane_DYFF.pkl"), log=None)
    system.e_id, system.e_tag, system.e_step_counter = 0, "chx", 0
    pf = str(tmp_path / "remotes.json")
    profiles.save({"name": "m", "host": "m", "workdir": str(tmp_path / "w"), "scheduler": scheduler}, pf)
    manager = jobs.RemoteJobs(registry=str(tmp_path / "jobs.json"), profiles_file=pf)
    base = {"simulation_type": "Umbrella_Sampling", "input_type": 2, "folder": "output",
            "traj_folder_name": "US", "source_folder": str(tmp_path), "RC1": {}, "RC2": None,
            "MD_parm": {}, "NmaxThreads": 2, "system": system, "array_tasks": 2}
    base.update(params)
    return manager, base


def test_prepare_refuses_array_without_slurm(tmp_path, monkeypatch):
    manager, params = _prepare_case(tmp_path, monkeypatch, "direct")
    from remote.jobs import RemoteError
    with pytest.raises(RemoteError, match="need a SLURM machine"):
        manager.prepare(params["system"], params, "m", str(tmp_path / "local"))


def test_prepare_refuses_serial_umbrella_as_array(tmp_path, monkeypatch):
    manager, params = _prepare_case(tmp_path, monkeypatch, "slurm", input_type=0)
    from remote.jobs import RemoteError
    with pytest.raises(RemoteError, match="Only a parallel umbrella"):
        manager.prepare(params["system"], params, "m", str(tmp_path / "local"))


def test_ssh_control_path_falls_back_for_long_home(tmp_path, monkeypatch):
    from remote import transport
    monkeypatch.setattr(transport, "CONTROL_DIR", "/home/u/.easyhybrid")          # . short: used as it is
    assert transport.control_path() == "/home/u/.easyhybrid/ssh-%C"
    monkeypatch.setattr(transport, "CONTROL_DIR", "/home/u/" + "a_very_long_folder_name/" * 5 + ".easyhybrid")
    tmp = tmp_path / "tmp"
    monkeypatch.setattr(transport.tempfile, "gettempdir", lambda: str(tmp))
    path = transport.control_path()                                                 # . too long: temp folder
    assert path == os.path.join(str(tmp), "easyhybrid-{}".format(os.getuid()), "ssh-%C")
    assert os.path.isdir(os.path.dirname(path))
