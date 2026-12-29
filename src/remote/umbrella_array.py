#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: umbrella sampling split into SLURM array tasks (PROTOTYPE)
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Maintainer:
#      Fernando Bachega <ferbachega@gmail.com> or <easyhybrid3@gmail.com>
#
#  Description:
#      Parallel umbrella sampling (input_type 1 or 2: one starting frame per
#      window, frame<i>.pkl in a folder) runs its windows independently. As a
#      remote job today it is ONE job on ONE node, and the windows share that
#      node's CPUs through a multiprocessing.Pool. Here the windows are spread
#      over SLURM array tasks, which may run on any nodes:
#
#          setup    makes one folder per task (tasks/task_<k>/): the frames of
#                   its windows (links into input/) and a parameters.pkl
#          array    task k runs runner.run() on its own folder -- an ordinary
#                   UmbrellaSampling run of its windows, so each window gives
#                   the same result whichever node runs it
#          collect  copies every task's trajectories into output/<traj>/ and
#                   writes one output.log; runs even if some tasks failed, and
#                   then says which windows are missing
#
#      Serial umbrella sampling (input_type 0, each window starts where the
#      previous one ended) cannot be split this way.
#
#      Commands (run by the scheduler scripts, or by hand):
#          python3 -m remote.umbrella_array make    <job_dir> <n_tasks> <cpus_per_task>
#          python3 -m remote.umbrella_array run     <job_dir> <task>
#          python3 -m remote.umbrella_array collect <job_dir>
#
import json
import os
import pickle
import shutil
import sys

from remote import runner

PARALLEL_INPUT_TYPES = (1, 2)
TRAJECTORY_FOLDERS = ("equilibration", "data_collection", "data_collection_traj", "optmization.ptGeo")


def window_index(name):
    """ 'frame<i>.pkl' -> i, the naming UmbrellaSampling reads. """
    return int(name[5:-4])


def window_files(source):
    """ The frame<i>.pkl files of a folder, sorted by window index. """
    names = [f for f in os.listdir(source) if f.startswith("frame") and f.endswith(".pkl")]
    return sorted(names, key=window_index)


def assign(names, n_tasks):
    """ Round robin over the windows: task k gets windows k, k + n, k + 2n, ... """
    tasks = {k: [] for k in range(n_tasks)}
    for position, name in enumerate(names):
        tasks[position % n_tasks].append(name)
    return tasks


def _load_parameters(job_dir):
    with open(os.path.join(job_dir, "parameters.pkl"), "rb") as f:
        return pickle.load(f)


def make_tasks(job_dir, n_tasks, cpus_per_task=1):
    """ Writes tasks/task_<k>/ for k < n_tasks (never more tasks than windows).
        Returns the number of tasks written. """
    job_dir = os.path.abspath(job_dir)
    params = _load_parameters(job_dir)
    if params.get("input_type") not in PARALLEL_INPUT_TYPES:
        raise ValueError("Only parallel umbrella sampling (input_type 1 or 2) can be split; "
                         "this run has input_type {}.".format(params.get("input_type")))
    source = os.path.join(job_dir, params["source_folder"])
    names = window_files(source)
    if not names:
        raise ValueError("No frame<i>.pkl windows in {}.".format(source))
    n_tasks = max(1, min(int(n_tasks), len(names)))
    with open(os.path.join(job_dir, "job.json")) as f:
        job = json.load(f)
    for k, mine in assign(names, n_tasks).items():
        task_dir = os.path.join(job_dir, "tasks", "task_{}".format(k))
        windows = os.path.join(task_dir, "input", "windows")
        os.makedirs(windows)
        for name in mine:
            os.symlink(os.path.join(source, name), os.path.join(windows, name))
        os.symlink(os.path.join(job_dir, "system.pkl"), os.path.join(task_dir, "system.pkl"))
        task_job = dict(job, id="{}-t{}".format(job["id"], k))
        with open(os.path.join(task_dir, "job.json"), "w") as f:
            json.dump(task_job, f, indent=1, default=str)
        task_params = dict(params, source_folder="input/windows", NmaxThreads=max(1, int(cpus_per_task)))
        with open(os.path.join(task_dir, "parameters.pkl"), "wb") as f:
            pickle.dump(task_params, f, protocol=4)
    return n_tasks


def count_tasks(job_dir):
    base = os.path.join(job_dir, "tasks")
    return len([d for d in os.listdir(base) if d.startswith("task_")]) if os.path.isdir(base) else 0


def run_task(job_dir, task):
    """ Runs the windows of one task (an ordinary remote run in its own folder). """
    task_dir = os.path.join(os.path.abspath(job_dir), "tasks", "task_{}".format(int(task)))
    return runner.run(task_dir)


def _read_status(task_dir):
    path = os.path.join(task_dir, "status.json")
    if not os.path.isfile(path):
        return {"state": "missing", "error": "no status.json"}
    with open(path) as f:
        return json.load(f)


def collect(job_dir):
    """ Merges the trajectories of every task into output/<traj>/ and writes one
        output.log and the job status. Returns the list of problems (empty if none). """
    job_dir = os.path.abspath(job_dir)
    params = _load_parameters(job_dir)
    traj = params["traj_folder_name"]
    merged = os.path.join(job_dir, "output", traj)
    os.makedirs(merged, exist_ok=True)
    problems, logs = [], []
    n_tasks = count_tasks(job_dir)
    if n_tasks == 0:
        # . the setup did not create the tasks: nothing ran, so there is nothing to merge
        problems.append("the setup job created no window tasks")
    for k in range(n_tasks):
        task_dir = os.path.join(job_dir, "tasks", "task_{}".format(k))
        status = _read_status(task_dir)
        if status.get("state") != "finished":
            problems.append("task {}: {} {}".format(k, status.get("state"), status.get("error") or ""))
        source = os.path.join(task_dir, "output", traj)
        if not os.path.isdir(source):
            continue
        for folder in TRAJECTORY_FOLDERS:
            if os.path.isdir(os.path.join(source, folder)):
                shutil.copytree(os.path.join(source, folder), os.path.join(merged, folder), dirs_exist_ok=True)
        log = os.path.join(source, "output.log")
        if os.path.isfile(log):
            with open(log, errors="replace") as f:
                logs.append("\n===== task {} =====\n".format(k) + f.read())
    with open(os.path.join(merged, "output.log"), "w") as f:
        f.write("".join(logs))
    missing = missing_windows(job_dir, params, merged) if n_tasks else []
    if missing:
        problems.append("{} window(s) have no data: {}".format(len(missing), ", ".join(str(i) for i in missing)))
    state = "finished" if not problems else "error"
    runner._write_status(job_dir, state=state, logfile=os.path.join(traj, "output.log"),
                         error=("; ".join(problems) if problems else None),
                         tasks=n_tasks, failed_tasks=sum(1 for p in problems if p.startswith("task ")),
                         missing_windows=missing)
    return problems


def missing_windows(job_dir, params, merged):
    """ Indices of the windows with no data_collection result in the merged folder. """
    names = window_files(os.path.join(job_dir, params["source_folder"]))
    done = set(os.listdir(os.path.join(merged, "data_collection"))) if os.path.isdir(
        os.path.join(merged, "data_collection")) else set()
    return [window_index(n) for n in names if "window{}.ptRes".format(window_index(n)) not in done]


if __name__ == "__main__":
    command = sys.argv[1]
    if command == "make":
        print("made", make_tasks(sys.argv[2], int(sys.argv[3]), int(sys.argv[4])), "tasks")
    elif command == "run":
        sys.exit(run_task(sys.argv[2], sys.argv[3]))
    elif command == "collect":
        problems = collect(sys.argv[2])
        print("collected;", "problems: " + "; ".join(problems) if problems else "all tasks finished")
    else:
        sys.exit("unknown command " + command)
