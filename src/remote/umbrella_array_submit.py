#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: test driver for umbrella sampling split into SLURM array tasks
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
#      Prepares and sends a 15-window DYFF cyclohexane umbrella through the
#      same path the GUI and the API use (RemoteJobs.prepare -> send, with
#      parameters["array_tasks"]). The SLURM scripts come from
#      schedulers.Slurm (array jobs) and the work from remote/umbrella_array.py.
#
#          python3 -m remote.umbrella_array_submit --profile bigblue --tasks 15
#          python3 -m remote.umbrella_array_submit --profile bigblue --tasks 0     (one job, Pool, as before)
#
import argparse
import os
import sys
import time

from remote import jobs as jobs_module


def demo_parameters(system, windows, traj_name, n_windows, threads):
    md = {"collisionFrequency": 25.0, "integrator": "Langevin", "logFrequency": 1000,
          "normal_deviate_generator": None, "pressure": None, "pressureControl": False,
          "pressureCoupling": None, "seed": 1234, "simulation_type": "Umbrella_Sampling",
          "steps_dc": 4000, "steps_eq": 1000, "temperature": 300.0, "temperatureControl": True,
          "temperatureCoupling": None, "temperatureScaleFrequency": 100, "temperatureStart": 300.0,
          "timeStep": 0.001, "trajectory_frequency": 100, "trajectory_frequency_dc_ptGeo": 100,
          "trajectory_frequency_dc_ptRes": 10}
    rc = {"rc_type": "simple_distance", "ATOMS": [1, 4], "ATOM_NAMES": ["C1", "C4"],
          "RC": [["C1", 1, "C4", 4, 1.0, 1.0]], "force_constant": 1000.0,
          "dminimum": 0.0, "dincre": 0.0, "nsteps": n_windows}
    return {"simulation_type": "Umbrella_Sampling", "input_type": 2, "folder": "output",
            "traj_folder_name": traj_name, "source_folder": windows, "RC1": rc, "RC2": None,
            "OPT_parm": None, "MD_parm": md, "NmaxThreads": threads, "queue": None,
            "vobj": None, "new_vobject": False, "system": system}


def main(argv=None):
    parser = argparse.ArgumentParser(description="Umbrella sampling as SLURM array tasks (test driver).")
    parser.add_argument("--profile", default="bigblue")
    parser.add_argument("--tasks", type=int, default=15, help="array tasks; 0 = one job with a Pool (the old way)")
    parser.add_argument("--cpus", type=int, default=1, help="CPUs per array task, or CPUs of the pool job")
    parser.add_argument("--partition", default=None)
    parser.add_argument("--time", default="02:00:00")
    parser.add_argument("--mem", default="4G")
    parser.add_argument("--name", default="us_chx")
    parser.add_argument("--windows", default=None, help="folder of frame<i>.pkl windows (default: the tutorial's)")
    parser.add_argument("--control-dir", default=None,
                        help="where bundles and the job registry go (default: scratch_us_array/control), so the "
                             "demo never touches the jobs of the EasyHybrid window")
    args = parser.parse_args(argv)
    here = os.path.dirname(os.path.abspath(__file__))
    repo = os.path.dirname(os.path.dirname(here))
    inputs = os.path.join(repo, "examples", "tutorials", "13_feneb_validation", "inputs", "cyclohexane")
    from pBabel import ImportSystem
    system = ImportSystem(os.path.join(inputs, "cyclohexane_DYFF.pkl"), log=None)
    system.e_id, system.e_tag, system.e_step_counter = 0, "chx", 0
    windows = os.path.abspath(args.windows) if args.windows else os.path.join(inputs, "initial_band.ptGeo")
    n_windows = len(os.listdir(windows))
    control = os.path.abspath(args.control_dir or os.path.join(repo, "scratch_us_array", "control"))
    os.makedirs(control, exist_ok=True)
    jobs_module.CONTROL_DIR = control
    manager = jobs_module.RemoteJobs(registry=os.path.join(control, "remote_jobs.json"))
    params = demo_parameters(system, windows, args.name, n_windows, args.cpus if args.tasks == 0 else 1)
    if args.tasks:
        params["array_tasks"] = args.tasks
    overrides = {"time": args.time, "mem": args.mem}
    if args.partition:
        overrides["partition"] = args.partition
    local = os.path.join(repo, "scratch_us_array", time.strftime("%Y%m%d-%H%M%S"))
    os.makedirs(local, exist_ok=True)
    job = manager.prepare(system, params, args.profile, local, cpus=args.cpus, name=args.name, overrides=overrides)
    job = manager.send(job["id"])
    print("job", job["id"], "state", job["state"], "remote_dir", job.get("remote_dir"),
          "scheduler_id", job.get("scheduler_id"), "array_ids", job.get("array_ids"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
