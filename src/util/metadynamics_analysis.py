#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: analysis of metadynamics runs (no GUI)
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Description:
#      Reads a metadynamics run (its folder: run.json, hills.dat, fes.dat and the trajectory) and computes
#      what the Metadynamics Analysis window and the API show:
#
#        - the free energy rebuilt from the hills, at any moment of the run (convergence);
#        - the minima and the barriers of the profile;
#        - the statistics of the hills (bias, height, drift of the collective variable);
#        - the frame by frame data of the trajectory: the collective variable, the bias at that
#          frame, the RMSD to the first frame (after superposition), the radius of gyration and the
#          displacement of each atom (what moves, and when).
#
#      Units: the collective variable is in the user units of the run (A or degrees), the free energy and
#      the bias in kJ/mol, the time in ps. The internal units (radians for angles and dihedrals) are only
#      used inside the functions.
#
import json
import math
import os

import numpy as np

GRID_POINTS = 400
DEG = math.pi / 180.0


class RunData:
    """ One metadynamics run read from its folder. """

    def __init__(self, folder, info, hills, fes):
        self.folder = folder
        self.info = info
        self.hills = hills            # N x 4: step, cv (user units), bias (kJ/mol), hill height (kJ/mol)
        self.fes = fes                # M x 2 (from fes.dat) or None

    @property
    def cv(self):
        return self.info["cv"]

    @property
    def unit(self):
        return self.info.get("unit") or ""

    @property
    def scale(self):
        return float(self.info.get("scale", 1.0))

    @property
    def periodic(self):
        return bool(self.info.get("periodic"))

    @property
    def dt(self):
        return float(self.info["time_step"])

    @property
    def steps(self):
        return int(self.info["steps"])

    @property
    def gamma(self):
        return self.info.get("gamma")

    @property
    def times_ps(self):
        return self.hills[:, 0] * self.dt


def load_run(folder):
    """ The run in `folder` (the <name> folder of a metadynamics run). Raises FileNotFoundError or ValueError. """
    path = os.path.join(folder, "run.json")
    if not os.path.isfile(path):
        raise FileNotFoundError("No run.json in {}: run the metadynamics again (runs made before the "
                                "analysis existed have no run.json).".format(folder))
    with open(path, encoding="utf-8") as f:
        info = json.load(f)
    hills_path = os.path.join(folder, "hills.dat")
    hills = np.loadtxt(hills_path, comments="#", ndmin=2) if os.path.isfile(hills_path) else np.zeros((0, 4))
    if hills.size == 0:
        hills = np.zeros((0, 4))
    fes_path = os.path.join(folder, "fes.dat")
    fes = np.loadtxt(fes_path, comments="#", ndmin=2) if os.path.isfile(fes_path) else None
    return RunData(folder, info, hills, fes)


# ------------------------------------------------------------------ the bias and the free energy
def _difference(s, centres, periodic):
    d = s - centres
    if periodic:
        d = d - 2.0 * math.pi * np.round(d / (2.0 * math.pi))
    return d


def bias_on(grid_internal, centres, heights, sigma, periodic):
    """ Sum of the hills, V(s), on a grid (internal units). """
    V = np.zeros(len(grid_internal))
    if len(centres) == 0:
        return V
    for c, h in zip(centres, heights):          # one hill at a time: small memory, any number of hills
        d = _difference(grid_internal, c, periodic)
        V += h * np.exp(-d * d / (2.0 * sigma * sigma))
    return V


def grid_user(run):
    """ The grid of the free energy, in user units, the same as the fes.dat written by the run. """
    if run.periodic:
        return np.linspace(-180.0, 180.0, 360, endpoint=False)
    centres = run.hills[:, 1]
    if len(centres) == 0:
        return np.linspace(0.0, 1.0, GRID_POINTS)
    sigma = float(run.info["sigma"])
    lo = centres.min() - 3.0 * sigma
    hi = centres.max() + 3.0 * sigma
    if run.info.get("nonnegative"):
        lo = max(lo, 0.0)
    return np.linspace(lo, hi, GRID_POINTS)


def free_energy(run, hill_count=None, grid=None):
    """ Free energy (kJ/mol, minimum 0) rebuilt from the first hill_count hills, on the grid (user units).

    Standard metadynamics: F = -V. Well-tempered: F = -(gamma/(gamma-1)) V. Same formula as the run.
    """
    if grid is None:
        grid = grid_user(run)
    n = len(run.hills) if hill_count is None else int(hill_count)
    h = run.hills[:n]
    scale = run.scale
    V = bias_on(grid * (DEG if run.periodic else scale), h[:, 1] * scale, h[:, 3],
                float(run.info["sigma"]) * scale, run.periodic)
    F = -V if not run.gamma else -(float(run.gamma) / (float(run.gamma) - 1.0)) * V
    return F - F.min() if len(F) else F


def convergence(run, fractions=None):
    """ The free energy rebuilt at several times of the run (fractions of its length).

    Returns a dict: fractions, hill counts, one free-energy profile per fraction (rows), and the RMS change
    between consecutive fractions over the sampled part of the profile (F at the last fraction <= 30 kJ/mol).
    The change goes to zero as the profile converges.
    """
    if fractions is None:
        fractions = np.round(np.linspace(0.1, 1.0, 10), 4)
    grid = grid_user(run)
    times = run.hills[:, 0]
    total = run.steps if run.steps else (times.max() if len(times) else 1)
    profiles, counts = [], []
    for f in fractions:
        n = int(np.sum(times <= f * total))
        counts.append(n)
        profiles.append(free_energy(run, n, grid))
    profiles = np.array(profiles) if profiles else np.zeros((0, len(grid)))
    rms, mask_size = [], 0
    if len(profiles) >= 2:
        last = profiles[-1]
        mask = last <= 30.0
        mask_size = int(mask.sum())
        for k in range(1, len(profiles)):
            diff = profiles[k] - profiles[k - 1]
            rms.append(float(np.sqrt(np.mean(diff[mask] ** 2))) if mask.any() else float("nan"))
    return {"fractions": [float(f) for f in fractions], "hills": counts, "grid": grid, "profiles": profiles,
            "rms_change": rms, "mask_points": mask_size}


def basins(grid, F):
    """ Local minima of a profile, with the barrier from each one to the global minimum.

    Returns a list of dicts sorted by free energy: x, F, barrier (highest point between the minimum and the
    global minimum, minus its own F; 0 for the global minimum).
    """
    F = np.asarray(F)
    if len(F) < 2:
        return []
    g = int(np.argmin(F))
    out = []
    for i in range(len(F)):
        left = F[i - 1] if i > 0 else np.inf
        right = F[i + 1] if i < len(F) - 1 else np.inf
        if F[i] <= left and F[i] <= right:
            if i == g:
                barrier = 0.0
            else:
                lo, hi = sorted((i, g))
                barrier = float(np.max(F[lo:hi + 1]) - F[i])
            out.append({"x": float(grid[i]), "F": float(F[i]), "barrier": barrier})
    return sorted(out, key=lambda b: b["F"])


# ------------------------------------------------------------------ the hills
def hill_statistics(run):
    """ Numbers about the hills: the bias at the last hill, the height of the first and last hills, the spread
    of the collective variable, and the drift between the first and the second half of the run. """
    h = run.hills
    if len(h) == 0:
        return {"hills": 0}
    half = len(h) // 2
    first, second = h[:half, 1], h[half:, 1]
    last_quarter = h[int(0.75 * len(h)):]
    if len(last_quarter) >= 2 and np.ptp(last_quarter[:, 0]) > 0:
        slope = float(np.polyfit(last_quarter[:, 0] * run.dt, last_quarter[:, 2], 1)[0])   # kJ/mol per ps
    else:
        slope = 0.0
    bias_last = float(h[-1, 2])
    return {"hills": int(len(h)),
            "last_bias": bias_last,
            "first_height": float(h[0, 3]),
            "last_height": float(h[-1, 3]),
            "bias_slope_last_quarter": slope,
            "bias_growth_last_quarter": float(slope * (last_quarter[-1, 0] - last_quarter[0, 0]) * run.dt)
            if len(last_quarter) >= 2 else 0.0,
            "cv_min": float(h[:, 1].min()), "cv_max": float(h[:, 1].max()),
            "cv_mean": float(h[:, 1].mean()), "cv_std": float(h[:, 1].std()),
            "cv_mean_first_half": float(first.mean()) if len(first) else float("nan"),
            "cv_mean_second_half": float(second.mean()) if len(second) else float("nan")}


def occupancy(values, times, bins=60, blocks=20, lo=None, hi=None):
    """ Counts of the values in bins (rows) over time blocks (columns): where the run was, and when.
    Returns (matrix bins x blocks, bin edges, block edges in the time of `times`)."""
    values = np.asarray(values, dtype=float)
    times = np.asarray(times, dtype=float)
    if len(values) == 0:
        return np.zeros((bins, blocks)), np.linspace(0, 1, bins + 1), np.linspace(0, 1, blocks + 1)
    lo = float(values.min()) if lo is None else lo
    hi = float(values.max()) if hi is None else hi
    if hi <= lo:
        hi = lo + 1.0
    t0, t1 = float(times.min()), float(times.max())
    if t1 <= t0:
        t1 = t0 + 1.0
    edges_v = np.linspace(lo, hi, bins + 1)
    edges_t = np.linspace(t0, t1, blocks + 1)
    H, _, _ = np.histogram2d(values, times, bins=[edges_v, edges_t])
    return H, edges_v, edges_t


# ------------------------------------------------------------------ the trajectory
def _coordinates_of(frame):
    c3 = frame[0] if isinstance(frame, tuple) else frame
    return c3, np.array(list(c3.RowIterator()), dtype=float).reshape(-1, 3)


def trajectory_data(run, system):
    """ Frame by frame data of the run's trajectory, read with the given pDynamo system (same atoms).

    Returns a dict of arrays: step, time (ps), cv (user units), bias (kJ/mol, of the hills deposited before
    that frame), rmsd (A, all atoms, after superposition on the first frame), rg (A, mass weighted), and
    displacement (natoms x frames, A: each atom's distance from its first-frame position after superposition).
    """
    from pBabel import ImportTrajectory
    from ehbackend.p_methods.metadynamics import make_cv, kabsch_superpose

    path = run.info["trajectory"]
    if not os.path.isdir(path):
        raise FileNotFoundError("Trajectory not found: {}".format(path))
    natoms = int(run.info["natoms"])
    if len(system.atoms) != natoms:
        raise ValueError("The system has {} atoms; the run has {}.".format(len(system.atoms), natoms))
    masses = np.array(run.info["masses"], dtype=float)
    traj = ImportTrajectory(path, system, format="ptGeo")
    freq = int(run.info.get("trajectory_frequency") or 1)
    options = run.info.get("cv_options") or {}
    cv = None
    ref = None
    out = {k: [] for k in ("step", "cv", "bias", "rmsd", "rg")}
    displacement = []
    h_step = run.hills[:, 0]
    for i in range(len(traj)):
        c3, xyz = _coordinates_of(traj.ReadFrame(frame=i))
        if ref is None:
            ref = xyz.copy()
            cv = make_cv(run.cv, run.info["atoms"], masses=masses.tolist(), coordinates=ref,
                         r0=options.get("r0", 3.0), n=options.get("n", 6), m=options.get("m", 12),
                         axis=options.get("axis", "z"))
            rmsd_ref = ref - ref.mean(axis=0)
        step = i * freq
        value_internal = cv.evaluate(c3, False)[0]
        centres = run.hills[h_step < step, 1] * run.scale
        heights = run.hills[h_step < step, 3]
        sigma = float(run.info["sigma"]) * run.scale
        bias = float(bias_on(np.array([value_internal]), centres, heights, sigma, run.periodic)[0])
        pc = xyz - xyz.mean(axis=0)
        R, diff = kabsch_superpose(pc, rmsd_ref)
        out["step"].append(step)
        out["cv"].append(value_internal / run.scale)
        out["bias"].append(bias)
        out["rmsd"].append(float(math.sqrt(np.sum(diff * diff) / natoms)))
        centre_of_mass = (masses[:, None] * xyz).sum(axis=0) / masses.sum()
        out["rg"].append(float(math.sqrt(np.sum(masses * np.sum((xyz - centre_of_mass) ** 2, axis=1))
                                         / masses.sum())))
        displacement.append(np.linalg.norm(diff, axis=1))
    data = {k: np.array(v, dtype=float) for k, v in out.items()}
    data["step"] = data["step"].astype(int)
    data["time"] = data["step"] * run.dt
    data["displacement"] = np.array(displacement).T if displacement else np.zeros((natoms, 0))
    data["cv_name"] = run.cv
    data["unit"] = run.unit
    return data


def summary(run, traj=None, conv=None):
    """ The main numbers of a run, for the window and the API (plain Python types, JSON-ready). """
    conv = conv if conv is not None else convergence(run)
    stats = hill_statistics(run)
    grid = conv["grid"]
    F = conv["profiles"][-1] if len(conv["profiles"]) else None
    minima = basins(grid, F) if F is not None else []
    result = {"cv": run.cv, "unit": run.unit, "atoms": run.info["atoms"], "sigma": run.info["sigma"],
              "height": run.info["height"], "pace": run.info["pace"], "gamma": run.gamma,
              "temperature": run.info["temperature"], "steps": run.steps, "time_ps": run.steps * run.dt,
              "hill_statistics": stats, "minima": minima[:10]}
    if F is not None and len(minima) >= 2:
        deepest, second = minima[0], minima[1]
        lo, hi = sorted((deepest["x"], second["x"]))
        mask = (grid >= lo) & (grid <= hi)
        result["barrier_between_deepest"] = float(np.max(F[mask]) - max(deepest["F"], second["F"]))
    result["convergence_rms_last"] = conv["rms_change"][-1] if conv["rms_change"] else None
    result["convergence_points"] = conv["mask_points"]
    verdict = []
    rms = result["convergence_rms_last"]
    if rms is not None and not math.isnan(rms):
        verdict.append("profile %s: RMS change of the last 10%% of the run is %.2f kJ/mol"
                       % ("stable" if rms <= 1.0 else "still changing", rms))
    if run.gamma:
        if stats.get("hills") and stats["last_height"] < 0.1 * stats["first_height"]:
            verdict.append("well-tempered: hills shrank to %.1f%% of the first one" %
                           (100.0 * stats["last_height"] / stats["first_height"]))
        else:
            verdict.append("well-tempered: hills have not shrunk much yet (longer run needed)")
    else:
        if stats.get("hills") and stats["bias_growth_last_quarter"] > 0.05 * max(abs(stats["last_bias"]), 1e-9):
            verdict.append("standard: the bias grew %.1f%% in the last quarter of the run (not converged)" %
                           (100.0 * stats["bias_growth_last_quarter"] / abs(stats["last_bias"])))
        else:
            verdict.append("standard: the bias grew little in the last quarter of the run")
    result["verdict"] = verdict
    if traj is not None:
        result["trajectory"] = {"frames": int(len(traj["step"])), "cv_min": float(traj["cv"].min()),
                                "cv_max": float(traj["cv"].max()), "rmsd_max": float(traj["rmsd"].max()),
                                "rg_min": float(traj["rg"].min()), "rg_max": float(traj["rg"].max())}
    return result
