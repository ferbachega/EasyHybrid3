#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Adaptive Umbrella Sampling
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program; if not, write to the Free Software
#  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston,
#  MA 02110-1301, USA.
#
#  Maintainer:
#      Fernando Bachega <ferbachega@gmail.com> or <easyhybrid3@gmail.com>
#
#  Description:
#      An orchestration layer on top of the existing, UNMODIFIED
#      UmbrellaSampling.run() (umbrella_sampling.py): runs the user's
#      initial window set exactly as a normal Umbrella Sampling run, then
#      iteratively (a) inserts a new window wherever two neighbours'
#      sampled reaction-coordinate distributions overlap too little for
#      WHAM to bridge them, and (b) raises the force constant of -- and
#      re-samples -- any window whose sampled mean has drifted too far
#      from its own target relative to its own sampled spread. Both
#      triggers are read from ehbackend.us_data.USRun, the same module the
#      Umbrella Sampling Browser / us_check / wham already use -- the
#      result is, at every point, an ordinary Umbrella Sampling run folder
#      (data_collection/, data_collection_traj/, output.log with the usual
#      parameters dict), so no other tool needs to change to read it.
#
#      One new/adjusted window = one isolated call to
#      UmbrellaSampling().run() with RC1.nsteps=1 (a literal restraint
#      target, independent of the starting structure -- umbrella_sampling.py's
#      own "From Coordinates" mode), run in a scratch subfolder of the main
#      run, then moved into data_collection[_traj]/window<N>.* under the
#      next free window index (window ordering is already by RC *target*
#      value everywhere that matters -- USRun/overlap_1d -- not by index,
#      so no renumbering of existing windows is ever needed).
#
import glob
import json
import math
import os
import shutil
import time

from pMolecule import (RestraintDihedral, RestraintDistance, RestraintEnergyModel,
                        RestraintModel, RestraintMultipleDistance)

from ehbackend.p_methods.umbrella_sampling import UmbrellaSampling, _us_geo_opt, _us_molecular_dynamics
from ehbackend.p_methods.wham import WHAMAnalysis
from ehbackend.us_data import KB, USRun

_DEFAULTS = {
    "overlap_tolerance": 0.03,
    "d_tolerance": 0.5,
    "alpha": 0.5,
    "k_max_factor": 1.5,
    "max_iterations": 5,
    "max_new_windows": 20,
    # . A window whose force constant has already been raised this many
    # . times (lifetime total, across the whole run -- not "consecutive")
    # . stops being raised further, even if its deviation is still above
    # . d_tolerance: if k_max_factor-sized jumps haven't fixed it by then,
    # . more of the same almost never will (a real case: equilibrationSteps
    # . too low/zero for the window's own target, or a reaction coordinate
    # . coupled to another, slower degree of freedom -- raising k alone
    # . cannot fix either), and letting it escalate forever is wasted
    # . compute at best; at worst the ever-stiffer restraint starts
    # . fighting the integrator itself. One warning is logged when a
    # . window first hits this cap; see also docs/adaptive_umbrella_sampling_report.md.
    "max_k_raises_per_window": 4,
    # . 2D only (ignored for 1D runs): "point" inserts exactly the missing
    # . window; "row_column" inserts a whole new row/column (one window per
    # . existing distinct value of the OTHER coordinate), keeping the grid
    # . rectangular at the cost of more windows per fix. See _decide_insertions_2d.
    "insertion_mode": "point",
    # . Not exposed in the GUI/automation API (internal/reporting use only,
    # . e.g. the case-study report script) -- saves a small per-iteration
    # . JSON snapshot under <runFolder>/_history/, see the keep_history
    # . block in run() below.
    "keep_history": False,
}

_TEMP_FOLDER_NAME = "_adaptive_tmp"


# ============================================================================ pure decision logic
# (no pDynamo/file I/O below -- unit-tested directly against synthetic input)

def _adequate_bins(lo, hi, min_std, base=60, cap=500):
    """ Smallest base-doubling bin count whose histogram bin width is at
    most half the narrowest neighbouring window's own sampled spread -- a
    too-coarse histogram would under/over-estimate the real overlap between
    windows ("garantir que o numero de bins está adequado"). """
    bins = int(base)
    if min_std is None or min_std <= 0 or hi <= lo:
        return bins
    while bins < cap and (hi - lo) / bins > 0.5 * min_std:
        bins *= 2
    return min(bins, cap)


def _new_force_constant(k_old, D_i, d_tolerance, alpha, k_max_factor):
    """ k_new = k_old * [1 + alpha * max(0, D_i - D_tol)], capped at a
    k_max_factor multiple of k_old per update (user's own Section 1). """
    factor = 1.0 + alpha * max(0.0, D_i - d_tolerance)
    factor = min(factor, k_max_factor)
    return k_old * factor


def _apply_raise_cap(items, count_key_of, raiseCounts, cappedWarned, maxRaises):
    """ Splits a list of raise-decision items (1D: (key, D_i); 2D: (key, component, D_i))
    into (actionable, newlyCapped) against a lifetime (whole-run) raiseCounts dict keyed
    by count_key_of(item) -- see max_k_raises_per_window's own comment in _DEFAULTS for
    why this cap exists. An item whose count key has already reached maxRaises is
    dropped from actionable; the first time that happens for a given count key, it is
    also added to cappedWarned (mutated in place, so later iterations of the same run
    see it and stay silent) and returned in newlyCapped for the caller to log once.
    Does not itself increment raiseCounts: only the caller knows which actionable items
    are actually acted on this iteration (some may still be dropped later, e.g. by a
    budget check), so only those should bump the count. """
    actionable, newlyCapped = [], []
    for item in items:
        countKey = count_key_of(item)
        if raiseCounts.get(countKey, 0) >= maxRaises:
            if countKey not in cappedWarned:
                cappedWarned.add(countKey)
                newlyCapped.append(countKey)
        else:
            actionable.append(item)
    return actionable, newlyCapped


def _decide_actions(stats, targets, forces, overlap_pairs, d_tolerance, overlap_tolerance):
    """ From one stats()/overlap_1d() snapshot, decide what to do next.

    stats          -- { key: {"n", "mean": [x], "std": [x], ...} } (USRun.stats() shape; a
                       window with st["n"] == 0 is skipped: nothing to judge it by yet)
    targets, forces -- { key: float } current target / force constant per key
    overlap_pairs  -- [ (key_a, key_b, overlap) ] of neighbouring pairs (USRun.overlap_1d()[0])

    Returns (toRaise, toInsert):
      toRaise  -- [ (key, D_i) ], D_i = |mean-target|/std -- the window's own mean sits
                  too far from its own target relative to its own sampled spread.
      toInsert -- [ (key_a, key_b, target_mid, k_new) ], one per neighbour pair whose
                  overlap is below tolerance -- target_mid is the arithmetic midpoint
                  of the two targets, k_new the average of their own force constants.
    Independent, complementary triggers (not a single merged score): a gap between two
    windows and a mis-centred window are different failure modes with different fixes,
    and both can fire in the same iteration for different windows/pairs. """
    toRaise = []
    for key, st in stats.items():
        if not st.get("n"):
            continue
        std = st["std"][0]
        D_i = abs(st["mean"][0] - st["target"][0]) / std if std > 0 else 0.0
        if D_i > d_tolerance:
            toRaise.append((key, D_i))

    toInsert = []
    for a, b, overlap in overlap_pairs:
        if overlap < overlap_tolerance:
            target_mid = 0.5 * (targets[a] + targets[b])
            k_new = 0.5 * (forces[a] + forces[b])
            toInsert.append((a, b, target_mid, k_new))

    return toRaise, toInsert


def _plan_renumbered_insertions(orderedKeys, insertions):
    """ 1D only: where a newly-inserted window should actually land so that
    window index always equals rank along the reaction coordinate (window
    i is always the i-th lowest target) -- i.e. a window inserted between
    windows i and i+1 becomes the new i+1, and every existing window from
    the old i+1 onward shifts up by one, rather than always taking the
    next free top-level index (this module's own, cheaper default
    elsewhere -- 2D keeps that scheme; only 1D renumbers, per the user's
    own request).

    orderedKeys -- existing window keys, sorted by target value;
                   orderedKeys[i] is assumed to currently BE window i (the
                   invariant this function maintains call after call).
    insertions  -- [ (afterKey, payload) ], afterKey the LEFT member of the
                   neighbour pair a new window goes between (its right
                   neighbour is whichever key currently follows it in
                   orderedKeys); payload is opaque, carried through
                   unchanged into newWindowOps.

    Returns (renameOps, newWindowOps):
      renameOps    -- [ (oldIndex, newIndex) ], oldIndex != newIndex,
                       sorted by newIndex DESCENDING -- the only order
                       that never overwrites a not-yet-moved file: each
                       rename's destination was already vacated by the
                       previous (higher-newIndex) rename in this same
                       list, since every shift only ever moves a window to
                       a HIGHER index, never lower.
      newWindowOps -- [ (newIndex, payload) ], one per insertion, sorted
                       by newIndex ascending. The caller must execute every
                       renameOp first, then these -- never interleaved. """
    positions = [orderedKeys.index(afterKey) for afterKey, _payload in insertions]
    processOrder = sorted(range(len(insertions)), key=lambda n: positions[n])

    working = [("existing", k) for k in orderedKeys]
    offset = 0
    for n in processOrder:
        working.insert(positions[n] + 1 + offset, ("new", n))
        offset += 1

    renameOps, newWindowOpsByIndex = [], {}
    for newIndex, (tag, value) in enumerate(working):
        if tag == "new":
            newWindowOpsByIndex[newIndex] = insertions[value][1]
        else:
            oldIndex = value[0]
            if oldIndex != newIndex:
                renameOps.append((oldIndex, newIndex))

    renameOps.sort(key=lambda pair: pair[1], reverse=True)
    newWindowOps = sorted(newWindowOpsByIndex.items())
    return renameOps, newWindowOps


def _decide_deviations_2d(stats, d_tolerance, dims=2):
    """ _decide_actions's own toRaise logic, generalized to dims RC
    components judged INDEPENDENTLY of each other (RC1's own k1 and RC2's
    own k2 are independent restraints in the same RestraintModel, so a 2D
    window can need only one of its two force constants raised).

    Returns [ (key, component, D_i) ], component 0 = RC1, 1 = RC2. """
    out = []
    for key, st in stats.items():
        if not st.get("n"):
            continue
        for d in range(dims):
            std = st["std"][d]
            D_i = abs(st["mean"][d] - st["target"][d]) / std if std > 0 else 0.0
            if D_i > d_tolerance:
                out.append((key, d, D_i))
    return out


def _target_distance(t1, t2):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(t1, t2)))


def _closest_in_group(groupKeys, targets, axis, value):
    """ Among `groupKeys` (all sharing the same value on the OTHER axis --
    one row or one column of USRun.grid_axes()), the one whose own
    target[axis] is closest to `value`. """
    return min(groupKeys, key=lambda k: abs(targets[k][axis] - value))


def _decide_insertions_2d(targets, forces, overlap_pairs, constantRC1, constantRC2,
                           overlap_tolerance, insertion_mode, tolerance=None):
    """ 2D analogue of _decide_actions's own toInsert half, from one
    USRun.overlap_2d()/grid_axes() snapshot.

    targets, forces -- { key: (t1, t2) } / { key: (k1, k2) }
    overlap_pairs   -- USRun.overlap_2d()'s own return
    constantRC1, constantRC2 -- USRun.grid_axes()'s own return (value-grouped
                       rows/columns -- which existing distinct RC1/RC2 values
                       to span for "row_column" mode)

    Returns a list of actions, each either:
      {"mode": "point", "target": (t1,t2), "k": (k1,k2), "start": key, "overlap": o}
    or:
      {"mode": "row_column", "axis": 0 or 1, "value": midpoint, "overlap": o,
       "points": [ {"target": (t1,t2), "k": (k1,k2), "start": key}, ... ]}
    "point" inserts exactly the missing window (cheap, grid becomes
    irregular); "row_column" inserts a whole new row (axis=0, one point per
    EXISTING distinct RC2 value) or column (axis=1, one point per existing
    distinct RC1 value) -- several flagged pairs along the same boundary
    (e.g. every column showing the same RC1 gap, the expected case on a
    uniform grid) collapse into ONE row/column action, not one per pair. """
    flagged = [(a, b, o) for a, b, o in overlap_pairs if o < overlap_tolerance]

    if tolerance is None:
        # . Same adaptive scheme as USRun.grid_axes() (1% of the larger
        # . axis' own value span) -- keeps the two consistent, since
        # . overlap_pairs/constantRC1/constantRC2 were already grouped by
        # . grid_axes() using that same scheme.
        if targets:
            v1 = [t[0] for t in targets.values()]; v2 = [t[1] for t in targets.values()]
            span = max(max(v1) - min(v1), max(v2) - min(v2))
            tolerance = max(span * 0.01, 1e-6)
        else:
            tolerance = 1e-6

    if insertion_mode == "point":
        actions = []
        for a, b, o in flagged:
            target = tuple(0.5 * (targets[a][d] + targets[b][d]) for d in range(2))
            k = tuple(0.5 * (forces[a][d] + forces[b][d]) for d in range(2))
            start = a if _target_distance(targets[a], target) <= _target_distance(targets[b], target) else b
            actions.append({"mode": "point", "target": target, "k": k, "start": start, "overlap": o})
        return actions

    groups = {}
    for a, b, o in flagged:
        sameRC1 = abs(targets[a][0] - targets[b][0]) <= tolerance
        axis = 1 if sameRC1 else 0  # . 0: gap along RC1 (same RC2) -> a new ROW; 1: along RC2 -> a new COLUMN
        mid = 0.5 * (targets[a][axis] + targets[b][axis])
        # . Bucket by multiples of `tolerance` (not a fixed decimal round) so
        # . several pairs along the same boundary, whose own midpoints only
        # . agree to within the same noise grid_axes() already tolerates,
        # . still collapse into one row/column action.
        bucket = round(mid / tolerance) if tolerance > 0 else mid
        groups.setdefault((axis, bucket), []).append((a, b, o, mid))

    actions = []
    for (axis, _bucket), entries in groups.items():
        pairs = [(a, b, o) for a, b, o, _mid in entries]
        mid = sum(m for _a, _b, _o, m in entries) / len(entries)
        worstOverlap = min(o for _a, _b, o in pairs)
        points = []
        if axis == 0:
            k1New = sum(0.5 * (forces[a][0] + forces[b][0]) for a, b, _o in pairs) / len(pairs)
            for t2, groupKeys in constantRC2.items():
                anchor = _closest_in_group(groupKeys, targets, 0, mid)
                points.append({"target": (mid, t2), "k": (k1New, forces[anchor][1]), "start": anchor})
        else:
            k2New = sum(0.5 * (forces[a][1] + forces[b][1]) for a, b, _o in pairs) / len(pairs)
            for t1, groupKeys in constantRC1.items():
                anchor = _closest_in_group(groupKeys, targets, 1, mid)
                points.append({"target": (t1, mid), "k": (forces[anchor][0], k2New), "start": anchor})
        actions.append({"mode": "row_column", "axis": axis, "value": mid, "overlap": worstOverlap, "points": points})
    return actions


def _build_restraint(rc, target, forceConstant):
    """ One pMolecule.Restraint with a LITERAL target value -- same
    dihedral/weighted-distance dispatch umbrella_sampling.py's own
    restraint-building blocks already use (e.g.
    _run_serial_umbrella_sampling_1D), just taking the target as a literal
    argument instead of computing it from dminimum + i*dincre, since 2D has
    no existing literal-target entry point to reuse wholesale (see the
    module docstring). Mirrors feneb.py's own _coordinate() dispatch, which
    solves the exact same "RC1/RC2 dict -> restraint" problem for the same
    dict shape, just returning a bare Restraint instead of a
    FENEBCoordinate wrapper. """
    forceConstant = float(forceConstant)
    target = float(target)
    if rc.get("RC"):
        distances = [(int(a1), int(a2), float(weight)) for (_n1, a1, _n2, a2, weight, _dist) in rc["RC"]]
        model = RestraintEnergyModel.Harmonic(target, forceConstant)
        return RestraintMultipleDistance.WithOptions(energyModel=model, distances=distances)

    rcType = rc.get("rc_type")
    atoms = rc["ATOMS"]
    if rcType == "simple_distance":
        model = RestraintEnergyModel.Harmonic(target, forceConstant)
        return RestraintDistance.WithOptions(energyModel=model, point1=atoms[0], point2=atoms[1])
    elif rcType == "dihedral":
        model = RestraintEnergyModel.Harmonic(target, forceConstant, period=360.0)
        return RestraintDihedral.WithOptions(energyModel=model, point1=atoms[0], point2=atoms[1],
                                              point3=atoms[2], point4=atoms[3])
    elif rcType == "multiple_distance":
        s13 = float(rc.get("sigma_pk1pk3", 1.0)); s31 = float(rc.get("sigma_pk3pk1", -1.0))
        model = RestraintEnergyModel.Harmonic(target, forceConstant)
        return RestraintMultipleDistance.WithOptions(
            energyModel=model, distances=[(atoms[0], atoms[1], s13), (atoms[1], atoms[2], s31)])
    elif rcType == "multiple_distance*4atoms":
        model = RestraintEnergyModel.Harmonic(target, forceConstant)
        return RestraintMultipleDistance.WithOptions(
            energyModel=model, distances=[(atoms[0], atoms[1], 1.0), (atoms[2], atoms[3], -1.0)])
    raise ValueError("Unsupported reaction-coordinate type: {}".format(rcType))


# ============================================================================ orchestration

class AdaptiveUmbrellaSampling:
    """ Simulate > Umbrella Sampling, "Adaptive Sampling" option. """

    def __init__(self):
        pass

    def _log(self, logPath, text):
        """ Append one line to the run's own output.log -- a plain append
        (never a second TextLogFileWriter on this path: that class opens
        its file in "w" mode, so a second instance would truncate
        everything UmbrellaSampling.run() already wrote/closed). """
        with open(logPath, "a") as handle:
            handle.write("\n" + text + "\n")

    def _representative_frame(self, run, key):
        """ The window's own best single geometry (closest sampled frame to
        its target), as a plain (N,3) array ready to assign into a live
        System's coordinates3 -- None if the window has no usable frames. """
        index, _distance = run.representative(key, source="dc")
        files = run.frame_files(key, source="dc")
        if index is None or not files:
            return None
        return USRun.read_frame(files[index])

    def _set_coordinates(self, system, frame):
        """ Same idiom us_data.export_frames() already uses: write into the
        System's own (already-allocated) coordinates3 component by
        component, rather than assigning a bare numpy array to it. """
        for i in range(len(frame)):
            for k in range(3):
                system.coordinates3[i, k] = float(frame[i][k])

    def _shift_window_index(self, runFolder, oldIndex, newIndex):
        """ Renames window<oldIndex>'s on-disk files to window<newIndex>,
        wherever they exist (data_collection/.ptRes, data_collection_traj/
        .ptGeo, equilibration/.ptGeo, optmization.ptGeo/frame<N>.pkl --
        Phase 0's own subfolders; a re-sampled/inserted window never writes
        the last two, see _mini_run). Used by _plan_renumbered_insertions'
        1D renumbering so window index always equals rank along the
        reaction coordinate. Caller must process renames in the order
        _plan_renumbered_insertions itself returns (descending newIndex) --
        this method does no collision checking of its own. """
        for directory, pattern in (
            (os.path.join(runFolder, "data_collection"), "window{:d}.ptRes"),
            (os.path.join(runFolder, "data_collection_traj"), "window{:d}.ptGeo"),
            (os.path.join(runFolder, "equilibration"), "window{:d}.ptGeo"),
        ):
            src = os.path.join(directory, pattern.format(oldIndex))
            if os.path.exists(src):
                shutil.move(src, os.path.join(directory, pattern.format(newIndex)))
        optDirectory = os.path.join(runFolder, "optmization.ptGeo")
        src = os.path.join(optDirectory, "frame{:d}.pkl".format(oldIndex))
        if os.path.exists(src):
            shutil.move(src, os.path.join(optDirectory, "frame{:d}.pkl".format(newIndex)))

    def _mini_run(self, baseParameters, runFolder, index, target, forceConstant, startFrame):
        """ One new or re-sampled window: a single-window, literal-target
        ("From Coordinates", nsteps=1) UmbrellaSampling().run() in a scratch
        subfolder of the main run, its window0.* then moved/renamed into
        the run's own data_collection[_traj]/window<index>.* (replacing any
        existing files there, e.g. when re-sampling in place after a force
        constant increase). """
        system = baseParameters["system"]
        if startFrame is not None:
            self._set_coordinates(system, startFrame)

        tempFolder = os.path.join(runFolder, _TEMP_FOLDER_NAME)
        if os.path.isdir(tempFolder):
            shutil.rmtree(tempFolder)

        rc1 = dict(baseParameters["RC1"])
        rc1["dminimum"] = float(target)
        rc1["dincre"] = 0.0
        rc1["nsteps"] = 1
        rc1["force_constant"] = float(forceConstant)

        miniParameters = dict(baseParameters)
        miniParameters.update({
            "simulation_type": "Umbrella_Sampling", "input_type": 0, "RC1": rc1, "RC2": None,
            "NmaxThreads": 1, "folder": runFolder, "traj_folder_name": _TEMP_FOLDER_NAME,
        })
        UmbrellaSampling().run(miniParameters)

        for sub in ("data_collection", "data_collection_traj"):
            src = os.path.join(tempFolder, sub, "window0." + ("ptRes" if sub == "data_collection" else "ptGeo"))
            if not os.path.exists(src):
                continue
            dst = os.path.join(runFolder, sub, "window{:d}.{}".format(index, "ptRes" if sub == "data_collection" else "ptGeo"))
            if os.path.exists(dst):
                shutil.rmtree(dst)
            shutil.move(src, dst)

        shutil.rmtree(tempFolder, ignore_errors=True)

    def _mini_run_2d(self, baseParameters, runFolder, indexI, indexJ, target1, target2, k1, k2, startFrame):
        """ 2D analogue of _mini_run: one new or re-sampled 2D window. 2D
        has no existing "literal target, no pre-built frame" entry point to
        reuse the way 1D's input_type=0/nsteps=1 does (see the module
        docstring), so this builds the restraints directly
        (_build_restraint, literal RC1/RC2 targets) and calls
        _us_molecular_dynamics -- umbrella_sampling.py's own shared
        MD-running primitive, already used by every 1D/2D/serial/parallel
        code path there -- with the ACTUAL new (indexI, indexJ), writing
        straight into the run's own equilibration/data_collection[_traj]
        folders. No temp folder, no move/rename step (unlike _mini_run). """
        system = baseParameters["system"]
        if startFrame is not None:
            self._set_coordinates(system, startFrame)

        restraints = RestraintModel()
        system.DefineRestraintModel(restraints)
        restraints["RC1"] = _build_restraint(baseParameters["RC1"], target1, k1)
        restraints["RC2"] = _build_restraint(baseParameters["RC2"], target2, k2)

        optParameters = baseParameters.get("OPT_parm")
        if optParameters is not None:
            _us_geo_opt(system, dict(optParameters))

        mdParams = dict(baseParameters["MD_parm"])
        equilibrationDir = os.path.join(runFolder, "equilibration")
        dataCollectionDir = os.path.join(runFolder, "data_collection")
        os.makedirs(equilibrationDir, exist_ok=True)
        os.makedirs(dataCollectionDir, exist_ok=True)
        os.makedirs(dataCollectionDir + "_traj", exist_ok=True)
        _us_molecular_dynamics(system, mdParams, equilibrationDir, mode=0, i=indexI, j=indexJ)
        _us_molecular_dynamics(system, mdParams, dataCollectionDir, mode=1, i=indexI, j=indexJ)

        system.DefineRestraintModel(None)

    def _temperature_adequacy(self, run, stats):
        """ Informational diagnostic ("garantir que... a temperatura de
        amostragem está certa"): the ratio of a window's own EMPIRICAL
        sampled spread to the THEORETICAL restraint width sqrt(kT/2k)
        should be close to 1 if it is actually equilibrated at the nominal
        temperature; windows far from that are flagged, not corrected. """
        flagged = []
        for key, st in stats.items():
            if not st.get("n"):
                continue
            force = run.force(key)
            if not force or force[0] <= 0:
                continue
            sigmaTheoretical = math.sqrt(KB * run.temperature / (2.0 * force[0]))
            if sigmaTheoretical <= 0:
                continue
            ratio = st["std"][0] / sigmaTheoretical
            if ratio < 0.5 or ratio > 2.0:
                flagged.append((key, round(ratio, 2)))
        return flagged

    def run(self, parameters):
        settings = dict(_DEFAULTS)
        settings.update(parameters.get("adaptive") or {})
        if settings.get("insertion_mode") not in ("point", "row_column"):
            settings["insertion_mode"] = "point"

        runFolder = os.path.join(parameters["folder"], parameters["traj_folder_name"])
        logPath = os.path.join(runFolder, "output.log")
        # . simulations_mixin._configure_logfile() guesses this path before the
        # . job actually runs (same pre-existing guess-vs-reality gap already
        # . fixed inside UmbrellaSampling.run() itself for its OWN parameters --
        # . but that fix lands on the *copy* passed to it below, not on this
        # . outer dict, which is what the Process Manager's "open log" actually
        # . tracks) -- corrected here too so it points at the real file.
        parameters["logfile"] = logPath

        # . Phase 0: the initial window set, through the existing,
        # . unmodified UmbrellaSampling().run() -- identical to a plain run.
        initial = dict(parameters)
        initial["simulation_type"] = "Umbrella_Sampling"
        UmbrellaSampling().run(initial)

        initialRun = USRun(runFolder)
        initialWindows = len(initialRun.keys)
        dims = initialRun.dims
        self._log(logPath, "Adaptive Umbrella Sampling: starting with {:d} window(s) ({:d}D"
                            "{}) (overlap tolerance {:.3f}, D tolerance {:.2f}, alpha {:.2f}, "
                            "k factor cap {:.2f}, max {:d} iteration(s), max {:d} new window(s)).".format(
                                initialWindows, dims, ", {} insertion".format(settings["insertion_mode"]) if dims == 2 else "",
                                settings["overlap_tolerance"], settings["d_tolerance"],
                                settings["alpha"], settings["k_max_factor"], settings["max_iterations"],
                                settings["max_new_windows"]))

        # . A real case this warning would have caught: a window whose force
        # . constant kept getting raised (up to k_max_factor compounded every
        # . iteration, 1000 -> 7593 in 5 iterations in one observed run)
        # . because its sampled mean never tracked its target -- not because
        # . the restraint was too weak, but because equilibrationSteps=0
        # . meant production started immediately from the representative
        # . frame, with no time to relax to the (possibly very different)
        # . new target/force constant before being averaged. Phase 0's own
        # . windows at least inherit a sequential progression (each starts
        # . from the previous one's final structure); a re-sampled or
        # . inserted window has no such head start. See
        # . max_k_raises_per_window's own comment: it stops the runaway, it
        # . does not fix this.
        warnings = []
        stepsEq = (parameters.get("MD_parm") or {}).get("steps_eq")
        if not stepsEq:
            warnings.append("MD_parm['steps_eq'] is {}: windows this algorithm re-samples or inserts get no "
                             "equilibration before data collection starts, which can show up as a window's "
                             "force constant being raised repeatedly without its deviation improving (not a "
                             "sign the restraint is too weak). Consider a non-zero steps_eq for adaptive "
                             "runs.".format(stepsEq))
        for message in warnings:
            self._log(logPath, "Adaptive Umbrella Sampling WARNING: {}".format(message))

        if dims == 2:
            iterationRecords, converged, stopReason, windowsAdded, kAdjustments = self._run_2d_loop(
                parameters, runFolder, logPath, settings)
        else:
            iterationRecords, converged, stopReason, windowsAdded, kAdjustments = self._run_1d_loop(
                parameters, runFolder, logPath, settings)

        finalRun = USRun(runFolder)

        # . Final, official PMF (pDynamo3's own WHAM), same call shape
        # . AutomationAPI.wham() already uses -- but with fewer bins per
        # . axis for a 2D run (bins^2 total cells; AutomationAPI.wham()'s
        # . own 100-per-axis default is fine for a dense scan-derived grid,
        # . but can leave a sparse/adaptive grid's histogram with
        # . zero-weight cells, which pSimulation.WHAM itself does not
        # . handle -- found live while testing this). Capped, not scaled
        # . to window count, to stay a simple, predictable default.
        files = sorted(glob.glob(os.path.join(runFolder, "data_collection", "window*.ptRes")))
        whamFolder = os.path.join(runFolder, "wham")
        os.makedirs(whamFolder, exist_ok=True)
        whamParameters = {
            "analysis_type": "wham", "system": None, "file_names": files, "type": 1 if dims == 2 else 0,
            "logFrequency": 1, "maximumIterations": 1000, "rmsGradientTolerance": 0.001,
            "temperature": finalRun.temperature, "bins": [40, 40] if dims == 2 else [100], "resamples": 0,
            "folder": whamFolder, "logfile": "wham",
        }
        try:
            whamOk, whamResults = WHAMAnalysis().run(whamParameters)
        except Exception as error:
            # . The final PMF is a convenience, not the point of the run --
            # . the windows themselves (what matters) are already on disk;
            # . never let a WHAM-side failure (e.g. too few/sparse windows
            # . for the chosen bin count) take down an otherwise-successful
            # . adaptive run.
            whamOk, whamResults = False, "{}: {}".format(type(error).__name__, error)
        if whamOk:
            self._log(logPath, "Adaptive Umbrella Sampling: final WHAM PMF written to {}.".format(
                whamResults.get("pmf")))
        else:
            self._log(logPath, "Adaptive Umbrella Sampling: final WHAM failed: {}.".format(whamResults))

        summary = {
            "initial_windows": initialWindows, "final_windows": len(finalRun.keys),
            "windows_added": windowsAdded, "k_adjustments": kAdjustments,
            "iterations": iterationRecords, "converged": converged, "stop_reason": stopReason,
            "settings": settings, "timestamp": time.asctime(), "warnings": warnings,
        }
        with open(os.path.join(runFolder, "adaptive_summary.json"), "w") as handle:
            json.dump(summary, handle, indent=2, default=str)

        if not converged:
            parameters["warning"] = ("Adaptive Umbrella Sampling stopped without full convergence "
                                      "({}) -- see adaptive_summary.json.").format(stopReason)

    def _run_1d_loop(self, parameters, runFolder, logPath, settings):
        """ The original (1D) iterative loop -- unchanged behaviour, just
        extracted out of run() so run() can also dispatch to _run_2d_loop().
        Returns (iterationRecords, converged, stopReason, windowsAdded, kAdjustments). """
        iterationRecords = []
        converged = False
        stopReason = "max_iterations"
        windowsAdded = []
        kAdjustments = []
        # . Lifetime (whole-run, not per-iteration) raise count per window,
        # . and which windows have already had their one give-up warning
        # . logged -- see max_k_raises_per_window's own comment in _DEFAULTS.
        raiseCounts = {}
        cappedWarned = set()
        maxRaises = int(settings.get("max_k_raises_per_window", 4))

        for iteration in range(int(settings["max_iterations"])):
            run = USRun(runFolder)
            stats = run.stats()
            targets = { k: run.target(k)[0] for k in run.keys if run.target(k) }
            forces  = { k: run.force(k)[0] for k in run.keys if run.force(k) }
            stds = [ stats[k]["std"][0] for k in run.keys if (stats.get(k) or {}).get("n") ]

            if not targets or not stds:
                # . Nothing sampled yet to judge -- should not happen after a
                # . successful Phase 0, but avoids a crash on a pathological
                # . all-empty run instead of a confusing exception.
                self._log(logPath, "Adaptive iteration {:d}: no sampled window data found -- stopping.".format(iteration))
                stopReason = "no_data"
                iterationRecords.append({"iteration": iteration, "error": "no sampled window data"})
                break

            lo = min(targets.values()); hi = max(targets.values())
            bins = _adequate_bins(lo, hi, min(stds))
            pairs, _hist = run.overlap_1d(bins=bins)

            if settings.get("keep_history"):
                # . A lightweight (numbers only, no trajectory files) snapshot of
                # . this iteration's starting state -- windows get overwritten in
                # . place by later iterations, so this is the only record of what
                # . each window's distribution looked like at this point. Used by
                # . the case-study report script to draw the per-iteration figures
                # . ("figuras das gaussianas a cada etapa").
                historyDir = os.path.join(runFolder, "_history")
                os.makedirs(historyDir, exist_ok=True)
                snapshot = {
                    "iteration": iteration, "bins": bins,
                    "windows": { str(k[0]): {"target": targets[k], "mean": stats[k]["mean"][0],
                                              "std": stats[k]["std"][0], "n": stats[k]["n"],
                                              "force_constant": forces.get(k)}
                                 for k in run.keys if (stats.get(k) or {}).get("n") },
                    "overlap_pairs": [ [a[0], b[0], o] for a, b, o in pairs ],
                }
                with open(os.path.join(historyDir, "iter_{:03d}.json".format(iteration)), "w") as handle:
                    json.dump(snapshot, handle, indent=2)

            toRaise, toInsert = _decide_actions(stats, targets, forces, pairs,
                                                 settings["d_tolerance"], settings["overlap_tolerance"])

            record = {"iteration": iteration, "bins": bins, "raised": [], "inserted": [],
                      "min_overlap": round(min((o for _a, _b, o in pairs), default=1.0), 4)}

            flagged = self._temperature_adequacy(run, stats)
            if flagged:
                self._log(logPath, "Adaptive iteration {:d}: temperature-adequacy warning -- "
                                    "{} window(s) with sampled/theoretical spread ratio outside "
                                    "[0.5, 2.0]: {}.".format(iteration, len(flagged), flagged))

            if not toRaise and not toInsert:
                self._log(logPath, "Adaptive Umbrella Sampling converged after {:d} iteration(s): "
                                    "every neighbour overlap >= {:.3f}, every window's deviation "
                                    "<= {:.2f}.".format(iteration, settings["overlap_tolerance"], settings["d_tolerance"]))
                converged = True
                stopReason = "converged"
                iterationRecords.append(record)
                break

            # . Stop raising a window that has already been raised
            # . max_k_raises_per_window times without its deviation dropping
            # . below d_tolerance -- another k_max_factor-sized jump almost
            # . never fixes it (equilibrationSteps too low for this window,
            # . or a reaction coordinate coupled to a slower degree of
            # . freedom); escalating k forever just wastes compute, or
            # . eventually fights the integrator. This does NOT count as
            # . convergence (see the "not toRaise and not toInsert" check
            # . above, which already ran on the *unfiltered* toRaise).
            toRaise, newlyCapped = _apply_raise_cap(toRaise, lambda item: item[0], raiseCounts, cappedWarned, maxRaises)
            for key in newlyCapped:
                self._log(logPath, "Adaptive iteration {:d}: window {:d} raised {:d} time(s) without "
                                    "its deviation dropping below {:.2f} -- giving up on raising it "
                                    "further (check equilibrationSteps, or whether this reaction "
                                    "coordinate is coupled to a slower degree of freedom).".format(
                                        iteration, key[0], raiseCounts.get(key, maxRaises), settings["d_tolerance"]))

            # . Truncate to the worst gaps first if this iteration's
            # . insertions would exceed the total-new-windows budget.
            budget = settings["max_new_windows"] - len(windowsAdded)
            if len(toInsert) > max(budget, 0):
                overlapOf = { (a, b): o for a, b, o in pairs }
                toInsert = sorted(toInsert, key=lambda item: overlapOf.get((item[0], item[1]), 0.0))
                toInsert = toInsert[:max(budget, 0)]
                self._log(logPath, "Adaptive iteration {:d}: new-window budget ({:d} total) reached -- "
                                    "only the {:d} worst-overlap gap(s) inserted this run.".format(
                                        iteration, settings["max_new_windows"], len(toInsert)))

            # . Capture every needed starting frame BEFORE any mini-run or
            # . rename of this iteration executes, so later picks never
            # . read a just-overwritten/just-moved window's files.
            raiseJobs = [ (key, targets[key], _new_force_constant(forces[key], D_i, settings["d_tolerance"],
                                                                    settings["alpha"], settings["k_max_factor"]),
                          self._representative_frame(run, key), D_i)
                         for key, D_i in toRaise ]

            # . Window index always equals rank along the reaction
            # . coordinate (a window inserted between i and i+1 becomes
            # . the new i+1, shifting everything from the old i+1 onward
            # . up by one) -- see _plan_renumbered_insertions's own
            # . docstring for why this needs a plan computed up front
            # . (several insertions in one iteration can interact) rather
            # . than a simple running counter.
            orderedKeys = sorted(run.keys, key=lambda k: targets[k])
            insertions = []
            for a, b, targetMid, kNew in toInsert:
                nearer = a if abs(targets[a] - targetMid) <= abs(targets[b] - targetMid) else b
                insertions.append((a, (targetMid, kNew, self._representative_frame(run, nearer), a, b)))
            renameOps, newWindowOps = _plan_renumbered_insertions(orderedKeys, insertions)

            for key, target, kNew, startFrame, D_i in raiseJobs:
                kOld = forces[key]
                self._mini_run(parameters, runFolder, key[0], target, kNew, startFrame)
                raiseCounts[key] = raiseCounts.get(key, 0) + 1
                self._log(logPath, "Adaptive iteration {:d}: window {:d} force constant raised "
                                    "{:.3f} -> {:.3f} (D = {:.2f}); re-sampled.".format(
                                        iteration, key[0], kOld, kNew, D_i))
                record["raised"].append({"window": key[0], "k_old": kOld, "k_new": kNew, "D": D_i})
                kAdjustments.append(record["raised"][-1])

            for oldIndex, newIndex in renameOps:
                self._shift_window_index(runFolder, oldIndex, newIndex)
            if renameOps:
                self._log(logPath, "Adaptive iteration {:d}: renumbered window(s) to make room: {}.".format(
                    iteration, ", ".join("{}->{}".format(o, n) for o, n in renameOps)))

            for newIndex, (target, kNew, startFrame, a, b) in newWindowOps:
                self._mini_run(parameters, runFolder, newIndex, target, kNew, startFrame)
                self._log(logPath, "Adaptive iteration {:d}: inserted window {:d} at target "
                                    "{:.3f} (between windows {:d} and {:d}).".format(
                                        iteration, newIndex, target, a[0], b[0]))
                record["inserted"].append({"window": newIndex, "target": target, "between": [a[0], b[0]]})
                windowsAdded.append(record["inserted"][-1])

            iterationRecords.append(record)
        else:
            self._log(logPath, "Adaptive Umbrella Sampling stopped after reaching the maximum of "
                                "{:d} iteration(s) without full convergence.".format(settings["max_iterations"]))

        return iterationRecords, converged, stopReason, windowsAdded, kAdjustments

    def _run_2d_loop(self, parameters, runFolder, logPath, settings):
        """ 2D (RC1+RC2) iterative loop -- same shape as _run_1d_loop, but
        reading USRun.overlap_2d()/grid_axes() (value-based neighbours, see
        grid_axes()'s own docstring) and deciding via
        _decide_deviations_2d/_decide_insertions_2d (per-component
        deviation; "point" or "row_column" insertion, settings["insertion_mode"]).
        Returns (iterationRecords, converged, stopReason, windowsAdded, kAdjustments). """
        iterationRecords = []
        converged = False
        stopReason = "max_iterations"
        windowsAdded = []
        kAdjustments = []
        insertionMode = settings["insertion_mode"]
        # . Same lifetime raise cap as _run_1d_loop, keyed by (window, component)
        # . since RC1 and RC2 are raised independently -- see max_k_raises_per_window's
        # . own comment in _DEFAULTS.
        raiseCounts = {}
        cappedWarned = set()
        maxRaises = int(settings.get("max_k_raises_per_window", 4))

        for iteration in range(int(settings["max_iterations"])):
            run = USRun(runFolder)
            stats = run.stats()
            targets = { k: tuple(run.target(k)) for k in run.keys if run.target(k) }
            forces  = { k: tuple(run.force(k)) for k in run.keys if run.force(k) }
            stds = [ stats[k]["std"] for k in run.keys if (stats.get(k) or {}).get("n") ]

            if not targets or not stds:
                self._log(logPath, "Adaptive iteration {:d}: no sampled window data found -- stopping.".format(iteration))
                stopReason = "no_data"
                iterationRecords.append({"iteration": iteration, "error": "no sampled window data"})
                break

            vals1 = [ t[0] for t in targets.values() ]; vals2 = [ t[1] for t in targets.values() ]
            minStd = min(min(s) for s in stds)
            bins = _adequate_bins(min(vals1 + vals2), max(vals1 + vals2), minStd)
            pairs = run.overlap_2d(bins=bins)
            constantRC1, constantRC2 = run.grid_axes()

            deviations = _decide_deviations_2d(stats, settings["d_tolerance"], dims=2)
            insertions = _decide_insertions_2d(targets, forces, pairs, constantRC1, constantRC2,
                                                settings["overlap_tolerance"], insertionMode)

            record = {"iteration": iteration, "bins": bins, "raised": [], "inserted": [],
                      "min_overlap": round(min((o for _a, _b, o in pairs), default=1.0), 4)}

            flagged = self._temperature_adequacy(run, stats)
            if flagged:
                self._log(logPath, "Adaptive iteration {:d}: temperature-adequacy warning -- "
                                    "{} window(s) with sampled/theoretical spread ratio outside "
                                    "[0.5, 2.0]: {}.".format(iteration, len(flagged), flagged))

            if not deviations and not insertions:
                self._log(logPath, "Adaptive Umbrella Sampling converged after {:d} iteration(s): "
                                    "every neighbour overlap >= {:.3f}, every window's deviation "
                                    "<= {:.2f}.".format(iteration, settings["overlap_tolerance"], settings["d_tolerance"]))
                converged = True
                stopReason = "converged"
                iterationRecords.append(record)
                break

            # . New-window budget: an insertion action costs 1 ("point") or
            # . len(points) ("row_column") new windows -- keep the
            # . worst-overlap actions first, drop the rest.
            budget = max(settings["max_new_windows"] - len(windowsAdded), 0)
            actionCost = lambda a: 1 if a["mode"] == "point" else len(a["points"])
            if sum(actionCost(a) for a in insertions) > budget:
                insertions = sorted(insertions, key=lambda a: a["overlap"])
                kept, used = [], 0
                for action in insertions:
                    cost = actionCost(action)
                    if used + cost > budget:
                        continue
                    kept.append(action); used += cost
                insertions = kept
                self._log(logPath, "Adaptive iteration {:d}: new-window budget ({:d} total) reached -- "
                                    "only the worst-overlap gap(s) inserted this run ({:d} window(s)).".format(
                                        iteration, settings["max_new_windows"], used))

            # . Stop raising a (window, component) that has already been
            # . raised max_k_raises_per_window times without its deviation
            # . dropping below d_tolerance -- see the identical block in
            # . _run_1d_loop for why. Does NOT count as convergence (the
            # . "not deviations and not insertions" check above already ran
            # . on the unfiltered deviations).
            deviations, newlyCapped = _apply_raise_cap(deviations, lambda item: (item[0], item[1]),
                                                        raiseCounts, cappedWarned, maxRaises)
            for key, component in newlyCapped:
                label = "RC1" if component == 0 else "RC2"
                self._log(logPath, "Adaptive iteration {:d}: window ({:d},{:d}) {} raised {:d} time(s) "
                                    "without its deviation dropping below {:.2f} -- giving up on "
                                    "raising it further (check equilibrationSteps, or whether this "
                                    "reaction coordinate is coupled to a slower degree of freedom)."
                                    .format(iteration, key[0], key[1], label, raiseCounts.get((key, component), maxRaises),
                                            settings["d_tolerance"]))

            # . Capture every needed starting frame BEFORE any mini-run of
            # . this iteration executes (same reasoning as _run_1d_loop):
            # . re-sampled windows keep the SAME (i, j), one entry per window
            # . even if both RC1 and RC2 need raising there.
            raiseByWindow = {}
            for key, component, D_i in deviations:
                entry = raiseByWindow.setdefault(key, { "target": list(targets[key]), "k": list(forces[key]),
                                                         "changes": [], "start": self._representative_frame(run, key) })
                kNew = _new_force_constant(forces[key][component], D_i, settings["d_tolerance"],
                                            settings["alpha"], settings["k_max_factor"])
                entry["changes"].append((component, D_i, forces[key][component], kNew))
                entry["k"][component] = kNew

            nextI = (max(k[0] for k in run.keys) + 1) if run.keys else 0
            nextJ = (max(k[1] for k in run.keys) + 1) if run.keys else 0
            usedKeys = set(run.keys)
            insertPoints = []  # . [ (i, j, target1, target2, k1, k2, startFrame, description) ]
            for action in insertions:
                if action["mode"] == "point":
                    t1, t2 = action["target"]; k1, k2 = action["k"]
                    insertPoints.append((nextI, nextJ, t1, t2, k1, k2, self._representative_frame(run, action["start"]),
                                         "point at ({:.3f}, {:.3f})".format(t1, t2)))
                    usedKeys.add((nextI, nextJ)); nextI += 1; nextJ += 1
                else:
                    axis = action["axis"]
                    newIndex = nextI if axis == 0 else nextJ
                    for point in action["points"]:
                        t1, t2 = point["target"]; k1, k2 = point["k"]
                        anchorFrame = self._representative_frame(run, point["start"])
                        i = newIndex if axis == 0 else point["start"][0]
                        j = point["start"][1] if axis == 0 else newIndex
                        if (i, j) in usedKeys:
                            # . Two points of the same new row/column landed on the
                            # . same reused other-axis index (possible on an
                            # . irregular, previously-adaptively-grown grid) --
                            # . fall back to a fresh index on that axis instead.
                            if axis == 0: j = nextJ; nextJ += 1
                            else: i = nextI; nextI += 1
                        usedKeys.add((i, j))
                        insertPoints.append((i, j, t1, t2, k1, k2, anchorFrame,
                                             "{} {} at {:.3f}".format("row" if axis == 0 else "column",
                                                                       newIndex, action["value"])))
                    if axis == 0: nextI = newIndex + 1
                    else: nextJ = newIndex + 1

            for key, entry in raiseByWindow.items():
                self._mini_run_2d(parameters, runFolder, key[0], key[1], entry["target"][0], entry["target"][1],
                                   entry["k"][0], entry["k"][1], entry["start"])
                for component, D_i, kOld, kNew in entry["changes"]:
                    raiseCounts[(key, component)] = raiseCounts.get((key, component), 0) + 1
                    label = "RC1" if component == 0 else "RC2"
                    self._log(logPath, "Adaptive iteration {:d}: window ({:d},{:d}) {} force constant "
                                        "raised {:.3f} -> {:.3f} (D = {:.2f}); re-sampled.".format(
                                            iteration, key[0], key[1], label, kOld, kNew, D_i))
                    entryRecord = {"window": [key[0], key[1]], "component": label, "k_old": kOld, "k_new": kNew, "D": D_i}
                    record["raised"].append(entryRecord)
                    kAdjustments.append(entryRecord)

            for i, j, t1, t2, k1, k2, startFrame, description in insertPoints:
                self._mini_run_2d(parameters, runFolder, i, j, t1, t2, k1, k2, startFrame)
                self._log(logPath, "Adaptive iteration {:d}: inserted window ({:d},{:d}) -- {} "
                                    "(target ({:.3f}, {:.3f})).".format(iteration, i, j, description, t1, t2))
                entryRecord = {"window": [i, j], "target": [t1, t2], "description": description}
                record["inserted"].append(entryRecord)
                windowsAdded.append(entryRecord)

            iterationRecords.append(record)
        else:
            self._log(logPath, "Adaptive Umbrella Sampling stopped after reaching the maximum of "
                                "{:d} iteration(s) without full convergence.".format(settings["max_iterations"]))

        return iterationRecords, converged, stopReason, windowsAdded, kAdjustments
