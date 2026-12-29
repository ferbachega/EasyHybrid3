#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: MBAR analysis of a 1D umbrella sampling run (numbers for the MBAR window)
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Description:
#      analyse() reads an umbrella sampling folder (ehbackend.us_data.USRun) and
#      returns everything the Analysis > MBAR Free Energy window shows:
#
#        windows      per window: target, force constant, samples used, mean and
#                     spread, statistical inefficiency g and independent samples,
#                     MBAR free energy, BAR difference and overlap with the next one
#        pmf          MBAR PMF on a grid, its bootstrap error (single samples or
#                     blocks of g samples), the samples per bin and the bins that
#                     count as well sampled
#        landmarks    reactant and product minima and the highest point between
#                     them (well-sampled bins only), barrier and reaction free
#                     energy with bootstrap errors
#        overlap      MBAR overlap matrix and the overlap of neighbouring windows
#        histograms   distribution of the samples of each window
#        convergence  PMF and barrier from growing fractions of the data and from
#                     the two halves
#        wham         pDynamo's WHAM PMF of the same run (if present), shifted to
#                     the same reference point
#        warnings     what to check before using the PMF
#
#      Energies in kJ/mol. No GTK here: the window runs analyse() in a thread and
#      passes a progress callback (which may raise free_energy_estimators.Cancelled).
#

import math
import os

import numpy as np

from util import free_energy_estimators as fe

KB = 0.0083144626                      # . kJ mol-1 K-1
LOW_OVERLAP = 0.03                     # . MBAR overlap of neighbours below this: poorly connected
WELL_SAMPLED_FRACTION = 0.01           # . bins with fewer samples than this fraction of the fullest bin
WELL_SAMPLED_MINIMUM = 20              #   (or fewer than this number) do not set the zero or the landmarks


def rc_description(run):
    """ ( short label for the axis, unit, longer description ) of RC1 of a run, from the
        parameters written in its output.log. """
    rc = (run.params or {}).get("RC1") or {}
    kind = rc.get("rc_type") or ""
    names = rc.get("ATOM_NAMES") or []
    periods = run.periods(run.keys[0]) or (0.0,)
    if kind == "dihedral" or (periods and periods[0] > 0):
        label = "dihedral {}".format("–".join(names)) if names else "dihedral"
        return label + " (°)", "°", "dihedral angle of {}".format(", ".join(names) or "four atoms")
    terms = rc.get("RC") or []
    if kind == "simple_distance" or len(terms) == 1:
        pair = "–".join(names[:2]) if names else "two atoms"
        return "d({}) (Å)".format(pair), "Å", "distance {}".format(pair)
    if kind == "multiple_distance" and len(terms) >= 2:
        parts = []
        for term in terms:
            a, b, w = term[0], term[2], float(term[4])
            sign = "−" if w < 0 else "+"
            weight = "" if abs(abs(w) - 1.0) < 1e-6 else "{:.3f} ".format(abs(w))
            parts.append((sign, "{}d({}–{})".format(weight, a, b)))
        text = parts[0][1] if parts[0][0] == "+" else "−" + parts[0][1]
        for sign, part in parts[1:]:
            text += " {} {}".format(sign, part)
        return text + " (Å)", "Å", "combination of distances " + text
    return "RC1", "", "reaction coordinate 1"


def _window_data(run, discard, stride):
    keys = sorted(run.keys, key=lambda k: (run.target(k) or (k[0],))[0])
    samples, targets, forces, rows = [], [], [], []
    for key in keys:
        x = run.rc(key)[:, :1]
        start = int(math.floor(len(x) * discard))
        x = x[start::max(1, int(stride))]
        if len(x) < 2:
            continue
        t, k = run.target(key), run.force(key)
        if t is None or k is None:
            continue
        samples.append(x)
        targets.append([t[0]])
        forces.append([k[0]])
        rows.append({"key": key, "index": key[0], "target": float(t[0]), "force": float(k[0]), "n": int(len(x)),
                     "mean": float(x[:, 0].mean()), "std": float(x[:, 0].std())})
    return samples, np.array(targets), np.array(forces), rows


def _wrap_samples(samples, targets, period):
    """ Dihedrals: each sample next to its window's target, so that windows near +-180 do
        not split their samples between the two ends of the axis. """
    if not period:
        return samples
    out = []
    for s, t in zip(samples, targets[:, 0]):
        s = np.array(s, dtype=float, copy=True)
        s[:, 0] = t + (s[:, 0] - t + 0.5 * period) % period - 0.5 * period
        out.append(s)
    return out


def wham_1d(samples, targets, forces, kT, edges, periods=None, initial=None, tol=1e-7, max_iter=50000):
    """ WHAM PMF (kJ/mol) on the bins `edges` from the same samples MBAR uses: the standard
        equations with the bias at the bin centres (minimum image for a periodic coordinate).
        initial: window free energies to start from (MBAR's: then a few iterations suffice).
        Returns (F, iterations); F is NaN in empty bins, not shifted. """
    centres = 0.5 * (edges[1:] + edges[:-1])
    counts = np.array([np.histogram(s[:, 0], bins=edges)[0] for s in samples], dtype=float)
    N = counts.sum(axis=1)
    diff = centres[None, :] - np.asarray(targets)[:, :1]
    period = float(np.ravel(periods)[0]) if periods is not None else 0.0
    if period:
        diff = (diff + 0.5 * period) % period - 0.5 * period
    u = np.asarray(forces)[:, :1] * diff * diff / kT                   # . (K, bins) reduced bias
    total = counts.sum(axis=0)
    f = np.zeros(len(samples)) if initial is None else np.asarray(initial, dtype=float) / kT
    for it in range(1, max_iter + 1):
        log_den = fe._logsumexp(np.log(N)[:, None] + f[:, None] - u, axis=0)
        with np.errstate(divide="ignore"):
            logp = np.where(total > 0, np.log(np.where(total > 0, total, 1.0)) - log_den, -np.inf)
        new = -fe._logsumexp(logp[None, :] - u, axis=1)
        new -= new[0]
        if np.max(np.abs(new - f)) < tol:
            f = new
            break
        f = new
    with np.errstate(invalid="ignore"):
        F = -kT * logp
    F[~np.isfinite(F)] = np.nan
    return F, it


def _landmarks(x, F, good, kT=2.494):
    """ The barrier of the profile: among the local maxima of the well-sampled bins that have
        a lower point on each side, the one with the largest prominence (its height above
        the higher of the two minima beside it). The reactant is the lowest point on its
        left, the product the lowest on its right. None when no maximum stands at least kT
        above both sides (a monotonic profile). Returns indices (R, TS, P). """
    idx = np.where(good & np.isfinite(F))[0]
    if len(idx) < 5:
        return None
    best, best_prominence = None, kT
    values = F[idx]
    for m in range(1, len(idx) - 1):
        lo, hi = max(0, m - 2), min(len(idx), m + 3)
        if values[m] < values[lo:hi].max():
            continue
        left, right = values[:m].min(), values[m + 1:].min()
        prominence = values[m] - max(left, right)
        if prominence > best_prominence:
            best, best_prominence = m, prominence
    if best is None:
        return None
    r = idx[:best][np.argmin(values[:best])]
    p = idx[best + 1:][np.argmin(values[best + 1:])]
    return int(r), int(idx[best]), int(p)


def analyse(folder, bins=100, resamples=50, temperature=None, discard=0.0, stride=1, reference="minimum",
            reference_value=None, blocks=True, convergence=True, wham=False, progress=None, seed=1):
    """ MBAR analysis of a 1D umbrella sampling folder. See the module description.

        bins             bins of the PMF along RC1
        resamples        bootstrap resamples (0: no error bars)
        temperature      K; None: that of the run
        discard          fraction of each window's samples dropped at its start (equilibration)
        stride           use every stride-th sample
        reference        "minimum": zero at the lowest well-sampled bin; "global": at the lowest
                         bin; "value": at the bin nearest to reference_value
        blocks           True: bootstrap in blocks of g samples (g = statistical inefficiency of
                         each window); False: single samples (optimistic for correlated data)
        convergence      also compute the PMF from fractions and halves of the data
        wham             True: also compute WHAM here on the same samples and bins (comparison);
                         False: show pDynamo's WHAM file of the run, if there is one
        progress         progress(stage, fraction 0-1); may raise free_energy_estimators.Cancelled
    """
    from ehbackend.us_data import USRun, read_pmf
    say = progress or (lambda stage, fraction: None)
    say("Reading the windows", 0.0)
    run = USRun(folder)
    if run.dims != 1:
        raise ValueError("MBAR here works on 1D umbrella runs (this run has {} reaction coordinates).".format(run.dims))
    if not 0.0 <= discard < 1.0:
        raise ValueError("The discarded fraction must be between 0 and 1.")
    T = float(temperature or run.temperature)
    kT = KB * T
    period = float((run.periods(run.keys[0]) or (0.0,))[0] or 0.0)
    periods = [period] if period else None
    samples, targets, forces, rows = _window_data(run, discard, stride)
    if len(samples) < 2:
        raise ValueError("MBAR needs at least two windows with samples in {}.".format(folder))
    samples = _wrap_samples(samples, targets, period)
    label, unit, description = rc_description(run)

    say("Correlation of the samples", 0.05)
    for row, s in zip(rows, samples):
        g = fe.statistical_inefficiency(s[:, 0])
        row["g"], row["n_eff"] = g, row["n"] / g

    say("Solving the MBAR equations", 0.1)
    full = fe.mbar(samples, targets, forces, kT, periods=periods)
    if not full["converged"]:
        raise ValueError("The MBAR equations did not converge in {} iterations.".format(full["iterations"]))
    allx = full["X"][:, 0]
    edges = np.linspace(allx.min(), allx.max(), int(bins) + 1)
    x, F = fe.pmf_1d(full, edges=edges)
    counts = np.histogram(allx, bins=edges)[0]
    good = (counts >= max(WELL_SAMPLED_MINIMUM, WELL_SAMPLED_FRACTION * counts.max())) & np.isfinite(F)
    if reference == "value" and reference_value is not None:
        ref = int(np.argmin(np.abs(x - float(reference_value))))
    elif reference == "global" or not good.any():
        ref = int(np.nanargmin(F))
    else:
        ref = int(np.where(good)[0][np.nanargmin(F[good])])
    F = F - F[ref]

    say("Overlap of the windows", 0.15)
    O = fe.overlap_matrix(full)
    neighbour = [float(O[i, i + 1]) for i in range(len(samples) - 1)]
    bar = fe.bar_pairs(samples, targets, forces, kT, periods=periods)
    for i, row in enumerate(rows):
        row["f"] = float(full["free_energy"][i])
        row["bar_next"] = float(bar[i]) if i < len(bar) else None
        row["overlap_next"] = neighbour[i] if i < len(neighbour) else None

    se = lo = hi = None
    replicas = None
    if int(resamples) > 1:
        block = [max(1, int(math.ceil(r["g"]))) for r in rows] if blocks else None
        x_, F_, se, lo, hi, replicas = fe.bootstrap_pmf(
            samples, targets, forces, kT, edges=edges, resamples=int(resamples), seed=seed, periods=periods,
            blocks=block, reference=ref, full=full, return_replicas=True,
            progress=lambda done, total: say("Bootstrap {} / {}".format(done, total), 0.2 + 0.6 * done / total))

    marks = _landmarks(x, F, good, kT)
    landmarks = None
    if marks is not None:
        r, ts, p = marks
        landmarks = {"reactant": {"index": r, "rc": float(x[r]), "F": float(F[r])},
                     "ts": {"index": ts, "rc": float(x[ts]), "F": float(F[ts])},
                     "product": {"index": p, "rc": float(x[p]), "F": float(F[p])},
                     "barrier": float(F[ts] - F[r]), "reaction": float(F[p] - F[r])}
        if replicas is not None and len(replicas):
            with np.errstate(invalid="ignore"):
                b = replicas[:, ts] - replicas[:, r]
                d = replicas[:, p] - replicas[:, r]
            landmarks["barrier_se"] = float(np.nanstd(b))
            landmarks["reaction_se"] = float(np.nanstd(d))

    from ehbackend.us_data import window_densities
    hist_x, histograms = window_densities(samples)                 # . same densities as the WHAM and browser windows

    conv = None
    if convergence:
        conv = {"fractions": [], "halves": {}}
        parts = [("25 %", 0.25), ("50 %", 0.5), ("75 %", 0.75), ("100 %", 1.0)]
        for n, (name, fraction) in enumerate(parts):
            say("Convergence: first {} of the data".format(name), 0.82 + 0.03 * n)
            if fraction < 1.0:
                sub = [s[:max(2, int(len(s) * fraction))] for s in samples]
                res = fe.mbar(sub, targets, forces, kT, initial=full["free_energy"], periods=periods)
                _, Fs = fe.pmf_1d(res, edges=edges)
            else:
                _, Fs = fe.pmf_1d(full, edges=edges)
            Fs = Fs - Fs[ref] if np.isfinite(Fs[ref]) else Fs - np.nanmin(Fs)
            item = {"name": name, "fraction": fraction, "F": Fs}
            if marks is not None:
                item["barrier"] = float(Fs[marks[1]] - Fs[marks[0]])
                item["reaction"] = float(Fs[marks[2]] - Fs[marks[0]])
            conv["fractions"].append(item)
        for name, sl in (("first half", lambda s: s[:len(s) // 2]), ("second half", lambda s: s[len(s) // 2:])):
            say("Convergence: {}".format(name), 0.95)
            res = fe.mbar([sl(s) for s in samples], targets, forces, kT, initial=full["free_energy"], periods=periods)
            _, Fs = fe.pmf_1d(res, edges=edges)
            Fs = Fs - Fs[ref] if np.isfinite(Fs[ref]) else Fs - np.nanmin(Fs)
            item = {"F": Fs}
            if marks is not None:
                item["barrier"] = float(Fs[marks[1]] - Fs[marks[0]])
                item["reaction"] = float(Fs[marks[2]] - Fs[marks[0]])
            conv["halves"][name] = item
        both = np.isfinite(conv["halves"]["first half"]["F"]) & np.isfinite(conv["halves"]["second half"]["F"]) & good
        conv["halves_max_difference"] = float(np.max(np.abs(conv["halves"]["second half"]["F"][both] -
                                                            conv["halves"]["first half"]["F"][both]))) if both.any() else None

    wham_result = None
    if wham:
        say("WHAM on the same data", 0.97)
        Fw, wit = wham_1d(samples, targets, forces, kT, edges, periods, initial=full["free_energy"])
        if np.isfinite(Fw[ref]):
            Fw = Fw - Fw[ref]
        wham_result = {"file": None, "source": "WHAM computed here (same samples and bins, {} iterations)".format(wit),
                       "x": x, "F": Fw}
        both = good & np.isfinite(Fw)
        if both.any():
            wham_result["max_difference"] = float(np.max(np.abs(F[both] - Fw[both])))
    else:
        files = [f for f in run.pmf_files() if os.path.basename(os.path.dirname(f)) == "wham"] or run.pmf_files()
        if files:
            try:
                dims, wx, wF = read_pmf(files[0])
                if dims == 1:
                    ok = np.isfinite(wF)
                    shift = float(np.interp(x[ref], wx[ok], wF[ok]))
                    wham_result = {"file": files[0], "source": "pDynamo WHAM file " + os.path.relpath(files[0], run.folder),
                                   "x": wx, "F": wF - shift}
                    inside = good & (x >= wx[ok].min()) & (x <= wx[ok].max())
                    if inside.any():
                        wham_result["max_difference"] = float(np.max(np.abs(F[inside] - np.interp(x[inside], wx[ok], wF[ok] - shift))))
            except Exception:
                wham_result = None
    wham = wham_result

    warnings = []
    low = [(rows[i]["index"], rows[i + 1]["index"], o) for i, o in enumerate(neighbour) if o < LOW_OVERLAP]
    if low:
        warnings.append("{} pair(s) of neighbouring windows overlap below {:.2f} (lowest {:.3f}, windows {}–{}): the PMF "
                        "between them is poorly determined. Add windows there or lower the force constant."
                        .format(len(low), LOW_OVERLAP, min(o for *_, o in low), *min(low, key=lambda t: t[2])[:2]))
    if not good[ref]:
        warnings.append("The zero of the PMF is a bin with few samples: values relative to it carry its error.")
    if landmarks is None:
        warnings.append("No barrier between two minima was found in the well-sampled range.")
    g_max = max(r["g"] for r in rows)
    if g_max > 10:
        warnings.append("Samples are strongly correlated (g up to {:.0f}): fewer independent samples than stored.{}".format(
            g_max, "" if blocks else " Use block bootstrap for honest error bars."))
    if conv and landmarks is not None:
        h1, h2 = conv["halves"]["first half"], conv["halves"]["second half"]
        db, dr = abs(h2["barrier"] - h1["barrier"]), abs(h2["reaction"] - h1["reaction"])
        conv["halves_barrier_difference"], conv["halves_reaction_difference"] = db, dr
        if max(db, dr) > kT:
            warnings.append("The two halves of the data give barriers {:.2f} and {:.2f} kJ/mol and reaction free energies "
                            "{:.2f} and {:.2f} kJ/mol (differences above kT = {:.2f}): the run is not converged; sample "
                            "longer.".format(h1["barrier"], h2["barrier"], h1["reaction"], h2["reaction"], kT))
    elif conv and conv.get("halves_max_difference") is not None and conv["halves_max_difference"] > kT:
        warnings.append("The PMFs of the two halves of the data differ by up to {:.2f} kJ/mol (more than kT = {:.2f}): "
                        "the run may not be converged.".format(conv["halves_max_difference"], kT))
    if wham and wham.get("max_difference") is not None and wham["max_difference"] > max(1.0, kT):
        warnings.append("MBAR and WHAM differ by up to {:.2f} kJ/mol in the well-sampled range.".format(wham["max_difference"]))
    shifts = [abs(r["mean"] - r["target"]) / math.sqrt(kT / (2.0 * r["force"])) for r in rows]
    say("Done", 1.0)

    return {"folder": run.folder, "temperature": T, "kT": kT, "rc_label": label, "rc_unit": unit, "rc_description": description,
            "period": period, "discard": discard, "stride": int(stride), "bins": int(bins), "resamples": int(resamples),
            "blocks": bool(blocks), "solver": full.get("solver"), "iterations": full["iterations"], "converged": full["converged"],
            "windows": rows, "shifts": shifts, "replicas": replicas,
            "pmf": {"x": x, "F": F, "se": se, "lo": lo, "hi": hi, "counts": counts, "good": good, "reference": ref,
                    "reference_rc": float(x[ref])},
            "landmarks": landmarks, "overlap": {"matrix": O, "neighbour": neighbour}, "histograms": histograms, "hist_x": hist_x,
            "edges": edges, "convergence": conv, "wham": wham, "warnings": warnings}


def write_outputs(result, folder=None, name="mbar"):
    """ <run>/mbar/<name>_pmf.dat (RC, PMF, SE, 95 % limits, samples per bin) and
        <name>_windows.dat (the window table). Returns the two paths. """
    folder = folder or os.path.join(result["folder"], "mbar")
    os.makedirs(folder, exist_ok=True)
    P = result["pmf"]
    pmf_path = os.path.join(folder, "{}_pmf.dat".format(name))
    with open(pmf_path, "w") as f:
        f.write("# MBAR PMF (kJ/mol), {} windows, {} K, zero at RC = {:.4f}; {}\n".format(
            len(result["windows"]), result["temperature"], P["reference_rc"], result["rc_description"]))
        f.write("# RC  PMF  SE  lower95  upper95  samples\n")
        for i in range(len(P["x"])):
            vals = [P["F"][i]] + [P[k][i] if P[k] is not None else float("nan") for k in ("se", "lo", "hi")]
            f.write("{:14.6f}".format(P["x"][i]) + "".join(" {:14.6f}".format(v) for v in vals) +
                    " {:10d}\n".format(int(P["counts"][i])))
    win_path = os.path.join(folder, "{}_windows.dat".format(name))
    with open(win_path, "w") as f:
        f.write("# window target force n mean std g n_eff F_mbar(kJ/mol) BAR_next(kJ/mol) overlap_next\n")
        for r in result["windows"]:
            f.write("{:4d} {:12.5f} {:10.3f} {:8d} {:12.5f} {:10.5f} {:8.2f} {:10.1f} {:12.4f} {:>12} {:>10}\n".format(
                r["index"], r["target"], r["force"], r["n"], r["mean"], r["std"], r["g"], r["n_eff"], r["f"],
                "{:.4f}".format(r["bar_next"]) if r["bar_next"] is not None else "-",
                "{:.4f}".format(r["overlap_next"]) if r["overlap_next"] is not None else "-"))
    return pmf_path, win_path
