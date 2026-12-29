#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: free-energy estimators for umbrella sampling data (MBAR and BAR)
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
#      Estimators that use every window of an umbrella sampling run at once,
#      as an alternative to WHAM. Each window k is a harmonic bias
#      U_k(x) = sum_d K_kd/2 (x_d - c_kd)^2 with samples x_n drawn from its own
#      biased distribution.
#
#      mbar()       Multistate Bennett Acceptance Ratio (Shirts & Chodera, 2008):
#                   the free energy of every window and the unbiased probability
#                   of each sample, from all windows together.
#      bar_pairs()  BAR between neighbouring windows (the two-state case of
#                   MBAR): the free-energy difference of each pair. Useful to
#                   check the overlap of the windows.
#
#      Units: energies and free energies in kJ/mol; kT = R T in kJ/mol.
#
import numpy as np


def _logsumexp(a, axis=None):
    a = np.asarray(a, dtype=float)
    m = np.max(a, axis=axis, keepdims=True)
    m = np.where(np.isfinite(m), m, 0.0)
    s = np.log(np.sum(np.exp(a - m), axis=axis, keepdims=True)) + m
    return np.squeeze(s, axis=axis) if axis is not None else float(s.reshape(-1)[0])


def _as_samples(samples):
    out = []
    for s in samples:
        s = np.asarray(s, dtype=float)
        out.append(s.reshape(-1, 1) if s.ndim == 1 else s)
    dims = {s.shape[1] for s in out}
    if len(dims) != 1:
        raise ValueError("All windows must have the same number of dimensions.")
    return out


def reduced_energies(X, targets, forces, kT):
    """ U[k, n] = bias energy of sample n in window k, divided by kT.

        The bias is E = k (x - c)^2 per dimension, the convention of the pDynamo restraint
        (Restraint.py: energy = k * disp**power with power 2) and of the umbrella windows
        (the width of a window is sqrt(kT / 2k)). It is NOT 0.5 k (x - c)^2: with the 0.5
        the bias is halved, and the PMF comes out about 2x too low at the barrier top.
    """
    X = np.asarray(X, dtype=float)
    targets = np.asarray(targets, dtype=float)
    forces = np.asarray(forces, dtype=float)
    diff = X[None, :, :] - targets[:, None, :]                     # (K, N, d)
    return np.sum(forces[:, None, :] * diff * diff, axis=2) / kT


def mbar(samples, targets, forces, kT, tol=1e-9, max_iter=100000):
    """ Solves the MBAR equations.

        samples  list of K arrays (n_k, d) (or (n_k,) for one dimension)
        targets  (K, d) window centres c_k
        forces   (K, d) force constants K_k, in E = K_k (x - c_k)^2 (pDynamo convention)
        kT       R T (kJ/mol)

        Returns a dict:
          free_energy  (K,)  free energy of each window (kJ/mol), window 0 = 0
          weights      (N,)  unbiased weight of every sample (they sum to 1)
          X            (N, d) all the samples, windows in order
          N            (K,)  samples per window
          iterations   number of fixed-point iterations
          converged    bool
    """
    samples = _as_samples(samples)
    X = np.vstack(samples)
    N = np.array([len(s) for s in samples], dtype=float)
    U = reduced_energies(X, targets, forces, kT)                    # (K, Ntot)
    logN = np.log(N)[:, None]
    f = np.zeros(len(samples))
    converged, it = False, 0
    for it in range(1, max_iter + 1):
        # . denominator of each sample: log sum_j N_j exp(f_j - U_jn)
        logden = _logsumexp(logN + f[:, None] - U, axis=0)           # (Ntot,)
        f_new = -_logsumexp(-U - logden[None, :], axis=1)            # (K,)
        f_new -= f_new[0]
        change = np.max(np.abs(f_new - f))
        f = f_new
        if change < tol:
            converged = True
            break
    logden = _logsumexp(logN + f[:, None] - U, axis=0)
    weights = np.exp(-logden)
    # . the normalisation of the unbiased state is unknown here (it is a constant of the PMF): scale to sum 1
    weights /= weights.sum()
    return {"free_energy": f * kT, "weights": weights, "X": X, "N": N.astype(int),
            "iterations": it, "converged": converged, "kT": kT}


def pmf_1d(result, bins=100, edges=None):
    """ Unbiased free energy along the first dimension from an mbar() result:
        F(bin) = -kT ln P(bin), P = sum of the weights of the samples in the bin.
        Returns (centres, F) with F = 0 at its minimum; empty bins are NaN. """
    x = result["X"][:, 0]
    w = result["weights"]
    kT = result["kT"]
    if edges is None:
        edges = np.linspace(x.min(), x.max(), int(bins) + 1)
    index = np.clip(np.digitize(x, edges) - 1, 0, len(edges) - 2)
    P = np.bincount(index, weights=w, minlength=len(edges) - 1)
    with np.errstate(divide="ignore"):
        F = -kT * np.log(P)
    F = np.where(P > 0, F - np.nanmin(np.where(P > 0, F, np.nan)), np.nan)
    centres = 0.5 * (edges[1:] + edges[:-1])
    return centres, F


def bootstrap_pmf(samples, targets, forces, kT, bins=100, resamples=200, seed=1):
    """ Error bars of the MBAR PMF: each window is resampled with replacement (its own
        samples only) and the whole estimate is repeated. Returns (centres, F, standard
        error, lower 95 %, upper 95 %) on the grid of the full-data PMF; NaN where the
        full-data PMF is empty. """
    samples = _as_samples(samples)
    full = mbar(samples, targets, forces, kT)
    x, F = pmf_1d(full, bins=bins)
    edges = np.linspace(full["X"][:, 0].min(), full["X"][:, 0].max(), int(bins) + 1)
    rng = np.random.default_rng(seed)
    replicas = []
    for _ in range(int(resamples)):
        resampled = [s[rng.integers(0, len(s), len(s))] for s in samples]
        result = mbar(resampled, targets, forces, kT)
        _, Fr = pmf_1d(result, edges=edges)
        replicas.append(Fr)
    R = np.array(replicas)
    with np.errstate(invalid="ignore"):
        se = np.nanstd(R, axis=0)
        lo, hi = np.nanpercentile(R, [2.5, 97.5], axis=0)
    return x, F, se, lo, hi


def bar_pairs(samples, targets, forces, kT):
    """ Free-energy difference F_{k+1} - F_k (kJ/mol) between neighbouring windows,
        each from its own two states (BAR). Returns a list of K-1 values. """
    samples = _as_samples(samples)
    out = []
    for k in range(len(samples) - 1):
        pair = mbar(samples[k:k + 2], np.asarray(targets)[k:k + 2], np.asarray(forces)[k:k + 2], kT)
        out.append(float(pair["free_energy"][1]))
    return out
