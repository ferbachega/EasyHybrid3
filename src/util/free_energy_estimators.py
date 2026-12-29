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
#      U_k(x) = sum_d K_kd (x_d - c_kd)^2 (pDynamo convention) with samples x_n drawn from its own
#      biased distribution.
#
#      mbar()       Multistate Bennett Acceptance Ratio (Shirts & Chodera, 2008):
#                   the free energy of every window and the unbiased probability
#                   of each sample, from all windows together.
#      bar_pairs()  BAR between neighbouring windows (the two-state case of
#                   MBAR): the free-energy difference of each pair. Useful to
#                   check the overlap of the windows.
#      overlap_matrix()           MBAR overlap matrix of the windows.
#      statistical_inefficiency() correlation of a time series (N / g independent samples).
#      bootstrap_pmf()            error bars, single samples or blocks of correlated samples.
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


def reduced_energies(X, targets, forces, kT, periods=None):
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
    if periods is not None:                                         # . dihedrals: the nearest image of the target
        for d, period in enumerate(np.ravel(periods)):
            if period and period > 0.0:
                diff[:, :, d] = (diff[:, :, d] + 0.5 * period) % period - 0.5 * period
    return np.sum(forces[:, None, :] * diff * diff, axis=2) / kT


def _newton(U, N, f, tol, max_iter):
    """ Newton-Raphson on the convex MBAR objective (Shirts & Chodera 2008, eq. C6; the
        default solver of pymbar). U (K, Ntot) reduced bias energies, N (K,) samples per
        window, f (K,) starting reduced free energies. Window 0 stays at 0. Converges in
        about 10 iterations, against thousands for the self-consistent iteration when the
        windows are many and narrow. Returns (f, iterations, converged). """
    logN = np.log(N)

    def objective(f):
        logden = _logsumexp(logN[:, None] + f[:, None] - U, axis=0)
        return float(np.sum(logden) - np.dot(N, f)), logden

    A, logden = objective(f)
    for it in range(1, max_iter + 1):
        W = np.exp(f[:, None] - U - logden[None, :])                # (K, Ntot); sum_k N_k W_kn = 1
        s = W.sum(axis=1)
        g = N * s - N                                               # gradient of A
        NW = N[:, None] * W
        H = np.diag(N * s) - NW @ NW.T                              # Hessian of A (positive semidefinite)
        try:
            step = np.linalg.solve(H[1:, 1:], -g[1:])
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(H[1:, 1:], -g[1:], rcond=None)[0]
        alpha = 1.0
        while True:                                                 # . backtracking: A must not increase
            trial = f.copy()
            trial[1:] += alpha * step
            A_trial, logden_trial = objective(trial)
            if A_trial <= A + 1e-12 * abs(A) or alpha < 1e-6:
                break
            alpha *= 0.5
        change = np.max(np.abs(trial - f))
        f, A, logden = trial, A_trial, logden_trial
        if change < tol:
            return f, it, True
    return f, max_iter, False


def _self_consistent(U, N, f, tol, max_iter):
    """ The self-consistent iteration of MBAR (Shirts & Chodera 2008, eq. 11). Slow with
        many windows; kept as the fallback of _newton. Returns (f, iterations, converged). """
    logN = np.log(N)[:, None]
    for it in range(1, max_iter + 1):
        logden = _logsumexp(logN + f[:, None] - U, axis=0)          # (Ntot,)
        f_new = -_logsumexp(-U - logden[None, :], axis=1)           # (K,)
        f_new -= f_new[0]
        change = np.max(np.abs(f_new - f))
        f = f_new
        if change < tol:
            return f, it, True
    return f, max_iter, False


def mbar(samples, targets, forces, kT, tol=1e-9, max_iter=100000, initial=None, periods=None):
    """ Solves the MBAR equations.

        samples  list of K arrays (n_k, d) (or (n_k,) for one dimension)
        targets  (K, d) window centres c_k
        forces   (K, d) force constants K_k, in E = K_k (x - c_k)^2 (pDynamo convention)
        kT       R T (kJ/mol)
        tol      convergence of the reduced free energies (units of kT)
        initial  (K,) starting free energies in kJ/mol (e.g. those of the full data set when
                 bootstrapping); default zeros
        periods  (d,) period of each dimension (360 for a dihedral in degrees), 0 = not periodic

        Newton-Raphson first; the self-consistent iteration if Newton does not converge.

        Returns a dict:
          free_energy  (K,)  free energy of each window (kJ/mol), window 0 = 0
          weights      (N,)  unbiased weight of every sample (they sum to 1)
          X            (N, d) all the samples, windows in order
          N            (K,)  samples per window
          iterations   number of solver iterations
          converged    bool
          solver       "newton" or "self-consistent"
    """
    samples = _as_samples(samples)
    X = np.vstack(samples)
    N = np.array([len(s) for s in samples], dtype=float)
    U = reduced_energies(X, targets, forces, kT, periods)           # (K, Ntot)
    f0 = np.zeros(len(samples)) if initial is None else (np.asarray(initial, dtype=float) - initial[0]) / kT
    f, it, converged = _newton(U, N, f0.copy(), tol, min(int(max_iter), 200))
    solver = "newton"
    if not converged or not np.all(np.isfinite(f)):
        f, it2, converged = _self_consistent(U, N, f0.copy(), tol, max_iter)
        it, solver = it + it2, "self-consistent"
    logden = _logsumexp(np.log(N)[:, None] + f[:, None] - U, axis=0)
    weights = np.exp(-logden)
    # . the normalisation of the unbiased state is unknown here (it is a constant of the PMF): scale to sum 1
    weights /= weights.sum()
    return {"free_energy": f * kT, "weights": weights, "X": X, "N": N.astype(int),
            "iterations": it, "converged": converged, "kT": kT, "solver": solver,
            "targets": np.asarray(targets, dtype=float), "forces": np.asarray(forces, dtype=float), "periods": periods}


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


class Cancelled(Exception):
    """ Raised when the progress callback of a long computation asks to stop. """


def _resample(s, rng, block=1):
    """ One bootstrap copy of the samples of a window: whole blocks of `block` consecutive
        samples, drawn with replacement (block = 1: single samples). Blocks keep the time
        correlation inside them, so the error bars are not optimistic for correlated data. """
    n = len(s)
    block = int(max(1, min(block, n)))
    if block == 1:
        return s[rng.integers(0, n, n)]
    starts = rng.integers(0, n - block + 1, int(np.ceil(n / block)))
    index = (starts[:, None] + np.arange(block)[None, :]).ravel()[:n]
    return s[index]


def bootstrap_pmf(samples, targets, forces, kT, bins=100, resamples=200, seed=1, edges=None, periods=None,
                  blocks=None, progress=None, reference=None, full=None, return_replicas=False):
    """ Error bars of the MBAR PMF: each window is resampled with replacement (its own
        samples only) and the whole estimate is repeated. Returns (centres, F, standard
        error, lower 95 %, upper 95 %) on the grid of the full-data PMF; NaN where the
        full-data PMF is empty.

        blocks     block length per window (e.g. its statistical inefficiency); None = 1
        progress   progress(done, total) after each resample; it may raise Cancelled
        reference  bin index whose value is set to zero in every replica (None: the minimum)
        full       an mbar() result of the same data (avoids solving it again)
        return_replicas  also return the (resamples, bins) array of replica PMFs """
    samples = _as_samples(samples)
    full = full if full is not None else mbar(samples, targets, forces, kT, periods=periods)
    if edges is None:
        edges = np.linspace(full["X"][:, 0].min(), full["X"][:, 0].max(), int(bins) + 1)
    x, F = pmf_1d(full, edges=edges)
    if reference is not None and np.isfinite(F[reference]):
        F = F - F[reference]
    rng = np.random.default_rng(seed)
    blocks = blocks if blocks is not None else [1] * len(samples)
    replicas = []
    for r in range(int(resamples)):
        resampled = [_resample(s, rng, b) for s, b in zip(samples, blocks)]
        result = mbar(resampled, targets, forces, kT, initial=full["free_energy"], periods=periods)   # . warm start
        _, Fr = pmf_1d(result, edges=edges)
        if reference is not None:
            Fr = Fr - Fr[reference] if np.isfinite(Fr[reference]) else np.full_like(Fr, np.nan)
        replicas.append(Fr)
        if progress is not None:
            progress(r + 1, int(resamples))
    R = np.array(replicas) if replicas else np.full((0, len(F)), np.nan)
    with np.errstate(invalid="ignore"), __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore", RuntimeWarning)
        se = np.nanstd(R, axis=0) if len(R) else np.full(len(F), np.nan)
        lo, hi = np.nanpercentile(R, [2.5, 97.5], axis=0) if len(R) else (np.full(len(F), np.nan),) * 2
    if return_replicas:
        return x, F, se, lo, hi, R
    return x, F, se, lo, hi


def overlap_matrix(result):
    """ MBAR overlap matrix O (K, K) of an mbar() result (Shirts & Chodera 2008; pymbar's
        computeOverlap): O[i, j] = sum_n W_ni W_nj N_j, the probability that a sample of
        window i would be assigned to window j. Rows sum to 1. Neighbours with O[i, i+1]
        below about 0.03 are poorly connected. """
    X, N, kT = result["X"], np.asarray(result["N"], dtype=float), result["kT"]
    U = reduced_energies(X, result["targets"], result["forces"], kT, result.get("periods"))
    f = result["free_energy"] / kT
    logden = _logsumexp(np.log(N)[:, None] + f[:, None] - U, axis=0)
    W = np.exp(f[:, None] - U - logden[None, :])                    # (K, Ntot); columns of N_k W sum to 1
    return (W @ W.T) * N[None, :]


def statistical_inefficiency(x, mintime=3):
    """ Statistical inefficiency g of a time series (Chodera et al. 2007, as in pymbar's
        timeseries): g = 1 + 2 sum_t (1 - t/N) C(t), summed until C(t) first drops to zero
        after `mintime` lags. Independent samples: N / g. Returns at least 1. """
    x = np.asarray(x, dtype=float).ravel()
    n = len(x)
    if n < 4:
        return 1.0
    dx = x - x.mean()
    var = float(np.dot(dx, dx)) / n
    if var <= 0.0:
        return 1.0
    size = 1 << int(np.ceil(np.log2(2 * n)))
    spectrum = np.fft.rfft(dx, size)
    acov = np.fft.irfft(spectrum * np.conj(spectrum), size)[:n] / np.arange(n, 0, -1)
    C = acov / var
    g = 1.0
    for t in range(1, n):
        if C[t] <= 0.0 and t > mintime:
            break
        g += 2.0 * C[t] * (1.0 - t / n)
    return max(1.0, float(g))


def bar_pairs(samples, targets, forces, kT, periods=None):
    """ Free-energy difference F_{k+1} - F_k (kJ/mol) between neighbouring windows,
        each from its own two states (BAR). Returns a list of K-1 values. """
    samples = _as_samples(samples)
    out = []
    for k in range(len(samples) - 1):
        pair = mbar(samples[k:k + 2], np.asarray(targets)[k:k + 2], np.asarray(forces)[k:k + 2], kT, periods=periods)
        out.append(float(pair["free_energy"][1]))
    return out
