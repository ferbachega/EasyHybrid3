""" New MBAR pieces (2026-12-29): overlap matrix, statistical inefficiency, block bootstrap,
    periodic coordinates, landmarks and the RC label of the MBAR window. """
import types

import numpy as np

from util import free_energy_estimators as fe
from util import mbar_analysis as MA


def _harmonic_run(seed=0, n=2000):
    rng = np.random.default_rng(seed)
    kT, K = 2.494, 50.0
    centres = np.linspace(-1.0, 1.0, 9)
    sd = np.sqrt(kT / (2 * K))                      # . flat PMF: each window is a Gaussian at its centre
    samples = [rng.normal(c, sd, (n, 1)) for c in centres]
    return samples, centres[:, None], np.full((9, 1), K), kT


def test_overlap_matrix_rows_sum_to_one():
    samples, t, k, kT = _harmonic_run()
    O = fe.overlap_matrix(fe.mbar(samples, t, k, kT))
    assert np.allclose(O.sum(axis=1), 1.0, atol=1e-8)
    assert np.all(np.diag(O) > np.diag(O, 1).max() * 0.5)


def test_statistical_inefficiency_ar1():
    rng = np.random.default_rng(3)
    phi, x = 0.9, np.zeros(50000)
    for i in range(1, len(x)):
        x[i] = phi * x[i - 1] + rng.normal()
    g = fe.statistical_inefficiency(x)
    assert abs(g - (1 + phi) / (1 - phi)) < 4.0          # . exact 19
    assert fe.statistical_inefficiency(rng.normal(size=5000)) < 1.5


def test_block_bootstrap_and_progress():
    samples, t, k, kT = _harmonic_run(n=500)
    calls = []
    x, F, se, lo, hi = fe.bootstrap_pmf(samples, t, k, kT, bins=20, resamples=4, blocks=[5] * 9,
                                        progress=lambda d, n: calls.append(d))
    assert calls == [1, 2, 3, 4]
    inner = F[3:-3]                                       # . flat PMF away from the sparse ends
    assert np.nanmax(inner) - np.nanmin(inner) < 2.0
    assert np.all(se[np.isfinite(F)] >= 0)


def test_periodic_dihedral_matches_unwrapped():
    rng = np.random.default_rng(5)
    kT, K = 2.494, 0.05
    centres = np.array([150.0, 170.0, 190.0, 210.0])
    sd = np.sqrt(kT / (2 * K))
    raw = [rng.normal(c, sd, (2000, 1)) for c in centres]
    wrapped = [((s + 180.0) % 360.0) - 180.0 for s in raw]
    targets = ((centres + 180.0) % 360.0 - 180.0)[:, None]
    a = fe.mbar(raw, centres[:, None], np.full((4, 1), K), kT)["free_energy"]
    b = fe.mbar(wrapped, targets, np.full((4, 1), K), kT, periods=[360.0])["free_energy"]
    assert np.allclose(a, b, atol=1e-6)


def test_landmarks_double_well():
    x = np.linspace(-2, 2, 81)
    F = 10 * (x ** 2 - 1) ** 2 + 2 * x
    r, ts, p = MA._landmarks(x, F, np.ones_like(x, bool))
    assert abs(x[r] + 1) < 0.15 and abs(x[ts]) < 0.15 and abs(x[p] - 1) < 0.15
    assert MA._landmarks(x, x * 3.0, np.ones_like(x, bool)) is None


def test_rc_labels():
    def run(rc, period=0.0):
        return types.SimpleNamespace(params={"RC1": rc}, keys=[(0,)], periods=lambda k: (period,))
    assert MA.rc_description(run({"rc_type": "dihedral", "ATOM_NAMES": list("ABCD")}, 360.0))[1] == "°"
    assert MA.rc_description(run({"rc_type": "simple_distance", "ATOM_NAMES": ["O5", "H17"], "RC": [[0]]}))[0] == "d(O5–H17) (Å)"
    label = MA.rc_description(run({"rc_type": "multiple_distance", "RC": [["Cl", 0, "C", 1, 1.0, 1.0], ["C", 1, "Br", 2, -1.0, 1.0]]}))[0]
    assert label == "d(Cl–C) − d(C–Br) (Å)"


def test_wham_matches_mbar_on_flat_pmf():
    samples, t, k, kT = _harmonic_run(n=4000)
    full = fe.mbar(samples, t, k, kT)
    edges = np.linspace(-1.2, 1.2, 41)
    _, Fm = fe.pmf_1d(full, edges=edges)
    Fw, it = MA.wham_1d(samples, t, k, kT, edges, initial=full["free_energy"])
    both = np.isfinite(Fm) & np.isfinite(Fw)
    d = (Fw - Fm)[both][5:-5]
    assert np.max(np.abs(d - d.mean())) < 0.5
