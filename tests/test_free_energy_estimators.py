"""
MBAR and BAR (src/util/free_energy_estimators.py) against an exact case: an
unbiased harmonic potential V0 = a x^2 / 2, sampled in umbrella windows. Each
window's samples are drawn exactly from its biased Gaussian, so the estimators
must return the potential of mean force a x^2 / 2 and the window free energies
of the analytic normalisers.
"""
import numpy as np

from util import free_energy_estimators as fe

KT = 2.5          # kJ/mol
A = 3.0           # kJ/mol/A^2, unbiased force constant
CENTRES = np.linspace(-1.5, 1.5, 9)
K_BIAS = 40.0     # kJ/mol/A^2, umbrella force constant


# The umbrella bias is E = K (x - c)^2 (pDynamo convention). The biased Gaussian therefore
# has spring 2K in total: exp(-(A x^2/2 + K (x-c)^2) / kT).
SPRING = 2.0 * K_BIAS


def _samples(n, seed=7):
    rng = np.random.default_rng(seed)
    out = []
    for c in CENTRES:
        precision = (A + SPRING) / KT
        mean = SPRING * c / (A + SPRING)
        out.append(rng.normal(mean, 1.0 / np.sqrt(precision), n))
    return out


def _analytic_window_free_energy(c):
    # . Z_k = int exp(-(V0 + bias_k)/kT) dx = sqrt(2 pi kT / (A+K)) exp(-(K c^2/2 - (K c)^2 / (2 (A+K))) / kT)
    def log_z(centre, k):
        # k here is the spring constant of 0.5 k (x - c)^2; the umbrella bias K (x-c)^2 is k = 2K
        well = k * centre ** 2 / 2 - (k * centre) ** 2 / (2 * (A + k))
        return 0.5 * np.log(2 * np.pi * KT / (A + k)) - well / KT
    # . F_k = -kT ln(Z_k / Z_0)
    return -KT * (log_z(c, SPRING) - log_z(CENTRES[0], SPRING))


def test_mbar_recovers_harmonic_potential_of_mean_force():
    samples = _samples(4000)
    targets = CENTRES[:, None]
    forces = np.full((len(CENTRES), 1), K_BIAS)
    result = fe.mbar(samples, targets, forces, KT)
    assert result["converged"]
    x, F = fe.pmf_1d(result, bins=40)
    good = np.isfinite(F) & (np.abs(x) < 1.0)
    exact = 0.5 * A * x[good] ** 2
    # . compare shapes: both are defined up to a constant
    diff = (F[good] - F[good].mean()) - (exact - exact.mean())
    assert np.max(np.abs(diff)) < 0.35, np.max(np.abs(diff))


def test_mbar_window_free_energies_match_analytic():
    samples = _samples(4000, seed=3)
    targets = CENTRES[:, None]
    forces = np.full((len(CENTRES), 1), K_BIAS)
    result = fe.mbar(samples, targets, forces, KT)
    exact = np.array([_analytic_window_free_energy(c) for c in CENTRES])
    assert np.max(np.abs(result["free_energy"] - exact)) < 0.25, (result["free_energy"], exact)


def test_mbar_weights_sum_to_one():
    samples = _samples(500, seed=11)
    result = fe.mbar(samples, CENTRES[:, None], np.full((len(CENTRES), 1), K_BIAS), KT)
    assert abs(result["weights"].sum() - 1.0) < 1e-6


def test_bar_pairs_agree_with_mbar_for_two_windows():
    samples = _samples(3000, seed=5)
    targets = CENTRES[:, None]
    forces = np.full((len(CENTRES), 1), K_BIAS)
    pairs = fe.bar_pairs(samples, targets, forces, KT)
    assert len(pairs) == len(CENTRES) - 1
    total = sum(pairs)
    full = fe.mbar(samples, targets, forces, KT)["free_energy"]
    assert abs(total - (full[-1] - full[0])) < 0.5


def test_bootstrap_errors_are_small_and_cover_the_exact_pmf():
    samples = _samples(2000, seed=21)
    targets, forces = CENTRES[:, None], np.full((len(CENTRES), 1), K_BIAS)
    x, F, se, lo, hi = fe.bootstrap_pmf(samples, targets, forces, KT, bins=20, resamples=40, seed=2)
    good = np.isfinite(F) & np.isfinite(se) & (np.abs(x) < 1.0)
    assert good.sum() >= 5
    exact = 0.5 * A * x[good] ** 2
    shift = np.nanmean(F[good] - exact)
    assert np.nanmax(se[good]) < 0.6
    inside = (exact + shift >= lo[good] - 0.3) & (exact + shift <= hi[good] + 0.3)
    assert inside.mean() >= 0.8
