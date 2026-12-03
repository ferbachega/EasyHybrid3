#!/usr/bin/env python3
"""Figures of the FENEB validation tutorial, from results/*.json (written by
collect_results.py from the run outputs) and results/phi_psi_scan_*.npz.

    python3 scripts/make_figures.py [output folder]
Default output: <EasyHybrid>/docs/site/figures/feneb_validation_tutorial/
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy

TUTORIAL = Path(__file__).resolve().parents[1]
RESULTS  = TUTORIAL / "results"
OUT      = Path(sys.argv[1]) if len(sys.argv) > 1 else TUTORIAL.parents[2] / "docs" / "site" / "figures" / "feneb_validation_tutorial"
OUT.mkdir(parents=True, exist_ok=True)
KCAL = 4.184

# . Validated categorical slots 1-3 (reference palette), text and reference inks.
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID   = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({ "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                      "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                      "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2.0,
                      "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight" })

def load(name):
    with open(RESULTS / (name + ".json")) as handle:
        return json.load(handle)

def save(fig, name):
    fig.savefig(OUT / name)
    plt.close(fig)
    print("wrote", OUT / name)

def series(run, key):
    return numpy.array([ h.get(key) if h.get(key) is not None else numpy.nan for h in run["history"] ], dtype=float)

# =============================================================================== 1. method scheme
def method_scheme():
    x, y = numpy.meshgrid(numpy.linspace(-1.6, 1.6, 240), numpy.linspace(-1.0, 1.6, 200))
    A = (x**2 - 1.0)**2 + 2.5 * (y - 0.45 * (1.0 - x**2) - 0.15)**2 + 0.3 * x
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.contour(x, y, A, levels=numpy.linspace(-0.3, 2.6, 15), colors=MUTED, linewidths=0.6, alpha=0.6)
    t = numpy.linspace(-1.0, 1.0, 9)
    straight = numpy.c_[t, numpy.full_like(t, -0.25)]
    mfep = numpy.c_[t, 0.45 * (1.0 - t**2) + 0.15]
    ax.plot(*straight.T, "o--", color=MUTED, ms=5, lw=1.2, label="initial band (straight line)")
    ax.plot(*mfep.T, "o-", color=BLUE, ms=6, label="converged band (minimum free-energy path)")
    zr, q = numpy.array([0.25, -0.02]), numpy.array([0.27, 0.30])
    ax.plot(*zr, "s", color=ORANGE, ms=8, zorder=5)
    ax.annotate("reference $z_i$\n(restraint centre)", zr, (0.55, -0.62), color=INK, fontsize=9,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    ax.plot(*q, "o", color=AQUA, ms=8, zorder=5)
    ax.annotate(r"sampled mean $\langle q\rangle_i$", q, (0.6, 0.95), color=INK, fontsize=9,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    ax.annotate("", q, zr, arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.4, shrinkA=6, shrinkB=6))
    ax.text(0.20, 0.06, "mean force\n" + r"$-\nabla A \approx 2k(\langle q\rangle - z)$", fontsize=9, color=INK, ha="right")
    ax.set_xlabel("reaction coordinate space, direction 1"); ax.set_ylabel("direction 2")
    ax.set_title("One FENEB iteration on a model free-energy surface", fontsize=10, color=INK, loc="left")
    ax.legend(loc="lower left", fontsize=8.5)
    ax.set_xticks([]); ax.set_yticks([])
    save(fig, "05_method_scheme.png")

# =============================================================================== 2. cyclohexane
def cyclohexane():
    run, ref = load("cyclohexane"), load("cyclohexane_reference")
    it = series(run, "iteration")
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.plot(it, series(run, "rmsForce"), "-", color=BLUE, label="max image force (one iteration)")
    ax.plot(it, series(run, "averagedForce"), "--", color=ORANGE, label="averaged over 10 iterations")
    ax.plot(it, series(run, "noise"), ":", color=AQUA, label="sampling noise (block SE)")
    ax.axhline(1.5, color=MUTED, lw=1.0); ax.text(it[-1], 1.6, "tolerance 1.5", ha="right", va="bottom", fontsize=8.5, color=MUTED)
    ax.set_yscale("log"); ax.set_xlabel("FENEB iteration"); ax.set_ylabel(r"force (kJ mol$^{-1}$ Å$^{-1}$, RMS over components)")
    ax.legend(fontsize=8.5); save(fig, "10_cyclohexane_convergence.png")

    prof = run["profile"]; A, sd = numpy.array(prof["A"]), numpy.array(prof["AStd"])
    n = len(A); s = numpy.linspace(0, 1, n)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.fill_between(s, A - sd, A + sd, color=BLUE, alpha=0.18, lw=0)
    ax.plot(s, A, "o-", color=BLUE, ms=5, label="FENEB free energy (mean ± SD, last {} iterations)".format(prof["iterations"]))
    E = numpy.array(ref["nebEnergies"]); ax.plot(numpy.linspace(0, 1, len(E)), E, "s--", color=MUTED, ms=4, lw=1.2,
                                                   label="potential energy along the energy NEB")
    iTS = int(numpy.argmax(A))
    ax.plot([s[iTS]], [ref["harmonic"]["TS"]], "D", color=ORANGE, ms=8, label="harmonic tethered free energy (TS, twist-boat)")
    ax.plot([1.0], [ref["harmonic"]["twistboat"]], "D", color=ORANGE, ms=8)
    ax.annotate("chair", (0, 0), (0.02, -6), fontsize=9); ax.annotate("half-chair", (s[iTS], A[iTS]), (s[iTS] + 0.05, A[iTS] + 4), fontsize=9)
    ax.annotate("twist-boat", (1, A[-1]), (0.86, A[-1] - 9), fontsize=9)
    ax.set_xlabel("image (normalized position along the band)"); ax.set_ylabel(r"kJ mol$^{-1}$ relative to the chair")
    ax.set_ylim(-10, 70); ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1); save(fig, "11_cyclohexane_profile.png")

    tors = numpy.array(run["ringTorsions"])
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    styles = ["-", "--", ":", "-", "--", ":"]; colors = [BLUE, BLUE, BLUE, ORANGE, ORANGE, ORANGE]
    for j in range(6):
        ax.plot(range(len(tors)), tors[:, j], styles[j], color=colors[j], marker="o", ms=3, lw=1.5, label="τ{}".format(j + 1))
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xlabel("image (structure at the end of the last MD segment)"); ax.set_ylabel("ring torsion (degrees)")
    ax.legend(ncol=6, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    save(fig, "12_cyclohexane_torsions.png")

# =============================================================================== 3. alanine dipeptide, AMBER
AMBER_RUNS = [ ("alad_amber_executable_aligned_s1", "executable, aligned", BLUE, "-", "o"),
               ("alad_amber_executable_s1", "executable, not aligned", ORANGE, "--", "s"),
               ("alad_amber_text_aligned_s1", "paper text, aligned", AQUA, ":", "^") ]

def periodic_map(scan):
    """Close the periodic (phi, psi) grid at +180 so the map covers the whole square."""
    phi, psi, E = scan["phi"], scan["psi"], scan["E"]
    E = numpy.vstack([E, E[:1]]); E = numpy.hstack([E, E[:, :1]])
    return numpy.append(phi, 180.0), numpy.append(psi, 180.0), E

def alad_amber():
    runs = [ (load(name),) + tuple(rest) for name, *rest in AMBER_RUNS ]
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    ax.axhspan(3.0, 7.0, color=MUTED, alpha=0.12, lw=0); ax.text(1, 3.15, "paper, Fig. 4: 5 ± 2", ha="left", fontsize=8.5, color=INK)
    for run, label, color, style, marker in runs:
        ax.plot(series(run, "iteration"), series(run, "rmsForce") / KCAL, style, color=color, lw=1.6, label=label)
    ax.set_yscale("log"); ax.set_xlabel("FENEB iteration")
    ax.set_ylabel(r"$|\nabla_\perp A|_{max}$ (kcal mol$^{-1}$ Å$^{-1}$)")
    ax.set_title("largest atomic perpendicular force on any image", fontsize=9, color=MUTED, loc="left")
    ax.legend(fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3); save(fig, "21_alad_amber_convergence.png")

    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    for run, label, color, style, marker in runs:
        A, sd = numpy.array(run["profile"]["A"]) / KCAL, numpy.array(run["profile"]["AStd"]) / KCAL
        i = numpy.arange(len(A))
        ax.fill_between(i, A - sd, A + sd, color=color, alpha=0.15, lw=0)
        ax.plot(i, A, style, marker=marker, ms=4, color=color, label="{}: {:.1f}".format(label, A.max()))
    ax.axhline(8.0, color=INK, lw=1.0); ax.text(0.2, 8.25, "paper: 8.0 kcal/mol (10 ps)", fontsize=8.5, color=INK)
    ax.set_xlabel("image (0 = C7eq, 14 = C7ax)"); ax.set_ylabel(r"free energy (kcal mol$^{-1}$, mean ± SD, last 20)")
    ax.legend(fontsize=8.5, loc="upper right", title="barrier", title_fontsize=8.5); save(fig, "22_alad_amber_profiles.png")

    fig, ax = plt.subplots(figsize=(6.6, 3.4))
    for run, label, color, style, marker in runs:
        ax.plot(series(run, "iteration"), series(run, "bandLength"), style, color=color, lw=1.6, label=label)
    ax.set_xlabel("FENEB iteration"); ax.set_ylabel("band length in the RCS (Å)")
    ax.legend(fontsize=8.5); save(fig, "23_alad_amber_band_length.png")

    scan = numpy.load(RESULTS / "phi_psi_scan_amber.npz")
    fig, ax = plt.subplots(figsize=(5.6, 4.8))
    phi, psi, E = periodic_map(scan)
    cs = ax.contourf(phi, psi, numpy.clip(E.T, 0, 60), levels=numpy.arange(0, 61, 5), cmap="Greys", alpha=0.55)
    fig.colorbar(cs, ax=ax, label=r"relaxed potential energy (kJ mol$^{-1}$)")
    for run, label, color, style, marker in runs:
        p = numpy.array(run["phiPsi"])
        ax.plot(p[:, 0], p[:, 1], style, marker=marker, ms=5, color=color, label=label)
    ax.annotate("C7eq", (-80, 60), (-150, 110), fontsize=9, arrowprops=dict(arrowstyle="-", color=MUTED))
    ax.annotate("C7ax", (58, -40), (100, -110), fontsize=9, arrowprops=dict(arrowstyle="-", color=MUTED))
    ax.set_xlim(-180, 180); ax.set_ylim(-180, 180); ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-180, 181, 60))
    ax.set_xlabel("φ (degrees)"); ax.set_ylabel("ψ (degrees)"); ax.legend(fontsize=8, loc="upper right")
    save(fig, "24_alad_amber_paths.png")

# =============================================================================== 4. alanine dipeptide, OPLS dihedrals
def alad_opls():
    run = load("alad_opls_s1")
    it = series(run, "iteration")
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.plot(it, series(run, "rmsForce"), "-", color=BLUE, label="max image force (one iteration)")
    ax.plot(it, series(run, "averagedForce"), "--", color=ORANGE, label="averaged over 10 iterations")
    ax.plot(it, series(run, "noise"), ":", color=AQUA, label="sampling noise (block SE)")
    ax.axhline(0.05, color=MUTED, lw=1.0); ax.text(1, 0.047, "tolerance 0.05", ha="left", va="top", fontsize=8.5, color=INK)
    ax.set_yscale("log"); ax.set_xlabel("FENEB iteration"); ax.set_ylabel(r"force (kJ mol$^{-1}$ deg$^{-1}$)")
    ax.legend(fontsize=8.5); save(fig, "30_alad_opls_convergence.png")

    scan = numpy.load(RESULTS / "phi_psi_scan_opls.npz")
    fig, ax = plt.subplots(figsize=(5.6, 4.8))
    phi, psi, E = periodic_map(scan)
    cs = ax.contourf(phi, psi, numpy.clip(E.T, 0, 60), levels=numpy.arange(0, 61, 5), cmap="Greys", alpha=0.55)
    fig.colorbar(cs, ax=ax, label=r"relaxed potential energy (kJ mol$^{-1}$)")
    p0, p1 = numpy.array(run["initialImages"]), numpy.array(run["finalImages"])
    ax.plot(p0[:, 0], p0[:, 1], "--", marker="s", ms=4, color=ORANGE, lw=1.4, label="initial band (growing string)")
    ax.plot(p1[:, 0], p1[:, 1], "-", marker="o", ms=4, color=BLUE, label="converged band (FENEB)")
    ax.set_xlim(-180, 180); ax.set_ylim(-180, 180); ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-180, 181, 60))
    ax.set_xlabel("φ (degrees)"); ax.set_ylabel("ψ (degrees)"); ax.legend(fontsize=8, loc="upper right")
    save(fig, "31_alad_opls_paths.png")

    prof = run["profile"]; A, sd = numpy.array(prof["A"]) / KCAL, numpy.array(prof["AStd"]) / KCAL
    s = numpy.array(prof["s"])
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.fill_between(s, A - sd, A + sd, color=BLUE, alpha=0.18, lw=0)
    ax.plot(s, A, "o-", color=BLUE, ms=4, label="FENEB, OPLS, (φ, ψ) RCS: barrier {:.1f} kcal/mol".format(A.max()))
    ax.axhline(8.0, color=INK, lw=1.0); ax.text(s[-1], 8.2, "paper (AMBER, Cartesian RCS): 8.0", fontsize=8.5, color=INK, ha="right")
    ax.set_ylim(-0.5, 9.5)
    ax.set_xlabel("arc length along the band (degrees in the (φ, ψ) plane)"); ax.set_ylabel(r"free energy (kcal mol$^{-1}$)")
    ax.legend(fontsize=8.5, loc="lower center"); save(fig, "32_alad_opls_profile.png")

if __name__ == "__main__":
    method_scheme(); cyclohexane(); alad_amber(); alad_opls()
