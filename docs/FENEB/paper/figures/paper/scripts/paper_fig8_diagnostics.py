"""Figure 8 (Section 6.1): convergence diagnostics on case 1, EasyHybrid default run.

Panel a: per-iteration force versus the measured sampling noise of the mean force,
         and the analytic floor sigma_F = sqrt(2 kB T k tau_v / t_sim), tau_v measured
         from the restraint trajectories of the same run (Sokal estimator, c = 5).
Panel b: barrier per iteration, and the drift test over sliding windows of 20
         iterations, |dA| / SE (the criterion of FENEBAnalysis.DriftTest).

Only read-only inputs; writes Fig8_convergence_diagnostics.{png,pdf}.
"""
import os
import pickle
import sys

import numpy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "/home/fernando/programs/pDynamo3")
import pBabel, pMolecule  # noqa: F401,E402
from addOns.pyFENEB import FENEBAnalysis as FA  # noqa: E402

RUN = "/home/fernando/programs/EasyHybrid3_dev/examples/scratch/feneb_alad_vacuum_easyhybrid_default_s1"
OUT = "/home/fernando/programs/EasyHybrid3_dev/docs/FENEB/paper/figures/paper"
KB = 0.0083144626                      # kJ mol-1 K-1
BLUE, ORANGE, GREY = "#257de0", "#f47230", "#6b6b6b"
plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7})

# . Iteration records (kJ units; forces per component, kJ mol-1 A-1).
records = [l for l in map(lambda s: __import__("json").loads(s), open(os.path.join(RUN, "feneb_history.jsonl")))]
header = records[0]
its = [r for r in records if r.get("type") != "header"]
it = numpy.array([r["iteration"] for r in its])
rms = numpy.array([r["rmsForce"] for r in its])
noise = numpy.array([r["noise"] for r in its])
averaged = numpy.array([r.get("averagedForce") if r.get("averagedForce") is not None else numpy.nan for r in its], dtype=float)
barrier = numpy.array([float(numpy.max(numpy.array(r["freeEnergies"]))) for r in its])  # kJ

k = float(header["forceConstants"][0])               # kJ/(mol A^2) per component
T = float(header["temperature"])
dt = float(header["timeStep"])                       # ps
tsim = float(header["productionSteps"]) * dt         # ps

# . tau_v: integrated autocorrelation time of the restraint trajectories (last iteration).
taus = []
for wdir in sorted(os.listdir(os.path.join(RUN, "data_collection"))):
    if not wdir.endswith(".ptRes"):
        continue
    folder = os.path.join(RUN, "data_collection", wdir)
    series = []
    for f in sorted(x for x in os.listdir(folder) if x.startswith("block")):
        block = pickle.load(open(os.path.join(folder, f), "rb"))
        series.append(numpy.array([float(v) for v in block]))
    series = numpy.concatenate(series)
    taus.append(FA.AutocorrelationTime(series) * dt)  # ps
tau = float(numpy.median(taus))
floor = numpy.sqrt(2.0 * KB * T * k * tau / tsim)     # the formula of Section 6.1 (kJ mol-1 A-1)
derived = 2.0 * numpy.sqrt(KB * T * k * tau / tsim)   # from var(mean F) = 2 (tau/t) var(F), var(F) = 2 k kBT
KCAL = FA.KCAL

fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
ax = axes[0]
ax.semilogy(it, rms / KCAL, "-", color=BLUE, lw=1.2, label="max image RMS perpendicular force")
ax.semilogy(it, noise / KCAL, "o", ms=2.2, color=GREY, label="measured sampling noise $\\sigma_F$ (per iteration)")
ax.axhline(floor / KCAL, color=ORANGE, lw=1.2, label="analytic floor (Sec. 6.1)")
ax.axhline(2.0 / KCAL, color="black", lw=0.8, ls=":", label="default tolerance (2.0 kJ mol$^{-1}$ Å$^{-1}$ = 0.48 kcal)")
ax.set_xlabel("Iteration"); ax.set_ylabel("Force (kcal mol$^{-1}$ Å$^{-1}$)")
ax.set_title("a  Force versus sampling noise")
ax.legend(frameon=False, loc="upper right", fontsize=6.2)

ax = axes[1]
ax.plot(it, barrier / KCAL, "-", color=BLUE, lw=1.0, label="barrier, each iteration")
ax2 = ax.twinx()
ax2.spines["right"].set_visible(True)
run = FA.LoadRun(RUN)
ends, ratio = [], []
for end in range(int(it[0]) + 19, int(it[-1]) + 1):
    d = FA.DriftTest(run, first=end - 19, last=end)
    if d is None or not numpy.isfinite(d["se"]) or d["se"] == 0.0:
        continue
    ends.append(end); ratio.append(abs(d["difference"]) / d["se"])
ax2.plot(ends, ratio, "s", ms=2.2, color=ORANGE, label="|dA| / SE, 20-iteration window")
ax2.axhline(2.0, color=ORANGE, lw=0.8, ls=":")
ax2.set_ylabel("|dA| / SE (drift test)")
ax2.set_ylim(0, max(4.0, float(numpy.nanmax(ratio)) * 1.1) if ratio else 4.0)
ax.set_xlabel("Iteration"); ax.set_ylabel("Barrier (kcal mol$^{-1}$)")
ax.set_title("b  Barrier and drift test")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, "Fig8_convergence_diagnostics." + ext), dpi=300)
print("tau_v (ps) per window:", [round(t, 4) for t in taus], "median", round(tau, 4))
print("floor (kcal/molA):", round(floor / KCAL, 3), " derived variant:", round(derived / KCAL, 3))
print("measured noise median (kcal/molA):", round(float(numpy.median(noise)) / KCAL, 3))
