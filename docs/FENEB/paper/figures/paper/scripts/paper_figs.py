import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = "/home/fernando/programs/EasyHybrid3_dev/docs/FENEB/paper/data"
OUT = "/home/fernando/programs/EasyHybrid3_dev/docs/FENEB/paper/figures/paper"
KCAL = 4.184
BLUE, ORANGE, GREY = "#257de0", "#f47230", "#6b6b6b"   # first two slots of the validated palette, plus neutral grey
TOL = 2.0 / KCAL                                        # 2.0 kJ/mol/A in kcal/mol/A

plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "font.family": "DejaVu Sans"})

def iters(run):
    rows = list(csv.DictReader(open(os.path.join(D, run, "iterations.csv"))))
    it = np.array([float(r["iteration"]) for r in rows])
    f = lambda k: np.array([float(r[k]) if r[k] not in ("", "nan") else np.nan for r in rows])
    return it, f("rmsForce") / KCAL, f("averagedForce") / KCAL, f("noise") / KCAL, f("barrier_kcal")

def profile(run):
    rows = list(csv.DictReader(open(os.path.join(D, run, "profile_kcal.csv"))))
    g = lambda k: np.array([float(r[k]) for r in rows])
    return g("image"), g("s"), g("A_kcal_per_mol"), g("low95_kcal_per_mol"), g("high95_kcal_per_mol")

def summary():
    import json
    return {r["run"]: r for r in json.load(open(os.path.join(D, "summary.json")))}

S = summary()
LABEL = {"linb_sn2_local_30img": "LinB, 30 images", "linb_sn2_hpc_60img": "LinB, 60 images",
         "pgmase_60img": "PGMase, 60 images"}

# ---------- Figure 1: convergence of the three runs
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5))
for run, col in (("linb_sn2_local_30img", BLUE), ("linb_sn2_hpc_60img", ORANGE), ("pgmase_60img", GREY)):
    it, rms, avg, noise, bar = iters(run)
    ax = axes[0]
    ax.plot(it, avg, "-o", ms=2.2, lw=1.2, color=col, label=LABEL[run])
    ax = axes[1]
    ax.plot(it, rms, "-", lw=1.0, color=col, label=LABEL[run])
    ax = axes[2]
    ax.plot(it, bar, "-", lw=1.0, color=col, label=LABEL[run])
axes[0].axhline(TOL, color="black", lw=0.8, ls="--")
axes[0].text(12, 0.08, "tolerance 0.48 (2.0 kJ/mol/Å)", fontsize=7, va="bottom")
axes[0].set_title("a  Averaged perpendicular force"); axes[0].set_ylabel("kcal mol$^{-1}$ Å$^{-1}$")
axes[0].set_ylim(0, 6.2)
axes[1].set_title("b  Instantaneous RMS force")
axes[2].set_title("c  Barrier per iteration"); axes[2].set_ylabel("kcal mol$^{-1}$")
for ax in axes:
    ax.set_xlabel("Iteration"); ax.grid(axis="y", color="#e6e6e6", lw=0.6)
axes[0].legend(frameon=False, loc="upper right", ncol=1)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, "Fig1_convergence." + ext), dpi=300)
plt.close(fig)

# ---------- Figure 2: averaged profiles, two panels: LinB (both runs) and PGMase
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1.05, 1]})
ax = axes[0]
for run, col in (("linb_sn2_local_30img", BLUE), ("linb_sn2_hpc_60img", ORANGE)):
    im, s, A, lo, hi = profile(run)
    ax.fill_between(s, lo, hi, color=col, alpha=0.16, lw=0)
    ax.plot(s, A, "-o", ms=2.6, lw=1.3, color=col, label=LABEL[run])
ax.axhline(0, color="#999999", lw=0.6)
ax.set_title("a  LinB SN2 (AM1/AMBER), averaged profile")
ax.set_xlabel("Arc length s (normalised)"); ax.set_ylabel("Free energy (kcal mol$^{-1}$)")
ax.legend(frameon=False, loc="upper right")
ax = axes[1]
im, s, A, lo, hi = profile("pgmase_60img")
ax.fill_between(s, lo, hi, color=GREY, alpha=0.16, lw=0)
ax.plot(s, A, "-o", ms=2.6, lw=1.3, color=GREY, label=LABEL["pgmase_60img"])
ax.axhline(0, color="#999999", lw=0.6)
ax.set_title("b  PGMase (AM1-dPhoT/AMBER), averaged profile")
ax.set_xlabel("Arc length s (normalised)")
ax.legend(frameon=False, loc="upper right")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, "Fig2_profiles." + ext), dpi=300)
plt.close(fig)

# ---------- Figure 3: barriers and end points, FENEB against the reference calculations
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.7))
names = ["LinB\n30 img.", "LinB\n60 img.", "LinB\numbrella", "PGMase\nFENEB", "PGMase\nscan"]
bars = [S["linb_sn2_local_30img"]["barrier_kcal"], S["linb_sn2_hpc_60img"]["barrier_kcal"], 19.6,
        S["pgmase_60img"]["barrier_kcal"], 5.4]
errs = [[S["linb_sn2_local_30img"]["barrier_kcal"] - S["linb_sn2_local_30img"]["barrier_95"][0],
         S["linb_sn2_local_30img"]["barrier_95"][1] - S["linb_sn2_local_30img"]["barrier_kcal"]],
        [S["linb_sn2_hpc_60img"]["barrier_kcal"] - S["linb_sn2_hpc_60img"]["barrier_95"][0],
         S["linb_sn2_hpc_60img"]["barrier_95"][1] - S["linb_sn2_hpc_60img"]["barrier_kcal"]],
        [0, 0],
        [S["pgmase_60img"]["barrier_kcal"] - S["pgmase_60img"]["barrier_95"][0],
         S["pgmase_60img"]["barrier_95"][1] - S["pgmase_60img"]["barrier_kcal"]],
        [0, 0]]
cols = [BLUE, ORANGE, GREY, GREY, "#bdbdbd"]
ax = axes[0]
x = np.arange(len(names))
ax.bar(x, bars, color=cols, width=0.62)
ax.errorbar(x, bars, yerr=np.array(errs).T, fmt="none", ecolor="black", lw=0.8, capsize=2.5)
for xi, b, (el, eh) in zip(x, bars, errs):
    ax.text(xi, b + eh + 0.6, "{:.1f}".format(b), ha="center", fontsize=7.5)
ax.set_xticks(x); ax.set_xticklabels(names, fontsize=7.5)
ax.set_ylabel("Barrier (kcal mol$^{-1}$)"); ax.set_ylim(0, 25)
ax.set_title("a  Barriers")
ax = axes[1]
ends = [S["linb_sn2_local_30img"]["endpoint_diff_kcal"], S["linb_sn2_hpc_60img"]["endpoint_diff_kcal"],
        S["pgmase_60img"]["endpoint_diff_kcal"], -8.8]
e_err = [S["linb_sn2_local_30img"]["endpoint_SE_kcal"], S["linb_sn2_hpc_60img"]["endpoint_SE_kcal"],
         S["pgmase_60img"]["endpoint_SE_kcal"], 0]
xe = np.arange(4)
ax.bar(xe, ends, color=[BLUE, ORANGE, GREY, "#bdbdbd"], width=0.62)
ax.errorbar(xe, ends, yerr=[e_err, [0] * 4], fmt="none", ecolor="black", lw=0.8, capsize=2.5)
for xi, b, e in zip(xe, ends, e_err):
    ax.text(xi, b - e - 0.4, "{:.1f}".format(b), ha="center", fontsize=7.5, va="top")
ax.axhline(0, color="#999999", lw=0.6)
ax.set_xticks(xe); ax.set_xticklabels(["LinB\n30 img.", "LinB\n60 img.", "PGMase\nFENEB", "PGMase\nscan product"], fontsize=7.5)
ax.set_ylabel("A(end) − A(reactant) (kcal mol$^{-1}$)"); ax.set_ylim(-11.5, 1)
ax.set_title("b  End point")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, "Fig3_barriers_endpoints." + ext), dpi=300)
plt.close(fig)
print("saved")
