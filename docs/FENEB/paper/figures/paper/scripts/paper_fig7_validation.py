import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = "/home/fernando/programs/EasyHybrid3_dev/docs/FENEB/paper/data/validation_tutorials"
OUT = "/home/fernando/programs/EasyHybrid3_dev/docs/FENEB/paper/figures/paper"
BLUE, ORANGE, GREY, LGREY = "#257de0", "#f47230", "#6b6b6b", "#bdbdbd"
plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
                     "font.family": "DejaVu Sans"})
fig, axes = plt.subplots(1, 3, figsize=(7.4, 3.1), gridspec_kw={"width_ratios": [1, 1, 1.15]})
ax = axes[0]
for name, col, lab in (("tutorial_02_sn2", BLUE, "SN2"), ("tutorial_03_diels_alder", ORANGE, "Diels–Alder")):
    rows = list(csv.DictReader(open(os.path.join(D, name + "_force_history.csv"))))
    it = [int(r["iteration"]) for r in rows]; f = [float(r["max_rms_perp_force"]) for r in rows]
    ax.plot(it, f, "-o", ms=2.5, lw=1.2, color=col, label=lab)
ax.set_yscale("log"); ax.set_xlabel("Iteration"); ax.set_ylabel("Max. RMS force (kJ mol$^{-1}$ Å$^{-1}$)")
ax.set_title("a  Force history"); ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.1), fontsize=6.8)
ax = axes[1]
band = list(csv.DictReader(open(os.path.join(D, "tutorial_03_diels_alder_final_band.csv"))))
x = np.array([float(r["RC1"]) for r in band]); y = np.array([float(r["RC2"]) for r in band])
ax.plot(x, y, "-o", ms=2.6, lw=1.2, color=ORANGE, label="final band (restart)")
ax.plot(2.11, 2.21, "*", ms=9, color=GREY, label="scan saddle point")
ax.set_xlabel("RC1 = d(C8,C12) (Å)"); ax.set_ylabel("RC2 = d(C5,C11) (Å)")
ax.set_title("b  Diels–Alder band (2D RC)"); ax.legend(frameon=False, loc="lower right", fontsize=6.6)
ax = axes[2]
labels = ["SN2\nscan", "SN2\nband 0", "SN2\nFENEB", "DA\nscan", "DA\nband 0", "DA\nFENEB"]
vals = [37.0, 37.0, 20.8, 96.0, 104.0, 40.3]
cols = [GREY, LGREY, BLUE, GREY, LGREY, ORANGE]
xb = np.arange(len(vals)); ax.bar(xb, vals, color=cols, width=0.62)
for xi, v in zip(xb, vals): ax.text(xi, v + 2, "{:.1f}".format(v), ha="center", fontsize=6.8)
ax.set_xticks(xb); ax.set_xticklabels(labels, fontsize=6.2); ax.set_ylabel("Barrier (kJ mol$^{-1}$)")
ax.set_ylim(0, 125); ax.set_title("c  Barriers (READMEs)")
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(os.path.join(OUT, "Fig7_validation_tutorials." + ext), dpi=300)
print("saved")
