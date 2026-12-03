import csv, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

R = "/home/fernando/programs/EasyHybrid3_dev/examples/tutorials/13_feneb_validation/results"
OUT = "/home/fernando/programs/EasyHybrid3_dev/docs/FENEB/paper/figures/paper"
KCAL = 4.184
BLUE, ORANGE, GREY, LGREY = "#257de0", "#f47230", "#6b6b6b", "#bdbdbd"
plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
                     "font.family": "DejaVu Sans"})

def load(name):
    return json.load(open(os.path.join(R, name + ".json")))

# ---------- Figure 4: cyclohexane
cy = load("cyclohexane"); ref = json.load(open(os.path.join(R, "cyclohexane_reference.json")))
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={"width_ratios": [1.1, 1]})
ax = axes[0]
A = np.array(cy["profile"]["A"]) / KCAL; sd = np.array(cy["profile"]["AStd"]) / KCAL; s = np.array(cy["profile"]["s"])
ax.fill_between(s, A - sd, A + sd, color=BLUE, alpha=0.15, lw=0)
ax.plot(s, A, "-o", ms=2.4, lw=1.3, color=BLUE, label="FENEB (mean ± SD)")
neb = np.array(ref["nebEnergies"]) / KCAL
ax.plot(np.linspace(s[0], s[-1], len(neb)), neb, "--", lw=1.0, color=GREY, label="NEB, potential energy")
ax.axhline(0, color="#999999", lw=0.6)
ax.set_xlabel("Arc length s (normalised)"); ax.set_ylabel("Free energy (kcal mol$^{-1}$)")
ax.set_title("a  Cyclohexane, chair → twist-boat (DYFF)")
ax.legend(frameon=False, loc="lower right")
ax = axes[1]
labels = ["half-chair\n(barrier)", "twist-boat"]
fe = [A.max(), A[-1]]
hm = [ref["harmonic"]["TS"] / KCAL, ref["harmonic"]["twistboat"] / KCAL]
x = np.arange(2); w = 0.26
ax.bar(x - w, fe, w, color=BLUE, label="FENEB")
ax.bar(x, hm, w, color=ORANGE, label="harmonic reference")
ax.bar(x + w, [ref["potential"]["TS"] / KCAL, ref["potential"]["twistboat"] / KCAL], w, color=LGREY, label="potential energy")
for xi, v in zip(x - w, fe): ax.text(xi, v + 0.5, "{:.1f}".format(v), ha="center", fontsize=7)
for xi, v in zip(x, hm): ax.text(xi, v + 0.5, "{:.1f}".format(v), ha="center", fontsize=7)
ax.set_xticks(x); ax.set_xticklabels(labels); ax.set_ylabel("Energy relative to chair (kcal mol$^{-1}$)")
ax.set_ylim(0, 19); ax.set_title("b  Stationary points")
ax.legend(frameon=False, loc="upper right", fontsize=6.8)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(os.path.join(OUT, "Fig4_cyclohexane." + ext), dpi=300)
plt.close(fig)

# ---------- Figure 5: alanine dipeptide AMBER, variants
variants = [("alad_amber_executable_s1", "per atom, not aligned", LGREY),
            ("alad_amber_executable_aligned_s1", "per atom, aligned (seed 1)", BLUE),
            ("alad_amber_executable_aligned_s2", "per atom, aligned (seed 2)", "#5b9cf0"),
            ("alad_amber_text_aligned_s1", "full space, aligned", ORANGE)]
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
ax = axes[0]
for name, lab, col in variants:
    d = load(name)
    A = np.array(d["profile"]["A"]) / KCAL; sd = np.array(d["profile"]["AStd"]) / KCAL; s = np.array(d["profile"]["s"])
    ax.fill_between(s, A - sd, A + sd, color=col, alpha=0.15, lw=0)
    ax.plot(s, A, "-", lw=1.3, color=col, label=lab)
ax.axhline(0, color="#999999", lw=0.6)
ax.set_xlabel("Arc length s (normalised)"); ax.set_ylabel("Free energy (kcal mol$^{-1}$)")
ax.set_title("a  Alanine dipeptide (AMBER), profiles"); ax.set_ylim(-1, 14); ax.legend(frameon=False, loc="upper right", fontsize=6.8)
ax = axes[1]
for name, lab, col in variants:
    d = load(name)
    it = [x["iteration"] for x in d["history"]]
    f = [x["rmsForce"] / KCAL for x in d["history"]]
    ax.plot(it, f, "-", lw=0.9, color=col, label=lab)
ax.axhspan(4.0, 6.0, color="#e6e6e6", lw=0, zorder=0)
ax.text(99, -0.8, "grey band: paper plateau, 5 ± 1 kcal mol$^{-1}$ Å$^{-1}$", fontsize=6.8, color="#444444", ha="right")
ax.set_xlabel("Iteration"); ax.set_ylabel("Max. atomic RMS force (kcal mol$^{-1}$ Å$^{-1}$)")
ax.set_title("b  Force plateau (no stopping rule)"); ax.set_ylim(0, 16)
ax.legend(frameon=False, loc="upper right", fontsize=6.8)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(os.path.join(OUT, "Fig5_alad_amber_variants." + ext), dpi=300)
plt.close(fig)

# ---------- Figure 6: phi-psi maps with the final band (AMBER per atom aligned, OPLS)
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2))
for ax, ff, name, title in ((axes[0], "amber", "alad_amber_executable_aligned_s1", "a  AMBER, per atom, aligned"),
                            (axes[1], "opls", "alad_opls_s1", "b  OPLS-AA, dihedral RCS")):
    z = np.load(os.path.join(R, "phi_psi_scan_{}.npz".format(ff)))
    E = z["E"]; phi = z["phi"]; psi = z["psi"]
    cs = ax.contourf(phi, psi, np.minimum(E, 40) / KCAL, levels=np.arange(0, 10.5, 1.0), cmap="Blues_r", alpha=0.9)
    ax.contour(phi, psi, np.minimum(E, 40) / KCAL, levels=[2, 4, 6, 8], colors="#5a5a5a", linewidths=0.4)
    d = load(name)
    if ff == "amber":
        band = np.array(d["phiPsi"])
    else:
        band = np.array(d["finalImages"])
    ax.plot(band[:, 0], band[:, 1], "-o", ms=2.2, lw=1.2, color=ORANGE)
    ax.set_xlabel("φ (deg)"); ax.set_ylabel("ψ (deg)"); ax.set_title(title)
    ax.set_xlim(-180, 180); ax.set_ylim(-180, 180); ax.set_xticks(range(-180, 181, 90)); ax.set_yticks(range(-180, 181, 90))
    ax.set_aspect("equal")
cb = fig.colorbar(cs, ax=axes, shrink=0.85, pad=0.02)
cb.set_label("Energy rel. minimum (kcal mol$^{-1}$)")
for ext in ("png", "pdf"): fig.savefig(os.path.join(OUT, "Fig6_alad_phipsi_band." + ext), dpi=300, bbox_inches="tight")
plt.close(fig)
print("saved 4,5,6")
