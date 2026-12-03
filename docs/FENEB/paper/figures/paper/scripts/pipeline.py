import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
OUT = "/home/fernando/programs/EasyHybrid3_dev/docs/FENEB/paper/figures/paper/Fig0_pipeline"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
BLUE, ORANGE, GREY, TEXT = "#257de0", "#f47230", "#6b6b6b", "#191919"
fig, ax = plt.subplots(figsize=(7.2, 6.0)); ax.set_xlim(0, 100); ax.set_ylim(0, 90); ax.axis("off")

def box(x, y, w, h, title, body, edge=GREY):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.0", lw=1.0, ec=edge, fc="white"))
    ax.text(x + w / 2, y + h - 1.8, title, ha="center", va="top", fontsize=7.6, weight="bold", color=TEXT)
    ax.text(x + w / 2, y + h - 5.6, body, ha="center", va="top", fontsize=6.3, color=TEXT, linespacing=1.3)

def arrow(p, q, color=GREY, rad=0.0, style="-|>"):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=8, lw=0.9, color=color,
                                 connectionstyle="arc3,rad={}".format(rad)))

# A: preparation
ax.text(0.5, 88.5, "A  Preparation", fontsize=8.2, weight="bold", color=TEXT, va="top")
box(0.5, 72, 23, 13, "End states", "reactant and product\nstructures; system with\nQC/MM or MM model")
box(26.5, 72, 23, 13, "Reaction coordinates", "Cartesian tethers,\ndihedrals or distances;\nforce constant k")
box(52.5, 72, 23, 13, "Initial band", "N images by linear\ninterpolation in the RCS;\noptional alignment")
box(78.5, 72, 21, 13, "Settings", "optimizer, tangent,\nprojection, tolerance,\nprocesses, seed")
for x0 in (23.8, 49.8, 75.8):
    arrow((x0, 78.5), (x0 + 2.4, 78.5))

# B: iteration loop
ax.text(0.5, 69.6, "B  Iteration (repeated; images sampled in parallel, one process per image)",
        fontsize=8.2, weight="bold", color=TEXT, va="top")
ax.add_patch(FancyBboxPatch((0, 22.5), 100, 43.5, boxstyle="round,pad=0.3,rounding_size=1.5", lw=0.8, ec=BLUE,
                            fc="none", ls="--"))
box(1.5, 49, 22, 14, "1  Restrained MD", "each image held at its\ntarget z_i: Langevin,\nequilibration + production", BLUE)
box(26.5, 49, 22, 14, "2  Mean force", "⟨∂E/∂z⟩ averaged\nover the production\nframes of each image", BLUE)
box(51.5, 49, 22, 14, "3  Band forces", "tangent (central,\nbisector, improved);\nperpendicular component", BLUE)
box(76.5, 49, 22.5, 14, "4  Step", "FIRE (time step, maximum\nstep, reset on negative\npower) or paper rule", BLUE)
for x0 in (23.8, 48.8, 73.8):
    arrow((x0, 56), (x0 + 2.4, 56), BLUE)
box(26.5, 27, 35, 15, "5  Redistribute or couple", "redistribute: perpendicular step,\nthen re-spacing (paper scheme)\ncoupled: springs (Henkelman–Jónsson)", BLUE)
box(64.5, 27, 34.5, 15, "6  Checkpoint and convergence", "feneb.restart and history file;\naveraged force over W iterations\nagainst tolerance; displacement test", BLUE)
arrow((87.75, 48.6), (80.5, 42.6), BLUE)
arrow((64.3, 34.5), (61.9, 34.5), BLUE)
arrow((44, 48.6), (44, 42.6), BLUE)
# loop back: checkpoint -> MD (new band)
arrow((64.5, 30), (13, 48.6), BLUE, rad=0.22)
ax.text(31, 25.2, "not converged: next iteration", fontsize=6.4, color=BLUE, ha="center")
# converged exit
arrow((82, 27), (82, 16.5), ORANGE)
ax.text(83, 22, "converged, or\nmaximum iterations", fontsize=6.2, color=ORANGE, va="center")

# C: analysis
ax.text(0.5, 19.5, "C  Analysis (free energy and its uncertainty)", fontsize=8.2, weight="bold", color=TEXT, va="top")
box(0.5, 2, 31, 14, "7  Averaged profile", "average the profiles of the\nlast W iterations; free energy by\ntrapezoidal integration of ⟨∂E/∂s⟩", ORANGE)
box(34.5, 2, 31, 14, "8  Statistics", "autocorrelation time (Sokal)\nand block bootstrap; drift test\nbetween halves of the window", ORANGE)
box(68.5, 2, 31, 14, "9  Analysis window", "EasyHybrid: convergence,\nprofile, windows, select and\nimport images as objects", ORANGE)
arrow((31.8, 9), (34.2, 9), ORANGE); arrow((65.8, 9), (68.2, 9), ORANGE)

fig.savefig(OUT + ".png", dpi=300, bbox_inches="tight")
fig.savefig(OUT + ".pdf", bbox_inches="tight")
print("saved")
