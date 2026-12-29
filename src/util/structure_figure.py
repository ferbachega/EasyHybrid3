"""
Ball-and-stick figures of a region of a molecular system (white background), one panel per frame.

Pure numpy + matplotlib: no pDynamo, no GTK. Used by the automation API (render_structure), by the
GUI (Export image window, "Structure figure (flat)" style) and by the report scripts, so every
figure comes from the same code. The caller chooses the atoms to draw; the drawn set can add a
shell of neighbours around them.

The orientation can be the one of the 3D view: pass `view`, the 4x4 matrix model x view used by
the viewer (row-vector convention: eye = [x, y, z, 1] @ view). Without it, the figure is projected
onto the plane of largest spread.
"""
import numpy as np
import matplotlib.colors as mcolors
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from PIL import Image

COLORS = {"H": "#f2f2f2", "C": "#555555", "N": "#3b5bdb", "O": "#e03131", "Cl": "#2f9e44",
          "Br": "#a0522d", "S": "#f1c40f", "P": "#e8590c", "Fe": "#c0392b", "F": "#74c0fc"}
RADII = {"H": 0.32, "C": 0.77, "N": 0.75, "O": 0.73, "Cl": 0.99, "Br": 1.14, "S": 1.03, "P": 1.10,
         "F": 0.71, "Fe": 1.32}
DEFAULT_LABEL_SIZE = 7.0
BOND_COLOR = "0.35"
MONITOR_COLOR = "#f5c400"  # yellow, for the dashed monitored distances / angles / dihedrals
HYDROGEN_MODES = ("all", "polar", "none")  # polar: hydrogens bonded to N, O or S
REFERENCE_DPI = 150  # canvas sizes are in pixels at this resolution: exports scale from it
FRAME_TITLE_Y = 0.94  # figure coordinates: the frame labels sit at a fixed distance from the top


def _tone(color, fade):
    """ Mixes a colour with white by `fade` (0 = unchanged, 1 = white). """
    rgb = np.asarray(mcolors.to_rgb(color))
    return tuple(rgb * (1.0 - float(fade)) + float(fade))


def parse_indices(text):
    """ "0-10,15" -> [0, 1, ..., 10, 15] (0-based, sorted, no repeats). Empty text -> []. """
    out = set()
    for part in str(text or "").replace(" ", "").split(","):
        if not part:
            continue
        if "-" in part:
            lo, hi = part.split("-", 1)
            out.update(range(int(lo), int(hi) + 1))
        else:
            out.add(int(part))
    return sorted(out)


def parse_pairs(text):
    """ "4-16,6-14" -> [(4, 16), (6, 14)]. Empty text -> []. """
    pairs = []
    for part in str(text or "").replace(" ", "").split(","):
        if part:
            a, b = part.split("-")
            pairs.append((int(a), int(b)))
    return pairs


def measure(xyz, indices):
    """ Distance (2 atoms, A), angle (3 atoms, degrees at the middle atom) or dihedral (4 atoms,
        degrees, IUPAC sign). Returns (kind, value). """
    p = [np.asarray(xyz[i], dtype=float) for i in indices]
    if len(p) == 2:
        return "distance", float(np.linalg.norm(p[0] - p[1]))
    if len(p) == 3:
        v1, v2 = p[0] - p[1], p[2] - p[1]
        cos = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
        return "angle", float(np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))))
    if len(p) == 4:
        b0, b1, b2 = p[0] - p[1], p[2] - p[1], p[3] - p[2]
        b1n = b1 / np.linalg.norm(b1)
        v = b0 - np.dot(b0, b1n) * b1n
        w = b2 - np.dot(b2, b1n) * b1n
        x = np.dot(v, w)
        y = np.dot(np.cross(b1n, v), w)
        return "dihedral", float(np.degrees(np.arctan2(y, x)))
    raise ValueError("a monitored item has 2 (distance), 3 (angle) or 4 (dihedral) atoms")


def _bonded(sym_i, sym_j, xi, xj):
    cut = 1.25 * (RADII.get(sym_i, 0.9) + RADII.get(sym_j, 0.9))
    return np.linalg.norm(np.asarray(xi) - np.asarray(xj)) < cut


def drawn_atoms(base, symbols, region, shell=2.3):
    """ Sorted indices of the region plus the atoms within `shell` (A) of it, in the frame `base`. """
    drawn = set(int(i) for i in region)
    if shell and shell > 0:
        for a in list(drawn):
            for b in range(len(symbols)):
                if b not in drawn and np.linalg.norm(base[a] - base[b]) < float(shell):
                    drawn.add(b)
    return sorted(drawn)


def filter_hydrogens(drawn, symbols, base, mode="all"):
    """ Keeps the drawn atoms, minus the hydrogens according to `mode`:
        "all" keeps every hydrogen, "polar" keeps only those bonded to N, O or S, "none" drops them all.
    """
    if mode not in HYDROGEN_MODES:
        raise ValueError("hydrogens must be one of {}".format(", ".join(HYDROGEN_MODES)))
    if mode == "all":
        return list(drawn)
    kept = []
    for g in drawn:
        if symbols[g] != "H":
            kept.append(g)
        elif mode == "polar":
            near = np.nonzero(np.linalg.norm(base - base[g], axis=1) < 1.25)[0]
            if any(symbols[j] in ("N", "O", "S") for j in near if j != g):
                kept.append(g)
    return kept


def _projection(base, drawn, view):
    """ Returns project(xyz) -> (x, y, depth) in the figure plane. """
    if view is not None:
        M = np.asarray(view, dtype=float)
        linear, offset = M[:3, :3], M[3, :3]

        def project(xyz):
            eye = np.asarray(xyz, dtype=float) @ linear + offset
            return eye[:, 0], eye[:, 1], eye[:, 2]
        return project

    plane = base[drawn]
    center = plane.mean(axis=0)
    _, _, vt = np.linalg.svd(plane - center, full_matrices=False)

    def project(xyz):
        c = np.asarray(xyz, dtype=float) - center
        xy = c @ vt[:2].T
        return xy[:, 0], xy[:, 1], c @ vt[2]
    return project


def _figure(symbols, labels, frames, region, marked=(), pairs=(), shell=2.3, title=None,
            show_labels=True, label_size=DEFAULT_LABEL_SIZE, dpi=150, view=None, hydrogens="all",
            monitored=(), monitor_color=MONITOR_COLOR, atom_scale=1.0, hydrogen_scale=1.0,
            label_atoms=None, atom_colors=None, distance_size=7.5,
            split_bonds=False, depth_fade=False, halo=False, shadow=False, canvas=None):
    """ Builds the Figure (no pyplot: the GUI's own matplotlib backend is not touched).
        label_atoms: None labels the atoms as usual; a collection labels only those atoms.
        Returns (figure, drawn atom indices). """
    if not frames:
        raise ValueError("render: no frames")
    base = np.asarray(frames[0][1], dtype=float)
    drawn = filter_hydrogens(drawn_atoms(base, symbols, region, shell), symbols, base, hydrogens)
    if not drawn:
        raise ValueError("No atoms left to draw (check the hydrogen option).")
    project = _projection(base, drawn, view)
    marked = set(int(i) for i in marked)
    listed = None if label_atoms is None else set(int(i) for i in label_atoms)

    if canvas is None:
        size = (4.6 * len(frames), 4.6)
    else:
        # the figure has the canvas' proportions: one canvas width per frame, the canvas height
        size = (canvas[0] * len(frames) / REFERENCE_DPI, canvas[1] / REFERENCE_DPI)
    fig = Figure(figsize=size, dpi=dpi, facecolor="white")
    FigureCanvasAgg(fig)
    axes = fig.subplots(1, len(frames), squeeze=False)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.04, top=0.86, wspace=0.05)
    for ax, (name, coords) in zip(axes[0], frames):
        xyz = np.asarray(coords, dtype=float)
        x, y, depth = project(xyz[drawn])
        xy = np.column_stack([x, y])
        # nearer atoms (larger depth in the eye frame) are drawn on top
        rank = np.empty(len(drawn))
        rank[np.argsort(depth)] = np.linspace(0.0, 1.0, len(drawn))
        idx = {g: k for k, g in enumerate(drawn)}
        bonds = [(idx[i], idx[j]) for i in drawn for j in drawn
                 if i < j and _bonded(symbols[i], symbols[j], xyz[i], xyz[j])]
        # depth cue: the farther an atom is (rank near 0), the more its colours are mixed with white
        fade = 0.3 * (1.0 - rank) if depth_fade else np.zeros(len(drawn))
        for i, j in bonds:
            a_xy, b_xy = xy[i], xy[j]
            if split_bonds:
                # each half belongs to its own atom: it is hidden by nearer atoms and covers farther ones
                mid = (a_xy + b_xy) / 2
                for p_xy, q_xy, k in ((a_xy, mid, i), (b_xy, mid, j)):
                    ax.plot([p_xy[0], q_xy[0]], [p_xy[1], q_xy[1]], color=_tone(BOND_COLOR, fade[k]),
                            lw=2.2, solid_capstyle="butt", zorder=2 + rank[k] - 0.01)
            else:
                ax.plot([a_xy[0], b_xy[0]], [a_xy[1], b_xy[1]], color=_tone(BOND_COLOR, (fade[i] + fade[j]) / 2),
                        lw=2.2, zorder=1 + 0.9 * (rank[i] + rank[j]) / 2)
        for k, g in enumerate(drawn):
            sym = symbols[g]
            scale = atom_scale * (hydrogen_scale if sym == "H" else 1.0)
            r = (0.22 + 0.06 * RADII.get(sym, 0.9)) * scale
            if shadow:
                # soft shadow, offset to the lower right, under the atom and its halo
                ax.add_patch(Circle(xy[k] + 0.3 * r * np.array([1.0, -1.0]), r, color="0.0", alpha=0.18,
                                    ec="none", zorder=2 + rank[k] - 0.03))
            if halo:
                # white ring around the atom: separates it from what lies behind it
                ax.add_patch(Circle(xy[k], r * 1.15, color="white", ec="none", zorder=2 + rank[k] - 0.02))
            color = atom_colors[g] if atom_colors is not None and atom_colors[g] else COLORS.get(sym, "0.8")
            ax.add_patch(Circle(xy[k], r, color=_tone(color, fade[k]), ec="0.2", lw=.8,
                                zorder=2 + rank[k]))
            if not show_labels:
                continue
            if listed is not None:
                wanted = g in listed
            else:
                wanted = sym != "H" or g in marked
            if wanted:
                ax.text(xy[k, 0], xy[k, 1], labels[g], ha="center", va="center",
                        fontsize=float(label_size),
                        color="white" if sym in ("C", "N", "O", "Fe", "Br") else "black",
                        zorder=2.5 + rank[k])
        for item in monitored:
            item = [int(i) for i in item]
            mx, my, _ = project(xyz[item])
            ax.plot(mx, my, linestyle=(0, (3, 3)), color=monitor_color, lw=2.2, zorder=1.95)
            kind, value = measure(xyz, item)
            if kind == "distance":
                text, tx, ty = "%.2f Å" % value, (mx[0] + mx[1]) / 2, (my[0] + my[1]) / 2
            elif kind == "angle":
                text, tx, ty = "%.1f°" % value, mx[1], my[1]
            else:
                text, tx, ty = "%.1f°" % value, (mx[1] + mx[2]) / 2, (my[1] + my[2]) / 2
            ax.text(tx, ty, text, fontsize=float(distance_size), ha="center", va="center", zorder=5,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
        text = "\n".join("d(%s(%d)-%s(%d)) = %.2f Å" % (labels[a], a, labels[b], b,
                                                         np.linalg.norm(xyz[a] - xyz[b]))
                         for a, b in pairs)
        ax.text(0.02, 0.02, text, transform=ax.transAxes, fontsize=float(distance_size), va="bottom")
        ax.set_aspect("equal")
        ax.axis("off")
        ax.autoscale_view()
    # frame labels at a fixed distance from the top of the figure, centred over each panel
    fig.canvas.draw()
    for ax, (name, _) in zip(axes[0], frames):
        box = ax.get_position()
        fig.text((box.x0 + box.x1) / 2, FRAME_TITLE_Y, name, ha="center", va="top", fontsize=10)
    if title:
        fig.suptitle(str(title), fontsize=11, y=0.99, va="top")
    return fig, drawn


def render(symbols, labels, frames, region, marked=(), pairs=(), shell=2.3, title=None, path=None,
           dpi=150, show_labels=True, label_size=DEFAULT_LABEL_SIZE, view=None, hydrogens="all",
           monitored=(), monitor_color=MONITOR_COLOR, atom_scale=1.0, hydrogen_scale=1.0,
           label_atoms=None, atom_colors=None, distance_size=7.5,
           split_bonds=False, depth_fade=False, halo=False, shadow=False, canvas=None):
    """ Draws the region as ball-and-stick, one panel per frame, and saves a PNG at `path`.

    symbols, labels: element symbol and label of every atom of the system.
    frames: list of (panel title, coordinates array (natoms, 3)); the first one fixes the projection,
            so every panel uses the same view.
    region: 0-based atom indices to draw; shell adds the neighbours within this distance (A).
    marked: atoms whose label is shown even when they are hydrogens (e.g. the QC atoms).
    pairs: (a, b) atom pairs whose distances are written in each panel.
    show_labels, label_size: atom labels on/off and their font size; label_atoms: only these atoms.
    view: 4x4 model x view matrix of the 3D viewer (its orientation); None = plane of largest spread.
    hydrogens: "all", "polar" (bonded to N, O, S) or "none".
    monitored: lists of 2 (distance), 3 (angle) or 4 (dihedral) atoms, drawn dashed in monitor_color.
    atom_scale, hydrogen_scale: radius multipliers for all atoms and for the hydrogens.
    atom_colors: one colour per atom (any matplotlib colour), or None for the element palette.
    distance_size: font size of the distance texts.
    Returns the list of drawn atom indices.
    """
    fig, drawn = _figure(symbols, labels, frames, region, marked, pairs, shell, title,
                         show_labels, label_size, dpi, view, hydrogens, monitored, monitor_color,
                         atom_scale, hydrogen_scale, label_atoms, atom_colors, distance_size,
                         split_bonds, depth_fade, halo, shadow, canvas)
    if path:
        fig.savefig(path, bbox_inches="tight", dpi=int(dpi), facecolor="white")
    return drawn


def render_image(symbols, labels, frames, region, marked=(), pairs=(), shell=2.3, title=None,
                 dpi=150, show_labels=True, label_size=DEFAULT_LABEL_SIZE, view=None, hydrogens="all",
                 monitored=(), monitor_color=MONITOR_COLOR, atom_scale=1.0, hydrogen_scale=1.0,
                 label_atoms=None, atom_colors=None, distance_size=7.5,
                 split_bonds=False, depth_fade=False, halo=False, shadow=False, canvas=None):
    """ Same figure as render(), returned as an RGB PIL image (for previews and exports). """
    fig, drawn = _figure(symbols, labels, frames, region, marked, pairs, shell, title,
                         show_labels, label_size, dpi, view, hydrogens, monitored, monitor_color,
                         atom_scale, hydrogen_scale, label_atoms, atom_colors, distance_size,
                         split_bonds, depth_fade, halo, shadow, canvas)
    fig.canvas.draw()
    rgba = np.asarray(fig.canvas.buffer_rgba())
    return Image.fromarray(rgba[..., :3].copy()), drawn
