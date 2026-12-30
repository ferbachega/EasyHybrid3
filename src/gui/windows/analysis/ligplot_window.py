"""
ligplot_window
==============

Analysis > Ligand Interactions... (2026-11-27): a LigPlot-style view of a ligand in a complex.

The 2D schematic (ligand atoms, the residues they touch, hydrogen bonds with their distances,
salt bridges, pi stacking and hydrophobic contacts) is drawn on the left, and the text report of
the findings on the right. The report can be saved as .txt, copied, and the drawing exported as
PNG or SVG. The chemistry is in util/interactions.py (no GUI there).
"""

import math

import numpy as np
import os
import traceback

import cairo

import gi
gi.require_version("Gtk", "3.0")
gi.require_version("Gdk", "3.0")
from gi.repository import Gtk, Gdk
from util.window_parent import make_independent

from util import interactions as IX
from gui.widgets.custom_widgets import SystemComboBox, CoordinatesComboBox

ELEMENT_COLORS = {"C": (0.55, 0.55, 0.55), "N": (0.2, 0.35, 0.9), "O": (0.9, 0.15, 0.15),
                  "S": (0.9, 0.75, 0.1), "P": (0.95, 0.5, 0.1), "H": (0.95, 0.95, 0.95),
                  "F": (0.3, 0.8, 0.3), "CL": (0.2, 0.75, 0.2), "BR": (0.6, 0.3, 0.1), "I": (0.5, 0.1, 0.6)}
EDGE_STYLE = {
    "hbond": {"color": (0.0, 0.55, 0.2), "dash": [6, 4], "width": 1.8, "label": "H-bond"},
    "salt_bridge": {"color": (0.75, 0.2, 0.6), "dash": [2, 3], "width": 2.2, "label": "salt bridge"},
    "pi_stacking": {"color": (0.9, 0.5, 0.0), "dash": None, "width": 2.4, "label": "pi stacking"},
    "hydrophobic": {"color": (0.85, 0.25, 0.25), "dash": None, "width": 1.2, "label": "hydrophobic"},
    "hbond_extended": {"color": (0.0, 0.6, 0.6), "dash": [2, 3, 6, 3], "width": 1.6, "label": "extended H-bond"},
    "polar": {"color": (0.35, 0.45, 0.6), "dash": [1, 3], "width": 1.2, "label": "polar contact"},
    "custom": {"color": (0.55, 0.35, 0.1), "dash": [8, 3, 2, 3], "width": 1.6, "label": "custom criterion"},
    "reactive": {"color": (0.85, 0.35, 0.0), "dash": [10, 4], "width": 2.2, "label": "reactive"},
}

# . families of interactions in the Setup list (key, name, what it means)
FAMILY_ROWS = [("hbond", "Hydrogen bond", "N/O donor and acceptor, D-H...A angle"),
               ("salt_bridge", "Salt bridge", "opposite charges within the salt distance"),
               ("pi_stacking", "Pi stacking", "aromatic ring centroids"),
               ("hydrophobic", "Hydrophobic", "apolar carbon or halogen contacts"),
               ("polar", "Polar contact", "N/O/S pairs that are not H-bonds"),
               ("reactive", "Reactive contact", "close approach where a bond forms, breaks or changes order")]


# . residue circles: pastel colour by physicochemical class (see util.interactions.RESIDUE_CLASSES)
RESIDUE_PALETTE = {"hydrophobic": (0.97, 0.88, 0.62), "polar": (0.75, 0.90, 0.78),
                   "positive": (0.73, 0.84, 0.95), "negative": (0.96, 0.75, 0.73),
                   "special": (0.86, 0.82, 0.93), None: (0.90, 0.90, 0.90)}
PALETTE_LEGEND = [("hydrophobic", "hydrophobic AVLIMFWP"), ("polar", "polar STNQYC"),
                  ("positive", "positive KRH"), ("negative", "negative DE"), ("special", "Gly")]


# . interactions without direction (hydrophobic) are drawn as crowns around the residue and the ligand
#   atoms, as LigPlot does, instead of a line between them
CROWN_TYPES = {"hydrophobic"}
# . "crown" (LigPlot style) or "line" (the earlier representation, kept behind the scenes)
NON_DIRECTIONAL_STYLE = "crown"


# . several contacts of one ligand atom with one residue are drawn as a fan: each curve is FAN_GAP px
#   from the next, and the labels are spread along the fan
FAN_GAP = 14.0


def fan_slots(edges, hidden=()):
    """{edge index: (slot, count)} for the edges that share the ligand atom (or the ring) and the residue."""
    groups = {}
    for idx, e in enumerate(edges):
        if e["type"] in hidden or e["type"] not in EDGE_STYLE or e["type"] in CROWN_TYPES:
            continue
        key = (e["type"], e.get("atom"), tuple(e.get("ligand_index", [])) if e.get("atom") is None else None,
               e["residue"])
        groups.setdefault(key, []).append(idx)
    slots = {}
    for members in groups.values():
        for k, idx in enumerate(members):
            slots[idx] = (k, len(members))
    return slots


def draw_schematic(cr, sch, width, height, title="", hidden=(), residue_xy=None, atom_xy=None, atom_colors=None,
                   zoom=1.0, pan=(0.0, 0.0)):
    """Draws the schematic on a cairo context of width x height pixels (also used for the export).

    hidden: interaction types not drawn. residue_xy: {residue key: (x, y)} and atom_xy: {ligand atom
    index: (x, y)}: layout positions that replace the ones of the schematic (what the user moved).
    atom_colors: {ligand atom index: (r, g, b)} in 0-1, the colours of the atoms in the object.
    zoom: factor on the drawing scale (the user's zoom buttons). pan: (dx, dy) pixels of the view, moved
    with the middle mouse button.
    Returns the geometry in pixels, used to pick: {"cx", "cy", "scale", "residues": {key: (x, y)},
    "atoms": {index: (x, y)}, "segments": [(edge, x1, y1, x2, y2)]}.
    """
    cr.set_source_rgb(1, 1, 1)
    cr.paint()
    # . the residue ring and the box around it fill the drawing at zoom 1; moving things does not rescale
    extent = sch.get("ring", 2.2) + 0.55
    scale = zoom * 0.9 * min(width, height) / (2 * extent)
    cx, cy = width / 2.0 + pan[0], height / 2.0 + 10 + pan[1]

    def to_px(xy):
        return cx + scale * xy[0], cy - scale * xy[1]

    cr.select_font_face("Sans", cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)
    if title:
        cr.set_source_rgb(0.1, 0.1, 0.1)
        cr.set_font_size(15)
        cr.move_to(14, 24)
        cr.show_text(title)

    atoms = {a["index"]: a for a in sch["ligand_atoms"]}
    moved_atoms = atom_xy or {}
    aplace = {k: moved_atoms.get(k, a["xy"]) for k, a in atoms.items()}
    # . ligand bonds first, under everything: one line per bond order, the extra lines of a double
    #   or triple bond on the side of the ligand (inside the ring, for a ring bond)
    cr.set_source_rgb(0.35, 0.35, 0.35)
    cr.set_line_width(2.0)
    centre_px = np.mean([to_px(aplace[a]) for a in aplace], axis=0) if aplace else (cx, cy)
    orders = {(a, b): o for a, b, o in sch.get("orders", [])}
    # . stereo bonds (wedge: toward the viewer, hashed: away) are drawn as wedges, not as lines
    wedge_of = {}
    for c, n, sign in sch.get("wedges", []):
        wedge_of[(c, n)] = sign
        wedge_of[(n, c)] = sign
    for a, b in sch["bonds"]:
        if (a, b) in wedge_of:
            continue
        if a in aplace and b in aplace:
            x1, y1 = to_px(aplace[a])
            x2, y2 = to_px(aplace[b])
            order = orders.get((a, b), 1)
            length = math.hypot(x2 - x1, y2 - y1) or 1.0
            nx_, ny_ = -(y2 - y1) / length, (x2 - x1) / length
            if np.dot([nx_, ny_], [centre_px[0] - (x1 + x2) / 2, centre_px[1] - (y1 + y2) / 2]) < 0:
                nx_, ny_ = -nx_, -ny_
            offsets = {1: [0.0], 2: [-2.5, 2.5], 3: [-3.5, 0.0, 3.5]}.get(order, [0.0])
            for off in offsets:
                ox, oy = nx_ * off, ny_ * off
                cr.move_to(x1 + ox, y1 + oy)
                cr.line_to(x2 + ox, y2 + oy)
            cr.stroke()
    # . wedges: a solid wedge from the stereocentre toward the viewer, hashes away from it
    for c, n, sign in sch.get("wedges", []):
        if c not in aplace or n not in aplace:
            continue
        x1, y1 = to_px(aplace[c])
        x2, y2 = to_px(aplace[n])
        length = math.hypot(x2 - x1, y2 - y1) or 1.0
        px_, py_ = -(y2 - y1) / length, (x2 - x1) / length
        cr.set_source_rgb(0.2, 0.2, 0.2)
        if sign > 0:
            cr.move_to(x1, y1)
            cr.line_to(x2 + px_ * 4, y2 + py_ * 4)
            cr.line_to(x2 - px_ * 4, y2 - py_ * 4)
            cr.close_path()
            cr.fill()
        else:
            cr.set_line_width(1.4)
            for t in range(1, 6):
                f = t / 6.0
                hx, hy = x1 + (x2 - x1) * f, y1 + (y2 - y1) * f
                half = 4 * f
                cr.move_to(hx + px_ * half, hy + py_ * half)
                cr.line_to(hx - px_ * half, hy - py_ * half)
            cr.stroke()
    # . aromatic rings: a circle inside, as in a chemical drawing
    for ring in sch.get("rings", []):
        if not ring.get("aromatic"):
            continue
        pts = [to_px(aplace[a]) for a in ring["atoms"] if a in aplace]
        if len(pts) < 5:
            continue
        mx, my = np.mean(pts, axis=0)
        radius = 0.6 * np.mean([math.hypot(px - mx, py - my) for px, py in pts])
        cr.set_source_rgb(0.35, 0.35, 0.35)
        cr.set_line_width(1.2)
        cr.new_path()
        cr.arc(mx, my, radius, 0, 2 * math.pi)
        cr.stroke()

    moved = residue_xy or {}
    residues = {r["key"]: r for r in sch["residues"]}
    place = {k: moved.get(k, r["xy"]) for k, r in residues.items()}
    geometry = {"cx": cx, "cy": cy, "scale": scale,
                "residues": {k: to_px(xy) for k, xy in place.items()},
                "atoms": {k: to_px(xy) for k, xy in aplace.items()}, "segments": []}
    crowns = []                                   # (edge, x1, y1, x2, y2) drawn as crowns
    slots = fan_slots(sch["edges"], hidden)
    # . interactions with direction: lines from the ligand atom (or ring centre) to the residue
    for idx, e in enumerate(sch["edges"]):
        if e["type"] in hidden or e["type"] not in EDGE_STYLE:
            continue
        style = dict(EDGE_STYLE[e["type"]])
        freq = e.get("frequency")
        alpha = 1.0
        if freq is not None:                       # . trajectory: thicker and darker when frequent
            style["width"] = 1.0 + 3.5 * freq
            alpha = 0.3 + 0.7 * freq
        if e["type"] == "pi_stacking" and e.get("ligand_index"):
            ring = [aplace[a] for a in e["ligand_index"] if a in aplace]
            centre = np.mean(ring, axis=0) if ring else e["xy"]
            x1, y1 = to_px(centre)
        elif e["type"] == "pi_stacking":
            x1, y1 = to_px(e["xy"])
        else:
            x1, y1 = to_px(aplace[e["atom"]]) if e["atom"] in aplace else (cx, cy)
        if e["residue"] not in place:
            continue
        x2, y2 = geometry["residues"][e["residue"]]
        geometry["segments"].append((e, x1, y1, x2, y2))
        if e["type"] in CROWN_TYPES and NON_DIRECTIONAL_STYLE == "crown":
            crowns.append((e, x1, y1, x2, y2, alpha, style))
            continue
        cr.set_source_rgba(*style["color"], alpha)
        cr.set_line_width(style["width"])
        if style["dash"]:
            cr.set_dash(style["dash"])
        slot, count = slots.get(idx, (0, 1))
        if count > 1 and e["type"] != "hydrophobic":
            # . a fan: the curves bow to one side or the other, the label sits on its own curve
            mx, my = (x1 + x2) / 2, (y1 + y2) / 2
            length = math.hypot(x2 - x1, y2 - y1) or 1.0
            nx_, ny_ = -(y2 - y1) / length, (x2 - x1) / length
            off = (slot - (count - 1) / 2.0) * FAN_GAP
            cxp, cyp = mx + nx_ * 2 * off, my + ny_ * 2 * off
            cr.move_to(x1, y1)
            cr.curve_to(x1 + 2 / 3.0 * (cxp - x1), y1 + 2 / 3.0 * (cyp - y1),
                        x2 + 2 / 3.0 * (cxp - x2), y2 + 2 / 3.0 * (cyp - y2), x2, y2)
            cr.stroke()
            cr.set_dash([])
            if e["type"] in ("hbond", "salt_bridge", "hbond_extended", "polar", "custom", "reactive") or freq is not None:
                t = 0.5 + (slot - (count - 1) / 2.0) * 0.22
                lx = (1 - t) ** 2 * x1 + 2 * (1 - t) * t * cxp + t * t * x2
                ly = (1 - t) ** 2 * y1 + 2 * (1 - t) * t * cyp + t * t * y2
                name = (e.get("receptor_names") or [""])[0]
                value = "{:.0f} %".format(100 * freq) if freq is not None else "{:.2f}".format(e["distance"])
                cr.set_source_rgb(*style["color"])
                cr.set_font_size(10)
                cr.move_to(lx + 4, ly - 4)
                cr.show_text("{} {}".format(name, value).strip())
            continue
        if e["type"] == "hydrophobic":
            # . the line representation: an arc, so several contacts to one atom do not overlap
            mx, my = (x1 + x2) / 2, (y1 + y2) / 2
            nx_, ny_ = -(y2 - y1), (x2 - x1)
            norm = math.hypot(nx_, ny_) or 1.0
            k = 0.18 * math.hypot(x2 - x1, y2 - y1)
            cr.move_to(x1, y1)
            cr.curve_to(x1 + (mx - x1) * 0.5 + nx_ / norm * k, y1 + (my - y1) * 0.5 + ny_ / norm * k,
                        x2 - (x2 - mx) * 0.5 + nx_ / norm * k, y2 - (y2 - my) * 0.5 + ny_ / norm * k, x2, y2)
        else:
            cr.move_to(x1, y1)
            cr.line_to(x2, y2)
        cr.stroke()
        cr.set_dash([])
        if e["type"] in ("hbond", "salt_bridge", "hbond_extended", "polar", "custom", "reactive") or freq is not None:
            cr.set_source_rgb(*style["color"])
            cr.set_font_size(10)
            cr.move_to((x1 + x2) / 2 + 4, (y1 + y2) / 2 - 4)
            cr.show_text("{:.0f} %".format(100 * freq) if freq is not None else "{:.2f}".format(e["distance"]))

    # . residues: a pastel disc by class, the code on the first line and the number below, both centred
    for key, r in residues.items():
        x, y = geometry["residues"][key]
        colour = RESIDUE_PALETTE.get(r.get("class"), RESIDUE_PALETTE[None])
        cr.set_source_rgb(*colour)
        cr.new_path()              # . a clean path: no leftover shape from the previous disc or text
        cr.arc(x, y, 22, 0, 2 * math.pi)
        cr.fill_preserve()
        cr.set_source_rgb(0.1, 0.1, 0.1)
        cr.set_line_width(1.4)
        cr.stroke()
        code = (r.get("name") or key.split()[0])[:3]          # three-letter code, as in the object
        number = r.get("number", "")
        cr.select_font_face("Sans", cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_BOLD)
        cr.set_source_rgb(0.1, 0.1, 0.1)
        cr.set_font_size(12)
        ext = cr.text_extents(code)
        cr.move_to(x - ext.width / 2 - ext.x_bearing, y - 1)
        cr.show_text(code)
        cr.select_font_face("Sans", cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)
        cr.set_font_size(10)
        ext2 = cr.text_extents(number)
        cr.move_to(x - ext2.width / 2 - ext2.x_bearing, y + 12)
        cr.show_text(number)

    # . crowns: an arc around each residue and around each ligand atom, facing the other end
    if crowns:
        draw_crowns(cr, crowns, geometry)

    # . ligand atoms
    colours = atom_colors or {}
    for a in sch["ligand_atoms"]:
        x, y = geometry["atoms"][a["index"]]
        cr.set_source_rgb(*colours.get(a["index"], (1, 1, 1)))
        cr.new_path()
        cr.arc(x, y, 10, 0, 2 * math.pi)
        cr.fill_preserve()
        cr.set_source_rgb(0.25, 0.25, 0.25)
        cr.set_line_width(1.0)
        cr.stroke()
        cr.set_source_rgb(0.1, 0.1, 0.1)
        cr.set_font_size(11)
        cr.move_to(x + 13, y + 4)
        cr.show_text(a["name"])
        label = sch.get("labels", {}).get(a["index"])
        if label:                                          # the chemical label on the atom: OH, NH2, Cl
            cr.select_font_face("Sans", cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_BOLD)
            cr.set_font_size(9)
            ext = cr.text_extents(label)
            cr.move_to(x - ext.width / 2 - ext.x_bearing, y + ext.height / 2)
            cr.show_text(label)
            cr.select_font_face("Sans", cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)

    # . legend of the residue colours
    cr.set_font_size(10)
    ly = height - 14 - 15 * len(PALETTE_LEGEND)
    for klass, text in PALETTE_LEGEND:
        cr.set_source_rgb(*RESIDUE_PALETTE[klass])
        cr.rectangle(12, ly - 9, 12, 11)
        cr.fill()
        cr.set_source_rgb(0.2, 0.2, 0.2)
        cr.move_to(30, ly)
        cr.show_text(text)
        ly += 15
    return geometry


def draw_crowns(cr, crowns, geometry):
    """LigPlot-style crowns: for the non-directional contacts, an arc of the residue circle facing the
    ligand atoms in contact, and an arc around each ligand atom facing the residues it touches. The
    arc of a residue grows with the number of its contacts."""
    by_residue, by_atom = {}, {}
    for e, x1, y1, x2, y2, alpha, style in crowns:
        by_residue.setdefault(e["residue"], []).append((x1, y1, alpha, style))
        by_atom.setdefault(e["atom"], []).append((x2, y2, alpha, style))
    for key, items in by_residue.items():
        x, y = geometry["residues"][key]
        mx = sum(p[0] for p in items) / len(items)
        my = sum(p[1] for p in items) / len(items)
        angle = math.atan2(my - y, mx - x)
        half = min(1.1, 0.3 + 0.12 * len(items))
        style = items[0][3]
        cr.set_source_rgba(*style["color"], max(p[2] for p in items))
        cr.set_line_width(2.2)
        cr.new_path()
        cr.arc(x, y, 27, angle - half, angle + half)
        cr.stroke()
    for atom, items in by_atom.items():
        if atom is None:
            continue
        ax, ay = geometry["atoms"].get(atom, (None, None))
        if ax is None:
            continue
        for rx, ry, alpha, style in items:
            angle = math.atan2(ry - ay, rx - ax)
            cr.set_source_rgba(*style["color"], alpha)
            cr.set_line_width(2.0)
            cr.new_path()
            cr.arc(ax, ay, 15, angle - 0.45, angle + 0.45)     # 5 px outside the atom disc (radius 10)
            cr.stroke()


def draw_timeline(cr, traj, rows, width, height, title="", options=None, lower="distance", window=10,
                  clusters=None, extra=None):
    """Interaction timeline.

    Top: a raster, one row per interaction (or residue), a mark on each frame where it exists, and
    optionally a strip with the cluster of each frame. Below: the lower panel, either the distance of
    each row along the frames ("distance", with the cut-off of its criterion as a dashed line) or the
    fraction of the last `window` frames where the row exists ("window"). Then one panel per extra
    series ({label, frames, values}) such as the distance of a pair or the ligand RMSD.

    Returns the geometry used (to map a click back to a frame and a row).
    """
    cr.set_source_rgb(1, 1, 1)
    cr.paint()
    cr.select_font_face("Sans", cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)
    if title:
        cr.set_source_rgb(0.1, 0.1, 0.1)
        cr.set_font_size(15)
        cr.move_to(14, 24)
        cr.show_text(title)
    if not rows:
        cr.set_source_rgb(0.4, 0.4, 0.4)
        cr.set_font_size(13)
        cr.move_to(20, 60)
        cr.show_text("No interaction shown: tick some in the list.")
        return None
    frames = traj["frames"]
    f0, f1 = frames[0], frames[-1]
    step = frames[1] - frames[0] if len(frames) > 1 else 1
    pos_of = {f: k for k, f in enumerate(frames)}
    left, right = 230, width - 24
    top = 46
    strip = 12 if clusters else 0
    plot_w = max(1.0, right - left)
    bottom_margin = 46
    available = height - top - strip - bottom_margin
    raster_top = top + strip
    raster_h = min(available * 0.45, 20 * len(rows) + 6)
    row_h = raster_h / len(rows)
    lower_top = raster_top + raster_h + 34
    extra = list(extra or [])
    lower_h = max(90.0, height - lower_top - bottom_margin - len(extra) * (EXTRA_PANEL + 14))

    def x_of(frame):
        return left + (frame - f0) / float(f1 - f0 or 1) * plot_w

    cr.set_font_size(11)
    if clusters:
        for k, frame in enumerate(frames):
            label = clusters["labels"][k]
            cr.set_source_rgb(*CLUSTER_COLORS[label % len(CLUSTER_COLORS)])
            mark = max(1.5, plot_w / max(1, len(frames)))
            cr.rectangle(x_of(frame) - mark / 2, top + 1, mark, strip - 2)
            cr.fill()
        cr.set_source_rgb(0.15, 0.15, 0.15)
        cr.set_font_size(10)
        cr.move_to(8, top + 9)
        cr.show_text("cluster")

    for k, r in enumerate(rows):
        y = raster_top + k * row_h
        if k % 2 == 0:
            cr.set_source_rgb(0.95, 0.95, 0.95)
            cr.rectangle(left - 4, y, plot_w + 8, row_h)
            cr.fill()
        style = EDGE_STYLE.get(r["type"], {"color": (0.4, 0.4, 0.4)})
        cr.set_source_rgb(0.15, 0.15, 0.15)
        cr.set_font_size(11)
        label = r["label"] if len(r["label"]) < 34 else r["label"][:32] + "..."
        cr.move_to(8, y + row_h / 2 + 4)
        cr.show_text(label)
        mark = max(1.5, plot_w / max(1, len(frames)) * 0.9)
        composition = r.get("composition")
        if composition is None:
            cr.set_source_rgba(*style["color"], 0.9)
            for frame in r["frames"]:
                cr.rectangle(x_of(frame) - mark / 2, y + 2, mark, max(2.0, row_h - 4))
            cr.fill()
        else:
            # . a residue: each frame is split in bands, one per interaction type present there
            for frame in r["frames"]:
                kinds = composition["frames"].get(frame, [])
                if not kinds:
                    continue
                band = max(2.0, (row_h - 4) / len(kinds))
                for b, kind in enumerate(kinds):
                    color = EDGE_STYLE.get(kind, {"color": (0.4, 0.4, 0.4)})["color"]
                    cr.set_source_rgba(*color, 0.9)
                    cr.rectangle(x_of(frame) - mark / 2, y + 2 + b * band, mark, band - 0.5)
                    cr.fill()

    axis_y = raster_top + raster_h
    cr.set_source_rgb(0.3, 0.3, 0.3)
    cr.set_line_width(1)
    cr.move_to(left, axis_y)
    cr.line_to(right, axis_y)
    cr.stroke()

    # . lower panel
    cr.set_source_rgb(0.3, 0.3, 0.3)
    cr.rectangle(left, lower_top, plot_w, lower_h)
    cr.stroke()
    cr.set_font_size(10)
    if lower == "window":
        def y_of(value):
            return lower_top + lower_h - value * lower_h
        for tick in range(3):
            cr.move_to(left - 30, y_of(tick / 2.0) + 4)
            cr.show_text("{:d} %".format(int(tick * 50)))
        for r in rows:
            style = EDGE_STYLE.get(r["type"], {"color": (0.4, 0.4, 0.4)})
            positions = [pos_of[f] for f in r["frames"]]
            fractions = IX.window_fraction(positions, len(frames), window)
            cr.set_source_rgba(*style["color"], 0.85)
            cr.set_line_width(1.5)
            for k, value in enumerate(fractions):
                if k == 0:
                    cr.move_to(x_of(frames[k]), y_of(value))
                else:
                    cr.line_to(x_of(frames[k]), y_of(value))
            cr.stroke()
        cr.set_source_rgb(0.1, 0.1, 0.1)
        cr.move_to(8, lower_top + 12)
        cr.set_font_size(11)
        cr.show_text("window {} frames".format(window))
    elif lower == "smooth":
        def y_of(value):
            return lower_top + lower_h - value * lower_h
        series_values = []
        smooth_parts = []
        for r in rows:
            positions = [pos_of[f] for f in r["frames"]]
            mean, sd, _ = IX.moving_stats(positions, r["distances"], len(frames), window)
            smooth_parts.append((r, mean, sd))
            series_values += [m + d for m, d in zip(mean, sd) if m is not None] + \
                             [m - d for m, d in zip(mean, sd) if m is not None]
        lo, hi = (min(series_values), max(series_values)) if series_values else (2.5, 4.0)
        lo, hi = min(lo, 2.0), max(hi, lo + 0.5)
        hi = hi + 0.05 * (hi - lo)

        def y_dist(dist):
            return lower_top + lower_h - (dist - lo) / (hi - lo) * lower_h
        for tick in range(5):
            dist = lo + (hi - lo) * tick / 4.0
            cr.set_source_rgb(0.3, 0.3, 0.3)
            cr.move_to(left - 36, y_dist(dist) + 4)
            cr.show_text("{:.1f}".format(dist))
        for r, mean, sd in smooth_parts:
            style = EDGE_STYLE.get(r["type"], {"color": (0.4, 0.4, 0.4)})
            # . runs of frames where the moving mean exists: a band of +- SD, and the mean line
            run = []
            for k in range(len(frames) + 1):
                if k < len(frames) and mean[k] is not None:
                    run.append(k)
                    continue
                if run:
                    cr.set_source_rgba(*style["color"], 0.28)
                    for idx, pos in enumerate(run):
                        x = x_of(frames[pos])
                        y = y_dist(mean[pos] + sd[pos])
                        cr.move_to(x, y) if idx == 0 else cr.line_to(x, y)
                    for pos in reversed(run):
                        cr.line_to(x_of(frames[pos]), y_dist(mean[pos] - sd[pos]))
                    cr.close_path()
                    cr.fill()
                    cr.set_source_rgba(*style["color"], 0.95)
                    cr.set_line_width(1.8)
                    for idx, pos in enumerate(run):
                        x = x_of(frames[pos])
                        y = y_dist(mean[pos])
                        cr.move_to(x, y) if idx == 0 else cr.line_to(x, y)
                    cr.stroke()
                    run = []
        cr.set_source_rgb(0.1, 0.1, 0.1)
        cr.move_to(8, lower_top + 12)
        cr.set_font_size(11)
        cr.show_text("mean +- SD, window {} frames".format(window))
    else:
        values = [d for r in rows for d in r["distances"]]
        cutoffs = {}
        for r in rows:
            # . custom criteria have no single cut-off (each rule has its own distance): no line for them
            if r["type"] in ("hbond", "salt_bridge", "hydrophobic", "hbond_extended", "polar") and options is not None:
                cutoffs.setdefault(r["type"], IX.cutoff_for(r["type"], options))
        if cutoffs:
            values += list(cutoffs.values())
        lo, hi = (min(values), max(values)) if values else (2.5, 4.0)
        lo, hi = min(lo, 2.0), max(hi, lo + 0.5)
        hi = hi + 0.1 * (hi - lo)

        def y_of(dist):
            return lower_top + lower_h - (dist - lo) / (hi - lo) * lower_h
        for tick in range(5):
            dist = lo + (hi - lo) * tick / 4.0
            cr.set_source_rgb(0.3, 0.3, 0.3)
            cr.move_to(left - 36, y_of(dist) + 4)
            cr.show_text("{:.1f}".format(dist))
        cr.set_source_rgb(0.1, 0.1, 0.1)
        cr.move_to(8, lower_top + 12)
        cr.set_font_size(11)
        cr.show_text("distance (A)")
        # . criterion of each type: dashed line and its value
        for kind, cutoff in cutoffs.items():
            style = EDGE_STYLE[kind]
            cr.set_source_rgba(*style["color"], 0.8)
            cr.set_line_width(1)
            cr.set_dash([5, 4])
            cr.move_to(left, y_of(cutoff))
            cr.line_to(right, y_of(cutoff))
            cr.stroke()
            cr.set_dash([])
            cr.set_font_size(10)
            cr.move_to(right - 118, y_of(cutoff) - 4)
            cr.show_text("{} {:.2f} A".format(style["label"], cutoff))
        for r in rows:
            style = EDGE_STYLE.get(r["type"], {"color": (0.4, 0.4, 0.4)})
            cr.set_source_rgba(*style["color"], 0.9)
            cr.set_line_width(1.6)
            run = []
            for frame, dist in zip(r["frames"], r["distances"]):
                if run and frame - run[-1][0] != step:
                    _stroke_run(cr, run, x_of, y_of)
                    run = []
                run.append((frame, dist))
            _stroke_run(cr, run, x_of, y_of)
            for frame, dist in zip(r["frames"], r["distances"]):
                cr.arc(x_of(frame), y_of(dist), 2.2, 0, 2 * math.pi)
                cr.fill()

    # . extra panels (pair distance, RMSD...)
    panel_top = lower_top + lower_h + 14
    for item in extra:
        values = list(item["values"])
        lo, hi = (min(values), max(values)) if values else (0.0, 1.0)
        if hi - lo < 0.02:                             # a flat series still gets a readable scale
            lo, hi = lo - 0.01, hi + 0.01
        cr.set_source_rgb(0.3, 0.3, 0.3)
        cr.rectangle(left, panel_top, plot_w, EXTRA_PANEL)
        cr.stroke()
        cr.set_source_rgb(0.1, 0.1, 0.1)
        cr.set_font_size(11)
        cr.move_to(8, panel_top + 14)
        cr.show_text(item["label"][:34])
        cr.set_font_size(10)
        cr.move_to(left - 56, panel_top + 10)
        cr.show_text("{:.2f}".format(hi))
        cr.move_to(left - 56, panel_top + EXTRA_PANEL)
        cr.show_text("{:.2f}".format(lo))

        def y_extra(v, top=panel_top, lo=lo, hi=hi):
            return top + EXTRA_PANEL - (v - lo) / (hi - lo) * EXTRA_PANEL
        cr.set_source_rgba(*item.get("color", (0.1, 0.1, 0.1)), 0.9)
        cr.set_line_width(1.4)
        for k, (frame, value) in enumerate(zip(item["frames"], values)):
            if k == 0:
                cr.move_to(x_of(frame), y_extra(value))
            else:
                cr.line_to(x_of(frame), y_extra(value))
        cr.stroke()
        panel_top += EXTRA_PANEL + 14

    # . frame axis under the stack of panels (below the last extra panel, if any)
    cr.set_source_rgb(0.3, 0.3, 0.3)
    cr.set_font_size(10)
    axis_at = lower_top + lower_h + (len(extra) * (EXTRA_PANEL + 14) - 14 if extra else 0)
    for tick in range(6):
        frame = f0 + (f1 - f0) * tick / 5.0
        x = x_of(frame)
        cr.move_to(x, axis_at)
        cr.line_to(x, axis_at + 4)
        cr.stroke()
        text = "{:d}".format(int(round(frame)))
        ext = cr.text_extents(text)
        cr.move_to(x - ext.width / 2, axis_at + 16)
        cr.show_text(text)
    cr.set_font_size(11)
    cr.move_to(left + plot_w / 2 - 20, axis_at + 32)
    cr.show_text("frame")
    return {"left": left, "plot_w": plot_w, "raster_top": raster_top, "row_h": row_h, "n_rows": len(rows),
            "raster_h": raster_h, "f0": f0, "f1": f1, "rows": rows, "frames": frames}


def timeline_needed_height(n_rows, n_extra, clusters=False):
    """Height (px) the timeline needs: header, raster, lower panel (at least 150), extra panels, axis."""
    strip = 12 if clusters else 0
    return int(46 + strip + 20 * n_rows + 6 + 34 + 150 + n_extra * (EXTRA_PANEL + 14) + 60)


def _stroke_run(cr, run, x_of, y_of):
    if len(run) < 2:
        return
    cr.move_to(x_of(run[0][0]), y_of(run[0][1]))
    for frame, dist in run[1:]:
        cr.line_to(x_of(frame), y_of(dist))
    cr.stroke()


def draw_residue_evolution(cr, evo, width, height, mode):
    """Contacts of one residue per frame: the total (one line) or stacked by interaction type."""
    left, right, top, bottom = 56, width - 14, 46, height - 30
    frames = evo["frames"]
    cr.set_source_rgb(1, 1, 1)
    cr.paint()
    cr.set_font_size(11)
    if not frames:
        return
    f0, f1 = frames[0], frames[-1]

    def x_of(frame):
        return left if f1 == f0 else left + (frame - f0) / float(f1 - f0) * (right - left)
    stack = [("total", evo["total"])] if mode == "total" else list(evo["types"].items())
    ymax = max([1] + [max(v) for _, v in stack if v])          # whole contacts on the axis

    def y_of(value):
        return bottom - value / float(ymax) * (bottom - top)
    cr.set_source_rgb(0.25, 0.25, 0.25)
    cr.move_to(8, 16)
    cr.show_text("{} - contacts per frame ({} in total)".format(evo["residue"], evo["n_contacts"]))
    for tick in range(ymax + 1):
        cr.move_to(left - 30, y_of(tick) + 4)
        cr.show_text(str(tick))
        cr.set_source_rgba(0.5, 0.5, 0.5, 0.25)
        cr.set_line_width(0.5)
        cr.move_to(left, y_of(tick))
        cr.line_to(right, y_of(tick))
        cr.stroke()
    cr.set_source_rgb(0.25, 0.25, 0.25)
    cr.set_line_width(1)
    cr.move_to(left, top)
    cr.line_to(left, bottom)
    cr.line_to(right, bottom)
    cr.stroke()
    cr.move_to(right - 40, height - 8)
    cr.show_text("frame")

    base = [0.0] * len(frames)
    legend_x = left
    for name, values in stack:
        color = (0.45, 0.5, 0.6) if name == "total" else EDGE_STYLE.get(name, {"color": (0.4, 0.4, 0.4)})["color"]
        top_values = [b + v for b, v in zip(base, values)]
        cr.set_source_rgba(*color, 0.45)
        cr.move_to(x_of(frames[0]), y_of(base[0]))
        for k, frame in enumerate(frames):
            cr.line_to(x_of(frame), y_of(top_values[k]))
        for k in reversed(range(len(frames))):
            cr.line_to(x_of(frames[k]), y_of(base[k]))
        cr.close_path()
        cr.fill()
        cr.set_source_rgb(*color)
        cr.set_line_width(1.6)
        for k, frame in enumerate(frames):
            cr.move_to(x_of(frame), y_of(top_values[k])) if k == 0 else cr.line_to(x_of(frame), y_of(top_values[k]))
        cr.stroke()
        cr.rectangle(legend_x, 30, 10, 10)
        cr.fill()
        cr.set_source_rgb(0.2, 0.2, 0.2)
        label = "total" if name == "total" else EDGE_STYLE.get(name, {"label": name})["label"]
        cr.move_to(legend_x + 14, 39)
        cr.show_text(label)
        legend_x += 26 + 7 * len(label)
        if mode != "total":
            base = top_values


class LigPlotWindow:

    def __init__(self, main):
        self.main = main
        self.p_session = main.p_session
        self.vm_session = main.vm_session
        self.window = None
        self.Visible = False
        self.result = None
        self.trajectory_vobject = None
        self.trajectory_report = ""
        self.schematic = None
        self.residue_pos = {}            # residue key -> layout xy the user moved it to
        self.atom_pos = {}               # ligand atom index -> layout xy the user moved it to
        self.zoom = 1.0                  # zoom of the diagram (the + and - buttons)
        self.pan = [0.0, 0.0]            # view offset in pixels (middle mouse button drags it)
        self.pan_press = None
        self.drag_atom = None
        self.map_geometry = None         # pixel geometry of the last drawing (picking)
        self.map_vobject = None
        self.drag_key = None
        self.press = None
        self.moved = False
        self._syncing = False            # guards the slider <-> window spins updates
        self.report = ""

    # ------------------------------------------------------------------ window
    def open_window(self):
        if self.window is not None:
            self.window.present()
            return
        self.window = Gtk.Window(title="Ligand Interactions")
        self.window.set_default_size(1180, 760)
        make_independent(self.window)
        self.window.connect("destroy", self._on_destroy)
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=10)
        self.window.add(box)
        box.pack_start(self._build_input(), False, False, 0)

        run = Gtk.Box(spacing=8)
        self.btn_analyse = Gtk.Button(label="Analyse")
        self.btn_analyse.connect("clicked", lambda *_: self._safe(self.analyse))
        self.label_status = Gtk.Label(xalign=0)
        self.label_status.set_ellipsize(3)
        self.btn_trajectory = Gtk.Button(label="Average over trajectory")
        self.btn_trajectory.set_tooltip_text("Frequency and mean distance of each interaction over the frames chosen")
        self.btn_trajectory.connect("clicked", lambda *_: self._safe(self.analyse_trajectory))
        run.pack_start(self.btn_analyse, False, False, 0)
        run.pack_start(self.btn_trajectory, False, False, 0)
        run.pack_start(self.label_status, True, True, 0)
        box.pack_start(run, False, False, 0)

        paned = Gtk.Paned(orientation=Gtk.Orientation.HORIZONTAL)
        self.drawing = Gtk.DrawingArea()
        self.drawing.set_size_request(520, 480)
        self.drawing.connect("draw", self._on_draw)
        self.drawing.add_events(Gdk.EventMask.BUTTON_PRESS_MASK | Gdk.EventMask.BUTTON_RELEASE_MASK
                                | Gdk.EventMask.POINTER_MOTION_MASK)
        self.drawing.connect("button-press-event", self._on_map_press)
        self.drawing.connect("motion-notify-event", self._on_map_motion)
        self.drawing.connect("button-release-event", self._on_map_release)
        paned.pack1(self._build_map_panel(), True, False)

        self.text = Gtk.TextView(editable=False, cursor_visible=False, monospace=True)
        self.text.set_left_margin(8)
        self.text.set_right_margin(8)
        scroll = Gtk.ScrolledWindow()
        scroll.set_policy(Gtk.PolicyType.AUTOMATIC, Gtk.PolicyType.AUTOMATIC)
        scroll.set_size_request(460, 480)
        scroll.add(self.text)
        paned.pack2(scroll, True, False)
        paned.set_position(560)
        self.notebook = Gtk.Notebook()
        self.notebook.append_page(self._build_setup_page(), Gtk.Label(label="Setup"))
        self.notebook.append_page(paned, Gtk.Label(label="Map and report"))
        self.notebook.append_page(self._build_timeline_page(), Gtk.Label(label="Timeline"))
        self.notebook.append_page(self._build_trajectory_report_page(), Gtk.Label(label="Trajectory report"))
        box.pack_start(self.notebook, True, True, 0)

        bottom = Gtk.Box(spacing=8)
        for label, callback in (("Save report...", self.save_report), ("Copy report", self.copy_report),
                                ("Export image...", self.export_image)):
            button = Gtk.Button(label=label)
            button.connect("clicked", lambda _b, cb=callback: self._safe(cb))
            bottom.pack_start(button, False, False, 0)
        close = Gtk.Button(label="Close")
        close.connect("clicked", lambda *_: self.window.destroy())
        bottom.pack_end(close, False, False, 0)
        box.pack_start(bottom, False, False, 0)
        self.window.show_all()
        self.notebook.set_current_page(2)     # the trajectory contact analysis is the default view
        self.Visible = True
        if self.p_session.psystem:
            self.combobox_systems.set_active_system(e_id=self.p_session.active_id)

    def _build_input(self):
        grid = Gtk.Grid(column_spacing=8, row_spacing=6)
        self.coordinates_combobox = CoordinatesComboBox()
        self.coordinates_combobox.connect("changed", self._on_object_changed)
        self.combobox_systems = SystemComboBox(self.main, coord_combobox=self.coordinates_combobox)
        self.spin_frame = Gtk.SpinButton.new_with_range(0, 0, 1)
        self.spin_frame.set_tooltip_text("The frame analysed.")
        self.combo_ligand = Gtk.ComboBoxText()
        self.combo_ligand.set_tooltip_text("Residue of the ligand (non-protein residue with more than one atom).")
        grid.attach(Gtk.Label(label="System", xalign=0), 0, 0, 1, 1)
        grid.attach(self.combobox_systems, 1, 0, 1, 1)
        grid.attach(Gtk.Label(label="Object", xalign=0), 2, 0, 1, 1)
        grid.attach(self.coordinates_combobox, 3, 0, 1, 1)
        grid.attach(Gtk.Label(label="Frame", xalign=0), 4, 0, 1, 1)
        grid.attach(self.spin_frame, 5, 0, 1, 1)
        grid.attach(Gtk.Label(label="Ligand", xalign=0), 0, 1, 1, 1)
        grid.attach(self.combo_ligand, 1, 1, 3, 1)
        self.check_selection = Gtk.CheckButton(label="Use the atoms selected in EasyHybrid")
        self.check_selection.set_tooltip_text("The ligand is the selection of the object at the time of the analysis "
                                              "(select the atoms in the 3D view first).")
        self.check_selection.connect("toggled", self._on_selection_toggled)
        grid.attach(self.check_selection, 4, 1, 2, 1)
        self.spin_first = Gtk.SpinButton.new_with_range(0, 0, 1)
        self.spin_last = Gtk.SpinButton.new_with_range(0, 0, 1)
        self.spin_step = Gtk.SpinButton.new_with_range(1, 1000, 1)
        self.spin_first.set_tooltip_text("First frame of the trajectory average.")
        self.spin_last.set_tooltip_text("Last frame (-1 is the last frame of the object).")
        self.spin_step.set_tooltip_text("Every how many frames.")
        grid.attach(Gtk.Label(label="Trajectory: frames", xalign=0), 0, 2, 1, 1)
        grid.attach(self.spin_first, 1, 2, 1, 1)
        grid.attach(self.spin_last, 2, 2, 1, 1)
        grid.attach(Gtk.Label(label="step", xalign=0), 3, 2, 1, 1)
        grid.attach(self.spin_step, 4, 2, 1, 1)
        return grid

    def _build_setup_page(self):
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=10, margin=10)
        top = Gtk.Box(spacing=16)
        distances = Gtk.Frame(label=" Distance and angle criteria ")
        distances.set_label_align(0.0, 0.5)
        distances.add(self._build_criteria_grid())
        top.pack_start(distances, False, False, 0)

        types = Gtk.Frame(label=" Interactions in the lists ")
        types.set_label_align(0.0, 0.5)
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin=8)
        self.types_store = Gtk.ListStore(bool, str, str, str, str)   # on, family, name, kind, details
        view = Gtk.TreeView(model=self.types_store)
        view.set_tooltip_text("Untick an interaction to leave it out of the analysis")
        toggle = Gtk.CellRendererToggle()
        toggle.connect("toggled", self._on_type_toggled)
        view.append_column(Gtk.TreeViewColumn("On", toggle, active=0))
        for title, index in (("Family", 1), ("Interaction", 2), ("Details", 4)):
            view.append_column(Gtk.TreeViewColumn(title, Gtk.CellRendererText(), text=index))
        self.types_view = view
        scroll = Gtk.ScrolledWindow()
        scroll.set_policy(Gtk.PolicyType.AUTOMATIC, Gtk.PolicyType.AUTOMATIC)
        scroll.set_size_request(560, 300)
        scroll.add(view)
        box.pack_start(scroll, True, True, 0)
        buttons = Gtk.Box(spacing=6)
        for label, value in (("Enable all", True), ("Disable all", False)):
            button = Gtk.Button(label=label)
            button.connect("clicked", lambda _b, v=value: self._set_all_types(v))
            buttons.pack_start(button, False, False, 0)
        remove = Gtk.Button(label="Remove selected custom criterion")
        remove.connect("clicked", lambda *_: self._safe(self._remove_custom))
        buttons.pack_end(remove, False, False, 0)
        box.pack_start(buttons, False, False, 0)
        types.add(box)
        top.pack_start(types, True, True, 0)
        page.pack_start(top, False, False, 0)

        advanced = Gtk.Expander(label="Advanced: add a custom criterion")
        grid = Gtk.Grid(column_spacing=8, row_spacing=6, margin=8)
        self.entry_donors = Gtk.Entry(text="N,O")
        self.entry_donors.set_width_chars(8)
        self.entry_donors.set_tooltip_text("Donor elements, comma separated (e.g. N,O,S,C)")
        self.entry_acceptors = Gtk.Entry(text="S")
        self.entry_acceptors.set_width_chars(8)
        self.entry_acceptors.set_tooltip_text("Acceptor elements, comma separated (e.g. CL,BR,S,N,O)")
        self.check_need_h = Gtk.CheckButton(label="donor must carry an H")
        self.check_need_h.set_active(True)
        self.spin_custom_distance = Gtk.SpinButton.new_with_range(2.0, 6.0, 0.1)
        self.spin_custom_distance.set_digits(2)
        self.spin_custom_distance.set_value(3.5)
        self.spin_custom_angle = Gtk.SpinButton.new_with_range(90, 180, 1)
        self.spin_custom_angle.set_value(120)
        self.entry_custom_name = Gtk.Entry()
        self.entry_custom_name.set_placeholder_text("name (optional)")
        add = Gtk.Button(label="Add criterion")
        add.connect("clicked", lambda *_: self._safe(self._add_custom))
        grid.attach(Gtk.Label(label="Donor elements", xalign=0), 0, 0, 1, 1)
        grid.attach(self.entry_donors, 1, 0, 1, 1)
        grid.attach(Gtk.Label(label="Acceptor elements", xalign=0), 2, 0, 1, 1)
        grid.attach(self.entry_acceptors, 3, 0, 1, 1)
        grid.attach(self.check_need_h, 4, 0, 1, 1)
        grid.attach(Gtk.Label(label="D..A (A)", xalign=0), 0, 1, 1, 1)
        grid.attach(self.spin_custom_distance, 1, 1, 1, 1)
        grid.attach(Gtk.Label(label="angle (deg)", xalign=0), 2, 1, 1, 1)
        grid.attach(self.spin_custom_angle, 3, 1, 1, 1)
        grid.attach(self.entry_custom_name, 4, 1, 1, 1)
        grid.attach(add, 4, 2, 1, 1)
        advanced.add(grid)
        page.pack_start(advanced, False, False, 0)
        self.custom_rules = {}
        self._fill_types()
        return page

    def _fill_types(self):
        self.types_store.clear()
        for key, name, details in FAMILY_ROWS:
            self.types_store.append([True, "Family", name, key, details])
        for donor, acceptor in IX.EXTENDED_PRESETS:
            self.types_store.append([True, "Extended H-bond", IX.extended_id(donor, acceptor), "preset",
                                     "donor {}, acceptor {}; distance from the criteria".format(
                                         donor, acceptor.capitalize())])
        for rule in self.custom_rules.values():
            self.types_store.append([True, "Custom", rule["id"], "custom", self._rule_text(rule)])

    @staticmethod
    def _rule_text(rule):
        return "donor {}, acceptor {}; {} H; {:.2f} A, {:.0f} deg".format(
            ",".join(rule["donors"]), ",".join(a.capitalize() for a in rule["acceptors"]),
            "with" if rule["need_h"] else "no", rule["distance"], rule["angle"])

    def _on_type_toggled(self, _cell, path):
        self.types_store[path][0] = not self.types_store[path][0]

    def _set_all_types(self, value):
        for row in self.types_store:
            row[0] = value

    def _add_custom(self):
        def elements(text):
            items = [e.strip().upper() for e in text.split(",") if e.strip()]
            if not items or not all(e.isalpha() and len(e) <= 2 for e in items):
                raise ValueError("Give element symbols separated by commas, e.g. N,O or CL,BR.")
            return items
        donors = elements(self.entry_donors.get_text())
        acceptors = elements(self.entry_acceptors.get_text())
        rule = {"donors": donors, "acceptors": acceptors, "need_h": self.check_need_h.get_active(),
                "distance": round(self.spin_custom_distance.get_value(), 2),
                "angle": float(self.spin_custom_angle.get_value())}
        name = self.entry_custom_name.get_text().strip() or "{}-{}".format("/".join(donors), "/".join(acceptors))
        if name in self.custom_rules or any(r[2] == name for r in self.types_store):
            raise ValueError("A criterion named '{}' already exists.".format(name))
        rule["id"] = name
        self.custom_rules[name] = rule
        self.types_store.append([True, "Custom", name, "custom", self._rule_text(rule)])
        self.entry_custom_name.set_text("")

    def _remove_custom(self):
        model, it = self.types_view.get_selection().get_selected()
        if it is None or model[it][3] != "custom":
            raise ValueError("Select a custom criterion in the list first.")
        self.custom_rules.pop(model[it][2], None)
        model.remove(it)

    def _build_criteria_grid(self):
        grid = Gtk.Grid(column_spacing=8, row_spacing=6)
        self.spins = {}
        fields = [("hbond_distance", "H-bond D..A (A)", 2.5, 4.5, 3.5),
                  ("hbond_angle", "H-bond angle (deg)", 90, 180, 120),
                  ("salt_distance", "Salt bridge (A)", 2.5, 5.0, 4.0),
                  ("pi_distance", "Pi stacking (A)", 3.0, 7.0, 5.5),
                  ("hydrophobic_distance", "Hydrophobic (A)", 3.0, 5.5, 4.5),
                  ("extended_distance", "Extended H-bond (A)", 3.0, 4.5, 3.8),
                  ("polar_distance", "Polar contact (A)", 2.8, 4.5, 3.5)]
        grid.set_margin_start(8)
        grid.set_margin_end(8)
        grid.set_margin_top(6)
        grid.set_margin_bottom(6)
        for row, (key, label, lo, hi, value) in enumerate(fields):
            grid.attach(Gtk.Label(label=label, xalign=0), 0, row, 1, 1)
            spin = Gtk.SpinButton.new_with_range(lo, hi, 0.1)
            spin.set_digits(2 if key != "hbond_angle" else 0)
            spin.set_value(value)
            self.spins[key] = spin
            grid.attach(spin, 1, row, 1, 1)
        return grid

    def _build_map_panel(self):
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=4, margin=4)
        filters = Gtk.Box(spacing=10)
        self.map_checks = {}
        for kind, label in (("hbond", "H-bond"), ("hbond_extended", "extended H-bond"),
                            ("salt_bridge", "salt bridge"), ("pi_stacking", "pi"), ("hydrophobic", "hydrophobic"),
                            ("polar", "polar"), ("custom", "custom"), ("reactive", "reactive")):
            check = Gtk.CheckButton(label=label)
            check.set_active(True)
            check.connect("toggled", lambda *_: self.drawing.queue_draw())
            filters.pack_start(check, False, False, 0)
            self.map_checks[kind] = check
        box.pack_start(filters, False, False, 0)
        options = Gtk.Box(spacing=12)
        self.check_pick = Gtk.CheckButton(label="Click an interaction selects its atoms in EasyHybrid")
        self.check_pick.set_tooltip_text("Picks the donor and acceptor atoms of the interaction (in EasyHybrid)")
        self.combo_map = Gtk.ComboBoxText()
        for item in ("Frame", "Window average", "All frames average"):
            self.combo_map.append_text(item)
        self.combo_map.set_active(0)
        self.combo_map.set_tooltip_text("Frame: the contacts of one frame. Window average: the mean over the "
                                        "frames between the two values. All frames: the mean of the trajectory.")
        self.combo_map.connect("changed", self._on_map_mode_changed)
        options.pack_start(Gtk.Label(label="Map shows", xalign=0), False, False, 0)
        options.pack_start(self.combo_map, False, False, 0)
        self.spin_win_from = Gtk.SpinButton.new_with_range(0, 10 ** 9, 1)
        self.spin_win_to = Gtk.SpinButton.new_with_range(0, 10 ** 9, 1)
        for spin in (self.spin_win_from, self.spin_win_to):
            spin.set_digits(0)
            spin.connect("value-changed", self._on_window_spin)
        self.label_window = Gtk.Label(label="window frames", xalign=0)
        options.pack_start(self.label_window, False, False, 0)
        options.pack_start(Gtk.Label(label="from", xalign=0), False, False, 0)
        options.pack_start(self.spin_win_from, False, False, 0)
        options.pack_start(Gtk.Label(label="to", xalign=0), False, False, 0)
        options.pack_start(self.spin_win_to, False, False, 0)
        self.zoom = 1.0
        zoom_out = Gtk.Button(label="−")
        zoom_out.set_tooltip_text("Zoom out of the diagram")
        zoom_out.connect("clicked", lambda *_: self._set_zoom(self.zoom / 1.25))
        zoom_in = Gtk.Button(label="+")
        zoom_in.set_tooltip_text("Zoom in on the diagram")
        zoom_in.connect("clicked", lambda *_: self._set_zoom(self.zoom * 1.25))
        self.label_zoom = Gtk.Button(label="100 %")
        self.label_zoom.set_tooltip_text("Back to zoom 100 %")
        self.label_zoom.connect("clicked", lambda *_: self._set_zoom(1.0))
        for button in (zoom_out, self.label_zoom, zoom_in):
            options.pack_start(button, False, False, 0)
        self.spin_bond = Gtk.SpinButton.new_with_range(20, 120, 2)
        self.spin_bond.set_value(44)
        self.spin_bond.set_tooltip_text("Length of the bonds of the ligand after Adjust layout, in pixels")
        options.pack_start(Gtk.Label(label="Bond (px)"), False, False, 0)
        options.pack_start(self.spin_bond, False, False, 0)
        reset = Gtk.Button(label="Reset positions")
        reset.set_tooltip_text("Puts the residues and the ligand atoms back where the layout put them")
        reset.connect("clicked", lambda *_: self._reset_positions())
        options.pack_start(reset, False, False, 0)
        adjust = Gtk.Button(label="Adjust layout")
        adjust.set_tooltip_text("Separates the overlapping ligand atoms and residues (keeps the bonds of the ligand)")
        adjust.connect("clicked", lambda *_: self._safe(self._adjust_layout))
        options.pack_start(adjust, False, False, 0)
        box.pack_start(options, False, False, 0)
        box.pack_start(self.drawing, True, True, 0)
        frame_row = Gtk.Box(spacing=8)
        frame_row.pack_start(Gtk.Label(label="Frame", xalign=0), False, False, 0)
        self.scale_frame = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 0, 1, 1)
        self.scale_frame.set_digits(0)
        self.scale_frame.set_draw_value(False)
        self.scale_frame.connect("value-changed", self._on_frame_scale)
        self.scale_frame.set_tooltip_text("Frame: the frame of the map. Window: moves the window (its width is kept).")
        frame_row.pack_start(self.scale_frame, True, True, 0)
        self.label_frame = Gtk.Label(label="", xalign=0)
        self.label_frame.set_width_chars(22)
        frame_row.pack_start(self.label_frame, False, False, 0)
        box.pack_start(frame_row, False, False, 0)
        self.scale_frame.set_sensitive(False)
        self._update_mode_widgets()
        return box

    def _map_mode(self):
        return ("frame", "window", "all")[max(0, self.combo_map.get_active())]

    def _traj(self):
        return self.result if self.result and "series" in self.result else None

    def _window_positions(self):
        """(first, last) analysed positions of the window spins, or (None, None)."""
        traj = self._traj()
        if traj is None:
            return None, None
        return IX.positions_between(traj["frames"], int(self.spin_win_from.get_value()),
                                    int(self.spin_win_to.get_value()))

    def _update_mode_widgets(self):
        mode = self._map_mode()
        traj = self._traj() is not None
        self.scale_frame.set_sensitive(traj and mode != "all")
        for widget in (self.spin_win_from, self.spin_win_to, self.label_window):
            widget.set_sensitive(traj and mode == "window")
        self._update_frame_label()
        self.drawing.queue_draw()

    def _on_map_mode_changed(self, *_):
        self._update_mode_widgets()

    def _on_frame_scale(self, scale):
        traj = self._traj()
        if traj is not None and self._map_mode() == "window" and not self._syncing:
            first = int(round(scale.get_value()))
            width = self._window_positions()
            span = (width[1] - width[0]) if width[0] is not None else 0
            last = min(traj["n_frames"] - 1, first + span)
            self._syncing = True
            try:
                self.spin_win_from.set_value(traj["frames"][first])
                self.spin_win_to.set_value(traj["frames"][last])
            finally:
                self._syncing = False
        self._update_frame_label()
        self.drawing.queue_draw()

    def _on_window_spin(self, _spin):
        traj = self._traj()
        if traj is None or self._syncing:
            return
        first, _last = self._window_positions()
        self._syncing = True
        try:
            if first is not None:
                self.scale_frame.set_value(first)
        finally:
            self._syncing = False
        self._update_frame_label()
        self.drawing.queue_draw()

    def _update_frame_label(self):
        traj = self._traj()
        if traj is None:
            self.label_frame.set_text("")
            return
        mode = self._map_mode()
        if mode == "all":
            self.label_frame.set_text("all frames (average)")
        elif mode == "window":
            first, last = self._window_positions()
            if first is None:
                self.label_frame.set_text("no analysed frame in the window")
            else:
                self.label_frame.set_text("frames {}-{} ({} analysed)".format(
                    traj["frames"][first], traj["frames"][last], last - first + 1))
        else:
            pos = int(round(self.scale_frame.get_value()))
            self.label_frame.set_text("frame {} ({} of {})".format(traj["frames"][pos], pos + 1, traj["n_frames"]))

    def _map_schematic(self):
        """The drawing for the frame chosen (the layout stays the same, only the contacts change)."""
        if self.schematic is None:
            return None
        traj = self._traj()
        mode = self._map_mode()
        if traj is None or mode == "all":
            return self.schematic
        if mode == "window":
            first, last = self._window_positions()
            contacts = [] if first is None else IX.window_contacts(traj, first, last)
            return dict(self.schematic, edges=IX.schematic_edges(self.schematic, contacts))
        pos = int(round(self.scale_frame.get_value()))
        return dict(self.schematic, edges=IX.schematic_edges(self.schematic, IX.contacts_at(traj, pos)))

    def _hidden_types(self):
        return {kind for kind, check in self.map_checks.items() if not check.get_active()}

    def _residue_at(self, x, y):
        if not self.map_geometry:
            return None
        for key, (px, py) in self.map_geometry["residues"].items():
            if math.hypot(x - px, y - py) <= 24:
                return key
        return None

    def _edge_at(self, x, y, tolerance=7.0):
        best, best_d = None, tolerance
        for edge, x1, y1, x2, y2 in (self.map_geometry or {}).get("segments", []):
            dx, dy = x2 - x1, y2 - y1
            length2 = dx * dx + dy * dy or 1.0
            t = max(0.0, min(1.0, ((x - x1) * dx + (y - y1) * dy) / length2))
            d = math.hypot(x - (x1 + t * dx), y - (y1 + t * dy))
            if d < best_d:
                best, best_d = edge, d
        return best

    def _atom_colors(self):
        """{ligand atom index: (r, g, b)} from the reference colours of the object (vobject.colors)."""
        vobject = self.map_vobject
        if vobject is None or self.schematic is None:
            return {}
        try:
            colours = np.asarray(vobject.colors, dtype=float)
        except (AttributeError, TypeError, ValueError):
            return {}
        out = {}
        for a in self.schematic["ligand_atoms"]:
            i = a["index"]
            if colours.ndim == 2 and i < len(colours):
                out[i] = tuple(float(v) for v in colours[i][:3])
        return out

    def _adjust_layout(self):
        """Runs IX.relax_layout on the drawing as it is now (the positions the user set are the start)."""
        if self.map_geometry is None or self.schematic is None:
            return
        sch = self._map_schematic()
        # . the bonds are bond_px on the screen at the zoom the user has
        atoms, residues, stats = IX.relax_layout(sch, self.atom_pos, self.residue_pos,
                                                 scale=self.map_geometry["scale"],
                                                 bond_px=self.spin_bond.get_value())
        self.atom_pos.update(atoms)
        self.residue_pos.update(residues)
        self.drawing.queue_draw()
        self.label_status.set_text(
            "Layout adjusted: overlaps atoms {} -> {}, residues {} -> {}, atom-residue {} -> {}.".format(
                *stats["atoms"], *stats["residues"], *stats["atom_residue"]))

    def _set_zoom(self, zoom):
        self.zoom = min(4.0, max(0.25, zoom))
        if self.zoom == 1.0:                          # the 100 % button also puts the view back in the middle
            self.pan = [0.0, 0.0]
        self.label_zoom.set_label("{:.0f} %".format(100 * self.zoom))
        self.drawing.queue_draw()

    def _reset_positions(self):
        self.residue_pos = {}
        self.atom_pos = {}
        self.drawing.queue_draw()

    def _atom_at(self, x, y, radius=10):
        if not self.map_geometry:
            return None
        for index, (px, py) in self.map_geometry["atoms"].items():
            if math.hypot(x - px, y - py) <= radius:
                return index
        return None

    def _on_map_press(self, _widget, event):
        if event.button == 2:                         # the middle button (wheel): drags the view
            self.pan_press = (event.x, event.y)
            return True
        if event.button != 1 or self.map_geometry is None:
            return False
        self.press = (event.x, event.y)
        self.moved = False
        # . ligand atoms first (they are small and sit over the bonds), then residues
        self.drag_atom = self._atom_at(event.x, event.y)
        self.drag_key = None if self.drag_atom is not None else self._residue_at(event.x, event.y)
        return True

    def _on_map_motion(self, widget, event):
        if self.pan_press is not None:
            self.pan[0] += event.x - self.pan_press[0]
            self.pan[1] += event.y - self.pan_press[1]
            self.pan_press = (event.x, event.y)
            widget.queue_draw()
            return True
        if self.press is None or (self.drag_key is None and self.drag_atom is None):
            return False
        if not self.moved and math.hypot(event.x - self.press[0], event.y - self.press[1]) < 4:
            return True
        self.moved = True
        g = self.map_geometry
        xy = ((event.x - g["cx"]) / g["scale"], (g["cy"] - event.y) / g["scale"])
        if self.drag_atom is not None:
            self.atom_pos[self.drag_atom] = xy
        else:
            self.residue_pos[self.drag_key] = xy
        widget.queue_draw()
        return True

    def _on_map_release(self, _widget, event):
        if self.pan_press is not None and event.button == 2:
            self.pan_press = None
            return True
        if self.press is None:
            return False
        key, atom, moved = self.drag_key, self.drag_atom, self.moved
        self.press, self.drag_key, self.drag_atom, self.moved = None, None, None, False
        if key is None and atom is None and not moved and self.check_pick.get_active():
            edge = self._edge_at(event.x, event.y)
            if edge is not None:
                self._safe(lambda: self._pick_edge(edge))
        return True

    def _pick_edge(self, edge):
        atoms = sorted(set(edge["ligand_index"]) | set(edge["receptor_index"]))
        self._select_atoms(atoms, self.map_vobject)
        self.label_status.set_text("Picked {} atoms of the {} interaction in EasyHybrid.".format(
            len(atoms), edge["type"]))

    def _build_trajectory_report_page(self):
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin=6)
        self.trajectory_text = Gtk.TextView(editable=False, cursor_visible=False, monospace=True)
        self.trajectory_text.set_left_margin(8)
        self.trajectory_text.set_right_margin(8)
        scroll = Gtk.ScrolledWindow()
        scroll.set_policy(Gtk.PolicyType.AUTOMATIC, Gtk.PolicyType.AUTOMATIC)
        scroll.add(self.trajectory_text)
        box.pack_start(scroll, True, True, 0)
        self.label_trajectory = Gtk.Label(
            label="Run Average over trajectory: the report of the frames analysed appears here.", xalign=0)
        box.pack_start(self.label_trajectory, False, False, 0)
        block_row = Gtk.Box(spacing=6)
        block_row.pack_start(Gtk.Label(label="Average over blocks of frames:", xalign=0), False, False, 0)
        self.spin_block = Gtk.SpinButton.new_with_range(1, 100000, 1)
        self.spin_block.set_value(10)
        self.spin_block.connect("value-changed", lambda *_: self._refresh_trajectory_text())
        block_row.pack_start(self.spin_block, False, False, 0)
        box.pack_start(block_row, False, False, 0)
        buttons = Gtk.Box(spacing=6)
        for label, callback in (("Save trajectory report...", self.save_trajectory_report),
                                ("Copy trajectory report", self.copy_trajectory_report)):
            button = Gtk.Button(label=label)
            button.connect("clicked", lambda _b, cb=callback: self._safe(cb))
            buttons.pack_start(button, False, False, 0)
        box.pack_start(buttons, False, False, 0)
        return box

    def _refresh_trajectory_text(self):
        """The log of a trajectory: the averages, then the interactions frame by frame and in blocks."""
        traj = self.result if self.result and "series" in self.result else None
        if traj is None:
            return
        meta = {"system": self._system_name(), "object": self.trajectory_vobject.name}
        full = IX.trajectory_report_text(traj, meta) + "\n" + IX.frame_listing_text(traj, int(self.spin_block.get_value()))
        self.trajectory_report = full
        self.report = full
        self.trajectory_text.get_buffer().set_text(full)
        self.text.get_buffer().set_text(full)

    def save_trajectory_report(self):
        if not self.trajectory_report:
            raise ValueError("Run Average over trajectory first.")
        dialog = Gtk.FileChooserDialog(title="Save the trajectory report", parent=self.window,
                                       action=Gtk.FileChooserAction.SAVE)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_SAVE, Gtk.ResponseType.OK)
        dialog.set_current_name("ligplot_trajectory_{}.txt".format(
            self.result["ligand"]["name"].replace(" ", "_")))
        path = dialog.get_filename() if dialog.run() == Gtk.ResponseType.OK else None
        dialog.destroy()
        if not path:
            return
        with open(path, "w") as handle:
            handle.write(self.trajectory_report)
        self._message("Trajectory report written:\n{}".format(path))

    def copy_trajectory_report(self):
        if not self.trajectory_report:
            raise ValueError("Run Average over trajectory first.")
        Gtk.Clipboard.get(Gdk.SELECTION_CLIPBOARD).set_text(self.trajectory_report, -1)
        self.label_trajectory.set_text("Trajectory report copied.")

    def _build_timeline_page(self):
        paned = Gtk.Paned(orientation=Gtk.Orientation.HORIZONTAL)
        side = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin=4)
        self.timeline_store = Gtk.ListStore(bool, str, str, str, str, str)   # shown, id, type, label, freq, distance
        view = Gtk.TreeView(model=self.timeline_store)
        view.set_tooltip_text("Tick the rows to draw in the timeline")
        toggle = Gtk.CellRendererToggle()
        toggle.connect("toggled", self._on_timeline_toggled)
        view.append_column(Gtk.TreeViewColumn("Show", toggle, active=0))
        for title, index in (("Row", 3), ("Type", 2), ("Frequency", 4), ("Mean D..A (A)", 5)):
            view.append_column(Gtk.TreeViewColumn(title, Gtk.CellRendererText(), text=index))
        scroll = Gtk.ScrolledWindow()
        scroll.set_policy(Gtk.PolicyType.AUTOMATIC, Gtk.PolicyType.AUTOMATIC)
        scroll.set_size_request(430, 240)
        scroll.add(view)
        side.pack_start(scroll, True, True, 0)
        select = Gtk.ComboBoxText()
        for item in ("Select rows...", "All", "None", "Frequent >= 50 %", "Top 15"):
            select.append_text(item)
        select.set_active(0)
        select.set_tooltip_text("Tick rows in bulk; the list is then yours to change")

        def on_select(combo):
            index = combo.get_active()
            if index > 0:
                self._timeline_bulk(("all", "none", "frequent", "top")[index - 1])
                combo.set_active(0)
        select.connect("changed", on_select)
        side.pack_start(select, False, False, 0)

        # . how the timeline is drawn
        options = Gtk.Grid(column_spacing=6, row_spacing=4)
        self.combo_view = Gtk.ComboBoxText()
        for item in ("Interactions", "Residues"):
            self.combo_view.append_text(item)
        self.combo_view.set_active(1)                # by default: residues, as the trajectory contact analysis
        self.combo_view.connect("changed", self._on_view_changed)
        self.combo_lower = Gtk.ComboBoxText()
        for item in ("Distance", "Window frequency", "Moving average +- SD"):
            self.combo_lower.append_text(item)
        self.combo_lower.set_active(0)
        self.combo_lower.connect("changed", lambda *_: self.timeline_drawing.queue_draw())
        self.spin_window = Gtk.SpinButton.new_with_range(2, 500, 1)
        self.spin_window.set_value(10)
        self.spin_window.set_tooltip_text("Frames in the sliding window of the frequency panel.")
        self.spin_window.connect("value-changed", lambda *_: self.timeline_drawing.queue_draw())
        self.spin_cluster = Gtk.SpinButton.new_with_range(0.05, 0.95, 0.05)
        self.spin_cluster.set_digits(2)
        self.spin_cluster.set_value(0.5)
        self.spin_cluster.set_tooltip_text("Jaccard distance up to which frames share a cluster.")
        self.spin_cluster.connect("value-changed", lambda *_: self.timeline_drawing.queue_draw())
        self.check_clusters = Gtk.CheckButton(label="Clusters strip")
        self.check_clusters.set_active(True)
        self.check_clusters.connect("toggled", lambda *_: self.timeline_drawing.queue_draw())
        options.attach(Gtk.Label(label="Rows", xalign=0), 0, 0, 1, 1)
        options.attach(self.combo_view, 1, 0, 1, 1)
        options.attach(Gtk.Label(label="Lower panel", xalign=0), 2, 0, 1, 1)
        options.attach(self.combo_lower, 3, 0, 1, 1)
        options.attach(Gtk.Label(label="window", xalign=0), 0, 1, 1, 1)
        options.attach(self.spin_window, 1, 1, 1, 1)
        options.attach(Gtk.Label(label="cluster distance", xalign=0), 2, 1, 1, 1)
        options.attach(self.spin_cluster, 3, 1, 1, 1)
        options.attach(self.check_clusters, 0, 2, 2, 1)
        display = Gtk.Expander(label="Display")
        display.add(options)
        side.pack_start(display, False, False, 0)

        # . extra series: distance of a pair of atoms, ligand RMSD
        series = Gtk.Grid(column_spacing=6, row_spacing=4)
        self.spin_pair_a = Gtk.SpinButton.new_with_range(0, 10000000, 1)
        self.spin_pair_b = Gtk.SpinButton.new_with_range(0, 10000000, 1)
        self.spin_pair_a.set_tooltip_text("0-based atom index of the object")
        self.spin_pair_b.set_tooltip_text("0-based atom index of the object")
        button_pair = Gtk.Button(label="Add pair distance")
        button_pair.connect("clicked", lambda *_: self._safe(self.add_pair_series))
        button_rmsd = Gtk.Button(label="Add ligand RMSD")
        button_rmsd.connect("clicked", lambda *_: self._safe(self.add_rmsd_series))
        button_clear = Gtk.Button(label="Clear series")
        button_clear.connect("clicked", lambda *_: self._clear_series())
        series.attach(Gtk.Label(label="Atom A", xalign=0), 0, 0, 1, 1)
        series.attach(self.spin_pair_a, 1, 0, 1, 1)
        series.attach(Gtk.Label(label="Atom B", xalign=0), 2, 0, 1, 1)
        series.attach(self.spin_pair_b, 3, 0, 1, 1)
        series.attach(button_pair, 0, 1, 2, 1)
        series.attach(button_rmsd, 2, 1, 2, 1)
        series.attach(button_clear, 0, 2, 4, 1)
        extra = Gtk.Expander(label="Extra series")
        extra.add(series)
        side.pack_start(extra, False, False, 0)

        export = Gtk.MenuButton(label="Export")
        menu = Gtk.Menu()
        for label, callback in (("Drawing (PNG or SVG)...", self.export_timeline),
                                ("Table (CSV)...", self.save_timeline_csv)):
            item = Gtk.MenuItem(label=label)
            item.connect("activate", lambda _i, cb=callback: self._safe(cb))
            menu.append(item)
        menu.show_all()
        export.set_popup(menu)
        side.pack_start(export, False, False, 0)
        self.label_click = Gtk.Label(label="Click a row: the 3D view goes to that frame and selects the atoms.",
                                     xalign=0)
        self.label_click.set_line_wrap(True)
        side.pack_start(self.label_click, False, False, 0)
        paned.pack1(side, False, False)

        self.timeline_drawing = Gtk.DrawingArea()
        self.timeline_drawing.set_size_request(640, 480)
        self.timeline_drawing.add_events(Gdk.EventMask.BUTTON_PRESS_MASK)
        self.timeline_drawing.connect("draw", self._on_timeline_draw)
        self.timeline_drawing.connect("button-press-event", self._on_timeline_click)
        scroll_plot = Gtk.ScrolledWindow()
        scroll_plot.set_policy(Gtk.PolicyType.AUTOMATIC, Gtk.PolicyType.AUTOMATIC)
        scroll_plot.add(self.timeline_drawing)
        frame = Gtk.Frame()
        frame.add(scroll_plot)
        below = Gtk.Paned(orientation=Gtk.Orientation.VERTICAL)
        below.pack1(frame, True, False)
        evolution = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=4, margin=4)
        head = Gtk.Box(spacing=8)
        self.label_evolution = Gtk.Label(
            label="Select a residue row: its contacts along the trajectory appear here.", xalign=0)
        self.label_evolution.set_ellipsize(3)
        head.pack_start(self.label_evolution, True, True, 0)
        self.combo_evolution = Gtk.ComboBoxText()
        for item in ("Total", "By type"):
            self.combo_evolution.append_text(item)
        self.combo_evolution.set_active(0)
        self.combo_evolution.connect("changed", lambda *_: self.evolution_drawing.queue_draw())
        head.pack_end(self.combo_evolution, False, False, 0)
        evolution.pack_start(head, False, False, 0)
        self.evolution_drawing = Gtk.DrawingArea()
        self.evolution_drawing.set_size_request(600, 170)
        self.evolution_drawing.connect("draw", self._on_evolution_draw)
        evolution.pack_start(self.evolution_drawing, True, True, 0)
        below.pack2(evolution, False, False)
        below.set_position(360)
        paned.pack2(below, True, False)
        paned.set_position(440)
        self.timeline_view = view
        self.selected_residue = None
        view.get_selection().connect("changed", self._on_timeline_selection)
        self.timeline_layout = None
        self.extra_series = []
        self.clusters_cache = None
        return paned

    def _residue_of_row(self, row_id):
        if row_id.startswith("res|"):
            return row_id[4:]
        traj = self.result if self.result and "series" in self.result else None
        if traj is None:
            return None
        return next((c["residue"] for c in traj["contacts"] if c["id"] == row_id), None)

    def _on_timeline_selection(self, selection):
        model, it = selection.get_selected()
        residue = self._residue_of_row(model[it][1]) if it is not None else None
        self.selected_residue = residue
        self.label_evolution.set_text("Residue: {}".format(residue) if residue else
                                      "Select a residue row: its contacts along the trajectory appear here.")
        self.evolution_drawing.queue_draw()

    def _on_evolution_draw(self, widget, cr):
        traj = self.result if self.result and "series" in self.result else None
        width, height = widget.get_allocated_width(), widget.get_allocated_height()
        if traj is None or not self.selected_residue:
            cr.set_source_rgb(1, 1, 1)
            cr.paint()
            cr.set_source_rgb(0.4, 0.4, 0.4)
            cr.set_font_size(12)
            cr.move_to(12, height / 2.0)
            cr.show_text("Run Average over trajectory, then select a residue row.")
            return
        evo = IX.residue_evolution(traj, self.selected_residue)
        mode = "total" if self.combo_evolution.get_active() == 0 else "types"
        draw_residue_evolution(cr, evo, width, height, mode)

    def _on_view_changed(self, *_):
        traj = self.result if self.result and "series" in self.result else None
        if traj is not None:
            self._fill_rows(traj)

    def _fill_rows(self, traj):
        """The rows to tick: the interactions, or the residues of the trajectory (the first 15 ticked)."""
        residues = self.combo_view.get_active() == 1
        rows = IX.residue_timeline_rows(traj) if residues else [
            {"id": c["id"], "label": IX.timeline_rows(traj, shown={c["id"]})[0]["label"], "type": c["type"],
             "frequency": c["frequency"], "distance": c["distance"]} for c in traj["contacts"]]
        self.timeline_store.clear()
        for k, r in enumerate(rows):
            distance = r.get("distance")
            if distance is None:
                distance = min(r["distances"]) if r.get("distances") else 0.0
            kind = r["type"]
            if residues and r.get("composition"):
                # . a residue: the interaction types it makes, with the frames of each
                kind = ", ".join("{} {}".format(t, n) for t, n in r["composition"]["types"].items()) or "-"
            self.timeline_store.append([k < 15, r["id"], kind, r["label"],
                                        "{:.0f} %".format(100 * r["frequency"]), "{:.2f}".format(distance)])
        self.timeline_drawing.queue_draw()

    def _fill_timeline(self, traj):
        self._fill_rows(traj)

    def _timeline_shown(self):
        return {row[1] for row in self.timeline_store if row[0]}

    def _on_timeline_toggled(self, _cell, path):
        row = self.timeline_store[path]
        row[0] = not row[0]
        self.timeline_drawing.queue_draw()

    def _timeline_bulk(self, mode):
        for k, row in enumerate(self.timeline_store):
            freq = float(row[4].rstrip(" %")) / 100.0
            if mode == "all":
                row[0] = True
            elif mode == "none":
                row[0] = False
            elif mode == "frequent":
                row[0] = freq >= 0.5
            elif mode == "top":
                row[0] = k < 15
        self.timeline_drawing.queue_draw()

    def _timeline_rows(self):
        traj = self.result
        if not traj or "series" not in traj:
            return None, []
        shown = self._timeline_shown()
        if self.combo_view.get_active() == 1:
            return traj, IX.residue_timeline_rows(traj, shown=shown)
        return traj, IX.timeline_rows(traj, shown=shown)

    def _clusters(self, traj):
        threshold = round(self.spin_cluster.get_value(), 2)
        if self.clusters_cache is None or self.clusters_cache[0] is not traj or self.clusters_cache[1] != threshold:
            self.clusters_cache = (traj, threshold, IX.cluster_frames(traj, threshold=threshold))
        return self.clusters_cache[2]

    def _timeline_kwargs(self, traj):
        clusters = self._clusters(traj) if self.check_clusters.get_active() else None
        lower = ("distance", "window", "smooth")[self.combo_lower.get_active()]
        return {"options": traj["options"], "lower": lower,
                "window": int(self.spin_window.get_value()), "clusters": clusters, "extra": self.extra_series}

    def _on_timeline_draw(self, widget, cr):
        traj, rows = self._timeline_rows()
        if traj is None:
            self.timeline_layout = None
            cr.set_source_rgb(0.97, 0.97, 0.97)
            cr.paint()
            cr.set_source_rgb(0.4, 0.4, 0.4)
            cr.select_font_face("Sans")
            cr.set_font_size(13)
            cr.move_to(20, 40)
            cr.show_text("Run Average over trajectory: the timeline follows the frames analysed.")
            return False
        needed = timeline_needed_height(len(rows), len(self.extra_series),
                                        bool(self.check_clusters.get_active()))
        if widget.get_size_request()[1] != needed:
            widget.set_size_request(640, needed)          # the scrolled window shows what does not fit
        width = widget.get_allocated_width()
        height = widget.get_allocated_height()
        self.timeline_layout = draw_timeline(cr, traj, rows, width, height, self._title(),
                                             **self._timeline_kwargs(traj))
        return False

    def _on_timeline_click(self, widget, event):
        """Click on the raster: the 3D view goes to the frame nearest to the x position, and the atoms
        of the interaction (or of the residue) are selected there."""
        lay = self.timeline_layout
        if event.button != 1 or lay is None or self.result is None:
            return False
        frames = lay["frames"]
        x = min(max(event.x, lay["left"]), lay["left"] + lay["plot_w"])
        target = lay["f0"] + (x - lay["left"]) / lay["plot_w"] * (lay["f1"] - lay["f0"])
        frame = min(frames, key=lambda f: abs(f - target))
        self.vm_session.set_frame(int(frame))
        if not (lay["raster_top"] <= event.y < lay["raster_top"] + lay["raster_h"]):
            self.label_click.set_text("Frame {}".format(frame))
            return True
        k = int((event.y - lay["raster_top"]) / lay["row_h"])
        if not 0 <= k < lay["n_rows"]:
            return True
        row = lay["rows"][k]
        atoms = self._row_atoms(self.result, row["id"])
        self._select_atoms(atoms)
        self.label_click.set_text("Frame {}: {} ({} atoms selected)".format(frame, row["label"], len(atoms)))
        return True

    def _row_atoms(self, traj, row_id):
        """Atom indices (0-based) of a timeline row: the two atoms of an interaction, or the atoms of a
        residue's contacts (ligand and protein)."""
        atoms = set()
        for c in traj["contacts"]:
            if row_id.startswith("res|"):
                if c["residue"] != row_id[4:]:
                    continue
            elif c["id"] != row_id:
                continue
            atoms.update(c["ligand_index"])
            atoms.update(c["receptor_index"])
        return sorted(atoms)

    def _select_atoms(self, atoms, vobject=None):
        vobject = vobject or self.trajectory_vobject
        sel = self.vm_session.selections[self.vm_session.current_selection]
        sel.selecting_by_indexes(vobject, [vobject.atoms[i].index for i in atoms if i in vobject.atoms], clear=True)

    def add_pair_series(self):
        if self.result is None or "series" not in self.result:
            raise ValueError("Run Average over trajectory first.")
        a, b = int(self.spin_pair_a.get_value()), int(self.spin_pair_b.get_value())
        traj = self.result
        values = IX.pair_distance_series(self.trajectory_vobject, a, b, traj["frames"])
        self.extra_series.append({"label": "distance {}-{} (A)".format(a, b), "frames": traj["frames"],
                                  "values": values, "color": (0.2, 0.4, 0.8)})
        self.timeline_drawing.queue_draw()

    def add_rmsd_series(self):
        if self.result is None or "series" not in self.result:
            raise ValueError("Run Average over trajectory first.")
        traj = self.result
        values = IX.ligand_rmsd_series(self.trajectory_vobject, traj["mask"], traj["frames"])
        self.extra_series.append({"label": "ligand RMSD (A, no fit)", "frames": traj["frames"],
                                  "values": values, "color": (0.1, 0.1, 0.1)})
        self.timeline_drawing.queue_draw()

    def _clear_series(self):
        self.extra_series = []
        self.timeline_drawing.queue_draw()

    def _title(self):
        return "{} - {} frames".format(self.result["ligand"]["name"], self.result["n_frames"])

    def export_timeline(self):
        traj, rows = self._timeline_rows()
        if traj is None:
            raise ValueError("Run Average over trajectory first.")
        dialog = Gtk.FileChooserDialog(title="Export the timeline (.png or .svg)", parent=self.window,
                                       action=Gtk.FileChooserAction.SAVE)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_SAVE, Gtk.ResponseType.OK)
        dialog.set_current_name("ligplot_timeline.png")
        path = dialog.get_filename() if dialog.run() == Gtk.ResponseType.OK else None
        dialog.destroy()
        if not path:
            return
        width = 1100
        height = timeline_needed_height(len(rows), len(self.extra_series), bool(self.check_clusters.get_active()))
        if path.lower().endswith(".svg"):
            surface = cairo.SVGSurface(path, width, height)
        else:
            if not path.lower().endswith(".png"):
                path += ".png"
            surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, width, height)
        cr = cairo.Context(surface)
        draw_timeline(cr, traj, rows, width, height, self._title(), **self._timeline_kwargs(traj))
        if path.lower().endswith(".svg"):
            surface.finish()
        else:
            surface.write_to_png(path)
        self._message("Timeline written:\n{}".format(path))

    def save_timeline_csv(self):
        traj, rows = self._timeline_rows()
        if traj is None:
            raise ValueError("Run Average over trajectory first.")
        dialog = Gtk.FileChooserDialog(title="Save the timeline table", parent=self.window,
                                       action=Gtk.FileChooserAction.SAVE)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_SAVE, Gtk.ResponseType.OK)
        dialog.set_current_name("ligplot_timeline.csv")
        path = dialog.get_filename() if dialog.run() == Gtk.ResponseType.OK else None
        dialog.destroy()
        if not path:
            return
        with open(path, "w") as handle:
            handle.write(IX.timeline_csv_text(traj, rows))
        self._message("Table written:\n{}".format(path))

    def _refresh_frame_ranges(self, vobject):
        """Frame limits of the object now (its frames can change after the window opened)."""
        n = len(vobject.frames) if vobject is not None else 1
        top = max(0, n - 1)
        was_at_end = self.spin_last.get_value() >= self.spin_last.get_adjustment().get_upper()
        self.spin_frame.set_range(0, top)
        self.spin_first.set_range(0, top)
        self.spin_last.set_range(0, top)
        if was_at_end or self.spin_last.get_value() > top:
            self.spin_last.set_value(top)

    def _on_selection_toggled(self, check):
        self.combo_ligand.set_sensitive(not check.get_active())

    def _ligand_arguments(self, vobject):
        """(residue label, atom indices): the chosen residue, or the atoms selected in EasyHybrid."""
        if self.check_selection.get_active():
            return None, self._selected_indices(vobject)
        ligand = self.combo_ligand.get_active_text()
        if not ligand:
            raise ValueError("No ligand in this object (a non-protein residue with more than one atom).")
        return ligand, None

    def _selected_indices(self, vobject):
        sel = self.vm_session.selections[self.vm_session.current_selection]
        indices = sorted(a.index - 1 for a in sel.selected_atoms if a.vm_object is vobject)
        if not indices:
            raise ValueError("No atoms of this object are selected in EasyHybrid.")
        return indices

    def _options(self):
        options = {key: spin.get_value() for key, spin in self.spins.items()}
        rows = list(self.types_store)
        family_keys = {key for key, _name, _details in FAMILY_ROWS}
        options["disabled"] = [row[3] for row in rows if row[3] in family_keys and not row[0]]
        options["extended"] = [row[2] for row in rows if row[3] == "preset" and row[0]]
        options["custom_rules"] = [dict(self.custom_rules[row[2]], enabled=True)
                                   for row in rows if row[3] == "custom" and row[0]]
        return options

    def _on_object_changed(self, *_):
        vobject = self._vobject(quiet=True)
        n = len(vobject.frames) if vobject is not None else 1
        self._refresh_frame_ranges(vobject)
        try:
            self.spin_frame.set_value(min(int(self.vm_session.get_frame() or 0), n - 1))
        except Exception:
            self.spin_frame.set_value(0)
        self.combo_ligand.remove_all()
        if vobject is not None and len(vobject.frames):
            coords = self._coords(vobject)
            if coords is not None:
                s = IX.structure_from_vobject(vobject, coords)
                for key in sorted(IX.residue_groups(s)):
                    self.combo_ligand.append_text(key)
                if self.combo_ligand.get_model() is not None and len(self.combo_ligand.get_model()) > 0:
                    self.combo_ligand.set_active(0)

    def _coords(self, vobject):
        import numpy as np
        f = int(self.spin_frame.get_value())
        if not 0 <= f < len(vobject.frames):
            return None
        return np.asarray(vobject.frames[f], dtype=float).reshape(-1, 3)

    def _vobject(self, quiet=False):
        try:
            return self.vm_session.vm_objects_dic[self.coordinates_combobox.get_vobject_id()]
        except Exception:
            if quiet:
                return None
            raise ValueError("Choose a system and an object.")

    # ------------------------------------------------------------------ analysis
    def analyse(self):
        vobject = self._vobject()
        ligand, atoms = self._ligand_arguments(vobject)
        self.label_status.set_text("Analysing...")
        while Gtk.events_pending():
            Gtk.main_iteration_do(False)
        result, s, mask = IX.analyse_vobject(vobject, frame=int(self.spin_frame.get_value()),
                                             ligand=ligand, options=self._options(), atoms=atoms)
        self.result = result
        self.schematic = IX.schematic(s, mask, result)
        self.residue_pos = {}
        self.atom_pos = {}
        self.map_vobject = vobject
        self._set_frame_range(1)
        self.combo_map.set_active(0)
        self.report = IX.report_text(result, {"system": self._system_name(), "object": vobject.name,
                                              "frame": result["frame"]})
        self.text.get_buffer().set_text(self.report)
        self.drawing.queue_draw()
        counts = {}
        for c in result["contacts"]:
            counts[c["type"]] = counts.get(c["type"], 0) + 1
        self.label_status.set_text("  ".join("{}: {}".format(EDGE_STYLE[k]["label"], v)
                                            for k, v in sorted(counts.items())) or "No interaction found")

    def analyse_trajectory(self):
        vobject = self._vobject()
        self._refresh_frame_ranges(vobject)
        ligand, atoms = self._ligand_arguments(vobject)
        first, last = int(self.spin_first.get_value()), int(self.spin_last.get_value())
        step = int(self.spin_step.get_value())

        def progress(done, total):
            self.label_status.set_text("Trajectory: frame {} of {}...".format(done + 1, total))
            while Gtk.events_pending():
                Gtk.main_iteration_do(False)

        traj = IX.analyse_trajectory(vobject, ligand=ligand, first=first, last=last, step=step,
                                     options=self._options(), progress=progress, atoms=atoms)
        self.result = traj
        self.trajectory_vobject = vobject
        self.label_trajectory.set_text("{} frames, {} contacts. Save or copy the full report below.".format(
            traj["n_frames"], len(traj["contacts"])))
        self.extra_series = []
        self.clusters_cache = None
        self._fill_timeline(traj)
        self.schematic = IX.schematic(traj["structure"], traj["mask"], traj)
        self.residue_pos = {}
        self.atom_pos = {}
        self.map_vobject = vobject
        self._refresh_trajectory_text()
        self._set_frame_range(traj["n_frames"])
        self._set_window_defaults(traj)
        self.drawing.queue_draw()
        self.label_status.set_text("Average of {} frames: {} contacts".format(traj["n_frames"], len(traj["contacts"])))

    def _set_frame_range(self, n):
        old = int(round(self.scale_frame.get_value()))
        self._syncing = True
        try:
            self.scale_frame.set_range(0, max(0, n - 1))
            self.scale_frame.set_value(min(old, max(0, n - 1)))
        finally:
            self._syncing = False
        self._update_mode_widgets()

    def _set_window_defaults(self, traj):
        """The window starts with the first analysed frames (about five) until the user changes it."""
        frames = traj["frames"]
        self._syncing = True
        try:
            self.spin_win_from.set_range(frames[0], frames[-1])
            self.spin_win_to.set_range(frames[0], frames[-1])
            self.spin_win_from.set_value(frames[0])
            self.spin_win_to.set_value(frames[min(len(frames) - 1, 4)])
        finally:
            self._syncing = False
        self._on_window_spin(None)

    def _system_name(self):
        try:
            e_id = self.p_session.active_id
            return str(getattr(self.p_session.psystem[e_id], "label", "") or e_id)
        except Exception:
            return ""

    def _on_draw(self, widget, cr):
        if self.schematic is None:
            cr.set_source_rgb(0.97, 0.97, 0.97)
            cr.paint()
            cr.set_source_rgb(0.4, 0.4, 0.4)
            cr.select_font_face("Sans")
            cr.set_font_size(13)
            cr.move_to(20, 40)
            cr.show_text("Choose an object and a ligand, then Analyse.")
            return False
        width = widget.get_allocated_width()
        height = widget.get_allocated_height()
        title = "{} - {}".format(self.result["ligand"]["name"], self.result["ligand"]["formula"])
        mode = self._map_mode()
        if self._traj() is not None:
            if mode == "frame":
                title += "  -  frame {}".format(self.result["frames"][int(round(self.scale_frame.get_value()))])
            elif mode == "window":
                first, last = self._window_positions()
                if first is not None:
                    title += "  -  average of frames {}-{}".format(self.result["frames"][first],
                                                                  self.result["frames"][last])
            else:
                title += "  -  average of all frames"
        self.map_geometry = draw_schematic(cr, self._map_schematic(), width, height, title,
                                           hidden=self._hidden_types(), residue_xy=self.residue_pos,
                                           atom_xy=self.atom_pos, atom_colors=self._atom_colors(),
                                           zoom=self.zoom, pan=self.pan)
        return False

    # ------------------------------------------------------------------ output
    def save_report(self):
        if not self.report:
            raise ValueError("Analyse first.")
        dialog = Gtk.FileChooserDialog(title="Save the interactions report", parent=self.window,
                                       action=Gtk.FileChooserAction.SAVE)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_SAVE, Gtk.ResponseType.OK)
        dialog.set_current_name("ligplot_{}.txt".format(self.result["ligand"]["name"].replace(" ", "_")))
        path = dialog.get_filename() if dialog.run() == Gtk.ResponseType.OK else None
        dialog.destroy()
        if not path:
            return
        with open(path, "w") as handle:
            handle.write(self.report)
        self._message("Report written:\n{}".format(path))

    def copy_report(self):
        if not self.report:
            raise ValueError("Analyse first.")
        Gtk.Clipboard.get(Gdk.SELECTION_CLIPBOARD).set_text(self.report, -1)
        self.label_status.set_text("Report copied.")

    def export_image(self):
        if self.schematic is None:
            raise ValueError("Analyse first.")
        dialog = Gtk.FileChooserDialog(title="Export the drawing (.png or .svg)", parent=self.window,
                                       action=Gtk.FileChooserAction.SAVE)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_SAVE, Gtk.ResponseType.OK)
        dialog.set_current_name("ligplot_{}.png".format(self.result["ligand"]["name"].replace(" ", "_")))
        path = dialog.get_filename() if dialog.run() == Gtk.ResponseType.OK else None
        dialog.destroy()
        if not path:
            return
        width, height = 900, 760
        title = "{} - {}".format(self.result["ligand"]["name"], self.result["ligand"]["formula"])
        if path.lower().endswith(".svg"):
            surface = cairo.SVGSurface(path, width, height)
            cr = cairo.Context(surface)
            draw_schematic(cr, self.schematic, width, height, title, atom_colors=self._atom_colors(),
                           zoom=self.zoom, pan=self.pan)
            surface.finish()
        else:
            if not path.lower().endswith(".png"):
                path += ".png"
            surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, width, height)
            cr = cairo.Context(surface)
            draw_schematic(cr, self.schematic, width, height, title, atom_colors=self._atom_colors(),
                           zoom=self.zoom, pan=self.pan)
            surface.write_to_png(path)
        self._message("Drawing written:\n{}".format(path))

    # ------------------------------------------------------------------ helpers
    def _safe(self, callback):
        try:
            callback()
        except Exception as error:
            traceback.print_exc()
            self._message(str(error))

    def _message(self, text):
        from automation import events as automation_events
        if automation_events.active():
            automation_events.record("info", text, title="Ligand Interactions")
            return
        dialog = Gtk.MessageDialog(transient_for=self.window, modal=True, message_type=Gtk.MessageType.INFO,
                                   buttons=Gtk.ButtonsType.OK, text=text)
        dialog.run()
        dialog.destroy()

    def _on_destroy(self, *_):
        self.window = None
        self.Visible = False
