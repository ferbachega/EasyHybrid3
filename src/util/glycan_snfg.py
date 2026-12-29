#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#
#  Glycans in SNFG style (Symbol Nomenclature for Glycans):
#    - recognise sugar residues by residue name and give each one its SNFG shape and colour;
#    - infer the glycosidic linkages from geometry (anomeric C1 -- or C2 for sialic acid --
#      within bonding distance of an O of another sugar) and build the glycan tree;
#    - colour the carbons of the sugars in the 3D view with the SNFG colours;
#    - draw the flat 2D SNFG diagram (matplotlib, no GTK).
#
#  The residue-name table covers the common CHARMM/GLYCAM/CHARMM-GUI names; anything else
#  is not treated as a sugar. Extend SUGARS to add more.
import math

import numpy as np

# name -> (SNFG class, marker, RGB 0..1, anomeric carbon atom name)
# Colours follow the SNFG colour code (approximate hex values noted in comments).
SUGARS = {
    # GlcNAc: blue square (#0090BC)
    "NAG": ("GlcNAc", "s", (0.00, 0.56, 0.74), "C1"),
    "NDG": ("GlcNAc", "s", (0.00, 0.56, 0.74), "C1"),
    "A2G": ("GlcNAc", "s", (0.00, 0.56, 0.74), "C1"),
    # GalNAc: yellow square (#FFD400)
    "NGA": ("GalNAc", "s", (1.00, 0.83, 0.00), "C1"),
    # Glc: blue circle (#0090BC)
    "GLC": ("Glc", "o", (0.00, 0.56, 0.74), "C1"),
    "BGC": ("Glc", "o", (0.00, 0.56, 0.74), "C1"),
    "AGLC": ("Glc", "o", (0.00, 0.56, 0.74), "C1"),
    # Man: green circle (#00A651)
    "MAN": ("Man", "o", (0.00, 0.65, 0.32), "C1"),
    "BMA": ("Man", "o", (0.00, 0.65, 0.32), "C1"),
    "AMAN": ("Man", "o", (0.00, 0.65, 0.32), "C1"),
    "MAN1": ("Man", "o", (0.00, 0.65, 0.32), "C1"),
    # Gal: yellow circle (#FFD400)
    "GAL": ("Gal", "o", (1.00, 0.83, 0.00), "C1"),
    "GLA": ("Gal", "o", (1.00, 0.83, 0.00), "C1"),
    "BGA": ("Gal", "o", (1.00, 0.83, 0.00), "C1"),
    "AGAL": ("Gal", "o", (1.00, 0.83, 0.00), "C1"),
    # Fuc: red triangle (#ED1C24)
    "FUC": ("Fuc", "^", (0.93, 0.11, 0.14), "C1"),
    "FUL": ("Fuc", "^", (0.93, 0.11, 0.14), "C1"),
    "AFL": ("Fuc", "^", (0.93, 0.11, 0.14), "C1"),
    # Neu5Ac: purple diamond (#A54399); anomeric carbon is C2
    "SIA": ("Neu5Ac", "D", (0.65, 0.26, 0.60), "C2"),
    "NGC": ("Neu5Ac", "D", (0.65, 0.26, 0.60), "C2"),
    # Xyl: orange star (#F47920)
    "XYP": ("Xyl", "*", (0.96, 0.47, 0.13), "C1"),
    "XYL": ("Xyl", "*", (0.96, 0.47, 0.13), "C1"),
}

UNKNOWN_COLOUR = (0.6, 0.6, 0.6)
LINK_DISTANCE = 1.9   # A: anomeric C .. glycosidic O


def sugar_info(resn):
    """(SNFG class, marker, colour, anomeric atom) of a residue name, or None."""
    return SUGARS.get(str(resn).strip().upper())


def _residue_key(atom):
    residue = getattr(atom, "residue", None)
    chain = getattr(atom, "chain", None)
    chain_name = chain if isinstance(chain, str) else (getattr(chain, "name", None) or "")
    return (str(chain_name), getattr(residue, "index", None), getattr(residue, "name", None))


def find_sugars(vobject, frame=None):
    """Sugar residues of a vismol object.

    Returns a list of dicts: key, resn, resi, chain, cls, marker, colour, anomeric (atom),
    atoms (list of atoms of the residue), coords (anomeric carbon xyz), position (ring centre).
    """
    grouped = {}
    for atom in vobject.atoms.values():
        key = _residue_key(atom)
        if key[2] is None or sugar_info(key[2]) is None:
            continue
        grouped.setdefault(key, []).append(atom)

    sugars = []
    for key, atoms in grouped.items():
        cls, marker, colour, anomeric_name = sugar_info(key[2])
        anomeric = next((a for a in atoms if a.name.strip().upper() == anomeric_name), None)
        if anomeric is None:
            continue   # not a complete sugar (e.g. a fragment); skip rather than guess
        coords = np.asarray(anomeric.coords(frame), dtype=float)
        ring = np.array([np.asarray(a.coords(frame), dtype=float) for a in atoms])
        sugars.append({
            "key": key,
            "resn": key[2],
            "resi": key[1],
            "chain": key[0],
            "cls": cls,
            "marker": marker,
            "colour": colour,
            "anomeric": anomeric,
            "atoms": atoms,
            "coords": coords,
            "position": ring.mean(axis=0),
        })
    sugars.sort(key=lambda s: (s["chain"], s["resi"] or 0))
    return sugars


def find_linkages(sugars, frame=None):
    """Glycosidic links from geometry.

    A link parent -> child exists when an O atom of the parent sits within LINK_DISTANCE of
    the child's anomeric carbon. Returns a list of dicts: parent (index), child (index),
    position (the O locant, e.g. 4 for O4 -> "1-4"), distance.
    """
    links = []
    for ci, child in enumerate(sugars):
        best = None
        for pi, parent in enumerate(sugars):
            if pi == ci:
                continue
            for atom in parent["atoms"]:
                if atom.name.strip().upper()[:1] != "O":
                    continue
                d = float(np.linalg.norm(np.asarray(atom.coords(frame), dtype=float) - child["coords"]))
                if d <= LINK_DISTANCE and (best is None or d < best["distance"]):
                    digits = "".join(ch for ch in atom.name if ch.isdigit())
                    best = {"parent": pi, "child": ci, "position": int(digits) if digits else None,
                            "distance": d}
        if best is not None:
            links.append(best)
    return links


def build_tree(sugars, links):
    """Roots (reducing ends) and children lists. A sugar with two parents keeps the closest
    (already filtered by find_linkages: one link per child)."""
    parent_of = {}
    for link in links:
        parent_of.setdefault(link["child"], link)
    children = {i: [] for i in range(len(sugars))}
    for child, link in parent_of.items():
        children[link["parent"]].append(child)
    roots = [i for i in range(len(sugars)) if i not in parent_of]
    return roots, children, parent_of


def layout(sugars, roots, children):
    """2D positions: leaves get consecutive x, parents centred over their children, depth -> y."""
    x = {}
    depth = {}
    counter = [0]

    def place(node, level):
        depth[node] = level
        kids = children.get(node, [])
        if not kids:
            x[node] = float(counter[0])
            counter[0] += 1
        else:
            for kid in kids:
                place(kid, level + 1)
            x[node] = float(np.mean([x[k] for k in kids]))

    for root in roots:
        place(root, 0)
        counter[0] += 1   # gap between separate glycans
    return {i: (x[i], -depth[i]) for i in x}


def snfg_tree(vobject, frame=None):
    """Everything the GUI and the API need: sugars, linkages, tree roots and 2D positions."""
    sugars = find_sugars(vobject, frame)
    links = find_linkages(sugars, frame)
    roots, children, parent_of = build_tree(sugars, links)
    positions = layout(sugars, roots, children) if sugars else {}
    return {"sugars": sugars, "links": links, "roots": roots, "children": children,
            "parent_of": parent_of, "positions": positions}


def carbon_colour_groups(tree):
    """[(atom indexes, colour), ...]: the carbons of each sugar with its SNFG colour.

    One group per sugar, because the viewer's set_color_by_index() applies one colour per call.
    """
    groups = []
    for sugar in tree["sugars"]:
        indexes = [atom.index for atom in sugar["atoms"] if atom.symbol == "C"]
        if indexes:
            groups.append((indexes, list(sugar["colour"])))
    return groups


def draw_diagram(tree, path, width_in=7.0, height_in=5.0, dpi=200):
    """Writes the 2D SNFG diagram to `path` (PNG). Returns the path."""
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    fig = Figure(figsize=(width_in, height_in), dpi=dpi, facecolor="white")
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(111)
    ax.set_axis_off()
    sugars, positions = tree["sugars"], tree["positions"]

    for link in tree["links"]:
        if link["parent"] in positions and link["child"] in positions:
            (x0, y0), (x1, y1) = positions[link["parent"]], positions[link["child"]]
            ax.plot([x0, x1], [y0, y1], color="#444444", lw=1.2, zorder=1)
            mx, my = (x0 + x1) / 2, (y0 + y1) / 2
            label = "{}-{}".format(
                "2" if sugars[link["child"]]["cls"] == "Neu5Ac" else "1",
                link["position"] if link["position"] is not None else "?")
            ax.text(mx + 0.08, my, label, fontsize=8, color="#333333", ha="left", va="center", zorder=3)

    for i, sugar in enumerate(sugars):
        if i not in positions:
            continue
        x, y = positions[i]
        ax.scatter([x], [y], marker=sugar["marker"], s=520, color=sugar["colour"],
                   edgecolors="black", linewidths=0.8, zorder=2)
        ax.text(x, y - 0.28, "{} {}".format(sugar["resn"], sugar["resi"]), fontsize=8,
                ha="center", va="top", zorder=3)

    if positions:
        xs = [p[0] for p in positions.values()]
        ys = [p[1] for p in positions.values()]
        ax.set_xlim(min(xs) - 0.8, max(xs) + 0.8)
        ax.set_ylim(min(ys) - 0.9, max(ys) + 0.6)
    ax.set_title("Glycan (SNFG) diagram: {} sugar(s), {} linkage(s)".format(
        len(sugars), len(tree["links"])), fontsize=10)
    fig.savefig(path, dpi=dpi, facecolor="white", bbox_inches="tight")
    return path
