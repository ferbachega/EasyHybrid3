"""Protein-ligand interactions for the LigPlot-style analysis (Analysis > Ligand Interactions).

Pure numpy + networkx, no GUI, so the same functions serve the window, the automation API and the
tests. The input is a set of arrays (see ``structure_from_vobject`` for the EasyHybrid adapter).

Interactions found between the ligand (one residue group chosen by the user) and the rest of the
protein:

* hydrogen bond: donor D (N/O with an H) to acceptor A (N/O), D...A <= ``hbond_distance``; with the
  H present the angle D-H...A must be >= ``hbond_angle``. Without H the angle is not checked and the
  contact says so.
* salt bridge: a charged group of the protein (Lys NZ, Arg NH1/NH2/NE, Asp OD1/OD2, Glu OE1/OE2)
  and an opposite charge of the ligand (its formal charge), N...O <= ``salt_distance``. A salt
  bridge replaces the H-bond of the same pair.
* pi stacking: aromatic rings of the protein (Phe, Tyr, Trp, His, by atom names) and of the ligand
  (5- or 6-membered, planar, C/N/O/S), centroid distance <= ``pi_distance`` and normal angle <=
  ``pi_angle``.
* hydrophobic contact: two apolar atoms (carbon with no N/O/S neighbour, or a halogen) at
  <= ``hydrophobic_distance``.

Limits, stated in the report: bonds are inferred from distances (covalent radii), so a missing H
disables the angle check and the H-bond donors of a ligand without H; ligand charges come from the
formal charge of the atoms; ring planarity is a proxy for aromaticity.
"""

import datetime

import itertools
import math

import numpy as np

try:
    import networkx as nx
except ImportError:          # pragma: no cover - networkx is in requirements.txt
    nx = None

DEFAULTS = {"hbond_distance": 3.5, "hbond_angle": 120.0, "salt_distance": 4.0,
            "pi_distance": 5.5, "pi_angle": 30.0, "hydrophobic_distance": 4.5,
            "extended_distance": 3.8, "polar_distance": 3.5,
            "reactive_distance": 2.5, "reactive_track": 4.0}
# . extended hydrogen bonds: (donor, acceptor) element pairs; the id is e.g. "N-H...Cl" (fluorine is too weak)
EXTENDED_PRESETS = [("N", "CL"), ("N", "BR"), ("N", "I"), ("N", "S"),
                    ("O", "CL"), ("O", "BR"), ("O", "S"),
                    ("C", "CL"), ("C", "BR"), ("C", "S"), ("C", "O"), ("C", "N")]
# . the interaction families a user can switch on and off (the keys of options["disabled"] are these)
FAMILIES = ["hbond", "hbond_extended", "polar", "salt_bridge", "pi_stacking", "hydrophobic", "custom", "reactive"]


def extended_id(donor, acceptor):
    return "{}-H...{}".format(donor.capitalize(), acceptor.capitalize())

# . covalent radii (A), Cordero et al. 2008, for the bond graph
COVALENT = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "P": 1.07, "S": 1.05,
            "CL": 1.02, "BR": 1.20, "I": 1.39, "SE": 1.20, "B": 0.84, "SI": 1.11}
BOND_FACTOR = 1.15
METAL_RADIUS = 1.4
HALOGENS = {"F", "CL", "BR", "I"}

# . side chain atoms by residue name, used when a protein has no H (and for the charges and rings)
PROTEIN_DONORS = {("SER", "OG"), ("THR", "OG1"), ("TYR", "OH"), ("ASN", "ND2"), ("GLN", "NE2"),
                  ("HIS", "ND1"), ("HIS", "NE2"), ("LYS", "NZ"), ("ARG", "NE"), ("ARG", "NH1"),
                  ("ARG", "NH2"), ("TRP", "NE1")}
PROTEIN_ACCEPTORS = {("HIS", "ND1"), ("HIS", "NE2"), ("ASN", "OD1"), ("GLN", "OE1"), ("ASP", "OD1"),
                     ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2"), ("SER", "OG"), ("THR", "OG1"),
                     ("TYR", "OH")}
POSITIVE = {("LYS", "NZ"), ("ARG", "NH1"), ("ARG", "NH2"), ("ARG", "NE")}
NEGATIVE = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
RINGS = {"PHE": [["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]],
         "TYR": [["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]],
         "HIS": [["CG", "ND1", "CD2", "CE1", "NE2"]],
         "TRP": [["CG", "CD1", "CD2", "NE1", "CE2"], ["CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"]]}


def _element(symbol, name):
    s = (symbol or "").strip().upper()
    if not s:
        s = "".join(ch for ch in (name or "") if ch.isalpha())[:1].upper()
    return s


def _radius(element):
    return COVALENT.get(element, METAL_RADIUS)


def _pair_distances(a, b):
    """(len(a), len(b)) matrix of distances, computed in blocks to keep memory small."""
    out = np.empty((len(a), len(b)))
    for start in range(0, len(a), 1024):
        block = a[start:start + 1024]
        out[start:start + 1024] = np.sqrt(((block[:, None, :] - b[None, :, :]) ** 2).sum(axis=2))
    return out


class Structure:
    """Atoms of the complex as arrays. Index i is the 0-based atom position in the object."""

    def __init__(self, coords, elements, names, residue_keys, residue_names, residue_numbers,
                 chains, is_protein, formal_charges):
        self.coords = np.asarray(coords, dtype=float).reshape(-1, 3)
        n = len(self.coords)
        self.elements = list(elements)
        self.names = list(names)
        self.residue_keys = list(residue_keys)          # "ASP 45 A"
        self.residue_names = list(residue_names)
        self.residue_numbers = list(residue_numbers)
        self.chains = list(chains)
        self.is_protein = np.asarray(is_protein, dtype=bool)
        self.formal_charges = np.asarray(formal_charges, dtype=int)
        if not all(len(x) == n for x in (self.elements, self.names, self.residue_keys, self.is_protein,
                                         self.formal_charges)):
            raise ValueError("All the atom arrays must have one entry per coordinate.")
        self.bonds = self._bond_lists()
        self.bond_orders = None     # {(a, b): order} with a < b, from the object when it has them

    def _bond_lists(self):
        n = len(self.coords)
        bonds = [[] for _ in range(n)]
        radii = np.array([_radius(e) for e in self.elements])
        for start in range(0, n, 1024):
            block = self.coords[start:start + 1024]
            d = _pair_distances(block, self.coords)
            limit = BOND_FACTOR * (radii[start:start + 1024, None] + radii[None, :])
            rows, cols = np.where((d <= limit) & (d > 0.01))
            for r, c in zip(rows, cols):
                i = start + r
                if i != c:
                    bonds[i].append(int(c))
        return bonds

    def hydrogens_of(self, i):
        return [j for j in self.bonds[i] if self.elements[j] == "H"]

    def heavy_neighbours(self, i):
        return [j for j in self.bonds[i] if self.elements[j] != "H"]


def _is_apolar(s, i):
    e = s.elements[i]
    if e in HALOGENS:
        return True
    if e != "C":
        return False
    return not any(s.elements[j] in ("N", "O", "S") for j in s.bonds[i])


def _protein_key(s, i):
    return (s.residue_names[i].upper(), (s.names[i] or "").upper())


def _donor_info(s, i):
    """(is_donor, [H indices]) for a heavy atom, from its H or from the protein tables."""
    if s.elements[i] not in ("N", "O"):
        return False, []
    hs = s.hydrogens_of(i)
    if hs:
        return True, hs
    if s.is_protein[i] and s.elements[i] == "N" and s.names[i].upper() == "N" \
            and s.residue_names[i].upper() != "PRO":
        return True, []
    if s.is_protein[i] and _protein_key(s, i) in PROTEIN_DONORS:
        return True, []
    return False, []


def _acceptor_info(s, i):
    """Any O is an acceptor. N is one for ligands and for the ring N of His; the other protein
    N (backbone, Lys, Arg, Asn/Gln amides) are donors only."""
    if s.elements[i] == "O":
        return True
    if s.elements[i] == "N":
        if s.is_protein[i]:
            return _protein_key(s, i) in (("HIS", "ND1"), ("HIS", "NE2"))
        return True
    return False


def protein_rings(s):
    """Aromatic rings of the protein: list of (label, [atom indices])."""
    rings = []
    by_residue = {}
    for i in range(len(s.coords)):
        if s.is_protein[i]:
            by_residue.setdefault(s.residue_keys[i], {})[s.names[i].upper()] = i
    for key, atoms in by_residue.items():
        resname = key.split()[0].upper()
        for ring in RINGS.get(resname, []):
            members = [atoms[n] for n in ring if n in atoms]
            if len(members) == len(ring):
                rings.append(("{} ring".format(key), members))
    return rings


def ligand_rings(s, ligand):
    """Planar 5/6-membered rings of the ligand (C, N, O, S atoms), from its bond graph."""
    if nx is None:
        return []
    graph = nx.Graph()
    members = [int(i) for i in np.where(ligand)[0] if s.elements[i] != "H"]
    graph.add_nodes_from(members)
    for i in members:
        for j in s.heavy_neighbours(i):
            if ligand[j]:
                graph.add_edge(i, j)
    rings = []
    for cycle in nx.minimum_cycle_basis(graph):
        if len(cycle) not in (5, 6):
            continue
        if any(s.elements[i] not in ("C", "N", "O", "S") for i in cycle):
            continue
        pts = s.coords[cycle]
        centred = pts - pts.mean(axis=0)
        normal = np.linalg.svd(centred)[2][2]
        deviation = np.abs(centred @ normal).max()
        if deviation <= 0.1:
            rings.append(list(cycle))
    return rings


def _ring_centroid_normal(coords, members):
    pts = coords[members]
    centroid = pts.mean(axis=0)
    normal = np.linalg.svd(pts - centroid)[2][2]
    return centroid, normal


def _angle(u, v):
    """Angle between two vectors, degrees, 0..180 (the D-H...A angle needs the obtuse side)."""
    cos = float(np.dot(u, v)) / (np.linalg.norm(u) * np.linalg.norm(v) + 1e-12)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def _plane_angle(u, v):
    """Angle between two plane normals: sign-free, 0..90 degrees."""
    cos = abs(float(np.dot(u, v))) / (np.linalg.norm(u) * np.linalg.norm(v) + 1e-12)
    return math.degrees(math.acos(min(1.0, cos)))


def analyse(s, ligand, options=None):
    """Interactions of the ligand (boolean mask over the atoms) with the protein.

    Returns a dict: contacts (list of dicts), residues (per protein residue), ligand (summary),
    rings, notes, options.
    """
    opt = dict(DEFAULTS)
    opt.update(options or {})
    ligand = np.asarray(ligand, dtype=bool)
    if not ligand.any():
        raise ValueError("The ligand has no atoms.")
    protein = s.is_protein & ~ligand
    lig_idx = np.where(ligand)[0]
    rec_idx = np.where(protein)[0]
    if len(rec_idx) == 0:
        raise ValueError("No protein atoms: the complex needs a receptor.")
    notes = []
    has_h_ligand = any(s.elements[i] == "H" for i in lig_idx)
    has_h_protein = any(s.elements[i] == "H" for i in rec_idx)
    if not has_h_ligand:
        notes.append("The ligand has no hydrogens: its H-bond donors were not counted.")
    if not has_h_protein:
        notes.append("The protein has no hydrogens: H-bond donors come from the residue table and the "
                     "D-H...A angle was not checked.")
    dist = _pair_distances(s.coords[lig_idx], s.coords[rec_idx])
    contacts = []
    salt_pairs = set()
    hbond_pairs = set()
    ext_pairs = set()

    # . salt bridges (take precedence over the H-bond of the same pair)
    disabled = set(opt.get("disabled") or [])
    on = lambda kind: kind not in disabled
    for a_pos, b_pos in (np.argwhere(dist <= opt["salt_distance"]) if on("salt_bridge") else []):
        i, j = lig_idx[a_pos], rec_idx[b_pos]
        d = dist[a_pos, b_pos]
        key_j = _protein_key(s, j)
        opposite = (s.formal_charges[i] < 0 and key_j in POSITIVE) or \
                   (s.formal_charges[i] > 0 and key_j in NEGATIVE)
        if not opposite:
            continue
        salt_pairs.add((i, j))
        contacts.append(_contact("salt_bridge", s, i, j, d, None, "charged groups"))

    # . hydrogen bonds: ligand donor -> protein acceptor, and protein donor -> ligand acceptor
    for a_pos, b_pos in (np.argwhere(dist <= opt["hbond_distance"]) if on("hbond") else []):
        i, j = lig_idx[a_pos], rec_idx[b_pos]
        d = dist[a_pos, b_pos]
        if (i, j) in salt_pairs:
            continue
        both_polar = s.elements[i] in ("N", "O") and s.elements[j] in ("N", "O")
        if not both_polar:
            continue
        donor_i, hs_i = _donor_info(s, i)
        donor_j, hs_j = _donor_info(s, j)
        if donor_i and _acceptor_info(s, j):
            direction, donor, acceptor, hs = "ligand donor", i, j, hs_i
        elif donor_j and _acceptor_info(s, i):
            direction, donor, acceptor, hs = "protein donor", j, i, hs_j
        else:
            continue
        angle = None
        if hs:
            angle = max(_angle(s.coords[donor] - s.coords[h], s.coords[acceptor] - s.coords[h]) for h in hs)
            if angle < opt["hbond_angle"]:
                continue
        contacts.append(_contact("hbond", s, i, j, d, angle, direction))
        hbond_pairs.add((i, j))

    # . extended hydrogen bonds (N-H...Cl, C-H...N, ...): the enabled (donor, acceptor) pairs
    ext_rules = set()
    for donor, acceptor in EXTENDED_PRESETS:
        if opt.get("extended") is None or extended_id(donor, acceptor) in opt["extended"]:
            ext_rules.add((donor, acceptor))
    for a_pos, b_pos in (np.argwhere(dist <= opt["extended_distance"]) if on("hbond_extended") and ext_rules else []):
        i, j = lig_idx[a_pos], rec_idx[b_pos]
        if (i, j) in salt_pairs or (i, j) in hbond_pairs:
            continue
        d = dist[a_pos, b_pos]
        found = _extended(s, i, j, opt, ext_rules)          # ligand donor, protein acceptor
        if found is None:
            found = _extended(s, j, i, opt, ext_rules)      # protein donor, ligand acceptor
        if found is None:
            continue
        _, donor, acceptor, _, angle = found
        note = extended_id(s.elements[donor], s.elements[acceptor])
        contacts.append(_contact("hbond_extended", s, i, j, d, angle, note))   # always (ligand, protein)
        ext_pairs.add((i, j))

    # . custom criteria (advanced): any donor/acceptor elements, with or without an H on the donor
    for rule in opt.get("custom_rules") or []:
        if not rule.get("enabled", True) or not on("custom"):
            continue
        donors = {e.upper() for e in rule["donors"]}
        acceptors = {e.upper() for e in rule["acceptors"]}
        for a_pos, b_pos in np.argwhere(dist <= rule["distance"]):
            i, j = lig_idx[a_pos], rec_idx[b_pos]
            for donor_atom, acc in ((i, j), (j, i)):
                if s.elements[donor_atom] not in donors or s.elements[acc] not in acceptors:
                    continue
                hs = s.hydrogens_of(donor_atom)
                if rule.get("need_h", True) and not hs:
                    continue
                angle = None
                if hs:
                    angle = max(_angle(s.coords[donor_atom] - s.coords[h], s.coords[acc] - s.coords[h]) for h in hs)
                    if angle < rule.get("angle", 120.0):
                        continue
                contacts.append(_contact("custom", s, i, j, dist[a_pos, b_pos], angle, rule["id"]))
                break

    # . polar contacts: N/O/S pairs close enough that are not a salt bridge or an H-bond (a bent H-bond,
    #   or a ligand N/O without an H, so it cannot donate)
    for a_pos, b_pos in (np.argwhere(dist <= opt["polar_distance"]) if on("polar") else []):
        i, j = lig_idx[a_pos], rec_idx[b_pos]
        if (i, j) in salt_pairs or (i, j) in hbond_pairs or (i, j) in ext_pairs:
            continue
        if s.elements[i] not in POLAR_ELEMENTS or s.elements[j] not in POLAR_ELEMENTS:
            continue
        if s.elements[i] not in ("N", "O") and s.elements[j] not in ("N", "O"):
            continue
        contacts.append(_contact("polar", s, i, j, dist[a_pos, b_pos], None,
                                 "{}...{}".format(s.elements[i].capitalize(), s.elements[j].capitalize())))

    # . pi stacking
    rings_l = ligand_rings(s, ligand) if on("pi_stacking") else []
    rings_p = protein_rings(s) if on("pi_stacking") else []
    for li, lring in enumerate(rings_l):
        cl, nl = _ring_centroid_normal(s.coords, lring)
        for label, pring in rings_p:
            cp, np_ = _ring_centroid_normal(s.coords, pring)
            d = float(np.linalg.norm(cl - cp))
            if d > opt["pi_distance"]:
                continue
            ang = _plane_angle(nl, np_)
            if ang > opt["pi_angle"]:
                continue
            contacts.append({"type": "pi_stacking", "ligand_atoms": [s.names[k] for k in lring],
                             "ligand_index": [int(k) for k in lring], "ligand_label": "ring {}".format(li + 1),
                             "residue": label.replace(" ring", ""), "receptor_atoms": [s.names[k] for k in pring],
                             "receptor_index": [int(k) for k in pring], "distance": round(d, 2),
                             "angle": round(ang, 1), "note": "ring centroids"})

    # . hydrophobic contacts
    lig_apolar = [i for i in lig_idx if _is_apolar(s, i)]
    rec_apolar = [j for j in rec_idx if _is_apolar(s, j)]
    if lig_apolar and rec_apolar and on("hydrophobic"):
        hd = _pair_distances(s.coords[lig_apolar], s.coords[rec_apolar])
        for a_pos, b_pos in np.argwhere(hd <= opt["hydrophobic_distance"]):
            contacts.append(_contact("hydrophobic", s, lig_apolar[a_pos], rec_apolar[b_pos],
                                     hd[a_pos, b_pos], None, "apolar carbon/halogen"))

    residues = _per_residue(s, contacts)
    ligand_info = _ligand_summary(s, lig_idx)
    return {"contacts": contacts, "residues": residues, "ligand": ligand_info,
            "rings": {"ligand": len(rings_l), "protein": len(rings_p)}, "notes": notes, "options": opt}


POLAR_ELEMENTS = {"N", "O", "S"}


def _extended(s, donor_atom, acceptor_atom, opt, rules):
    """(direction, donor, acceptor, hs, angle) of an extended H-bond with the donor on donor_atom
    (ligand side for the first call), or None. The donor is N/O/S/C with an H; the acceptor a
    halogen/S, or N/O when the donor is a C-H. The angle D-H...A must reach hbond_angle."""
    if s.elements[donor_atom] not in ("N", "O", "S", "C"):
        return None
    hs = s.hydrogens_of(donor_atom)
    if not hs:
        return None
    acc = acceptor_atom
    if (s.elements[donor_atom], s.elements[acc]) not in rules:
        return None
    angle = max(_angle(s.coords[donor_atom] - s.coords[h], s.coords[acc] - s.coords[h]) for h in hs)
    if angle < opt["hbond_angle"]:
        return None
    return ("ligand donor", donor_atom, acc, hs, angle)


def _contact(kind, s, i, j, d, angle, note):
    return {"type": kind, "ligand_atoms": [s.names[i]], "ligand_index": [int(i)],
            "ligand_label": s.names[i],
            "residue": s.residue_keys[j], "receptor_atoms": [s.names[j]], "receptor_index": [int(j)],
            "distance": round(float(d), 2), "angle": None if angle is None else round(float(angle), 1),
            "note": note}


def _per_residue(s, contacts):
    out = {}
    for c in contacts:
        key = c["residue"]
        entry = out.setdefault(key, {"hbond": 0, "salt_bridge": 0, "pi_stacking": 0, "hydrophobic": 0,
                                     "hbond_extended": 0, "polar": 0, "closest": None, "ligand_atoms": set()})
        entry[c["type"]] = entry.get(c["type"], 0) + 1
        entry["ligand_atoms"].update(c["ligand_atoms"])
        if entry["closest"] is None or c["distance"] < entry["closest"]:
            entry["closest"] = c["distance"]
    for entry in out.values():
        entry["ligand_atoms"] = sorted(entry["ligand_atoms"])
    return out


def _ligand_summary(s, lig_idx):
    counts = {}
    for i in lig_idx:
        e = s.elements[i]
        counts[e] = counts.get(e, 0) + 1
    heavy = sum(1 for i in lig_idx if s.elements[i] != "H")
    charge = int(sum(s.formal_charges[i] for i in lig_idx))
    names = sorted({s.residue_keys[i] for i in lig_idx})
    return {"name": names[0] if names else "", "atoms": len(lig_idx), "heavy_atoms": heavy,
            "formula": "".join("{}{}".format(e.capitalize(), counts[e] if counts[e] > 1 else "")
                               for e in sorted(counts, key=lambda x: (x != "C", x != "H", x))),
            "charge": charge}


def residue_groups(s):
    """Non-protein residues with more than one atom (ligands), as {key: atom count}. Ions and water
    are left out. The key is the residue label used by ``ligand_mask``."""
    groups = {}
    for i in range(len(s.coords)):
        if s.is_protein[i]:
            continue
        key = s.residue_keys[i]
        groups[key] = groups.get(key, 0) + 1
    return {k: v for k, v in groups.items() if v > 1 and not k.upper().startswith("HOH")}


def ligand_mask(s, key):
    return np.array([rk == key for rk in s.residue_keys], dtype=bool)


def report_text(result, meta=None):
    """Plain-text report of the findings (what the window shows and what is saved)."""
    meta = dict(meta or {})
    lig = result["ligand"]
    contacts = result["contacts"]
    lines = []
    add = lines.append
    add("LIGAND INTERACTIONS REPORT")
    add("=" * 60)
    add("Date:       {}".format(meta.get("date", datetime.date.today().isoformat())))
    if meta.get("system"):
        add("System:     {}".format(meta["system"]))
    if meta.get("object"):
        add("Object:     {}  frame {}".format(meta["object"], meta.get("frame", 0)))
    add("Ligand:     {}  ({} atoms, {} heavy, formula {}, charge {:+d})".format(
        lig["name"], lig["atoms"], lig["heavy_atoms"], lig["formula"], lig["charge"]))
    o = result["options"]
    add("Criteria:   H-bond <= {:.2f} A, angle >= {:.0f} deg; salt bridge <= {:.2f} A; pi-stacking <= {:.2f} A, "
        "normal angle <= {:.0f} deg; hydrophobic <= {:.2f} A".format(
            o["hbond_distance"], o["hbond_angle"], o["salt_distance"], o["pi_distance"], o["pi_angle"],
            o["hydrophobic_distance"]))
    add("")

    kinds = {"hbond": "Hydrogen bonds", "hbond_extended": "Extended H-bonds (halogen/S, C-H)",
             "salt_bridge": "Salt bridges", "pi_stacking": "Pi stacking", "hydrophobic": "Hydrophobic contacts",
             "polar": "Polar contacts (no H-bond geometry)", "custom": "Custom criteria",
             "reactive": "Reactive contacts (bond formed, broken or changed order)"}
    by_type = {k: [c for c in contacts if c["type"] == k] for k in kinds}
    residues = sorted({c["residue"] for c in contacts})
    add("FINDINGS")
    add("-" * 60)
    if not contacts:
        add("No interaction was found with the current criteria.")
    else:
        for k in kinds:
            if by_type[k]:
                add("- {}: {} contact(s) with {} residue(s).".format(
                    kinds[k], len(by_type[k]), len({c["residue"] for c in by_type[k]})))
        hb = sorted({c["residue"] for c in by_type["hbond"] + by_type["salt_bridge"]})
        if hb:
            add("- Polar contacts with: {}.".format(", ".join(hb)))
        hp = sorted({c["residue"] for c in by_type["hydrophobic"] + by_type["pi_stacking"]})
        if hp:
            add("- Apolar or aromatic contacts with: {}.".format(", ".join(hp)))
        closest = min(contacts, key=lambda c: c["distance"])
        add("- Closest contact: {} to {} at {:.2f} A ({}).".format(
            closest["ligand_atoms"][0], closest["residue"], closest["distance"], kinds[closest["type"]].lower()))
        add("- Residues in contact: {}.".format(len(residues)))
    add("")

    def table(title, rows, columns):
        add(title)
        add("-" * 60)
        if not rows:
            add("  none")
        else:
            add("  " + "  ".join(name.ljust(width) for name, width in columns))
            for row in rows:
                add("  " + "  ".join(str(v).ljust(width) for v, (_, width) in zip(row, columns)))
        add("")

    table("HYDROGEN BONDS", [(c["ligand_atoms"][0], c["residue"], "{:.2f}".format(c["distance"]),
                              "-" if c["angle"] is None else "{:.0f}".format(c["angle"]), c["note"])
                             for c in sorted(by_type["hbond"], key=lambda c: c["distance"])],
          [("ligand atom", 12), ("residue", 14), ("D..A (A)", 9), ("angle", 7), ("donor", 14)])
    table("EXTENDED H-BONDS", [(c["ligand_atoms"][0], c["residue"], "{:.2f}".format(c["distance"]),
                                "{:.0f}".format(c["angle"]), c["note"])
                               for c in sorted(by_type["hbond_extended"], key=lambda c: c["distance"])],
          [("ligand atom", 12), ("residue", 14), ("D..A (A)", 9), ("angle", 7), ("type", 14)])
    table("POLAR CONTACTS", [(c["ligand_atoms"][0], c["residue"], "{:.2f}".format(c["distance"]), c["note"])
                             for c in sorted(by_type["polar"], key=lambda c: c["distance"])],
          [("ligand atom", 12), ("residue", 14), ("distance (A)", 13), ("atoms", 10)])
    table("SALT BRIDGES", [(c["ligand_atoms"][0], c["residue"], "{:.2f}".format(c["distance"]))
                           for c in sorted(by_type["salt_bridge"], key=lambda c: c["distance"])],
          [("ligand atom", 12), ("residue", 14), ("N..O (A)", 9)])
    table("PI STACKING", [(c["ligand_label"], c["residue"], "{:.2f}".format(c["distance"]),
                           "{:.0f}".format(c["angle"])) for c in sorted(by_type["pi_stacking"],
                                                                        key=lambda c: c["distance"])],
          [("ligand ring", 12), ("residue", 14), ("centroids (A)", 14), ("angle", 7)])

    add("RESIDUES")
    add("-" * 60)
    res = result["residues"]
    if not res:
        add("  none")
    else:
        add("  {}  {}  {}  {}  {}  {}  {}  {}".format("residue".ljust(14), "H-bond", "ext.", "polar", "salt",
                                                    "pi", "hydroph.", "closest (A)"))
        for key in sorted(res, key=lambda k: res[k]["closest"]):
            r = res[key]
            add("  {}  {}  {}  {}  {}  {}  {}  {}".format(
                key.ljust(14), str(r["hbond"]).ljust(6), str(r.get("hbond_extended", 0)).ljust(4),
                str(r.get("polar", 0)).ljust(5), str(r["salt_bridge"]).ljust(4), str(r["pi_stacking"]).ljust(2),
                str(r["hydrophobic"]).ljust(8), "{:.2f}".format(r["closest"])))
            add("      ligand atoms: {}".format(", ".join(r["ligand_atoms"])))
    add("")
    add("NOTES")
    add("-" * 60)
    for note in result["notes"] or ["none"]:
        add("- " + note)
    add("- Bonds are inferred from distances; ring aromaticity is a planarity test (5/6 atoms, "
        "deviation <= 0.1 A).")
    add("- Hydrophobic contacts are counted atom by atom: one residue can give many.")
    return "\n".join(lines) + "\n"


def structure_from_vobject(vobject, coords):
    """Adapter from an EasyHybrid object (duck-typed: .atoms with .symbol, .name, .residue, .chain,
    .formal_charge) and its coordinates for one frame (N, 3)."""
    atoms = vobject.atoms
    indices = sorted(atoms)
    elements, names, keys, rnames, rnums, chains, prot, charges = [], [], [], [], [], [], [], []
    for i in indices:
        atom = atoms[i]
        residue = atom.residue
        chain = getattr(atom.chain, "name", "") if atom.chain is not None else ""
        rname = getattr(residue, "name", "") if residue is not None else ""
        rnum = getattr(residue, "index", 0) if residue is not None else 0
        elements.append(_element(atom.symbol, atom.name))
        names.append(str(atom.name or "").strip())
        keys.append("{} {} {}".format(rname, rnum, chain).strip())
        rnames.append(rname)
        rnums.append(rnum)
        chains.append(chain)
        prot.append(bool(residue is not None and getattr(residue, "is_protein", False)))
        charges.append(int(getattr(atom, "formal_charge", 0) or 0))
    structure = Structure(np.asarray(coords, dtype=float)[:len(indices)], elements, names, keys, rnames,
                          rnums, chains, prot, charges)
    structure.bond_orders = _object_bond_orders(vobject)
    return structure


def _object_bond_orders(vobject):
    """{(a, b): order} from the object's bond list (index_bonds, one order per pair), or None."""
    pairs = getattr(vobject, "index_bonds", None)
    orders = getattr(vobject, "bond_order_list", None)
    if pairs is None or orders is None:
        return None
    try:
        pairs = np.asarray(pairs).reshape(-1, 2)
        orders = np.asarray(orders).ravel()
    except (TypeError, ValueError):
        return None
    if len(orders) != len(pairs):
        return None
    return {(min(int(a), int(b)), max(int(a), int(b))): int(o) for (a, b), o in zip(pairs, orders)}


def _resolve_ligand(s, ligand):
    """Residue label of the ligand: the given one, or the only ligand of the structure."""
    groups = residue_groups(s)
    if not groups:
        raise ValueError("No ligand in the object (a non-protein residue with more than one atom).")
    if ligand is None:
        if len(groups) > 1:
            raise ValueError("More than one ligand: choose one of {}.".format(", ".join(sorted(groups))))
        return next(iter(groups))
    if ligand not in groups:
        raise ValueError("No ligand '{}'. Ligands: {}.".format(ligand, ", ".join(sorted(groups))))
    return ligand


def ligand_from_atoms(s, atoms):
    """Mask of a user-chosen ligand: 0-based atom indices (e.g. the atoms selected in EasyHybrid)."""
    idx = sorted({int(i) for i in atoms})
    if not idx:
        raise ValueError("The selection has no atoms.")
    n = len(s.elements)
    if idx[0] < 0 or idx[-1] >= n:
        raise ValueError("Atom indices must be between 0 and {}.".format(n - 1))
    mask = np.zeros(n, dtype=bool)
    mask[idx] = True
    return mask


def ligand_name(s, mask):
    """Label of a ligand mask: its residue when it is one residue, otherwise the atom count."""
    keys = sorted({s.residue_keys[i] for i in np.where(mask)[0]})
    if len(keys) == 1:
        return keys[0]
    return "selection of {} atoms".format(int(np.sum(mask)))


def analyse_vobject(vobject, frame=None, ligand=None, options=None, atoms=None):
    """Runs the analysis on one frame of an EasyHybrid object.

    ligand: residue label of the ligand ("LIG 301 A"); None picks the only ligand of the object.
    Returns (result, structure, ligand mask). Raises ValueError with the choices when ambiguous.
    """
    frames = vobject.frames
    if len(frames) == 0:
        raise ValueError("The object has no coordinates.")
    f = len(frames) - 1 if frame is None or int(frame) == -1 else int(frame)
    if not 0 <= f < len(frames):
        raise ValueError("The object has frames 0-{}.".format(len(frames) - 1))
    coords = np.asarray(frames[f], dtype=float).reshape(-1, 3)
    s = structure_from_vobject(vobject, coords)
    if len(coords) < len(s.elements):
        raise ValueError("The frame has fewer coordinates than the object has atoms.")
    if atoms is not None:
        mask = ligand_from_atoms(s, atoms)
    else:
        ligand = _resolve_ligand(s, ligand)
        mask = ligand_mask(s, ligand)
    result = analyse(s, mask, options)
    result["frame"] = f
    result["ligand"]["name"] = ligand_name(s, mask)
    return result, s, mask


def analyse_trajectory(vobject, ligand=None, first=0, last=None, step=1, options=None, progress=None, atoms=None):
    """Average interactions of the ligand over the frames first..last (every `step`).

    For each interaction (type, ligand atom, protein atom) the result gives the frequency (fraction
    of the analysed frames where it is present) and its mean distance over those frames; each
    residue gets the fraction of frames with any contact. The structure is the average of the
    frames' coordinates (the bonds of the first frame are used for all of them). Returns a dict:
    frames, n_frames, contacts (sorted by frequency), residues, ligand, notes, options,
    structure (average), mask.
    """
    frames = vobject.frames
    n = len(frames)
    if n == 0:
        raise ValueError("The object has no coordinates.")
    last = n - 1 if last is None or int(last) == -1 else int(last)
    first, step = int(first), max(1, int(step))
    if not 0 <= first <= last < n:
        raise ValueError("The object has frames 0-{}; first must not be after last.".format(n - 1))
    indices = list(range(first, last + 1, step))
    first_coords = np.asarray(frames[indices[0]], dtype=float).reshape(-1, 3)
    s = structure_from_vobject(vobject, first_coords)
    if atoms is not None:
        mask = ligand_from_atoms(s, atoms)
        ligand = ligand_name(s, mask)
    else:
        ligand = _resolve_ligand(s, ligand)
        mask = ligand_mask(s, ligand)
    sums = np.zeros_like(s.coords)
    tally = {}
    res_at = {}                      # analysed position -> residues with any contact there
    notes = []
    opt = dict(DEFAULTS, **(options or {}))
    track = "reactive" not in (opt.get("disabled") or [])
    lig_heavy = [int(i) for i in np.where(mask)[0] if s.elements[i] != "H"]
    # . reactive partners: any heavy atom that is not the ligand, solvent (a water attacking the ligand)
    #   included; the ordinary contacts keep to the protein
    rec_heavy = [int(j) for j in np.where(~mask)[0] if s.elements[j] != "H"]
    close_at = {}                    # position -> {(lig, rec): distance} for pairs within reactive_track
    dyn_at = {}                      # position -> bonds of the object at that frame (or None)
    for count, f in enumerate(indices):
        if progress is not None:
            progress(count, len(indices))
        coords = np.asarray(frames[f], dtype=float).reshape(-1, 3)[:len(s.elements)]
        s.coords = coords
        sums += coords
        result = analyse(s, mask, options)
        notes = result["notes"]
        seen_residues = set()
        if track and lig_heavy and rec_heavy:
            d = _pair_distances(coords[lig_heavy], coords[rec_heavy])
            near = {}
            for a_pos, b_pos in np.argwhere(d <= opt["reactive_track"]):
                near[(lig_heavy[a_pos], rec_heavy[b_pos])] = float(d[a_pos, b_pos])
            close_at[count] = near
            dyn_at[count] = _dynamic_bonds(vobject, f)
        for c in result["contacts"]:
            key = (c["type"], tuple(c["ligand_index"]), c["residue"], tuple(c["receptor_index"]))
            entry = tally.setdefault(key, {"frames": 0, "distance": 0.0, "template": c,
                                           "positions": [], "distances": []})
            entry["frames"] += 1
            entry["distance"] += c["distance"]
            entry["positions"].append(count)
            entry["distances"].append(float(c["distance"]))
            seen_residues.add(c["residue"])
        res_at.setdefault(count, set()).update(seen_residues)
    total = len(indices)
    contacts = []
    series = {}
    for key, entry in tally.items():
        c = dict(entry["template"])
        c["frequency"] = round(entry["frames"] / total, 4)
        c["mean_distance"] = round(entry["distance"] / entry["frames"], 2)
        c["distance"] = c["mean_distance"]
        c.pop("angle", None)
        c["id"] = contact_id(c)
        series[c["id"]] = {"positions": list(entry["positions"]), "distances": list(entry["distances"])}
        contacts.append(c)
    # . reactive contacts: close approaches of a ligand and a protein heavy atom that form or break a bond
    if track and close_at:
        reactive, reactive_series = _reactive_contacts(s, close_at, dyn_at, indices, opt, res_at)
        for c in reactive:
            c["frequency"] = round(c["frequency"], 4)
            c["id"] = contact_id(c)
            contacts.append(c)
        series.update(reactive_series)
    contacts.sort(key=lambda c: (-c["frequency"], c["distance"]))
    residue_frames = {}
    for count in res_at:
        for res in res_at[count]:
            residue_frames[res] = residue_frames.get(res, 0) + 1
    residues = {res: round(k / total, 4) for res, k in sorted(residue_frames.items(), key=lambda kv: -kv[1])}
    average = Structure(sums / total, s.elements, s.names, s.residue_keys, s.residue_names, s.residue_numbers,
                        s.chains, s.is_protein, s.formal_charges)
    average.bonds = s.bonds
    average.bond_orders = s.bond_orders
    summary = _ligand_summary(s, np.where(mask)[0])
    summary["name"] = ligand_name(s, mask)
    return {"frames": indices, "n_frames": total, "contacts": contacts, "residues": residues,
            "ligand": summary, "notes": notes, "series": series,
            "options": dict(DEFAULTS, **(options or {})), "structure": average, "mask": mask,
            "ligand_key": ligand}


def contact_id(c):
    """Stable text id of a contact (type, ligand atoms, protein atoms): the key of the timeline."""
    return "{}|{}|{}".format(c["type"], ",".join(str(i) for i in c["ligand_index"]),
                             ",".join(str(i) for i in c["receptor_index"]))


def timeline_rows(traj, shown=None):
    """Rows of the interaction timeline: one per contact (all, or the ids in `shown`), in the order of
    the contacts (by frequency). Each row: id, label, type, frames (the frame numbers where it
    exists), distances (A, same order), frequency."""
    rows = []
    frames = traj["frames"]
    for c in traj["contacts"]:
        cid = c["id"]
        if shown is not None and cid not in shown:
            continue
        data = traj["series"][cid]
        if c["type"] == "pi_stacking":
            label = "{} - {}".format(c["ligand_label"], c["residue"])
        else:
            label = "{} - {} {}".format(c["ligand_atoms"][0], c["residue"], c["receptor_atoms"][0])
            if c["type"] in ("hbond_extended", "polar", "custom", "reactive") and c.get("note"):
                label += " ({})".format(c["note"])
        rows.append({"id": cid, "label": label, "type": c["type"],
                     "frames": [frames[p] for p in data["positions"]],
                     "distances": list(data["distances"]), "frequency": c["frequency"]})
    return rows


def schematic(s, mask, result):
    """2D layout of the LigPlot-style drawing, in ligand units (ligand radius 1).

    The ligand heavy atoms are projected on their own best plane (first two principal axes). The
    residues in contact sit on a ring around it, at the angle of the ligand atoms they touch, and
    are spread apart when they crowd. Returns plain dicts (no drawing code).
    """
    heavy = [int(i) for i in np.where(mask)[0] if s.elements[i] != "H"]
    if not heavy:
        heavy = [int(i) for i in np.where(mask)[0]]
    heavy_set = set(heavy)
    bonds = sorted({tuple(sorted((a, b))) for a in heavy for b in s.bonds[a] if b in heavy_set})
    wedges = []
    depicted = depict(s, heavy, bonds) if len(heavy) >= 2 else None
    if depicted is not None:                         # the chemical depiction: rings and chains
        flat, wedges = depicted
        xy = np.array([flat[a] for a in heavy], dtype=float)
    else:                                            # no networkx: the projection on the best plane
        pts = s.coords[heavy]
        centred = pts - pts.mean(axis=0)
        if len(heavy) >= 2:
            axes = np.linalg.svd(centred, full_matrices=False)[2]
            xy = np.column_stack([centred @ axes[0], centred @ axes[1]])
        else:
            xy = np.zeros((len(heavy), 2))
    xy = xy - xy.mean(axis=0)
    radius = float(np.linalg.norm(xy, axis=1).max()) or 1.0
    xy = xy / radius
    pos = {atom: xy[k] for k, atom in enumerate(heavy)}

    ligand_atoms = [{"index": a, "name": s.names[a], "element": s.elements[a], "xy": [float(pos[a][0]), float(pos[a][1])]}
                    for a in heavy]

    # . residues: angle from the mean position of the ligand atoms they touch
    touched = {}
    for c in result["contacts"]:
        touched.setdefault(c["residue"], []).extend(c["ligand_index"])
    angles = {}
    for key, atoms in touched.items():
        if atoms and all(a in pos for a in atoms):
            mean = np.mean([pos[a] for a in atoms], axis=0)
            angles[key] = math.atan2(mean[1], mean[0]) if np.linalg.norm(mean) > 1e-6 else 0.0
        else:
            angles[key] = 0.0
    keys = sorted(angles, key=lambda k: angles[k])
    values = np.array([angles[k] for k in keys], dtype=float)
    # . radians between neighbouring residues: 0.55 at most, and never more than what fits on the ring
    #   (13 residues cannot keep 0.55 rad apart: that is more than a full turn)
    min_gap = min(0.55, 0.85 * 2 * math.pi / max(1, len(keys)))
    for _ in range(400):                            # push apart the crowded neighbours
        moved = False
        for k in range(len(values)):
            nxt = (k + 1) % len(values)
            gap = (values[nxt] - values[k]) % (2 * math.pi) if len(values) > 1 else 2 * math.pi
            if len(values) > 1 and gap < min_gap:
                push = (min_gap - gap) / 2
                values[k] -= push
                values[nxt] += push
                moved = True
        if not moved:
            break
    placed = {k: float(values[i]) for i, k in enumerate(keys)}
    # . the ring grows with the number of residues, so their discs do not overlap
    ring = max(2.2, 0.24 * len(keys))
    residues = [{"key": k, "xy": [ring * math.cos(placed[k]), ring * math.sin(placed[k])],
                 "angle": placed[k]} for k in keys]

    residues = [dict(r, **residue_parts(r["key"])) for r in residues]
    edges = schematic_edges({"ligand_atoms": ligand_atoms, "residues": residues}, result["contacts"])
    orders, labels = _chemistry(s, heavy, bonds)
    rings = [{"atoms": [int(a) for a in cycle], "aromatic": _aromatic(s, cycle, orders)}
             for cycle in ligand_rings(s, mask)]
    return {"ligand_atoms": ligand_atoms, "bonds": [list(b) for b in bonds], "residues": residues,
            "edges": edges, "ring": ring, "orders": [[a, b, orders[(a, b)]] for a, b in bonds],
            "labels": labels, "rings": rings, "wedges": [list(w) for w in wedges]}


# . valence of the atoms that get a chemical label (implicit hydrogens when the object has none)
VALENCE = {"C": 4, "N": 3, "O": 2, "S": 2, "P": 3, "B": 3, "F": 1, "CL": 1, "BR": 1, "I": 1}


def depict(s, heavy, bonds):
    """Flat chemical depiction of the heavy atoms, from their bond graph (not from the 3D projection).

    Rings are regular polygons (side 1), fused rings share an edge, chains grow at 120 degrees. The
    side of each ring and each branch follows the 3D geometry (projected on the first two principal
    axes), so the depicted configuration keeps the 3D one. Returns (positions {atom: (x, y)} in units of
    the bond length, wedges [(centre, neighbour, +1 toward the viewer / -1 away)]) or None when
    networkx is not available.
    """
    if nx is None or not heavy:
        return None
    graph = nx.Graph()
    graph.add_nodes_from(heavy)
    heavy_set = set(heavy)
    for a, b in bonds:
        if a in heavy_set and b in heavy_set:
            graph.add_edge(a, b)
    Q = s.coords[heavy]
    centred = Q - Q.mean(axis=0)
    e1, e2 = np.linalg.svd(centred, full_matrices=False)[2][:2]
    e3 = np.cross(e1, e2)
    P2 = {a: np.array([centred[k] @ e1, centred[k] @ e2]) for k, a in enumerate(heavy)}
    Z = {a: float(centred[k] @ e3) for k, a in enumerate(heavy)}

    rings = []
    for cycle in nx.minimum_cycle_basis(graph):
        if 3 <= len(cycle) <= 8:
            rings.append(_walk_ring(graph, cycle))
    ring_of_edge = {}
    for r, order in enumerate(rings):
        for k in range(len(order)):
            ring_of_edge.setdefault(frozenset((order[k], order[(k + 1) % len(order)])), []).append(r)
    ring_done = set()
    pos = {}

    def sense(order):
        """+1 when the atoms of the ring, in this order, turn counter-clockwise in the 3D projection."""
        area = sum(P2[order[k]][0] * P2[order[(k + 1) % len(order)]][1]
                   - P2[order[(k + 1) % len(order)]][0] * P2[order[k]][1] for k in range(len(order)))
        return 1 if area >= 0 else -1

    def place_ring(r, a=None, b=None, origin=(0.0, 0.0)):
        order = list(rings[r])
        if a is not None:                              # start at a, going to b
            i = order.index(a)
            order = order[i:] + order[:i]
            if order[1] != b:
                order = [order[0]] + order[1:][::-1]
        n = len(order)
        sgn = sense(order)
        radius = 1.0 / (2 * math.sin(math.pi / n))
        if a is None:
            centre = np.array(origin, dtype=float)
            start = math.pi / 2
        else:
            pa, pb = pos[a], pos[b]
            mid = (pa + pb) / 2
            direction = pb - pa
            length = float(np.linalg.norm(direction)) or 1.0
            left = np.array([-direction[1], direction[0]]) / length
            h = math.sqrt(max(radius * radius - 0.25, 0.0))
            centre = mid + sgn * left * h
            start = math.atan2(pa[1] - centre[1], pa[0] - centre[0])
        for k, atom in enumerate(order):
            ang = start + sgn * k * 2 * math.pi / n
            if atom not in pos:
                pos[atom] = centre + radius * np.array([math.cos(ang), math.sin(ang)])
        ring_done.add(r)

    def chain_position(a, b):
        placed = [p for p in graph[a] if p in pos]
        if not placed:
            return pos[a] + np.array([1.0, 0.0])
        taken = [math.atan2(*(pos[q] - pos[a])[::-1]) for q in placed]
        p = placed[0]
        base = math.atan2(*(pos[p] - pos[a])[::-1])
        options = [base + 2 * math.pi / 3, base - 2 * math.pi / 3]

        def separation(theta):
            return min(abs(math.remainder(theta - t, 2 * math.pi)) for t in taken)

        target = _cross(P2[p] - P2[a], P2[b] - P2[a])
        if len(placed) == 1 and abs(target) > 1e-6:
            # the 3D sense of the three atoms decides the side of the new bond
            for theta in options:
                d = np.array([math.cos(theta), math.sin(theta)])
                if np.sign(_cross(pos[p] - pos[a], d)) == np.sign(target):
                    return pos[a] + d
        theta = max(options, key=separation)
        return pos[a] + np.array([math.cos(theta), math.sin(theta)])

    offset = 0.0
    components = sorted(nx.connected_components(graph), key=lambda c: (-len(c), min(c)))
    for comp in components:
        comp_rings = [r for r, order in enumerate(rings) if order[0] in comp]
        if comp_rings:
            place_ring(comp_rings[0], origin=(offset, 0.0))
            queue = list(rings[comp_rings[0]])
        else:
            root = min(comp)
            pos[root] = np.array([offset, 0.0])
            queue = [root]
        while queue:
            a = queue.pop(0)
            # . a ring whose edge at a is already drawn (fused rings) is placed before any chain
            for b in sorted(graph[a]):
                if b not in pos:
                    continue
                for r in ring_of_edge.get(frozenset((a, b)), []):
                    if r not in ring_done and not any(x in pos for x in rings[r] if x not in (a, b)):
                        place_ring(r, a, b)
                        queue.extend(x for x in rings[r] if x not in queue)
                        break
            for b in sorted(graph[a]):
                if b in pos:
                    continue
                free = [r for r in ring_of_edge.get(frozenset((a, b)), [])
                        if r not in ring_done and not any(x in pos for x in rings[r] if x not in (a, b))]
                pos[b] = chain_position(a, b)
                if free:                              # a new ring on the bond a-b
                    place_ring(free[0], a, b)
                    queue.extend(x for x in rings[free[0]] if x not in queue)
                else:
                    queue.append(b)
        xs = [pos[a][0] for a in comp]
        offset = max(xs) + 3.0

    # . stereo: a tetrahedral centre (its three bonds are not coplanar in 3D) gets one wedge, on the
    #   neighbour that sticks out of the depicted plane the most: toward the viewer (+1) or away (-1)
    wedges = []
    Qc = {a: centred[k] for k, a in enumerate(heavy)}
    for c in heavy:
        outer = [n for n in graph[c] if frozenset((c, n)) not in ring_of_edge]
        if len(outer) < 1 or graph.degree(c) < 3:
            continue
        nbrs = list(graph[c])[:3]
        vecs = np.array([Qc[n] - Qc[c] for n in nbrs])
        norms = np.linalg.norm(vecs, axis=1)
        if np.any(norms < 1e-9):
            continue
        pyramid = abs(np.linalg.det(vecs)) / float(np.prod(norms))
        if pyramid < 0.2:                            # planar (sp2) centre: no stereo
            continue
        n_best = max(outer, key=lambda n: abs(Z[n] - Z[c]))
        dz = Z[n_best] - Z[c]
        if abs(dz) > 0.3:
            wedges.append((c, n_best, 1 if dz > 0 else -1))
    return pos, wedges


def _walk_ring(graph, cycle):
    """The atoms of a simple cycle in their order around it."""
    members = set(cycle)
    start = cycle[0]
    order = [start]
    prev, cur = None, start
    while len(order) < len(cycle):
        nxt = [n for n in graph[cur] if n in members and n != prev and n not in order]
        if not nxt:
            break
        prev, cur = cur, nxt[0]
        order.append(cur)
    return order


def _cross(u, v):
    return float(u[0] * v[1] - u[1] * v[0])


def _chemistry(s, heavy, bonds):
    """Bond orders of the ligand bonds (1 when the object does not say) and the labels of the heteroatoms:
    the element and its hydrogens (OH, NH2, Cl); carbon gets no label, as in a chemical drawing."""
    known = s.bond_orders or {}
    orders = {(a, b): int(known.get((a, b), 1)) for a, b in bonds}
    heavy_set = set(heavy)
    has_h = any(s.elements[j] == "H" for a in heavy for j in s.bonds[a])
    labels = {}
    for a in heavy:
        e = s.elements[a]
        if e in ("C", "H"):
            continue
        if has_h:
            n_h = len(s.hydrogens_of(a))
        else:
            charge = int(s.formal_charges[a])
            valence = VALENCE.get(e, 0) + (charge if e == "N" and charge > 0 else 0) \
                      - (charge if e == "O" and charge < 0 else 0)
            used = sum(orders.get((min(a, b), max(a, b)), 1) for b in s.heavy_neighbours(a) if b in heavy_set)
            n_h = max(0, valence - used) if e in VALENCE else 0
        text = e.title()
        if n_h == 1:
            text += "H"
        elif n_h > 1:
            text += "H{}".format(n_h)
        labels[a] = text
    return orders, labels


def _aromatic(s, ring, orders):
    """A planar 5/6 ring with half of its atoms in double bonds inside it (benzene, pyridine, furan):
    a planarity and bond-order test, not a full aromaticity perception."""
    n = len(ring)
    doubles = 0
    for k in range(n):
        a, b = int(ring[k]), int(ring[(k + 1) % n])
        if orders.get((min(a, b), max(a, b)), 1) == 2:
            doubles += 1
    return doubles == n // 2


def schematic_edges(sch, contacts):
    """Edges of the drawing for some contacts, on the layout of `sch` (ligand atoms and residues with
    their xy). Each edge keeps the atoms of the contact, so it can be picked in EasyHybrid. Contacts
    whose ligand atom or residue is not in the layout are left out."""
    pos = {a["index"]: np.asarray(a["xy"], dtype=float) for a in sch["ligand_atoms"]}
    residues = {r["key"] for r in sch["residues"]}
    edges = []
    seen = set()
    for c in contacts:
        if c["residue"] not in residues:
            continue
        if c["type"] == "pi_stacking":
            ring = [pos[a] for a in c["ligand_index"] if a in pos]
            if not ring:
                continue
            centre = np.mean(ring, axis=0)
            token = ("pi", tuple(c["ligand_index"]), c["residue"])
            if token in seen:
                continue
            seen.add(token)
            edges.append({"type": "pi_stacking", "atom": None, "xy": [float(centre[0]), float(centre[1])],
                          "residue": c["residue"], "distance": c["distance"], "frequency": c.get("frequency"),
                          "receptor_names": list(c.get("receptor_atoms", [])),
                          "ligand_index": [int(a) for a in c["ligand_index"]],
                          "receptor_index": [int(a) for a in c.get("receptor_index", [])]})
            continue
        a = c["ligand_index"][0]
        if a not in pos:
            continue
        token = (c["type"], a, c["residue"], c.get("note"))
        if token in seen:
            continue
        seen.add(token)
        edges.append({"type": c["type"], "atom": a, "residue": c["residue"], "distance": c["distance"],
                      "frequency": c.get("frequency"), "note": c.get("note", ""),
                      "receptor_names": list(c.get("receptor_atoms", [])),
                      "ligand_index": [int(x) for x in c["ligand_index"]],
                      "receptor_index": [int(x) for x in c.get("receptor_index", [])]})
    return edges


def contacts_at(traj, position):
    """The contacts of a trajectory present at one analysed position (0-based), with their distance
    there. Returns contact dicts (frequency left out), as schematic_edges expects."""
    out = []
    for c in traj["contacts"]:
        data = traj["series"][c["id"]]
        if position in data["positions"]:
            d = data["distances"][data["positions"].index(position)]
            out.append(dict(c, distance=d, frequency=None))
    return out


def trajectory_report_text(traj, meta=None):
    """Plain-text report of the average interactions over a trajectory."""
    meta = dict(meta or {})
    lig = traj["ligand"]
    lines = []
    add = lines.append
    add("LIGAND INTERACTIONS - AVERAGE OVER A TRAJECTORY")
    add("=" * 60)
    add("Date:       {}".format(meta.get("date", datetime.date.today().isoformat())))
    if meta.get("system"):
        add("System:     {}".format(meta["system"]))
    if meta.get("object"):
        add("Object:     {}".format(meta["object"]))
    frames = traj["frames"]
    add("Frames:     {} analysed (first {}, last {}, step {})".format(
        traj["n_frames"], frames[0], frames[-1], (frames[1] - frames[0]) if len(frames) > 1 else 1))
    add("Ligand:     {}  ({} heavy atoms, formula {})".format(lig["name"], lig["heavy_atoms"], lig["formula"]))
    o = traj["options"]
    add("Criteria:   H-bond <= {:.2f} A, angle >= {:.0f} deg; salt bridge <= {:.2f} A; pi-stacking <= {:.2f} A; "
        "hydrophobic <= {:.2f} A".format(o["hbond_distance"], o["hbond_angle"], o["salt_distance"],
                                         o["pi_distance"], o["hydrophobic_distance"]))
    add("Frequency = fraction of the analysed frames where the contact exists.")
    add("")
    kinds = {"hbond": "HYDROGEN BONDS", "hbond_extended": "EXTENDED H-BONDS", "salt_bridge": "SALT BRIDGES",
             "pi_stacking": "PI STACKING", "hydrophobic": "HYDROPHOBIC CONTACTS", "polar": "POLAR CONTACTS",
             "custom": "CUSTOM CRITERIA", "reactive": "REACTIVE CONTACTS (bond formed, broken or changed order)"}
    for kind, title in kinds.items():
        rows = [c for c in traj["contacts"] if c["type"] == kind]
        add(title)
        add("-" * 60)
        if not rows:
            add("  none")
        else:
            add("  {}  {}  {}  {}".format("ligand atom".ljust(12), "residue".ljust(14),
                                          "frequency".rjust(9), "mean D..A (A)".rjust(13)))
            for c in rows:
                add("  {}  {}  {}  {}".format(c["ligand_label"].ljust(12), c["residue"].ljust(14),
                                              "{:.1f} %".format(100 * c["frequency"]).rjust(9),
                                              "{:.2f}".format(c["distance"]).rjust(13)))
                if kind == "reactive":
                    dist = traj["series"][c["id"]]["distances"]
                    add("      distance {:.2f} - {:.2f} A (close approach); bond orders {}".format(
                        min(dist), max(dist), "from the object" if c.get("bond_orders_known")
                        else "not available (covalent radii used)"))
                    for ev in c.get("events", []):
                        add("      frame {:>6}: {}".format(ev["frame"], _event_text(ev)))
        add("")
    clusters = cluster_frames(traj, threshold=0.5)
    names = {r["id"]: r["label"] for r in timeline_rows(traj)}
    add("FRAME CLUSTERS (frames sharing the same interactions, Jaccard distance <= {:.2f})".format(
        clusters["threshold"]))
    add("-" * 60)
    if len(clusters["clusters"]) <= 1 and not traj["contacts"]:
        add("  none")
    for cl in clusters["clusters"][:10]:
        add("  cluster {}: {} frames ({:.1f} %), representative frame {}".format(
            cl["id"], cl["size"], 100 * cl["fraction"], cl["representative"]))
        add("      most common: {}".format("; ".join("{} ({:.0f} %)".format(names.get(cid, cid), 100 * f)
                                              for cid, f in cl["top"][:3]) or "none"))
    add("")
    add("RESIDUES (fraction of frames with any contact)")
    add("-" * 60)
    if not traj["residues"]:
        add("  none")
    for key, frac in traj["residues"].items():
        add("  {}  {}".format(key.ljust(14), "{:.1f} %".format(100 * frac).rjust(8)))
    add("")
    add("NOTES")
    add("-" * 60)
    for note in traj["notes"] or ["none"]:
        add("- " + note)
    add("- The drawing uses the average coordinates of the analysed frames; the bonds are those of the first frame.")
    return "\n".join(lines) + "\n"


def timeline_csv_text(traj, rows):
    """CSV of the timeline: one line per analysed frame, one column per shown interaction with its
    distance (A) where the contact exists, empty otherwise."""
    frames = traj["frames"]
    header = ["frame"] + [r["label"] for r in rows]
    table = {}
    for k, r in enumerate(rows):
        for frame, dist in zip(r["frames"], r["distances"]):
            table.setdefault(frame, {})[k] = dist
    lines = [",".join('"{}"'.format(h) for h in header)]
    for frame in frames:
        values = table.get(frame, {})
        cells = [str(frame)] + ["{:.2f}".format(values[k]) if k in values else "" for k in range(len(rows))]
        lines.append(",".join(cells))
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- trajectory extras (2026-11-27)

def fingerprints(traj):
    """Per analysed frame (by position), the set of contact ids present."""
    n = traj["n_frames"]
    sets = [set() for _ in range(n)]
    for cid, data in traj["series"].items():
        for pos in data["positions"]:
            sets[pos].add(cid)
    return [frozenset(s) for s in sets]


def jaccard_distance(a, b):
    """1 - |a & b| / |a | b|; two empty sets are identical (0)."""
    if not a and not b:
        return 0.0
    return 1.0 - len(a & b) / float(len(a | b))


def cluster_frames(traj, threshold=0.5, top=5):
    """Groups the frames by the interactions they share (greedy leader clustering, Jaccard distance).

    A frame joins the first cluster whose representative (its first frame) is within `threshold`;
    otherwise it starts a new one. Clusters are numbered by size (0 = the largest). Returns
    {threshold, labels (per analysed frame), clusters: [{id, size, fraction, representative,
    frames, top: [(contact id, fraction of the cluster)]}]}.
    """
    fps = fingerprints(traj)
    frames = traj["frames"]
    reps, members = [], []
    labels = [0] * len(fps)
    for k, fp in enumerate(fps):
        best, best_d = None, None
        for ci, rep in enumerate(reps):
            d = jaccard_distance(fp, fps[rep])
            if d <= threshold and (best_d is None or d < best_d):
                best, best_d = ci, d
        if best is None:
            reps.append(k)
            members.append([k])
            labels[k] = len(reps) - 1
        else:
            members[best].append(k)
            labels[k] = best
    order = sorted(range(len(reps)), key=lambda c: (-len(members[c]), reps[c]))
    new_id = {old: new for new, old in enumerate(order)}
    clusters = []
    for old in order:
        group = members[old]
        counts = {}
        for k in group:
            for cid in fps[k]:
                counts[cid] = counts.get(cid, 0) + 1
        ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:top]
        clusters.append({"id": new_id[old], "size": len(group), "fraction": round(len(group) / float(len(fps)), 4),
                         "representative": frames[reps[old]], "frames": [frames[k] for k in group],
                         "top": [(cid, round(n / float(len(group)), 4)) for cid, n in ranked]})
    return {"threshold": threshold, "labels": [new_id[l] for l in labels], "clusters": clusters}


def residue_timeline_rows(traj, shown=None):
    """Timeline rows by residue: a residue is present on a frame when any of its contacts is. The
    distance of a frame is the shortest of its contacts with that residue."""
    by_residue = {}
    for c in traj["contacts"]:
        data = traj["series"][c["id"]]
        entry = by_residue.setdefault(c["residue"], {})
        for pos, dist in zip(data["positions"], data["distances"]):
            if pos not in entry or dist < entry[pos]:
                entry[pos] = dist
    frames = traj["frames"]
    rows = []
    for residue, entry in by_residue.items():
        rid = "res|" + residue
        if shown is not None and rid not in shown:
            continue
        positions = sorted(entry)
        composition = residue_composition(traj, residue)
        rows.append({"id": rid, "label": residue, "type": "residue",
                     "frames": [frames[p] for p in positions], "distances": [entry[p] for p in positions],
                     "frequency": traj["residues"].get(residue, 0.0),
                     "composition": composition})
    rows.sort(key=lambda r: (-r["frequency"], r["label"]))
    return rows


def residue_composition(traj, residue):
    """Per analysed frame of a residue: the interaction types present there, as {frame: [types]}
    (each type once per frame), and per type the number of frames where it exists."""
    frames = traj["frames"]
    per_frame = {}
    per_type = {}
    for c in traj["contacts"]:
        if c["residue"] != residue:
            continue
        for pos in traj["series"][c["id"]]["positions"]:
            kinds = per_frame.setdefault(frames[pos], [])
            if c["type"] not in kinds:
                kinds.append(c["type"])
        # . frames per type, counted once per (type, frame)
    for frame, kinds in per_frame.items():
        for kind in kinds:
            per_type[kind] = per_type.get(kind, 0) + 1
    return {"frames": {f: sorted(k) for f, k in per_frame.items()},
            "types": dict(sorted(per_type.items(), key=lambda kv: -kv[1]))}


def moving_stats(positions, values, n, width):
    """Moving mean and standard deviation over the last `width` analysed frames (by position), using
    only the frames where the value exists. Returns (mean, sd, count) lists of length n; mean and sd
    are None where the window has no value. sd is the population SD (0 with a single value)."""
    by_pos = dict(zip(positions, values))
    mean, sd, count = [], [], []
    for k in range(n):
        window = [by_pos[p] for p in range(max(0, k - width + 1), k + 1) if p in by_pos]
        count.append(len(window))
        if not window:
            mean.append(None)
            sd.append(None)
            continue
        m = sum(window) / len(window)
        var = sum((x - m) ** 2 for x in window) / len(window)
        mean.append(m)
        sd.append(math.sqrt(var))
    return mean, sd, count


AA_ONE_LETTER = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
                 "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
                 "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
                 # . protonation and disulfide variants
                 "HID": "H", "HIE": "H", "HIP": "H", "HSD": "H", "HSE": "H", "HSP": "H", "CYX": "C",
                 "ASH": "D", "GLH": "E", "LYN": "K"}
# . physicochemical classes of the residues (one-letter codes)
RESIDUE_CLASSES = {"hydrophobic": "AVLIMFWP", "polar": "STNQYC", "positive": "KRH", "negative": "DE", "special": "G"}


def residue_parts(key):
    """(three-letter name, number, chain, one-letter code, physicochemical class) of a residue key
    such as "ASP 45 A". The class is None for names that are not amino acids."""
    parts = str(key).split()
    name = parts[0] if parts else str(key)
    number = parts[1] if len(parts) > 1 else ""
    chain = parts[2] if len(parts) > 2 else ""
    one = AA_ONE_LETTER.get(name.upper())
    klass = None
    if one:
        klass = next((k for k, letters in RESIDUE_CLASSES.items() if one in letters), None)
    return {"name": name, "number": number, "chain": chain, "code": one, "class": klass}


def cutoff_for(kind, options):
    """Distance criterion of an interaction type (None for pi stacking, whose criterion is a centroid
    distance drawn as its own value)."""
    key = {"hbond": "hbond_distance", "salt_bridge": "salt_distance", "hydrophobic": "hydrophobic_distance",
           "hbond_extended": "extended_distance", "polar": "polar_distance"}.get(kind)   # custom: per rule
    return None if key is None else float(options[key])


def window_fraction(positions, n, width):
    """Fraction of the last `width` analysed frames (by position, including the current one) where the
    interaction is present, for every analysed frame. Frames before the first one use what exists."""
    present = [0] * n
    for p in positions:
        present[p] = 1
    out = []
    running = 0
    for k in range(n):
        running += present[k]
        if k - width >= 0:
            running -= present[k - width]
        out.append(running / float(min(k + 1, width)))
    return out


def pair_distance_series(vobject, a, b, indices):
    """Distance (A) between atoms a and b (0-based) on each frame of `indices`."""
    out = []
    for f in indices:
        coords = np.asarray(vobject.frames[f], dtype=float).reshape(-1, 3)
        out.append(float(np.linalg.norm(coords[a] - coords[b])))
    return out


def ligand_rmsd_series(vobject, mask, indices):
    """RMSD (A) of the ligand atoms against the first frame of `indices`. No fitting: it measures the
    ligand moving in the frame of reference of the object (align the trajectory first if the protein
    moves as a whole)."""
    mask = np.asarray(mask, dtype=bool)
    ref = np.asarray(vobject.frames[indices[0]], dtype=float).reshape(-1, 3)[mask]
    out = []
    for f in indices:
        coords = np.asarray(vobject.frames[f], dtype=float).reshape(-1, 3)[mask]
        out.append(float(np.sqrt(((coords - ref) ** 2).sum(axis=1).mean())))
    return out


# ---------------------------------------------------------------- transitions (2026-11-27)

def _runs(flags):
    """Runs of equal values: [(value, start, end)] with end inclusive, positions 0..len-1."""
    out = []
    for k, value in enumerate(flags):
        if out and out[-1][0] == value:
            out[-1][2] = k
        else:
            out.append([value, k, k])
    return [tuple(r) for r in out]


def debounce_flags(flags, min_frames):
    """Removes the state changes that do not last: a run shorter than `min_frames` between two runs of
    the opposite state is taken as noise and flipped (repeated until stable). The first and the last
    runs are kept, since their true length is not known (censored)."""
    flags = list(flags)
    k = max(1, int(min_frames))
    if k <= 1:
        return flags
    changed = True
    while changed:
        changed = False
        runs = _runs(flags)
        for idx in range(1, len(runs) - 1):
            value, start, end = runs[idx]
            if end - start + 1 < k:
                for p in range(start, end + 1):
                    flags[p] = not value
                changed = True
                break
    return flags


def transitions_for(positions, distances, frames, n, min_frames=2):
    """Transitions of one interaction (or residue): presence over the n analysed frames.

    positions/distances: where it exists (analysed positions) and its distance there. Returns a dict:
    episodes (bound runs: start/end frames, length in frames, censored at either end), events
    (formed/broken at a frame, with the distance just before and just after), formed, broken,
    bound_fraction, mean_lifetime (uncensored episodes, frames), distance_on (mean distance at
    formation), distance_off (mean distance of the last bound frame before a break) and the class:
    absent, persistent (bound >= 80 % of the frames), transient (< 20 %) or intermittent.
    """
    dist_at = dict(zip(positions, distances))
    flags = [p in dist_at for p in range(n)]
    flags = debounce_flags(flags, min_frames)
    runs = _runs(flags)
    episodes = []
    for value, start, end in runs:
        if value:
            episodes.append({"start": frames[start], "end": frames[end], "frames": end - start + 1,
                             "censored_start": start == 0, "censored_end": end == n - 1})
    events = []
    on_distances, off_distances = [], []
    for (v1, s1, e1), (v2, s2, e2) in zip(runs, runs[1:]):
        frame = frames[s2]
        if v2:
            after = next((dist_at[p] for p in range(s2, e2 + 1) if p in dist_at), None)
            events.append({"frame": frame, "direction": "formed", "distance_before": None,
                           "distance_after": None if after is None else round(after, 3)})
            if after is not None:
                on_distances.append(after)
        else:
            before = next((dist_at[p] for p in range(e1, s1 - 1, -1) if p in dist_at), None)
            events.append({"frame": frame, "direction": "broken",
                           "distance_before": None if before is None else round(before, 3),
                           "distance_after": None})
            if before is not None:
                off_distances.append(before)
    bound = sum(1 for f in flags if f)
    fraction = bound / float(n) if n else 0.0
    lifetimes = [e["frames"] for e in episodes if not (e["censored_start"] or e["censored_end"])]
    if bound == 0:
        klass = "absent"
    elif fraction >= 0.8:
        klass = "persistent"
    elif fraction < 0.2:
        klass = "transient"
    else:
        klass = "intermittent"
    return {"episodes": episodes, "events": events,
            "formed": sum(1 for e in events if e["direction"] == "formed"),
            "broken": sum(1 for e in events if e["direction"] == "broken"),
            "bound_fraction": round(fraction, 4),
            "mean_lifetime": round(sum(lifetimes) / float(len(lifetimes)), 2) if lifetimes else None,
            "distance_on": round(sum(on_distances) / len(on_distances), 3) if on_distances else None,
            "distance_off": round(sum(off_distances) / len(off_distances), 3) if off_distances else None,
            "class": klass}


def transitions(traj, min_frames=2, by="contact"):
    """Transitions of every contact ("contact") or every residue ("residue") of a trajectory, sorted by
    the number of events (then by bound fraction). Each item has the fields of transitions_for and the
    label, the type (contact) and the id (the timeline id)."""
    frames = traj["frames"]
    n = traj["n_frames"]
    items = []
    if by == "residue":
        for row in residue_timeline_rows(traj):
            t = transitions_for(_row_positions(traj, row), row["distances"], frames, n, min_frames)
            items.append(dict(t, id=row["id"], label=row["label"], type="residue"))
    else:
        for c in traj["contacts"]:
            data = traj["series"][c["id"]]
            t = transitions_for(data["positions"], data["distances"], frames, n, min_frames)
            items.append(dict(t, id=c["id"], label=timeline_rows(traj, shown={c["id"]})[0]["label"],
                              type=c["type"]))
    items.sort(key=lambda it: (-(it["formed"] + it["broken"]), -it["bound_fraction"], it["label"]))
    return items


def _row_positions(traj, row):
    pos_of = {f: k for k, f in enumerate(traj["frames"])}
    return [pos_of[f] for f in row["frames"]]


def transitions_text(items, n_frames, min_frames, frames):
    """Plain-text section of the transitions (also used by the trajectory report)."""
    lines = []
    add = lines.append
    add("Debounce: a change lasts at least {} frame(s) to count (edge runs are censored).".format(min_frames))
    add("{:<26} {:>6} {:>6} {:>8} {:>10} {:>9}  {}".format("interaction", "formed", "broken", "bound %",
                                                       "lifetime", "d on/off", "class"))
    for it in items:
        if it["class"] == "absent":
            continue
        d = "{}/{}".format("-" if it["distance_on"] is None else "{:.2f}".format(it["distance_on"]),
                           "-" if it["distance_off"] is None else "{:.2f}".format(it["distance_off"]))
        life = "-" if it["mean_lifetime"] is None else "{:.1f}".format(it["mean_lifetime"])
        add("{:<26} {:>6} {:>6} {:>7.1f}% {:>10} {:>9}  {}".format(
            it["label"][:26], it["formed"], it["broken"], 100 * it["bound_fraction"], life, d, it["class"]))
    add("")
    add("Events in order of frame (formed = appears, broken = disappears):")
    events = []
    for it in items:
        for ev in it["events"]:
            events.append((ev["frame"], ev["direction"], it["label"], ev))
    if not events:
        add("  none")
    for frame, direction, label, ev in sorted(events, key=lambda e: (e[0], e[1], e[2])):
        when = ""
        if ev["direction"] == "formed" and ev["distance_after"] is not None:
            when = "d = {:.2f} A".format(ev["distance_after"])
        if ev["direction"] == "broken" and ev["distance_before"] is not None:
            when = "d before = {:.2f} A".format(ev["distance_before"])
        add("  frame {:>6}  {:<7} {:<26} {}".format(frame, direction, label[:26], when))
    return "\n".join(lines) + "\n"


def _dynamic_bonds(vobject, f):
    """{(a, b): order} of the object's bonds at frame f (0-based atom positions), or None when the
    object has no bonds per frame."""
    dyn = getattr(vobject, "dynamic_bond_orders", None)
    try:
        pairs, orders = dyn[f]
    except (TypeError, IndexError, KeyError, ValueError):
        return None
    pairs = np.asarray(pairs).reshape(-1, 2)
    orders = np.asarray(orders).ravel()
    if len(orders) != len(pairs):
        return None
    return {(min(int(a), int(b)), max(int(a), int(b))): int(o) for (a, b), o in zip(pairs, orders)}


def _reactive_contacts(s, close_at, dyn_at, indices, opt, res_at):
    """Reactive contacts: a ligand and a protein heavy atom that come within reactive_distance in some
    frame AND whose bond changes along the frames (formed, broken, or the order changes). The bond
    comes from the object's bonds per frame when there are any, otherwise from the covalent radii
    (distance < BOND_FACTOR x sum of radii). Returns (contacts, series) in the trajectory format; the
    series of a contact also carries "orders" (bond order per position, None without bonds data) and
    the "events" of the contact are listed in the contact."""
    n = len(indices)
    has_bonds = any(dyn_at.get(k) is not None for k in range(n))
    pairs = set()
    for near in close_at.values():
        for pair, d in near.items():
            if d <= opt["reactive_distance"]:
                pairs.add(pair)
    contacts, series = [], {}
    for i, j in sorted(pairs):
        dists, present, orders, state = [], [], [], []
        for k in range(n):
            d = close_at.get(k, {}).get((i, j))
            if has_bonds:
                bonds = dyn_at.get(k)
                order = 0 if bonds is None else bonds.get((min(i, j), max(i, j)), 0)
            else:
                order = (1 if d is not None and d < BOND_FACTOR * (_radius(s.elements[i]) + _radius(s.elements[j]))
                         else 0) if d is not None else 0
            orders.append(order if has_bonds and dyn_at.get(k) is not None else None)
            state.append(order)
            if d is not None and d <= opt["reactive_distance"]:
                present.append(k)
                dists.append(d)
        events = []
        for k in range(1, n):
            before, after = state[k - 1], state[k]
            if (before > 0) != (after > 0):
                events.append({"frame": indices[k], "kind": "formed" if after > 0 else "broken",
                               "order": after if after > 0 else before})
            elif before > 0 and after > 0 and before != after:
                events.append({"frame": indices[k], "kind": "order", "order": after, "from": before})
        if not events or not present:
            continue
        mean = sum(dists) / len(dists)
        note = "; ".join(_event_text(e) for e in events[:3])
        c = _contact("reactive", s, i, j, mean, None, note)
        c["events"] = events
        c["frequency"] = len(present) / float(n)
        c["mean_distance"] = round(mean, 2)
        c["distance"] = c["mean_distance"]
        c["bond_orders_known"] = has_bonds
        contacts.append(c)
        cid = contact_id(c)
        series[cid] = {"positions": present, "distances": dists,
                       "orders": {k: o for k, o in zip(range(n), orders) if o is not None}}
        for k in present:
            res_at.setdefault(k, set()).add(c["residue"])
    return contacts, series


def _event_text(e):
    if e["kind"] == "formed":
        return "bond formed at frame {} (order {})".format(e["frame"], e["order"])
    if e["kind"] == "broken":
        return "bond broken at frame {}".format(e["frame"])
    return "order {} -> {} at frame {}".format(e["from"], e["order"], e["frame"])


def residue_evolution(traj, residue):
    """Contacts of one residue along the analysed frames: per frame the number of distinct contacts
    (total) and, per interaction type, the number of those contacts of that type. Frame positions with
    no contact count 0."""
    frames = traj["frames"]
    n = len(frames)
    ids_at = [set() for _ in range(n)]
    type_of = {}
    for c in traj["contacts"]:
        if c["residue"] != residue:
            continue
        type_of[c["id"]] = c["type"]
        for pos in traj["series"][c["id"]]["positions"]:
            ids_at[pos].add(c["id"])
    types = sorted({t for t in type_of.values()})
    by_type = {t: [sum(1 for cid in ids_at[k] if type_of[cid] == t) for k in range(n)] for t in types}
    ordered = sorted(types, key=lambda t: -sum(by_type[t]))
    return {"residue": residue, "frames": frames, "total": [len(ids) for ids in ids_at],
            "types": {t: by_type[t] for t in ordered}, "n_contacts": len(type_of)}


def contact_label(c):
    """Short label of a contact: ligand atom, residue, protein atom (and the type note, if any)."""
    if c["type"] == "pi_stacking":
        return "{} - {}".format(c["ligand_label"], c["residue"])
    label = "{} - {} {}".format(c["ligand_atoms"][0], c["residue"], c["receptor_atoms"][0])
    if c["type"] in ("hbond_extended", "polar", "custom", "reactive") and c.get("note"):
        label += " ({})".format(c["note"])
    return label


def frame_listing_text(traj, block=10):
    """Interactions frame by frame, and averaged over blocks of `block` analysed frames: for each
    contact of a block its frequency in the block and its mean distance where it exists."""
    block = max(1, int(block))
    frames = traj["frames"]
    n = len(frames)
    lines = []
    add = lines.append
    add("INTERACTIONS PER FRAME (contact, distance in A)")
    add("-" * 60)
    if n == 0:
        add("  none")
    for pos in range(n):
        present = contacts_at(traj, pos)
        if not present:
            add("  frame {:>6}  0 contacts".format(frames[pos]))
            continue
        items = "; ".join("{} {:.2f}".format(contact_label(c), c["distance"]) for c in present)
        add("  frame {:>6}  {} contacts: {}".format(frames[pos], len(present), items))
    add("")
    add("INTERACTIONS AVERAGED OVER BLOCKS OF {} FRAMES (frequency in the block, mean distance)".format(block))
    add("-" * 60)
    for start in range(0, n, block):
        stop = min(n, start + block)
        add("  frames {} - {} ({} analysed)".format(frames[start], frames[stop - 1], stop - start))
        tally = {}
        for c in traj["contacts"]:
            data = traj["series"][c["id"]]
            ds = [d for p, d in zip(data["positions"], data["distances"]) if start <= p < stop]
            if ds:
                tally[c["id"]] = (c, len(ds), sum(ds) / len(ds))
        if not tally:
            add("      none")
        for cid, (c, count, mean) in sorted(tally.items(), key=lambda kv: (-kv[1][1], kv[1][0]["ligand_label"])):
            add("      {:<44} {:>6.1f} %   {:.2f} A".format(contact_label(c)[:44], 100.0 * count / (stop - start), mean))
    add("")
    return "\n".join(lines) + "\n"


def window_contacts(traj, first, last):
    """Contacts averaged over the analysed positions first..last (inclusive, 0-based): the frequency
    (fraction of those positions where the contact exists) and the mean distance where it exists.
    Contacts that never exist in the window are left out."""
    span = last - first + 1
    out = []
    for c in traj["contacts"]:
        data = traj["series"][c["id"]]
        ds = [d for p, d in zip(data["positions"], data["distances"]) if first <= p <= last]
        if not ds:
            continue
        out.append(dict(c, distance=round(sum(ds) / len(ds), 3), frequency=len(ds) / float(span)))
    return out


def positions_between(frames, first_frame, last_frame):
    """(first, last) analysed positions whose frame numbers lie in [first_frame, last_frame] (the two
    values may come in any order), or (None, None) when there is none."""
    lo, hi = min(first_frame, last_frame), max(first_frame, last_frame)
    inside = [k for k, f in enumerate(frames) if lo <= f <= hi]
    return (inside[0], inside[-1]) if inside else (None, None)


def _overlaps(points, minimum):
    """Number of pairs of points closer than `minimum` (layout units)."""
    if len(points) < 2:
        return 0
    d = np.linalg.norm(points[:, None, :] - points[None, :, :], axis=2)
    iu = np.triu_indices(len(points), 1)
    return int(np.sum(d[iu] < minimum))


def _count(A, R, d_atom, d_res, d_ar, bonded):
    """Overlapping pairs: atom-atom (bonded pairs excluded), residue-residue, atom-residue."""
    atom_pairs = 0
    if len(A) > 1:
        d = np.linalg.norm(A[:, None, :] - A[None, :, :], axis=2)
        close = np.argwhere(np.triu(d < d_atom, 1))
        atom_pairs = sum(1 for i, j in close if (i, j) not in bonded)
    return {"atoms": int(atom_pairs), "residues": _overlaps(R, d_res),
            "atom_residue": int(np.sum(np.linalg.norm(A[:, None] - R[None], axis=2) < d_ar)) if len(A) and len(R) else 0}


def _push_apart(P, minimum, skip=frozenset(), rounds=300):
    """Moves the points of each close pair (not in `skip`) half way apart, until none is closer than
    `minimum` or the rounds run out. Used at the end of relax_layout to clear what the forces left."""
    n = len(P)
    for _ in range(rounds):
        moved = False
        for i in range(n):
            for j in range(i + 1, n):
                if (i, j) in skip:
                    continue
                v = P[j] - P[i]
                d = float(np.linalg.norm(v))
                if d < minimum:
                    moved = True
                    u = v / d if d > 1e-9 else np.array([1.0, 0.0])
                    P[i] -= u * (minimum - d) / 2
                    P[j] += u * (minimum - d) / 2
        if not moved:
            break
    return P


def _refine_shape(A, bonds, centres, bond_len, th0):
    """Least squares on the bond lengths (target bond_len) and the bond angles of the centres (target
    th0). Returns the new positions; unchanged when scipy is not available or it fails."""
    try:
        from scipy.optimize import least_squares
    except ImportError:
        return A
    triples = [(i, j, k) for j, nb in centres for i, k in itertools.combinations(nb, 2)]
    if not bonds and not triples:
        return A

    def residuals(flat):
        P = flat.reshape(-1, 2)
        out = []
        for i, j in bonds:
            out.append(np.linalg.norm(P[j] - P[i]) - bond_len)
        for i, j, k in triples:
            u = P[i] - P[j]
            v = P[k] - P[j]
            c = float(u @ v) / max(np.linalg.norm(u) * np.linalg.norm(v), 1e-9)
            out.append(math.acos(min(1.0, max(-1.0, c))) - th0)
        return np.array(out)

    try:
        result = least_squares(residuals, A.ravel(), method="trf", max_nfev=2000)
    except (ValueError, FloatingPointError):
        return A
    return result.x.reshape(-1, 2)


def relax_layout(sch, atom_xy, residue_xy, scale, iterations=400, atom_px=13.0, residue_px=26.0, gap_px=10.0,
                 angle_deg=120.0, bond_px=None):
    """Relaxes the drawing so that the ligand atom discs and the residue discs do not overlap.

    Works in layout units; `scale` is the pixels per layout unit of the drawing and the radii are in
    pixels (atom disc 10 px, residue disc 22 px). By default an atom with two or three bonded neighbours
    is pushed to 120 degrees between its bonds (trigonal planar, as in a benzene ring, which becomes a
    hexagon); atoms with four neighbours are left alone (a tetrahedral centre has no planar angle). Ligand atoms keep their bonds near the median bond
    length; residues stay near their place on the ring (a weak spring). Starts from the given
    positions (which may be the ones the user moved). Returns (atom_xy, residue_xy, stats) with the
    numbers of overlapping pairs before and after: stats = {"atoms": (before, after), "residues":
    (before, after), "atom_residue": (before, after)}.
    """
    atoms = [a["index"] for a in sch["ligand_atoms"]]
    where = {idx: k for k, idx in enumerate(atoms)}
    base_a = {a["index"]: a["xy"] for a in sch["ligand_atoms"]}
    A = np.array([(atom_xy or {}).get(i, base_a[i]) for i in atoms], dtype=float).reshape(-1, 2)
    keys = [r["key"] for r in sch["residues"]]
    base_r = {r["key"]: r["xy"] for r in sch["residues"]}
    R = np.array([(residue_xy or {}).get(k, base_r[k]) for k in keys], dtype=float).reshape(-1, 2)
    R0 = np.array([base_r[k] for k in keys], dtype=float).reshape(-1, 2)
    bonds = [(where[a], where[b]) for a, b in sch["bonds"] if a in where and b in where]
    lengths = [np.linalg.norm(A[i] - A[j]) for i, j in bonds]
    d_atom = (atom_px * 2 + gap_px) / scale          # two atom discs plus a gap
    d_res = (residue_px * 2 + gap_px) / scale
    d_ar = (atom_px + residue_px + gap_px) / scale
    # . a bond is drawn between two discs, so bonded atoms are closer than the minimum on purpose: the
    #   bonds are kept at least that long, and bonded pairs are left out of the overlap count
    if bond_px is not None:                          # a fixed bond length on the screen, whatever the ligand
        wanted = float(bond_px) / scale
    else:
        wanted = float(np.median(lengths)) if lengths and np.median(lengths) > 1e-6 else 0.3
    bond_len = max(wanted, 1.1 * d_atom)
    bonded = {tuple(sorted(b)) for b in bonds}
    neighbours = {k: [] for k in range(len(A))}
    for i, j in bonds:
        neighbours[i].append(j)
        neighbours[j].append(i)
    centres = [(j, nb) for j, nb in neighbours.items() if 2 <= len(nb) <= 3]
    th0 = math.radians(angle_deg)
    kang = 1.0
    # . atoms and residues piled on one point have no direction to be pushed along: a fixed small
    #   offset (the same every run) gives them one
    rng = np.random.default_rng(0)
    A = A + rng.normal(scale=1e-3, size=A.shape)
    R = R + rng.normal(scale=1e-3, size=R.shape)

    before = _count(A, R, d_atom, d_res, d_ar, bonded)
    step = 0.1
    margin = 1.08                                        # push a little past the minimum, so pairs settle clear of it
    for _ in range(iterations):
        fa = np.zeros_like(A)
        fr = np.zeros_like(R)
        if len(A) > 1:                                       # atom-atom repulsion
            D = A[:, None, :] - A[None, :, :]
            dist = np.linalg.norm(D, axis=2)
            np.fill_diagonal(dist, np.inf)
            push = np.clip(d_atom * margin - dist, 0, None) / np.maximum(dist, 1e-9)
            fa += (D * push[:, :, None]).sum(axis=1)
        if len(R) > 1:                                       # residue-residue repulsion
            D = R[:, None, :] - R[None, :, :]
            dist = np.linalg.norm(D, axis=2)
            np.fill_diagonal(dist, np.inf)
            push = np.clip(d_res * margin - dist, 0, None) / np.maximum(dist, 1e-9)
            fr += (D * push[:, :, None]).sum(axis=1)
        if len(A) and len(R):                                # atom-residue repulsion (both move)
            D = A[:, None, :] - R[None, :, :]
            dist = np.linalg.norm(D, axis=2)
            push = np.clip(d_ar * margin - dist, 0, None) / np.maximum(dist, 1e-9)
            fa += (D * push[:, :, None]).sum(axis=1)
            fr -= (D * push[:, :, None]).sum(axis=0)
        for i, j in bonds:                                   # bonds keep their length
            v = A[j] - A[i]
            l = np.linalg.norm(v) or 1e-9
            f = (l - bond_len) * v / l * 0.5
            fa[i] += f
            fa[j] -= f
        for j, nb in centres:                                # bond angles at 120 degrees
            for i, k in itertools.combinations(nb, 2):
                u = A[i] - A[j]
                v = A[k] - A[j]
                lu, lv = np.linalg.norm(u), np.linalg.norm(v)
                if lu < 1e-9 or lv < 1e-9:
                    continue
                c = min(1.0, max(-1.0, float(u @ v) / (lu * lv)))
                th = math.acos(c)
                sn = max(math.sin(th), 1e-3)
                coef = 2 * kang * (th - th0) / sn
                dci = v / (lu * lv) - c * u / lu ** 2     # d cos / d u
                dck = u / (lu * lv) - c * v / lv ** 2     # d cos / d v
                fa[i] += coef * dci
                fa[k] += coef * dck
                fa[j] -= coef * (dci + dck)
        fr += 0.002 * (R0 - R)                               # residues stay near the ring
        A += step * np.clip(fa, -0.2, 0.2)
        R += step * np.clip(fr, -0.2, 0.2)

    # . the springs stop short of the target shape: a least-squares pass on the bond lengths and the
    #   angles (which scipy solves well) finishes it, and the repulsion is checked again after it
    A = _refine_shape(A, bonds, centres, bond_len, th0)
    # . a last pass pushes apart what is still closer than the minimum
    A = _push_apart(A, d_atom * margin, skip=bonded)
    R = _push_apart(R, d_res * margin)
    after = _count(A, R, d_atom, d_res, d_ar, bonded)
    new_atoms = {idx: (float(A[k][0]), float(A[k][1])) for k, idx in enumerate(atoms)}
    new_res = {key: (float(R[k][0]), float(R[k][1])) for k, key in enumerate(keys)}
    stats = {name: (before[name], after[name]) for name in before}
    return new_atoms, new_res, stats
