"""
dyffdock_session
================

The EasyHybrid side of dyffdock (src/dyffdock), without GTK: used by the
DYFFDock window (Extras > Run DYFFDock...) and by the control-server command
`dock`.

    receptor_atoms ( vobject, ... )       the atoms of a system kept as the receptor
    find_pockets ( system, ... )          the cavities of the receptor (util/cavities.py)
    pocket_box ( pockets, margin )        the docking box around one or more pockets
    ligand_from_atoms ( system, ... )     a docking ligand from atoms of a loaded system
    ligands_from_mol2 ( path )            the molecules of a .mol2 file
    prepare_run ( folder, ... )           the run folder (dyffdock.prepare.write_job)
    DockingRun                            "python3 -m dyffdock" in its own process group
    pose_system ( result )                the ligand (DYFF) with every pose as a frame
    complex_from_pose ( folder, ... )     receptor + one pose, as a new DYFF system

Ligand entries are dicts: name, mol2 (text), source, e_id and atoms (when they
come from a loaded system), atoms_count, charge, rotatable, note, warnings.
"""

import json
import os
import signal
import subprocess
import sys
import threading

import numpy as np

SRC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if SRC not in sys.path:
    sys.path.insert(0, SRC)


def describe(text, default_name="ligand"):
    """ The dyffdock view of a mol2 block: ( Ligand, summary ). Raises on errors. """
    import dyffdock as dd
    ligand = dd.Ligand.from_mol2_text(text, default_name=default_name)
    return ligand, ligand.summary()


def _entry(text, name, source, note="", e_id=None, atoms=None):
    ligand, s = describe(text, default_name=name)
    return {"name": s["name"], "mol2": text, "source": source, "e_id": e_id, "atoms": list(atoms) if atoms is not None else None,
            "atoms_count": s["atoms"], "heavy_atoms": s["heavy_atoms"], "charge": s["total_charge"],
            "rotatable": s["rotatable_bonds"], "note": note, "warnings": s["warnings"],
            "coordinates": ligand.coordinates.tolist()}


def ligands_from_mol2(path):
    """ One entry per molecule of a .mol2 file (charges of the file). """
    from dyffdock.ligand import split_mol2
    with open(path) as handle:
        blocks = split_mol2(handle.read())
    if not blocks:
        raise ValueError("{}: no @<TRIPOS>MOLECULE record.".format(path))
    stem = os.path.splitext(os.path.basename(path))[0]
    out = []
    for k, block in enumerate(blocks):
        name = stem if len(blocks) == 1 else "{}_{}".format(stem, k + 1)
        out.append(_entry(block, name, path, note="charges of the file"))
    return out


def ligand_from_atoms(system, atoms, coordinates, charges="system", name=None, threads=4):
    """ A ligand entry from atoms of a loaded system. coordinates: ( n_system, 3 ) of the
        frame shown; charges: "system" (the MM state) or "cm5" (xTB). """
    from dyffdock import prepare as P
    atoms = sorted(int(a) for a in atoms)
    if not atoms:
        raise ValueError("No atoms selected.")
    x = np.asarray(coordinates, dtype=float)[atoms]
    if name is None:
        residue = getattr(system.atoms[atoms[0]], "parent", None)
        name = (getattr(residue, "label", None) or "LIG").split(".")[0] or "LIG"
    q, note = P.ligand_charges(system, atoms, x, method=charges, threads=threads)
    text = P.ligand_mol2(system, atoms, x, q, name=name, residue=name[:3].upper())
    return _entry(text, name, "{} (system {}, {} atoms)".format(system.label, getattr(system, "e_id", "?"), len(atoms)),
                  note=note, e_id=getattr(system, "e_id", None), atoms=atoms)


def receptor_atoms(vobject, n_atoms, water=True, ions=False, other=False, exclude=()):
    """ Indices of the system atoms kept as the receptor: all but the water (water),
        the one-atom residues outside the protein (ions), the other residues that are
        neither protein nor water (other) and `exclude` (the ligands taken from it). """
    exclude = set(int(a) for a in exclude)
    keep = []
    for i in range(n_atoms):
        if i in exclude:
            continue
        atom = vobject.atoms.get(i) if hasattr(vobject.atoms, "get") else vobject.atoms[i]
        residue = getattr(atom, "residue", None)
        if residue is not None:
            if water and getattr(residue, "is_solvent", False):
                continue
            if not getattr(residue, "is_protein", False) and not getattr(residue, "is_solvent", False):
                single = len(getattr(residue, "atoms", [])) == 1
                if single and ions:
                    continue
                if not single and other:
                    continue
        keep.append(i)
    return keep


def find_pockets(system, coordinates, keep, options=None, ligands=(), meshes=False):
    """ The cavities of the receptor (util/cavities.py, as Analysis > Cavities and
        Pockets): the atoms `keep` of `system` at `coordinates` ( n_system, 3 ), so the
        pockets are those of the receptor actually docked into (no water, no ligand).
        options: those of cavities.detect_cavities. ligands: entries; for each pocket,
        the fraction of each ligand's heavy atoms within 1.5 A of its points (a ligand
        taken from the structure shows its own pocket).

        Returns a list, largest first, of dicts: id, volume (A^3), depth_max (A),
        buried, centre, points ( m, 3 ), residues (paths "A:TRP.38", as the Contacts
        of the results), ligand_overlap [ per ligand ]; with meshes, also mesh (the
        surface of cavities.cavity_mesh, None when marching cubes fails). """
    from dyffdock.prepare import _symbol
    from util import cavities as CV
    keep = np.asarray(sorted(int(a) for a in keep), dtype=np.int64)
    if keep.size == 0:
        raise ValueError("No receptor atoms.")
    x = np.asarray(coordinates, dtype=float)[keep]
    radii = CV.radii_for([_symbol(system.atoms[int(i)].atomicNumber) for i in keep])
    result = CV.detect_cavities(x, radii, **dict(options or {}))
    heavy = []
    for l in ligands:
        lx = np.asarray(l["coordinates"], dtype=float)
        z = np.array([a["element"] != "H" for a in _mol2_atoms(l["mol2"])]) if l.get("mol2") else np.ones(len(lx), bool)
        heavy.append(lx[z] if z.any() else lx)
    pockets = []
    for c in result["cavities"]:
        points = CV.grid_points(result, c["points"])
        residues = []
        for i in keep[c["lining_atoms"]]:
            path = getattr(system.atoms[int(i)].parent, "path", None) or getattr(system.atoms[int(i)].parent, "label", "")
            if path not in residues:
                residues.append(path)
        overlap = [float((CV._min_distances(h, points) <= 1.5).mean()) for h in heavy]
        pockets.append({"id": c["id"], "volume": c["volume"], "depth_max": c["depth_max"], "buried": c["buried"],
                        "centre": np.asarray(c["centre"]).tolist(), "points": points, "residues": residues,
                        "ligand_overlap": overlap})
        if meshes:
            pockets[-1]["mesh"] = CV.cavity_mesh(result, c["id"])
    return pockets


def _mol2_atoms(text):
    """ [ {"element"} ] of the atoms of a mol2 block (element from the SYBYL type). """
    block = text.split("@<TRIPOS>ATOM", 1)[1].split("@<TRIPOS>", 1)[0]
    return [{"element": line.split()[5].split(".")[0]} for line in block.strip().splitlines() if line.strip()]


def ligand_span(ligands):
    """ The largest heavy-atom distance (A) of the ligands' input conformations. """
    span = 0.0
    for l in ligands:
        x = np.asarray(l["coordinates"], dtype=float)
        if l.get("mol2"):
            z = np.array([a["element"] != "H" for a in _mol2_atoms(l["mol2"])])
            x = x[z] if z.any() else x
        if len(x) > 1:
            span = max(span, float(np.sqrt(((x[:, None, :] - x[None, :, :]) ** 2).sum(-1)).max()))
    return span


POCKET_MARGIN = 6.0    # . A added on every side of the pocket points
POCKET_MINIMUM = 10.0   # . A, smallest box edge


def pocket_box(pockets, margin=POCKET_MARGIN, ligands=(), minimum=POCKET_MINIMUM):
    """ dyffdock Box around the points of one or more pockets, `margin` on every side
        (the pocket points stop 2.4 A short of the mouth, and the ligand atoms sit on
        its walls). Every edge is at least `minimum` and at least the span of the
        largest ligand + 2 A, so the ligand fits in any orientation along an axis. """
    import dyffdock as dd
    if isinstance(pockets, dict):
        pockets = [pockets]
    if not pockets:
        raise ValueError("No pockets chosen.")
    points = np.vstack([np.asarray(p["points"], dtype=float) for p in pockets])
    floor = max(float(minimum), ligand_span(ligands) + 2.0 if ligands else 0.0)
    return dd.Box.around(points, padding=float(margin), minimum=floor)


def default_settings():
    return {"search": "anchor_grow", "scoring": "dyff", "dielectric": "distance", "dielectric_constant": None,
            "runs": None, "poses": 9, "processes": os.cpu_count() or 1, "seed": None, "refine": True,
            "rotate_amides": False, "search_options": {}}


def prepare_run(folder, system, frames, frame_labels, keep, ligands, box, settings, info=None):
    """ Writes the run folder. frames: list of ( n_system, 3 ) arrays (one: a rigid
        receptor; several: the ensemble); keep: the receptor atoms; box: dyffdock Box.
        info: extra keys for job.json (the window's own bookkeeping). """
    from dyffdock import prepare as P
    if not ligands:
        raise ValueError("No ligands to dock.")
    keep = sorted(int(a) for a in keep)
    receptor = P.receptor_system(system, keep, frames[0], label="{} receptor".format(system.label))
    ensemble = [np.asarray(f, dtype=float)[keep] for f in frames] if len(frames) > 1 else None
    job = P.write_job(folder, receptor, [l["mol2"] for l in ligands], box, frames=ensemble,
                      frame_labels=list(frame_labels), settings=settings)
    job.update(info or {})
    job.update(receptor_keep=keep, ligands=[{k: v for k, v in l.items() if k not in ("mol2", "coordinates")} for l in ligands],
               system_label=system.label, system_e_id=getattr(system, "e_id", None))
    with open(os.path.join(folder, "job.json"), "w") as handle:
        json.dump(job, handle, indent=1)
    return job


def new_run_folder(base, name="dyffdock"):
    """ <base>/<name>_<n>, the first that does not exist. """
    k = 1
    while os.path.exists(os.path.join(base, "{}_{}".format(name, k))):
        k += 1
    return os.path.join(base, "{}_{}".format(name, k))


class DockingRun:
    """ dyffdock on this computer, in its own process group (Stop ends its workers too).
        on_line ( text ) and on_exit ( returncode ) are called from a reader thread. """

    def __init__(self, folder, settings, on_line=None, on_exit=None):
        from dyffdock import prepare as P
        self.folder = folder
        self.command = P.job_command(folder, settings)
        self.on_line = on_line
        self.on_exit = on_exit
        self.process = None
        self.stopped = False
        self.lines = []

    def start(self):
        env = dict(os.environ)
        env["PYTHONUNBUFFERED"] = "1"
        log = open(os.path.join(self.folder, "dyffdock.log"), "w")
        log.write("$ " + " ".join(self.command) + "\n")
        log.flush()
        self.process = subprocess.Popen(self.command, cwd=self.folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                        text=True, bufsize=1, env=env, start_new_session=True)

        def read():
            try:
                for line in self.process.stdout:
                    log.write(line)
                    log.flush()
                    self.lines.append(line.rstrip("\n"))
                    if self.on_line:
                        self.on_line(line.rstrip("\n"))
                code = self.process.wait()
            finally:
                log.close()
            if self.on_exit:
                self.on_exit(code)

        self.thread = threading.Thread(target=read, daemon=True)
        self.thread.start()
        return self

    @property
    def running(self):
        return self.process is not None and self.process.poll() is None

    def stop(self):
        """ SIGTERM to the run's own process group (its pool workers included). """
        if not self.running:
            return
        self.stopped = True
        try:
            os.killpg(self.process.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass

    def wait(self, timeout=None):
        self.thread.join(timeout)
        return None if self.running else self.process.returncode


def pose_system(result, name=None):
    """ The ligand of a result (results.json + poses.mol2) as a pDynamo System with
        the DYFF model and its charges, and the pose coordinates ( n_poses, n, 3 ),
        best first. """
    import dyffdock as dd
    from dyffdock.ligand import split_mol2
    with open(result["poses_mol2"]) as handle:
        block = split_mol2(handle.read())[0]
    ligand = dd.Ligand.from_mol2_text(block)
    system = ligand.system
    system.label = name or "{} poses".format(result["ligand"]["name"])
    frames = np.array([p["coordinates"] for p in result["poses"]], dtype=float)
    return system, frames


def receptor_frame_coordinates(folder, frame):
    """ Coordinates of the receptor atoms in frame `frame` of a run folder. """
    from pCore import Unpickle
    from dyffdock.receptor import coordinates_to_array
    path = os.path.join(folder, "frames", "frame_{:05d}.pkl".format(int(frame)))
    if os.path.isfile(path):
        return coordinates_to_array(Unpickle(path))
    return coordinates_to_array(Unpickle(os.path.join(folder, "receptor.pkl")).coordinates3)


def complex_from_pose(folder, result, rank):
    """ Receptor of the run + the pose of rank `rank` as one DYFF System. """
    from pCore import Unpickle
    from dyffdock import prepare as P
    pose = next((p for p in result["poses"] if int(p["rank"]) == int(rank)), None)
    if pose is None:
        raise ValueError("No pose of rank {}.".format(rank))
    receptor = Unpickle(os.path.join(folder, "receptor.pkl"))
    ligand, _ = pose_system(result)
    xr = receptor_frame_coordinates(folder, pose["frame"])
    name = result["ligand"]["name"]
    label = "{}_pose{}_complex".format(name, rank)
    return P.complex_system(receptor, ligand, pose["coordinates"], xr, label=label, residue=name), pose


def run_folder_of(results_folder):
    """ The run folder of a results folder (the one with receptor.pkl). """
    for candidate in (results_folder, os.path.dirname(os.path.normpath(results_folder))):
        if os.path.isfile(os.path.join(candidate, "receptor.pkl")):
            return candidate
    return None


def pose_rows(results):
    """ Table rows: one per pose of every ligand. """
    rows = []
    for k, r in enumerate(results):
        if r.get("status") != "ok":
            rows.append({"ligand_index": k, "ligand": r["ligand"]["name"], "rank": 0, "error": r.get("error", "failed")})
            continue
        for p in r["poses"]:
            rows.append({"ligand_index": k, "ligand": r["ligand"]["name"], "rank": int(p["rank"]), "score": p["score"],
                         "kcal": p["score"] / 4.184, "inter": p["inter"], "lj": p["lj"], "elec": p["elec"],
                         "strain": p.get("strain"), "frame": int(p["frame"]), "rmsd_input": p.get("rmsd_input"),
                         "contacts": " ".join(c[0].split(":")[-1] if isinstance(c, list) else str(c)
                                              for c in p.get("contacts", [])[:8])})
    return rows
