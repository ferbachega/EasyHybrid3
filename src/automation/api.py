#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#
#  AutomationAPI (2026-10-28): the commands of the control server.
#
#  Every public method (no leading underscore) is one command: keyword
#  arguments in, a JSON-serialisable value out. They run in the GTK main
#  thread (the server schedules them there), so they may touch the
#  interface. The signature and the docstring are the documentation: the
#  server's "describe" command and the MCP server build their tool lists
#  from them, so keep the first docstring line short and document every
#  argument in an "Args:" block.
#
#  Conventions
#    sys    pDynamo system id (the "id" of `state`); None = active system
#    obj    object id (the "id" of an object in `state`); None = last
#           object of the system
#    atoms  0-based atom indices of the pDynamo system (as in the
#           reaction coordinate boxes): a list [0, 4, 7] or a string
#           "0-10,15"
#    frame  frame of the object; None = the last frame
#
#  Only standard-library imports at module level: the MCP server imports
#  this module (without GTK) to read the signatures.

import inspect
import io
import os
import re
import time
import contextlib

SIMULATION_TYPES = (
    "Energy", "Geometry_Optimization", "Relaxed_Surface_Scan", "Advanced_Relaxed_Surface_Scan",
    "Molecular_Dynamics", "Nudged_Elastic_Band", "Umbrella_Sampling", "Normal_Modes",
    "Energy_Refinement", "FENEB",
)

_RC_TYPES = {
    "distance": "simple_distance", "simple_distance": "simple_distance",
    "multiple_distance": "multiple_distance",
    "multiple_distance_4": "multiple_distance*4atoms", "multiple_distance*4atoms": "multiple_distance*4atoms",
    "dihedral": "dihedral",
}

_MNDO_METHODS = ("am1", "am1dphot", "pm3", "pm6", "rm1", "mndo")


class APIError(Exception):
    """ A clear, expected error (bad argument, missing object...): the
        server returns its message without a traceback. """


def _jsonable(value):
    """ numpy scalars/arrays, tuples, sets and objects -> JSON types. """
    try:
        import numpy as np
        if isinstance(value, np.generic):
            return value.item()
        if isinstance(value, np.ndarray):
            return value.tolist()
    except ImportError:
        pass
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_jsonable(v) for v in value]
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    return str(value)


def _angle(a, b, c):
    """ Angle a-b-c in degrees. """
    import numpy as np
    u, v = a - b, c - b
    cos = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return float(np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))))


def _dihedral(a, b, c, d):
    """ Dihedral a-b-c-d in degrees, (-180, 180], pDynamo's sign. """
    import numpy as np
    b1, b2, b3 = b - a, c - b, d - c
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    m1 = np.cross(n1, b2 / np.linalg.norm(b2))
    return -float(np.degrees(np.arctan2(np.dot(m1, n2), np.dot(n1, n2))))


def off_main_thread(method):
    """ Marks a command that does not touch GTK and may take long (reading
        files, WHAM): the server runs it in its own thread, so the window
        stays responsive. """
    method.off_main_thread = True
    return method


def _prominence(F, i, sign=1.0):
    """ Prominence of the local maximum i of sign*F (minimum for sign=-1):
        how far it stands above the higher of the lowest points that separate
        it from a higher peak (or the end) on each side. """
    import numpy as np
    G = sign * np.asarray(F, dtype=float)
    lows = []
    for step in (-1, 1):
        j, low = i, G[i]
        while 0 <= j + step < len(G) and np.isfinite(G[j + step]) and G[j + step] <= G[i]:
            j += step
            low = min(low, G[j])
        lows.append(low)
    return float(G[i] - max(lows))


def _profile_1d(x, F, min_prominence=1.0):
    """ Summary of a 1D energy curve: extremes and interior local extrema
        that stand out by at least min_prominence (kJ/mol; smaller ones are
        noise). """
    import numpy as np
    x, F = np.asarray(x, dtype=float), np.asarray(F, dtype=float)
    ok = np.isfinite(F)
    idx = np.nonzero(ok)[0]
    if not len(idx):
        return {}
    imax, imin = int(idx[np.argmax(F[ok])]), int(idx[np.argmin(F[ok])])
    first, last = int(idx[0]), int(idx[-1])
    point = lambda i: {"point": int(i), "rc": round(float(x[i]), 4), "energy": round(float(F[i]), 3)}
    inner = [i for i in idx if first < i < last and np.isfinite(F[i - 1]) and np.isfinite(F[i + 1])]
    maxima = [dict(point(i), prominence=round(_prominence(F, i), 3)) for i in inner
              if F[i] > F[i - 1] and F[i] >= F[i + 1] and _prominence(F, i) >= min_prominence]
    minima = [dict(point(i), depth=round(_prominence(F, i, -1.0), 3)) for i in inner
              if F[i] < F[i - 1] and F[i] <= F[i + 1] and _prominence(F, i, -1.0) >= min_prominence]
    out = {"highest": point(imax), "lowest": point(imin), "first": point(first), "last": point(last),
           "first_to_last": round(float(F[last] - F[first]), 3),
           # . interior extrema: the barrier of a curve that ends uphill is not its highest point
           "local_maxima": maxima, "local_minima": minima}
    if maxima:
        top = max(maxima, key=lambda m: m["energy"])
        before = [F[i] for i in idx if i <= top["point"]]
        out["barrier_from_first"] = round(float(top["energy"] - F[first]), 3)
        out["barrier_from_lowest_before_top"] = round(float(top["energy"] - min(before)), 3)
    return out


def _drop_arrays(out, keys, keep_short=True, limit=25):
    """ Summary replies: data arrays and path cells left out (keep_short keeps
        1D arrays of up to `limit` values). """
    dropped = []
    for key in keys:
        value = out.get(key)
        if value is None:
            continue
        if keep_short and isinstance(value, list) and len(value) <= limit and not (value and isinstance(value[0], list)):
            continue
        out.pop(key)
        dropped.append(key)
    path = out.get("path")
    if isinstance(path, dict) and "cells" in path:
        path["cells"] = len(path["cells"])
    if dropped:
        out["omitted"] = "{} (detail='full' returns them)".format(", ".join(dropped))
    return out


def _surface_2d(F, rc1_of, rc2_of, path_from=None, path_to=None):
    """ Summary of a 2D surface F[i, j]: lowest/highest cells and the
        lowest-barrier path between two cells (default: the two minima). """
    import numpy as np
    from ehbackend.us_data import default_endpoints, lowest_barrier_path
    F = np.asarray(F, dtype=float)
    cell = lambda c: {"cell": [int(c[0]), int(c[1])], "rc1": round(float(rc1_of(*c)), 4),
                      "rc2": round(float(rc2_of(*c)), 4), "energy": round(float(F[c]), 3)}
    G = np.where(np.isfinite(F), F, np.inf)
    lo = np.unravel_index(int(np.argmin(G)), F.shape)
    hi = np.unravel_index(int(np.nanargmax(np.where(np.isfinite(F), F, -np.inf))), F.shape)
    out = {"lowest": cell(lo), "highest": cell(hi)}
    try:
        a, b = default_endpoints(F)
        if path_from is not None:
            a = tuple(int(v) for v in path_from)
        if path_to is not None:
            b = tuple(int(v) for v in path_to)
        path = lowest_barrier_path(F, a, b)
        if path:
            top = max(path, key=lambda c: F[c])
            out["path"] = {"from": cell(a), "to": cell(b), "top": cell(top),
                           "barrier": round(float(F[top] - F[a]), 3),
                           "reaction_energy": round(float(F[b] - F[a]), 3),
                           "cells": [[int(i), int(j)] for i, j in path],
                           "note": "path_from/path_to choose other end cells [i, j]"}
    except Exception as error:
        out["path_error"] = str(error)
    return out


def parse_indices(spec):
    """ [1, 2, 5] / "1-3,5" / 7 -> sorted list of ints. """
    if spec is None:
        return None
    if isinstance(spec, int):
        return [spec]
    if isinstance(spec, str):
        out = []
        for part in spec.replace(" ", "").split(","):
            if not part:
                continue
            if "-" in part[1:]:
                lo, hi = part.split("-", 1) if not part.startswith("-") else (part, None)
                out.extend(range(int(lo), int(hi) + 1))
            else:
                out.append(int(part))
        return out
    return [int(i) for i in spec]


def _cv_atoms(spec):
    """ Atoms of a collective variable: a flat list ([1, 4]), a list of groups ([[0, 1], [5]]) or
    groups as text ("0-1; 5"). """
    if isinstance(spec, str) and ";" in spec:
        return [parse_indices(part) for part in spec.split(";") if part.strip()]
    if isinstance(spec, (list, tuple)) and spec and all(isinstance(g, (list, tuple)) for g in spec):
        return [parse_indices(list(g)) for g in spec]
    return parse_indices(spec) or []


class AutomationAPI:
    """ Commands of the EasyHybrid control server. """

    def __init__(self, main, settings=None):
        self.main = main
        self._command = None
        self.settings = settings          # . automation/settings.py; the server shares its own

    def _settings(self):
        if self.settings is None:
            from automation import settings as ai_settings
            self.settings = ai_settings.load()
        return self.settings

    def _summary(self, detail):
        """ True when the reply should be a summary (detail None = the AI settings). """
        if detail is None:
            return bool(self._settings().get("summaries"))
        return str(detail).lower() != "full"

    # ------------------------------------------------------------------ access
    @property
    def p_session(self):
        return self.main.p_session

    @property
    def vm_session(self):
        return self.main.vm_session

    @property
    def _cmd(self):
        """ The terminal's Command (show/hide/color/... and the 3.2 system
            commands), shared with the in-app terminal when it exists. """
        if self._command is None:
            from gui.windows.setup.easyhybrid_terminal import Command
            self._command = Command(self, self.vm_session)
        return self._command

    def _version(self):
        return getattr(self.main, "EASYHYBRID_VERSION", None) or getattr(self.main, "version", None)

    def _system_ids(self):
        """ Ids of the loaded systems (psystem keeps None placeholders). """
        return {k for k, v in self.p_session.psystem.items() if v is not None}

    def _system(self, sys=None):
        psystem = self.p_session.psystem
        if not self._system_ids():
            raise APIError("No system loaded. Use load or new_system first.")
        e_id = self.p_session.active_id if sys is None else int(sys)
        system = psystem.get(e_id)
        if system is None:
            raise APIError("No system with id {} (see state).".format(e_id))
        return e_id, system

    def _objects_of(self, e_id):
        return [v for v in self.vm_session.vm_objects_dic.values() if getattr(v, "e_id", None) == e_id]

    def _vobject(self, obj=None, sys=None):
        if obj is not None:
            vobject = self.vm_session.vm_objects_dic.get(int(obj))
            if vobject is None:
                raise APIError("No object with id {} (see state).".format(obj))
            return vobject
        e_id, _ = self._system(sys)
        objects = self._objects_of(e_id)
        if not objects:
            raise APIError("System {} has no object.".format(e_id))
        return objects[-1]

    def _frame_index(self, vobject, frame=None):
        n = len(vobject.frames)
        if n == 0:
            raise APIError("Object {} has no coordinates.".format(vobject.index))
        if frame is None or int(frame) == -1:
            return n - 1
        frame = int(frame)
        if not 0 <= frame < n:
            raise APIError("Object {} has frames 0-{}.".format(vobject.index, n - 1))
        return frame

    def _coords(self, vobject, frame=None):
        import numpy as np
        f = self._frame_index(vobject, frame)
        return np.asarray(vobject.frames[f], dtype=float).reshape(-1, 3)

    def _activate(self, e_id):
        """ Makes e_id the active system (radio button of the Objects panel). """
        if self.p_session.active_id == e_id:
            return
        for row in self.main.main_treeview.treestore:
            row[4] = (row[0] == e_id)
        self.p_session.active_id = e_id
        try:
            self.main.refresh_main_statusbar()
        except Exception:
            pass

    def _use_coordinates(self, vobject, frame=None):
        """ The pDynamo system takes the coordinates of vobject/frame. """
        self._activate(vobject.e_id)
        f = self._frame_index(vobject, frame)
        self.p_session.set_psystem_coordinates_from_vobject(vobject=vobject, system_id=vobject.e_id, frame=f)
        return f

    def _folder(self, folder, system):
        folder = folder or getattr(system, "e_working_folder", None) or os.getcwd()
        folder = os.path.abspath(os.path.expanduser(folder))
        if not os.path.isdir(folder):
            raise APIError("Folder does not exist: {}".format(folder))
        return folder

    def _unique_name(self, folder, name, suffix=".ptGeo"):
        """ name, or name_2, name_3... when folder/name+suffix exists. """
        candidate, n = name, 1
        while os.path.exists(os.path.join(folder, candidate + suffix)):
            n += 1
            candidate = "{}_{}".format(name, n)
        return candidate

    def _select_atoms(self, vobject, atoms=None, chain=None, resi=None, resn=None, name=None, symbol=None,
                      within=None, of=None, frame=None, by_residue=False):
        """ 0-based indices of the atoms of vobject that match. """
        import numpy as np
        if atoms is not None and str(atoms).strip().lower() == "all":
            atoms = None
            chosen = [a.index - 1 for a in vobject.atoms.values()]
        elif atoms is not None:
            chosen = parse_indices(atoms)
        elif any(v is not None for v in (chain, resi, resn, name, symbol)):
            chosen = [a.index - 1 for a in self._cmd._filter_atoms(vobject, chain=chain, resi=resi, resn=resn,
                                                                  name=name, symbol=symbol)]
        elif within is not None:
            chosen = [a.index - 1 for a in vobject.atoms.values()]
        else:
            chosen = []
        if within is not None:
            if of is None:
                raise APIError("within= needs of= (the reference atoms).")
            xyz = self._coords(vobject, frame)
            ref = xyz[parse_indices(of)]
            d2 = ((xyz[:, None, :] - ref[None, :, :]) ** 2).sum(-1).min(1)
            close = set(np.nonzero(d2 <= float(within) ** 2)[0].tolist())
            chosen = [i for i in chosen if i in close]
        if by_residue and chosen:
            residues = set()
            by_index = {a.index - 1: a for a in vobject.atoms.values()}
            for i in chosen:
                residue = getattr(by_index.get(i), "residue", None)
                if residue is not None:
                    residues.add(id(residue))
            chosen = [a.index - 1 for a in vobject.atoms.values() if id(getattr(a, "residue", None)) in residues]
        return sorted(set(chosen))

    def _job(self, system, job=None):
        history = system.e_job_history
        if not history:
            raise APIError("System {} has no job.".format(system.e_id))
        key = max(history) if job is None else int(job)
        if key not in history:
            raise APIError("System {} has no job {}.".format(system.e_id, job))
        return key, history[key]

    def _job_info(self, system, key, job):
        objects = [v.index for v in self._objects_of(system.e_id) if getattr(v, "key6", None) == job.get("key6")]
        error = job.get("error")
        info = {
            "system": system.e_id, "job": key, "type": job.get("simulation_type"),
            "status": job.get("status"), "potential": job.get("potential"),
            "logfile": job.get("logfile"), "warning": job.get("warning"),
            "error": None if error is None else "{}: {}".format(type(error).__name__, error),
            "object": objects[-1] if objects else None,
        }
        if job.get("remote"):
            info.update({"remote": job.get("remote"), "remote_job": job.get("remote_job"),
                         "remote_state": job.get("remote_state")})
        # . the process is still alive while 'status' is not set yet
        entry = getattr(self.p_session, "process_pool", {}).get(system.e_id)
        if info["status"] in (None, "Queued") and entry and entry[1].is_alive():
            info["status"] = "Running"
        return info

    @staticmethod
    def _remote_args(parameters, scope):
        """ remote / remote_cpus / array_tasks arguments of a simulation command -> parameters. """
        if scope.get("remote"):
            parameters["remote"] = scope["remote"]
        if scope.get("remote_cpus"):
            parameters["remote_cpus"] = int(scope["remote_cpus"])
        if scope.get("array_tasks"):
            parameters["array_tasks"] = int(scope["array_tasks"])

    def _start(self, parameters, vobject, system):
        """ run_simulation() with the active system = vobject's system;
            returns the job record. """
        e_id = system.e_id
        from ehbackend.pDynamo2EasyHybrid.remote_mixin import REMOTE_TYPES
        remote = parameters.get("remote")
        if remote is None and parameters["simulation_type"] in REMOTE_TYPES:
            remote = getattr(self.p_session, "remote_target", None)
        if remote:
            parameters["remote"] = remote
            parameters.setdefault("obj1_key6", vobject.key6)
            step = system.e_step_counter
            record = self.p_session.run_simulation(parameters=parameters)
            if not record:
                raise APIError("The remote job was not prepared (see events).")
            return {"system": e_id, "job": step, "type": parameters["simulation_type"], "status": "Queued",
                    "remote": remote, "remote_job": record["id"], "results_folder": record["local_folder"],
                    "hint": "it runs on {}: wait(sys={}, job={}) or remote_jobs; results come back "
                            "automatically".format(remote, e_id, step)}
        entry = getattr(self.p_session, "process_pool", {}).get(e_id)
        if entry and entry[1].is_alive():
            raise APIError("System {} already has a job running (one job per system). Wait for it.".format(e_id))
        parameters.setdefault("obj1_key6", vobject.key6)
        step = system.e_step_counter
        # . run_simulation() returns False in every case: a new process_pool entry means started
        self.p_session.run_simulation(parameters=parameters)
        if getattr(self.p_session, "process_pool", {}).get(e_id) is entry:
            raise APIError("The job was not started (see events).")
        return {"system": e_id, "job": step, "type": parameters["simulation_type"],
                "status": "Running", "logfile": system.e_job_history.get(step, {}).get("logfile"),
                "hint": "wait(sys={}, job={}) then import_result(sys={}, job={})".format(e_id, step, e_id, step)}

    # ===================================================================== info
    def ping(self):
        """ Checks the connection; returns the EasyHybrid version. """
        return {"ok": True, "version": self._version(), "pid": os.getpid()}

    def state(self):
        """ Systems, objects, running jobs and open dialogs of the session.

        Start here: the ids returned are the sys= and obj= of the other
        commands.
        """
        from ehbackend import mm_inspect
        systems = []
        for e_id, s in self.p_session.psystem.items():
            if s is None:
                continue
            qc = None
            if getattr(s, "qcModel", None) is not None:
                state = getattr(s, "electronicState", None)
                qc = {"model": type(s.qcModel).__name__.replace("QCModel", ""),
                      "hamiltonian": getattr(s.qcModel, "hamiltonian", None),
                      "atoms": len(getattr(s, "e_qc_table", None) or []) or len(s.atoms),
                      "charge": getattr(state, "charge", None), "multiplicity": getattr(state, "multiplicity", None)}
            try:
                ff = mm_inspect.force_field_name(s)
            except Exception:
                ff = None
            systems.append({
                "id": e_id, "name": s.label, "tag": getattr(s, "e_tag", None), "atoms": len(s.atoms),
                "active": e_id == self.p_session.active_id, "force_field": ff, "qc": qc,
                "fixed_atoms": len(getattr(s, "e_fixed_table", None) or []),
                "restraints": [k for k, v in (getattr(s, "e_restraints_dict", None) or {}).items() if v and v[0]],
                "working_folder": getattr(s, "e_working_folder", None),
                "jobs": len(getattr(s, "e_job_history", None) or {}),
            })
        objects = [{"id": v.index, "name": v.name, "system": getattr(v, "e_id", None),
                    "frames": len(v.frames), "atoms": len(v.atoms), "visible": bool(v.active)}
                   for v in self.vm_session.vm_objects_dic.values()]
        running = []
        for e_id, entry in getattr(self.p_session, "process_pool", {}).items():
            if entry and entry[1].is_alive() and e_id in self.p_session.psystem:
                s = self.p_session.psystem[e_id]
                running.append({"system": e_id, "job": s.e_step_counter,
                                "type": s.e_job_history.get(s.e_step_counter, {}).get("simulation_type")})
        return {"version": self._version(), "systems": systems, "objects": objects,
                "frame": int(self.vm_session.get_frame() or 0), "running_jobs": running,
                "session_file": getattr(self.main, "session_filename", None), "dialogs": self.dialogs()}

    def atoms(self, obj=None, sys=None, atoms=None, chain=None, resi=None, resn=None, name=None, symbol=None,
              within=None, of=None, by_residue=False, frame=None, limit=200):
        """ Lists atoms (index, name, residue, chain, element, xyz, charge, QC/fixed).

        Args:
          obj, sys: object / system (defaults: last object of the active system)
          atoms: indices "0-10,15" or "all"
          chain, resi, resn, name, symbol: filters, e.g. resn="HIS", resi="10-20", symbol="C,N"
          within, of: keep atoms within this distance (A) of the atoms `of`
          by_residue: extend the selection to whole residues
          frame: coordinates of this frame (default last)
          limit: maximum number of atoms listed (the count is always given)
        """
        vobject = self._vobject(obj, sys)
        if atoms is None and all(v is None for v in (chain, resi, resn, name, symbol, within)):
            atoms = "all"
        chosen = self._select_atoms(vobject, atoms, chain, resi, resn, name, symbol, within, of, frame, by_residue)
        xyz = self._coords(vobject, frame)
        system = self.p_session.psystem.get(vobject.e_id)
        qc = set(getattr(system, "e_qc_table", None) or [])
        fixed = set(getattr(system, "e_fixed_table", None) or [])
        charges = None
        try:
            charges = system.mmState.charges
        except Exception:
            pass
        by_index = {a.index - 1: a for a in vobject.atoms.values()}
        rows = []
        for i in chosen[:int(limit)]:
            a = by_index.get(i)
            if a is None:
                continue
            rows.append({
                "index": i, "name": a.name, "element": getattr(a, "symbol", None),
                "resn": getattr(getattr(a, "residue", None), "name", None),
                "resi": getattr(getattr(a, "residue", None), "index", None),
                "chain": getattr(getattr(a, "chain", None), "name", None),
                "xyz": [round(float(c), 4) for c in xyz[i]],
                "charge": round(float(charges[i]), 4) if charges is not None else None,
                "qc": i in qc, "fixed": i in fixed,
            })
        return {"object": vobject.index, "system": vobject.e_id, "count": len(chosen),
                "indices": chosen if len(chosen) <= 5000 else None, "atoms": rows}

    def measure(self, atoms, obj=None, sys=None, frame=None, frames=None):
        """ Distance (2 atoms), angle (3) or dihedral (4), in A / degrees.

        Args:
          atoms: the 2-4 atom indices, or a list of such lists
          frame: one frame (default last)
          frames: "all" or "0-20" for a value per frame (trajectories, scans)
        """
        import numpy as np
        vobject = self._vobject(obj, sys)
        groups = atoms if atoms and isinstance(atoms[0], (list, tuple)) else [atoms]
        groups = [parse_indices(g) for g in groups]
        if frames is None:
            frame_list = [self._frame_index(vobject, frame)]
        elif str(frames).lower() == "all":
            frame_list = list(range(len(vobject.frames)))
        else:
            frame_list = parse_indices(frames)

        def value(xyz, g):
            p = [xyz[i] for i in g]
            if len(g) == 2:
                return float(np.linalg.norm(p[0] - p[1]))
            if len(g) == 3:
                return _angle(*p)
            if len(g) == 4:
                return _dihedral(*p)
            raise APIError("measure takes 2, 3 or 4 atoms, got {}.".format(len(g)))

        out = []
        for g in groups:
            kind = {2: "distance", 3: "angle", 4: "dihedral"}.get(len(g), "?")
            values = [round(value(self._coords(vobject, f), g), 4) for f in frame_list]
            out.append({"atoms": g, "kind": kind, "unit": "A" if kind == "distance" else "deg",
                        "values": values if frames is not None else None,
                        "value": values[0] if frames is None else None})
        return {"object": vobject.index, "frames": frame_list if frames is not None else frame_list[0], "results": out}

    # ================================================================ systems
    def load(self, path):
        """ Opens a file as File > Open (.easy session, .pkl/.yaml system, PDB/XYZ/MOL2...).

        Args:
          path: file path
        """
        path = os.path.abspath(os.path.expanduser(str(path)))
        if not os.path.isfile(path):
            raise APIError("File not found: {}".format(path))
        before_s = self._system_ids()
        before_o = set(self.vm_session.vm_objects_dic)
        self.vm_session.load(path)
        if path.endswith(".easy"):
            self.main.session_filename = path
        return {"new_systems": sorted(self._system_ids() - before_s),
                "new_objects": sorted(set(self.vm_session.vm_objects_dic) - before_o)}

    @off_main_thread
    def fetch_structure(self, source, identifier, load=True):
        """ Downloads a structure from the PDB or the AlphaFold DB (File > Fetch Structure).

        The file goes to ~/.easyhybrid/fetched/ and, with load=true, opens as File > Open does.

        Args:
          source: "pdb" (PDB id, e.g. 1AKI) or "alphafold" (UniProt accession, e.g. P69905)
          identifier: the id or accession
          load: open the downloaded file as a new system (default true)
        """
        from util.structure_fetch import FetchError, fetch
        try:
            path = fetch(str(source).lower(), str(identifier))
        except FetchError as error:
            raise APIError(str(error))
        if not load:
            return {"path": path}
        return dict(self._on_main(lambda: self.load(path)), path=path)

    def new_system(self, coordinates, force_field="other", name=None, tag="molsys", topology=None,
                   parameters=None, parameter_folder=None):
        """ Creates a system as File > New (force field and coordinates).

        Args:
          coordinates: coordinate file (pdb, xyz, mol2, crd...) or a .pkl/.yaml system
          force_field: "amber" (topology=.prmtop), "charmm" (topology=.psf, parameters=[.prm...]),
                       "opls", "dyff", "pkl" (pDynamo file) or "other" (no force field)
          name, tag: system name and tag
          parameter_folder: OPLS/DYFF parameter set (default: the pDynamo OPLS protein set / dyff-1.0)
        """
        types = {"amber": 0, "charmm": 1, "opls": 2, "pkl": 3, "other": 4, "dyff": 5}
        if force_field not in types:
            raise APIError("force_field must be one of {}.".format(", ".join(types)))
        system_type = types[force_field]
        coordinates = os.path.abspath(os.path.expanduser(coordinates))
        if not os.path.isfile(coordinates):
            raise APIError("File not found: {}".format(coordinates))
        files = {"coordinates": coordinates, "charges": None}
        if system_type == 0:
            files["amber_prmtop"] = os.path.abspath(os.path.expanduser(topology or ""))
        elif system_type == 1:
            files["charmm_psf"] = os.path.abspath(os.path.expanduser(topology or ""))
            files["charmm_par"] = [os.path.abspath(os.path.expanduser(p)) for p in (parameters or [])]
        elif system_type == 2:
            files["prm_folder"] = parameter_folder or os.path.join(os.environ.get("PDYNAMO3_PARAMETERS", ""),
                                                                   "forceFields/opls/protein")
        elif system_type == 5:
            from pdynamo.dyff_edits import dyff_parameter_dir
            files["prm_folder"] = parameter_folder or dyff_parameter_dir("dyff-1.0")
            if coordinates.lower().endswith(".mol2"):
                try:
                    from util.file_parser import read_MOL2
                    files["charges"] = read_MOL2(coordinates)["charges"]
                except Exception:
                    files["charges"] = None
        before = self._system_ids()
        self.p_session.load_a_new_pDynamo_system_from_dict(input_files=files, system_type=system_type,
                                                           name=name, tag=tag)
        new = sorted(self._system_ids() - before)
        if not new:
            raise APIError("The system was not created (see events).")
        e_id = new[-1]
        return {"system": e_id, "name": self.p_session.psystem[e_id].label,
                "atoms": len(self.p_session.psystem[e_id].atoms),
                "objects": [v.index for v in self._objects_of(e_id)]}

    def save_session(self, path=None):
        """ Saves the session (.easy). Without path, to the current session file.

        Args:
          path: .easy file
        """
        path = path or getattr(self.main, "session_filename", None)
        if not path:
            raise APIError("No session file yet: give path=.../name.easy")
        path = os.path.abspath(os.path.expanduser(path))
        if not path.endswith(".easy"):
            path += ".easy"
        self.p_session.save_easyhybrid_session(filename=path)
        self.main.session_filename = path
        return {"saved": path}

    def activate(self, sys):
        """ Makes a system the active one (target of menus and of commands without sys=).

        Args:
          sys: system id
        """
        e_id, system = self._system(sys)
        self._activate(e_id)
        return {"active": e_id, "name": system.label}

    def set_qc(self, atoms=None, method="am1", charge=0, multiplicity=1, engine="pdynamo", sys=None, obj=None,
               chain=None, resi=None, resn=None, name=None, within=None, of=None, by_residue=False,
               restricted=True, orca_keywords="HF 6-31G*", gfn=2, cpus=1, scratch=None):
        """ Defines the QC region and the QC method (System > Set QC Region).

        Args:
          atoms: QC atoms ("0-15,20", a list, or "all" for a pure QC system); or use the filters below
          chain, resi, resn, name, within, of, by_residue: atom filters as in `atoms`
          method: pdynamo engine: am1, am1dphot, pm3, pm6, rm1, mndo
          engine: "pdynamo" (semiempirical), "orca", "xtb"
          charge, multiplicity: of the QC region
          orca_keywords: ORCA method line, e.g. "B3LYP 6-31G* D3"
          gfn: xTB GFN version (0, 1, 2)
          cpus: xTB threads
        """
        engine = str(engine).lower()
        if engine not in ("pdynamo", "orca", "xtb"):
            raise APIError("engine must be pdynamo, orca or xtb.")
        if engine == "pdynamo" and str(method).lower() not in _MNDO_METHODS:
            raise APIError("method must be one of {} (or engine=orca/xtb).".format(", ".join(_MNDO_METHODS)))
        vobject = self._vobject(obj, sys)
        e_id = vobject.e_id
        _, system = self._system(e_id)
        self._activate(e_id)
        if atoms is not None and str(atoms).strip().lower() == "all":
            qc_list = []
        else:
            qc_list = self._select_atoms(vobject, atoms, chain, resi, resn, name, None, within, of, None, by_residue)
            if not qc_list:
                raise APIError("No atom selected for the QC region.")
        if len(qc_list) == len(system.atoms):
            qc_list = []
        residue_dict = {}
        by_index = {a.index - 1: a for a in vobject.atoms.values()}
        for i in qc_list:
            residue = getattr(by_index.get(i), "residue", None)
            if residue is not None:
                residue_dict.setdefault(residue.index, []).append(i)
        system.e_qc_table = qc_list
        system.e_qc_residue_table = residue_dict

        parameters = {"charge": int(charge), "multiplicity": int(multiplicity), "isSpinRestricted": bool(restricted),
                      "qcmodel": "mndo", "method": str(method).lower(),
                      "energyTolerance": 0.0001, "densityTolerance": 1e-08, "maximumIterations": 550}
        scratch = scratch or os.environ.get("PDYNAMO3_SCRATCH") or os.path.expanduser("~")
        if engine == "pdynamo":
            if parameters["method"] not in _MNDO_METHODS:
                raise APIError("method must be one of {} (or engine=orca/xtb).".format(", ".join(_MNDO_METHODS)))
            parameters["qcengine"] = "pDynamo"
        elif engine == "orca":
            parameters.update({"qcengine": "ORCA", "orca_options": orca_keywords, "orca_scratch": scratch,
                               "random_scratch": False})
        elif engine == "xtb":
            parameters.update({"qcengine": "xTB", "gfn": int(gfn), "parallel": int(cpus), "acc": 1.0,
                               "iterations": 300, "fermi_temp": 300.0, "keywords": "",
                               "scratch": os.path.join(scratch, str(getattr(system, "e_tag", "") or "xtb")),
                               "xtb_backup_files": ["log"]})
        else:
            raise APIError("engine must be pdynamo, orca or xtb.")
        ok = self.p_session.define_a_new_QCModel(system=None, parameters=parameters, vismol_object=vobject)
        if not ok:
            raise APIError("The QC model was not defined (see events).")
        return {"system": e_id, "qc_atoms": len(qc_list) or len(system.atoms), "engine": parameters["qcengine"],
                "method": parameters["method"] if engine == "pdynamo" else (orca_keywords if engine == "orca" else "GFN{}-xTB".format(gfn)),
                "charge": int(charge), "multiplicity": int(multiplicity),
                "link_atoms": len(getattr(getattr(system, "qcState", None), "boundaryAtoms", None) or [])}

    def fix_atoms(self, atoms=None, free_within=None, of=None, by_residue=True, clear=False, sys=None, obj=None,
                  chain=None, resi=None, resn=None, name=None):
        """ Sets the fixed atoms of a system (System > Set as Fixed).

        Args:
          atoms: atoms to fix ("0-100", a list, or filters chain/resi/resn/name)
          free_within, of: instead, fix everything EXCEPT the atoms within this distance (A) of `of`
          by_residue: with free_within, keep whole residues free (default true)
          clear: free every atom
        """
        vobject = self._vobject(obj, sys)
        e_id = vobject.e_id
        _, system = self._system(e_id)
        self._activate(e_id)
        if clear:
            fixed = []
        elif free_within is not None:
            free = set(self._select_atoms(vobject, None, None, None, None, None, None, free_within, of, None, by_residue))
            fixed = [i for i in range(len(system.atoms)) if i not in free]
        else:
            fixed = self._select_atoms(vobject, atoms, chain, resi, resn, name)
            if not fixed:
                raise APIError("No atom selected.")
        self.p_session.define_free_or_fixed_atoms_from_iterable(fixed)
        for v in self._objects_of(e_id):
            self.p_session._apply_fixed_representation_to_vobject(system_id=None, vismol_object=v)
            self.p_session._apply_QC_representation_to_vobject(system_id=None, vismol_object=v)
        self.vm_session.vm_glcore.queue_draw()
        return {"system": e_id, "fixed_atoms": len(fixed), "free_atoms": len(system.atoms) - len(fixed)}

    def energy(self, sys=None, obj=None, frame=None):
        """ Single-point energy (kJ/mol) with its terms, at the coordinates of obj/frame.

        Args:
          obj, frame: coordinates to use (default: last frame of the last object)
        """
        vobject = self._vobject(obj, sys)
        _, system = self._system(vobject.e_id)
        if getattr(system, "mmModel", None) is None and getattr(system, "qcModel", None) is None:
            raise APIError("System {} has no energy model (force field or QC model).".format(system.e_id))
        f = self._use_coordinates(vobject, frame)
        energy = system.Energy(log=None)
        terms = getattr(getattr(system, "scratch", None), "energyTerms", None)
        return {"system": system.e_id, "object": vobject.index, "frame": f, "energy": round(float(energy), 6),
                "unit": "kJ/mol", "terms": {k: round(float(v), 6) for k, v in dict(terms or {}).items()}}

    # ============================================================= simulations
    def optimize(self, obj=None, sys=None, frame=None, optimizer="ConjugatedGradient", max_iterations=600,
                 rms_gradient=0.1, name=None, folder=None, save_trajectory=False, save_frequency=10, wait=None,
                 remote=None, remote_cpus=None):
        """ Geometry optimization (Simulate > Geometry Optimization). Returns the job; see wait.

        Args:
          obj, frame: starting coordinates
          optimizer: ConjugatedGradient, SteepestDescent, LFBGS, QuasiNewton, FIRE
          max_iterations, rms_gradient: convergence (rms gradient in kJ/mol/A)
          name: name of the result object / trajectory
          folder: output folder (default: the system's working folder)
          save_trajectory: also write the optimization path (.ptGeo)
          remote: run on this remote machine (see remotes); default: Simulate > Run Simulations On
          remote_cpus: CPUs requested from the remote machine (default: its profile)
          wait: wait for the job and return its result in this call (default: the AI settings)
        """
        vobject = self._vobject(obj, sys)
        _, system = self._system(vobject.e_id)
        self._use_coordinates(vobject, frame)
        folder = self._folder(folder, system)
        name = name or "{}_opt".format(system.e_tag or "system")
        parameters = {"simulation_type": "Geometry_Optimization", "trajectory_name": None, "dialog": False,
                      "folder": folder, "optimizer": optimizer, "maximumIterations": int(max_iterations),
                      "logFrequency": 10, "save_frequency": int(save_frequency),
                      "rmsGradientTolerance": float(rms_gradient), "save_format": None,
                      "save_traj": False, "save_pdb": False, "vobject_name": name}
        if save_trajectory:
            name = self._unique_name(folder, name)
            parameters.update({"save_traj": True, "trajectory_name": name + ".ptGeo", "save_format": ".ptGeo",
                               "vobject_name": name})
        self._remote_args(parameters, locals())
        return self._start(parameters, vobject, system)

    def _rc(self, rc, vobject, frame, system):
        """ Reaction coordinate dict of the scan/US windows from a short spec. """
        from gui.widgets.custom_widgets.reaction_coordinate import compute_sigma_a1_a3
        if not isinstance(rc, dict):
            raise APIError("A reaction coordinate is a dict: {type, atoms, step, nsteps, ...}.")
        rc_type = _RC_TYPES.get(str(rc.get("type", "distance")).lower())
        if rc_type is None:
            raise APIError("rc type must be distance, multiple_distance, multiple_distance_4 or dihedral.")
        atoms = parse_indices(rc.get("atoms"))
        need = {"simple_distance": 2, "multiple_distance": 3, "multiple_distance*4atoms": 4, "dihedral": 4}[rc_type]
        if not atoms or len(atoms) != need:
            raise APIError("{} needs {} atoms.".format(rc_type, need))
        xyz = self._coords(vobject, frame)
        import numpy as np
        d = lambda i, j: float(np.linalg.norm(xyz[i] - xyz[j]))
        s13, s31 = (1.0, -1.0) if rc_type.startswith("multiple") else (None, None)
        mass_weighted = bool(rc.get("mass_weighted", False)) and rc_type == "multiple_distance"
        if mass_weighted:
            s13, s31 = compute_sigma_a1_a3(vobject, atoms[0], atoms[2])
        if rc_type == "simple_distance":
            start = d(atoms[0], atoms[1])
        elif rc_type == "multiple_distance":
            start = s13 * d(atoms[0], atoms[1]) + s31 * d(atoms[1], atoms[2])
        elif rc_type == "multiple_distance*4atoms":
            start = d(atoms[0], atoms[1]) - d(atoms[2], atoms[3])
        else:
            start = _dihedral(*[xyz[i] for i in atoms])
        if rc.get("start") is not None:
            start = float(rc["start"])
        by_index = {a.index - 1: a for a in vobject.atoms.values()}
        out = {"rc_type": rc_type, "ATOMS": atoms, "ATOM_NAMES": [getattr(by_index.get(i), "name", "X") for i in atoms],
               "dminimum": round(start, 5), "sigma_pk1pk3": s13, "sigma_pk3pk1": s31,
               "nsteps": int(rc.get("nsteps", 10)), "dincre": float(rc.get("step", 0.1)),
               "force_constant": float(rc.get("force_constant", 4000.0))}
        if mass_weighted:
            out["MC"] = True
        return out

    def scan(self, rc1, rc2=None, obj=None, sys=None, frame=None, name="scan", folder=None, cpus=1,
             optimizer="ConjugatedGradient", max_iterations=1000, rms_gradient=0.1, wait=None,
             remote=None, remote_cpus=None):
        """ Relaxed surface scan, 1D or 2D (Simulate > Reaction Coordinate Scans).

        A reaction coordinate is a dict:
          {"type": "distance" | "multiple_distance" | "multiple_distance_4" | "dihedral",
           "atoms": [i, j(, k(, l))], "step": 0.1, "nsteps": 20,
           "force_constant": 4000, "mass_weighted": false, "start": null}
        multiple_distance (3 atoms) is d(i-j) - d(j-k), the atom j moving from i to k;
        multiple_distance_4 is d(i-j) - d(k-l). start defaults to the current value.

        Args:
          rc1: first coordinate
          rc2: second coordinate (2D scan, run on `cpus` processes)
          obj, frame: starting coordinates
          name: trajectory name (folder <name>.ptGeo)
          cpus: processes for a 2D scan
          remote: run on this remote machine (see remotes); default: Simulate > Run Simulations On
          remote_cpus: CPUs requested from the remote machine (default: its profile)
          wait: wait for the job and return its result in this call (default: the AI settings)
        """
        vobject = self._vobject(obj, sys)
        _, system = self._system(vobject.e_id)
        f = self._use_coordinates(vobject, frame)
        folder = self._folder(folder, system)
        name = self._unique_name(folder, name)
        parameters = {"simulation_type": "Relaxed_Surface_Scan", "logFrequency": 50, "optimizer": optimizer,
                      "folder": folder, "maximumIterations": float(max_iterations),
                      "rmsGradientTolerance": float(rms_gradient), "traj_folder_name": name, "vobject_name": name,
                      "initial_coordinates": vobject.name, "_is_ts_centered": False,
                      "RC1": self._rc(rc1, vobject, f, system)}
        if rc2:
            parameters.update({"RC2": self._rc(rc2, vobject, f, system), "NmaxThreads": int(cpus),
                               "traj_type": "pklfolder2D"})
        else:
            parameters.update({"RC2": None, "NmaxThreads": 1, "traj_type": "pklfolder"})
        self._remote_args(parameters, locals())
        job = self._start(parameters, vobject, system)
        job["rc1_start"] = parameters["RC1"]["dminimum"]
        if rc2:
            job["rc2_start"] = parameters["RC2"]["dminimum"]
        return job

    def md(self, obj=None, sys=None, frame=None, steps=1000, time_step=0.001, integrator="Langevin",
           temperature=300.0, collision_frequency=25.0, name=None, folder=None, save_frequency=50,
           log_frequency=100, seed=None, temperature_end=None, scale_option="constant", scale_frequency=10,
           temperature_coupling=0.1, pressure=None, pressure_coupling=2000.0, wait=None,
           remote=None, remote_cpus=None):
        """ Molecular dynamics (Simulate > Molecular Dynamics). Returns the job; see wait.

        Args:
          steps, time_step: number of steps and step in ps (0.001 = 1 fs)
          integrator: Langevin, Verlet or LeapFrog
          temperature: K; with temperature_end and scale_option "linear"/"exponential" a heating ramp
          collision_frequency: Langevin, ps^-1
          name: trajectory name (None = no trajectory saved)
          save_frequency: steps between saved frames
          pressure: atm, LeapFrog only (NPT)
          remote: run on this remote machine (see remotes); default: Simulate > Run Simulations On
          remote_cpus: CPUs requested from the remote machine (default: its profile)
          wait: wait for the job and return its result in this call (default: the AI settings)
        """
        import random
        vobject = self._vobject(obj, sys)
        _, system = self._system(vobject.e_id)
        self._use_coordinates(vobject, frame)
        folder = self._folder(folder, system)
        integrator = {"langevin": "Langevin", "verlet": "Verlet", "leapfrog": "LeapFrog"}.get(str(integrator).lower())
        if integrator is None:
            raise APIError("integrator must be Langevin, Verlet or LeapFrog.")
        leapfrog = integrator == "LeapFrog"
        parameters = {
            "simulation_type": "Molecular_Dynamics", "integrator": integrator, "logFrequency": int(log_frequency),
            "seed": int(seed) if seed is not None else random.randint(1, 10 ** 6), "steps": int(steps),
            "timeStep": float(time_step), "trajectories": None, "folder": folder,
            "temperatureScaleFrequency": int(scale_frequency), "temperatureScaleOption": scale_option,
            "temperatureStart": float(temperature),
            "temperatureStop": None if scale_option == "constant" else float(temperature_end or temperature),
            "pressure": float(pressure) if (leapfrog and pressure is not None) else None,
            "pressureControl": bool(leapfrog and pressure is not None),
            "pressureCoupling": float(pressure_coupling) if leapfrog else None,
            "temperature": float(temperature), "temperatureControl": True,
            "temperatureCoupling": float(temperature_coupling) if leapfrog else None,
            "collisionFrequency": float(collision_frequency) if integrator == "Langevin" else None,
            "restraints": None, "trajectory_name": None,
        }
        if name:
            name = self._unique_name(folder, name)
            parameters.update({"trajectory_name": name, "trajectory_format": ".ptGeo",
                               "trajectory_frequency": int(save_frequency)})
        self._remote_args(parameters, locals())
        return self._start(parameters, vobject, system)

    def metadynamics(self, atoms, cv="distance", obj=None, sys=None, frame=None, sigma=0.1, height=1.0, pace=50,
                     steps=10000, time_step=0.001, temperature=300.0, collision_frequency=25.0,
                     bias_factor=None, cv_r0=3.0, cv_n=6, cv_m=12, cv_axis="z",
                     name=None, folder=None, save_frequency=100, log_frequency=500, seed=None, wait=None):
        """ Metadynamics on a collective variable (Simulate > Metadynamics). Returns the job; see wait.

        Gaussian hills are added to the bias every pace steps at the current value of the collective
        variable, during a Langevin MD. Output (in <folder>/<name>/): hills.dat (each hill), fes.dat (free
        energy along the variable, minimum = 0), and the trajectory. A bias that keeps growing after the free
        energy is flat means the variable is not yet well explored: with bias_factor (well-tempered) the hills
        shrink as the bias grows.

        The collective variables (sigma is in the units of the variable):
          distance             two atoms; A
          angle                three atoms, the angle at the middle one; degrees
          dihedral             four atoms; degrees; periodic (the hills wrap around -180/180)
          com_distance         distance between the centres of mass of two groups; A
          distance_difference  d(a,b) - d(c,d) for four atoms: a bond breaking or forming; A
          coordination         sum of switching functions s(r) = (1-(r/r0)^n)/(1-(r/r0)^m) between two groups;
                               dimensionless (cv_r0, cv_n, cv_m)
          gyration             radius of gyration of one group; A
          axis_distance        the projection of the distance a -> b on an axis (cv_axis: x, y or z); A
          rmsd                 RMSD of one group to its positions at the start of the run, after superposition; A

        Args:
          atoms: the atoms, 0-based and in order. "picking" takes the picked atoms #1-#4 (atom variables), and
            "viewing" the atoms selected in the 3D view (one group: gyration and rmsd). A flat list for the atom CVs (2 for distance and axis_distance,
            3 for angle, 4 for dihedral and distance_difference), e.g. [1, 4]. A list of groups for com_distance and
            coordination (two groups), e.g. [[0, 1, 2], [10, 11]], or the text "0-2; 10-11". gyration and rmsd take
            one group, flat or as [[...]]. Or EasyHybrid selection criteria (as the Terminal's select: chain, resi,
            resn, name, symbol, and not_* to exclude), one slot per atom or group separated by ";", e.g.
            "resi=1 name=CA ; resi=4 name=CA" or "resi=0-2 ; resi=9-10". Each slot of an atom CV must match one atom.
          cv: the collective variable: distance, angle, dihedral, com_distance, distance_difference, coordination,
            gyration, axis_distance or rmsd
          cv_r0: coordination: the switching distance r0, A
          cv_n: coordination: the exponent n of the numerator (integer >= 1)
          cv_m: coordination: the exponent m of the denominator (integer > n)
          cv_axis: axis_distance: x, y or z
          sigma: width of a hill, in the units of the variable
          height: height of a hill, kJ/mol (0 gives plain MD, with the same output)
          pace: steps between hills
          bias_factor: well-tempered bias factor gamma (> 1); None = standard metadynamics
          save_frequency: steps between saved frames
          wait: wait for the job and return its result in this call (default: the AI settings)
        """
        import random
        from ehbackend.p_methods.metadynamics import make_cv, normalise_cv_atoms, CV_NAMES, CV_SPECS
        if cv not in CV_NAMES:
            raise APIError("cv: one of %s." % ", ".join(CV_NAMES))
        vobject = self._vobject(obj, sys)
        source = str(atoms).strip().lower()
        if source in ("picking", "viewing"):             # . the picked atoms #1-#4, or the viewing selection
            from util.atom_selection import picked_atoms, viewing_atoms
            try:
                ids = (picked_atoms if source == "picking" else viewing_atoms)(self.vm_session, vobject)
            except ValueError as exc:
                raise APIError("atoms: %s" % exc)
            if not ids:
                raise APIError("atoms: no atoms in the %s selection." % (
                    "picking (pick the atoms in order, #1 to #4)" if source == "picking" else "viewing"))
            if CV_SPECS[cv][0] == "groups":
                if source == "picking":
                    raise APIError("atoms: the picked atoms are for atom variables; %s takes groups: use viewing "
                                   "(gyration, rmsd), criteria or indices (\"0-2; 9-10\")" % cv)
                if cv not in ("gyration", "rmsd"):
                    raise APIError("atoms: %s needs two groups: use criteria or indices (\"0-2; 9-10\")" % cv)
                spec = [ids]
            else:
                spec = ids
        elif "=" in str(atoms):                          # . EasyHybrid selection criteria (see util/atom_selection.py)
            from util.atom_selection import resolve_slots
            try:
                slots = resolve_slots(atoms, vobject)
            except ValueError as exc:
                raise APIError("atoms: %s" % exc)
            if CV_SPECS[cv][0] == "groups":
                spec = slots
            else:
                several = [i + 1 for i, slot in enumerate(slots) if len(slot) != 1]
                if several:
                    raise APIError("atoms: slot(s) %s of %s match more than one atom; add name=, symbol= or resi= to "
                                   "narrow them" % (", ".join(map(str, several)), cv))
                spec = [slot[0] for slot in slots]
        else:
            spec = _cv_atoms(atoms)
        try:
            spec = normalise_cv_atoms(cv, spec)
            if cv != "rmsd":                             # . the rmsd needs the coordinates: checked when it runs
                make_cv(cv, spec, r0=float(cv_r0), n=int(cv_n), m=int(cv_m), axis=str(cv_axis))
        except ValueError as exc:
            raise APIError(str(exc))
        if float(sigma) <= 0 or float(height) < 0 or int(pace) < 1:
            raise APIError("sigma must be positive, height not negative and pace at least 1.")
        if bias_factor is not None and float(bias_factor) <= 1.0:
            raise APIError("bias_factor (gamma) must be greater than 1.")
        _, system = self._system(vobject.e_id)
        self._use_coordinates(vobject, frame)
        folder = self._folder(folder, system)
        name = self._unique_name(folder, name or "metadynamics")
        if spec and isinstance(spec[0], list):
            bias_atoms = tuple(tuple(g) for g in spec)
        else:
            bias_atoms = tuple(spec)
        parameters = {
            "simulation_type": "Metadynamics", "integrator": "Langevin", "logFrequency": int(log_frequency),
            "seed": int(seed) if seed is not None else random.randint(1, 10 ** 6), "steps": int(steps),
            "timeStep": float(time_step), "folder": folder, "temperatureStart": float(temperature),
            "temperature": float(temperature), "temperatureControl": True,
            "collisionFrequency": float(collision_frequency), "trajectories": None,
            "trajectory_name": name, "trajectory_format": ".ptGeo", "trajectory_frequency": int(save_frequency),
            "bias_cv": str(cv), "bias_atoms": bias_atoms, "bias_sigma": float(sigma), "bias_height": float(height),
            "bias_pace": int(pace), "bias_factor": float(bias_factor) if bias_factor else None,
            "bias_cv_options": {"r0": float(cv_r0), "n": int(cv_n), "m": int(cv_m), "axis": str(cv_axis)},
            "restraints": None,
        }
        job = self._start(parameters, vobject, system)
        job["results"] = os.path.join(folder, name)     # . hills.dat, fes.dat and the trajectory are here
        return job

    def metadynamics_analysis(self, folder, sys=None, trajectory=True, export=True):
        """ Analysis of a metadynamics run: the free energy rebuilt along the run (convergence), its minima and
        barriers, the statistics of the hills, and the frames of the trajectory (the variable, the bias, the RMSD to
        the first frame, the radius of gyration and the displacement of each atom). Returns the summary.

        Args:
          folder: the run folder (the <name> folder, with run.json, hills.dat and fes.dat; see Simulate > Metadynamics)
          sys: system id for the trajectory (default: the active system; it must have the atoms of the run)
          trajectory: read the frames of the trajectory (False: only the hills and the profile)
          export: write analysis/summary.json, analysis/convergence.csv and analysis/trajectory.csv in the folder
        """
        import csv
        import json
        from util import metadynamics_analysis as ma
        try:
            run = ma.load_run(folder)
        except (OSError, ValueError) as exc:
            raise APIError(str(exc))
        traj = None
        if trajectory:
            _, system = self._system(sys)
            try:
                traj = ma.trajectory_data(run, system)
            except (OSError, ValueError) as exc:
                raise APIError("Trajectory: {}".format(exc))
        conv = ma.convergence(run)
        result = ma.summary(run, traj=traj, conv=conv)
        if export:
            out = os.path.join(folder, "analysis")
            os.makedirs(out, exist_ok=True)
            with open(os.path.join(out, "summary.json"), "w", encoding="utf-8") as f:
                json.dump(result, f, indent=1)
            with open(os.path.join(out, "convergence.csv"), "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["cv (%s)" % run.unit] + ["F at %.0f%% (%d hills)" % (100 * fr, n)
                                                     for fr, n in zip(conv["fractions"], conv["hills"])])
                for k, x in enumerate(conv["grid"]):
                    w.writerow([x] + [float(p[k]) for p in conv["profiles"]])
            if traj is not None:
                with open(os.path.join(out, "trajectory.csv"), "w", newline="", encoding="utf-8") as f:
                    w = csv.writer(f)
                    w.writerow(["step", "time (ps)", "cv (%s)" % run.unit, "bias (kJ/mol)", "rmsd (A)", "rg (A)"])
                    for i in range(len(traj["step"])):
                        w.writerow([int(traj["step"][i]), float(traj["time"][i]), float(traj["cv"][i]),
                                    float(traj["bias"][i]), float(traj["rmsd"][i]), float(traj["rg"][i])])
            result["export"] = out
        return result

    def neb(self, reactant, product, reactant_frame=None, product_frame=None, images=11, max_iterations=600,
            rms_gradient=0.1, spring=500.0, spline=True, name="neb", folder=None, cpus=1, wait=None,
            remote=None, remote_cpus=None):
        """ Nudged elastic band between two objects of the same system (Simulate > NEB).

        Args:
          reactant, product: object ids (the last frame of each unless *_frame is given)
          images: number of structures, ends included
          spring: spring force constant
          spline: spline redistribution of the images
          cpus: processes for the image energies
          remote: run on this remote machine (see remotes); default: Simulate > Run Simulations On
          remote_cpus: CPUs requested from the remote machine (default: its profile)
          wait: wait for the job and return its result in this call (default: the AI settings)
        """
        import copy
        v1, v2 = self._vobject(reactant), self._vobject(product)
        if v1.e_id != v2.e_id:
            raise APIError("Reactant and product must belong to the same system.")
        _, system = self._system(v1.e_id)
        folder = self._folder(folder, system)
        name = self._unique_name(folder, name)
        self._use_coordinates(v2, product_frame)
        prod = copy.deepcopy(system.coordinates3)
        self._use_coordinates(v1, reactant_frame)
        reac = copy.deepcopy(system.coordinates3)
        parameters = {
            "simulation_type": "Nudged_Elastic_Band", "number_of_structures": int(images), "logFrequency": 1,
            "maximumIterations": int(max_iterations), "rmsGradientTolerance": float(rms_gradient),
            "trajectory_name": name, "folder": folder, "vobject_name": name,
            "fixedTerminalImages": True, "forceOneSingleImageOptimization": False,
            "forceSingleImageOptimizations": False, "forceSplineRedistributionCheckPerIteration": False,
            "freezeRMSGradientTolerance": 0.0, "optimizer": None, "poolFactory": int(cpus),
            "rmsGradientToleranceScale": 0.25, "splineRedistributionTolerance": 1.5,
            "springForceConstant": float(spring), "useSplineRedistribution": bool(spline),
            "reac_coordinates": reac, "prod_coordinates": prod, "obj1_key6": v1.key6, "obj2_key6": v2.key6,
            "external_coords": False,
        }
        self._remote_args(parameters, locals())
        return self._start(parameters, v1, system)

    def feneb(self, rc1=None, rc2=None, obj=None, sys=None, frame=None, images=None,
              steps_eq=2000, steps_dc=5000, time_step=0.001, temperature=300.0,
              collision_frequency=25.0, max_iterations=50, force_tolerance=2.0,
              spring=10.0, write_every_iteration=False, cpus=1, name="feneb", folder=None, wait=None,
              seed=None, optimizer="fire", tangent=None, force_metric=None, resume_from=None,
              band=None, cartesian=None, cartesian_force=1046.0, remote=None, remote_cpus=None,
              remove_rotation_translation=True):
        """ Free-energy nudged elastic band (Simulate > FENEB). Returns the job; see wait, job_summary.

        Builds an initial band from rc1 (+ rc2 for a 2D band): nsteps images,
        dminimum + dincre*i each, the same windowing scan()/umbrella() already
        use. The band then relaxes toward the minimum free-energy path: each
        image resamples with a short restrained MD segment every outer
        iteration, instead of the energy gradient neb() uses. The profile integrates sampled mean forces
        along the band, including the two fixed endpoints.

        Args:
          rc1, rc2: reaction coordinates as in scan() (type/atoms/step/nsteps/force_constant)
          seed: master seed for independent, reproducible MD streams
          optimizer: fire or paper
          tangent: improved, bisector or central secant
          force_metric: atom_rms, atom_max or component_rms (default depends on optimizer)
          resume_from: checkpoint path; max_iterations additional iterations
          images: override nsteps on rc1 (and rc2) with a single shared image count
          obj, frame: starting coordinates (every image samples from this same structure)
          steps_eq, steps_dc: equilibration/production MD steps per image, per iteration
          max_iterations: outer band-optimization iterations
          force_tolerance: convergence threshold on the maximum per-image force using force_metric
          spring: NEB-style spring force constant between images
          write_every_iteration: also keep a numbered trajectory copy per iteration (debugging)
          cpus: images in the same iteration sampled in parallel, one worker process per image
          band: folder of frames (a multi-frame object or a band written by an earlier run, one image per
            frame, e.g. "initial_band.ptGeo"): the band is read from it ("From Trajectory")
          cartesian: atoms (0-based, "0-15,20" or a list) whose raw Cartesian coordinates are the reaction
            coordinate (the paper's literal RCS, 3 dimensions per atom); needs band. Use instead of rc1.
          remove_rotation_translation: remove rigid-body motion during MD (default True).
            Set False to retain it for absolute Cartesian restraints. Resume uses checkpoint settings.
          cartesian_force: force constant of each Cartesian dimension, kJ/mol/A^2 (cartesian only)
          remote: run on this remote machine (see remotes); default: Simulate > Run Simulations On
          remote_cpus: CPUs requested from the remote machine (default: its profile)
          wait: wait for the job and return its result in this call (default: the AI settings)
        """
        vobject = self._vobject(obj, sys)
        _, system = self._system(vobject.e_id)
        f = self._use_coordinates(vobject, frame)
        folder = self._folder(folder, system)
        name = self._unique_name(folder, name, suffix="")
        input_type = 0
        source_folder = None
        if cartesian is not None:
            if not band:
                raise APIError("cartesian needs band: the folder of the frames that gives each image.")
            atoms = parse_indices(cartesian)
            if not atoms:
                raise APIError("cartesian needs at least one atom.")
            source_folder = self._folder(band, system)
            n_frames = len([x for x in os.listdir(source_folder) if x.startswith("frame") and x.endswith(".pkl")])
            if n_frames < 2:
                raise APIError("band folder has no frame*.pkl files: {}".format(source_folder))
            rc1d = {"rc_type": "cartesian_tether", "ATOMS": atoms,
                    "ATOM_NAMES": ["X"] * len(atoms), "force_constant": float(cartesian_force),
                    "dminimum": 0.0, "nsteps": n_frames}
            input_type = 1
        else:
            if rc1 is None:
                raise APIError("rc1 is required (or cartesian with band).")
            rc1d = self._rc(rc1, vobject, f, system)
            if images:
                rc1d["nsteps"] = int(images)
            if band:
                source_folder = self._folder(band, system)
                input_type = 1
        parameters = {
            "seed": None if seed is None else int(seed), "optimizer": optimizer, "tangent": tangent,
            "forceMetric": force_metric, "resumeFrom": resume_from,
            "removeRotationTranslation": bool(remove_rotation_translation),
            "simulation_type": "FENEB", "RC1": rc1d, "RC2": None, "folder": folder,
            "trajectory_name": name, "vobject_name": name,
            "equilibrationSteps": int(steps_eq), "productionSteps": int(steps_dc),
            "timeStep": float(time_step), "temperature": float(temperature),
            "collisionFrequency": float(collision_frequency), "maxIterations": int(max_iterations),
            "forceTolerance": float(force_tolerance), "springForceConstant": float(spring),
            "writeTrajectoriesEveryIteration": bool(write_every_iteration),
            "NmaxThreads": int(cpus), "input_type": input_type, "source_folder": source_folder,
        }
        if rc2:
            rc2d = self._rc(rc2, vobject, f, system)
            rc2d["nsteps"] = rc1d["nsteps"]
            parameters["RC2"] = rc2d
        self._remote_args(parameters, locals())
        return self._start(parameters, vobject, system)

    def simulate(self, parameters, obj=None, sys=None, frame=None):
        """ Any simulation from its full parameter dictionary (advanced).

        The dictionary is the one the Simulate windows build (see the
        "Export Script" output or pdynamo/p_methods). "simulation_type" is
        required; "folder" defaults to the working folder.

        Args:
          parameters: the dictionary
          obj, frame: starting coordinates
        """
        if not isinstance(parameters, dict) or "simulation_type" not in parameters:
            raise APIError("parameters must be a dict with simulation_type.")
        vobject = self._vobject(obj, sys)
        _, system = self._system(vobject.e_id)
        self._use_coordinates(vobject, frame)
        parameters = dict(parameters)
        parameters["folder"] = self._folder(parameters.get("folder"), system)
        self._remote_args(parameters, locals())
        return self._start(parameters, vobject, system)

    # ==================================================================== jobs
    def jobs(self, sys=None):
        """ Jobs of a system (or of all systems with sys="all"), newest last.

        Args:
          sys: system id, or "all"
        """
        if str(sys).lower() == "all":
            systems = [s for s in self.p_session.psystem.values() if s is not None]
        else:
            systems = [self._system(sys)[1]]
        out = []
        for s in systems:
            for key in sorted(s.e_job_history):
                out.append(self._job_info(s, key, s.e_job_history[key]))
        return {"jobs": out}

    def job_status(self, sys=None, job=None):
        """ Status of one job (default: the last job of the system).

        Args:
          sys, job: system id and job number
        """
        _, system = self._system(sys)
        key, job_record = self._job(system, job)
        return self._job_info(system, key, job_record)

    def import_result(self, sys=None, job=None, name=None):
        """ Imports the trajectory/frames of a finished job as a new object (the "Import..." of Finished!).

        Single-structure results (optimization without trajectory) already
        are an object: their id is returned.

        Args:
          sys, job: system id and job number (default: last job)
          name: name of the new object
        """
        _, system = self._system(sys)
        key, job_record = self._job(system, job)
        info = self._job_info(system, key, job_record)
        if info["status"] not in ("Finished", "Finished (not converged)"):
            raise APIError("Job {} is {}.".format(key, info["status"]))
        if job_record.get("simulation_type") == "Umbrella_Sampling":
            raise APIError("An umbrella sampling is analyzed with us_check and wham (sys={}, job={}).".format(
                system.e_id, key))
        logfile = job_record.get("logfile")
        folder = os.path.dirname(logfile) if logfile else None
        if not folder or not folder.endswith(".ptGeo") or not os.path.isdir(folder):
            if info["object"] is not None:
                return {"object": info["object"], "frames": len(self.vm_session.vm_objects_dic[info["object"]].frames),
                        "note": "single structure result"}
            raise APIError("Job {} wrote no trajectory to import.".format(key))
        data_type = "pklfolder"
        if any(re.match(r"frame\d+_\d+\.pkl$", f) for f in os.listdir(folder)):
            data_type = "pklfolder2D"
        try:
            from ehbackend.LogFileWriter import LogFileReader
            if LogFileReader(logfile).type is None:
                logfile = None
        except Exception:
            logfile = None
        name = name or "{}_{}_{}".format(system.label.strip(), job_record.get("simulation_type"), key)
        parameters = {"system_id": system.e_id, "data_path": folder, "data_type": data_type,
                      "new_vobj_name": name, "vobject_id": None, "vobject": None, "logfile": logfile,
                      "isAppend": False, "first": None, "last": None, "stride": None}
        self.p_session.import_data(parameters)
        vobject = parameters.get("vobject")
        if vobject is None:
            raise APIError("Import failed (see events).")
        return {"object": vobject.index, "name": vobject.name, "frames": len(vobject.frames),
                "data_type": data_type, "energies": bool(logfile)}

    def pes(self, sys=None, job=None, logfile=None, relative=True, path_from=None, path_to=None, detail=None):
        """ Energy profile/surface of a scan, NEB or refinement log (numbers, not a plot).

        1D: RC values, energies, extremes, interior local maxima (barriers)
        and minima. 2D: matrices with cell [i, j] = RC1 step i, RC2 step j,
        lowest/highest cells and the lowest-barrier path between the two
        minima (check it: isolated artefact cells can attract it; then give
        path_from/path_to).

        Args:
          sys, job: job whose log to read (default: last job of the active system)
          logfile: or the path of an output.log
          relative: energies relative to the lowest point (default true)
          path_from, path_to: 2D only, end cells [i, j] of the path (default: the two minima)
          detail: "summary" (no data arrays) or "full" (default: the AI settings)
        """
        from ehbackend.LogFileWriter import LogFileReader
        if logfile is None:
            _, system = self._system(sys)
            _, job_record = self._job(system, job)
            logfile = job_record.get("logfile")
        if not logfile or not os.path.isfile(logfile):
            raise APIError("Log file not found: {}".format(logfile))
        data = LogFileReader(logfile).get_data()
        if not data:
            raise APIError("No energy table in {}".format(logfile))
        import numpy as np
        Z = np.asarray(data["Z"], dtype=float)
        if relative:
            Z = Z - np.nanmin(Z)
        out = {"logfile": logfile, "type": data.get("type"), "unit": "kJ/mol",
               "rc1_atoms": data.get("RC1_indexes"), "rc2_atoms": data.get("RC2_indexes")}
        if data.get("type") == "plot2D":
            # . LogFileReader stores Z[j][i] (rows = RC2): transposed so that cell [i, j] is
            #   (RC1 step i, RC2 step j), the frame{i}_{j}.pkl of the scan
            Z = Z.T
            rc1, rc2 = np.asarray(data["RC1"], dtype=float).T, np.asarray(data["RC2"], dtype=float).T
            out.update({"shape": list(Z.shape), "RC1": np.round(rc1, 4).tolist(), "RC2": np.round(rc2, 4).tolist(),
                        "Z": np.round(Z, 3).tolist(),
                        "note": "cell [i, j] = RC1 step i, RC2 step j (structure frame{i}_{j}.pkl of the scan)"})
            out.update(_surface_2d(Z, lambda i, j: rc1[i, j], lambda i, j: rc2[i, j], path_from, path_to))
        else:
            rc1 = np.asarray(data["RC1"], dtype=float)
            out.update({"points": len(Z), "RC1": np.round(rc1, 4).tolist(), "Z": np.round(Z, 3).tolist()})
            out.update(_profile_1d(rc1, Z))
        if self._summary(detail):
            _drop_arrays(out, ("RC1", "RC2", "Z"), keep_short=out.get("type") != "plot2D")
        return out

    def pes_edit(self, obj=None, operation="delete", axis="rc2", lines=None, line=None, count=1,
                 interpolate_energy=False, name=None):
        """ Edits a 2D scan matrix into a NEW object: delete lines or interpolate new ones.

        The original object is not changed. Delete: the given lines disappear and the later
        indices move down. Interpolate: `count` lines are inserted between `line` and `line + 1`
        (coordinates and RC values interpolated linearly, cell by cell) and the later indices move
        up. The new cells have no energy (inf) unless interpolate_energy is true, which gives a
        linear ESTIMATE, not a calculated value (recalculate the new frames before using it).

        Args:
          obj: object of the 2D scan (default: the last object of the active system)
          operation: "delete" or "interpolate"
          axis: "rc2" = lines of constant RC2 step (the columns, horizontal axis of the PES plot) or
                "rc1" = lines of constant RC1 step (the rows, vertical axis)
          lines: delete only: line indices (0-based), e.g. [3, 5] or "3, 5-7"
          line: interpolate only: the new lines go between this line and the next one
          count: interpolate only: frames to insert (default 1)
          interpolate_energy: interpolate only: also interpolate the energies (default false)
          name: name of the new object
        """
        from util.pes_matrix_edit import (PESGrid, AXIS_COLUMN, AXIS_ROW, parse_line_list,
                                          create_edited_object)
        vobject = self._vobject(obj)
        data = None
        for item in self.p_session.psystem[vobject.e_id].e_logfile_data.get(vobject.index, []) or []:
            if item and item.get("type") == "plot2D":
                data = item
                break
        if data is None or not getattr(vobject, "idx_2D_xy", False):
            raise APIError("Object {} is not a 2D scan with an energy matrix (see state).".format(vobject.index))
        axis_key = str(axis).lower()
        if axis_key not in ("rc1", "rc2"):
            raise APIError('axis must be "rc1" or "rc2".')
        axis_id = AXIS_COLUMN if axis_key == "rc2" else AXIS_ROW
        grid = PESGrid.from_vobject(vobject.frames, vobject.idx_2D_xy, data)
        try:
            if operation == "delete":
                if lines is None:
                    raise APIError("delete needs lines.")
                if not isinstance(lines, (list, tuple)):
                    lines = parse_line_list(str(lines), grid.size(axis_id))
                out = grid.delete_lines(axis_id, lines)
                description = "deleted {} lines {}".format(axis_key, sorted(int(i) for i in lines))
            elif operation == "interpolate":
                if line is None:
                    raise APIError("interpolate needs line.")
                out = grid.interpolate_lines(axis_id, int(line), int(count), bool(interpolate_energy))
                description = "interpolated {} {} frame(s) after {} line {}{}".format(
                    count, axis_key, axis_key, line, ", energies interpolated (estimate)" if interpolate_energy else ", no energy")
            else:
                raise APIError('operation must be "delete" or "interpolate".')
        except ValueError as error:
            raise APIError(str(error))
        import re
        name = name or re.sub(r"(_edited)+$", "", vobject.name) + "_edited"
        new = create_edited_object(self.main, vobject, data, out, name, description)
        nx, ny = out.shape
        return {"object": new.index, "name": new.name, "frames": len(new.frames), "description": description,
                "shape": [ny, nx], "note": "shape = [RC1 steps, RC2 steps]; cells without energy are inf"}

    @off_main_thread
    def job_summary(self, sys=None, job=None, logfile=None, detail=None):
        """ What the log of a job says, as numbers: the "Plots" tab of View Log.

        Optimization: status, iterations, final energy and RMS gradient. MD:
        means of T and energies, drift. Scans: barriers, minima, 2D path.
        NEB: highest image, barrier. Umbrella sampling: overlap/deviation
        verdict. Normal modes: imaginary frequencies. Plus the ORCA/xTB files
        next to the log (energies of each calculation, last SCF, gap).

        Args:
          sys, job: the job (default: the last job of the active system)
          logfile: or the path of a log
          detail: "summary" (no plot data) or "full" (default: the AI settings)
        """
        from util.log_analysis import analyze
        sim_type = None
        if logfile is None:
            _, system = self._system(sys)
            _, job_record = self._job(system, job)
            logfile = job_record.get("logfile")
            sim_type = job_record.get("simulation_type")
        if not logfile or not os.path.isfile(logfile):
            raise APIError("Log file not found: {}".format(logfile))
        result = analyze(logfile, sim_type)
        out = {"logfile": logfile, "kind": result["kind"], "summary": dict(result["summary"])}
        if result.get("qc"):
            out["qc"] = {"program": result["qc"]["program"], "summary": dict(result["qc"]["summary"])}
        if self._summary(detail):
            out["plots"] = [p["title"] for p in result["panels"]]
        else:
            out["plots"] = result["panels"]
            if result.get("qc"):
                out["qc"]["plots"] = result["qc"]["panels"]
        return out

    # ========================================================== umbrella sampling
    def _us_folder(self, folder=None, sys=None, job=None):
        """ Folder of an umbrella sampling run: given, or that of a job. """
        if folder is None:
            _, system = self._system(sys)
            _, job_record = self._job(system, job)
            if job_record.get("simulation_type") != "Umbrella_Sampling":
                raise APIError("Job {} is a {}, not an umbrella sampling: give folder=.".format(
                    job_record.get("step_counter", job), job_record.get("simulation_type")))
            folder = os.path.dirname(job_record.get("logfile") or "")
        folder = os.path.abspath(os.path.expanduser(str(folder)))
        if not os.path.isdir(os.path.join(folder, "data_collection")):
            raise APIError("{} is not an umbrella sampling folder (no data_collection/).".format(folder))
        return folder

    def umbrella(self, source=None, sys=None, job=None, obj=None, frame=None, rc1=None, rc2=None,
                 force_constant=None, cpus=1, steps_eq=20000, steps_dc=50000, time_step=0.001,
                 integrator="Langevin", temperature=300.0, collision_frequency=25.0, temperature_coupling=0.1,
                 optimize=False, opt_max_iterations=600, opt_rms_gradient=0.1, save_frequency=100,
                 log_frequency=10, name="umbrella", folder=None, seed=None, wait=None,
                 remote=None, remote_cpus=None, array_tasks=None, adaptive=False, overlap_tolerance=0.03,
                 d_tolerance=0.5, alpha=0.5, k_max_factor=1.5, max_adaptive_iterations=5, max_new_windows=20,
                 insertion_mode="point"):
        """ Umbrella sampling (Simulate > Umbrella Sampling). Returns the job; see wait, us_check, wham.

        Two ways to define the windows:
          * from a scan trajectory (recommended; windows run in parallel):
            source=<folder .ptGeo> or sys/job of a finished scan. Each frame
            is a window, its target the RC value of the frame; the reaction
            coordinate is read from the scan's output.log (rc1/rc2 override it).
          * from one structure: obj (+frame) and rc1 with step and nsteps,
            the windows made one after the other (serial).
        Spacing and force constant go together: windows d apart overlap when
        d is about 2-3 sigma, sigma = sqrt(kT/2k) (k=600: 0.046 A at 300 K).

        Args:
          source: scan trajectory folder (.ptGeo); or sys and job of the scan
          obj, frame: starting structure (mode "from one structure")
          rc1, rc2: reaction coordinates as in scan; optional from a trajectory
          force_constant: restraint force constant, kJ/mol/A^2 (or per rc: "force_constant")
          cpus: windows run at the same time (from a trajectory)
          steps_eq, steps_dc: equilibration and data-collection steps per window
          time_step: ps; integrator: Langevin, Verlet, LeapFrog; temperature: K
          optimize: optimize each window with its restraint first
          save_frequency: steps between saved frames
          name: folder of the run (inside folder)
          remote: run on this remote machine (see remotes); default: Simulate > Run Simulations On
          remote_cpus: CPUs requested from the remote machine (default: its profile)
          adaptive: after the initial windows, iteratively insert a window wherever
            neighbours' RC distributions overlap below overlap_tolerance, and raise
            (then resample) a window's own force constant when its sampled mean drifts
            more than d_tolerance sigma from its target (k *= 1 + alpha*(D-d_tolerance),
            capped at k_max_factor per update); stops after max_adaptive_iterations or
            max_new_windows. Works for both 1D and 2D (rc1+rc2) runs.
            adaptive_summary.json in the run folder records what was done.
          insertion_mode: 2D only -- "point" inserts exactly the missing window
            (cheaper, the grid becomes irregular); "row_column" inserts a whole new
            row or column (one window per existing value of the other coordinate),
            keeping the grid rectangular at the cost of more windows per fix.
          remote: remote machine for the run (see remotes); needs SLURM
          array_tasks: split the windows over this many SLURM array tasks on the remote machine (each
            task runs some windows, on any node; results are merged when all tasks end). Needs remote, a
            parallel umbrella (one frame per window) and not adaptive; cpus = CPUs per task
          wait: wait for the job and return its result in this call (default: the AI settings)
        """
        import random
        md_integrator = {"langevin": "Langevin", "verlet": "Verlet", "leapfrog": "LeapFrog"}.get(str(integrator).lower())
        if md_integrator is None:
            raise APIError("integrator must be Langevin, Verlet or LeapFrog.")
        from_trajectory = source is not None or job is not None
        if from_trajectory:
            if source is None:
                _, system = self._system(sys)
                _, job_record = self._job(system, job)
                source = os.path.dirname(job_record.get("logfile") or "")
            source = os.path.abspath(os.path.expanduser(str(source)))
            if not os.path.isdir(source):
                raise APIError("Trajectory folder not found: {}".format(source))
            frames = sorted(f for f in os.listdir(source) if re.match(r"frame\d+(_\d+)?\.pkl$", f))
            if not frames:
                raise APIError("No frame*.pkl in {} (a scan .ptGeo folder is expected).".format(source))
            vobject = self._vobject(obj, sys)
        else:
            if rc1 is None:
                raise APIError("Give source= (a scan trajectory) or obj= and rc1= with step and nsteps.")
            vobject = self._vobject(obj, sys)
            frames = []
        _, system = self._system(vobject.e_id)
        f = self._use_coordinates(vobject, frame)
        folder = self._folder(folder, system)
        name = self._unique_name(folder, name, suffix="")

        def with_k(rc_dict, spec):
            k = (spec or {}).get("force_constant") if isinstance(spec, dict) else None
            k = k if k is not None else force_constant
            if k is None:
                raise APIError("Give force_constant= (kJ/mol/A^2 or kJ/mol/rad^2 for a dihedral).")
            rc_dict["force_constant"] = float(k)
            return rc_dict

        detected = {}
        if from_trajectory and (rc1 is None or (rc2 is None and any("_" in fr[5:] for fr in frames))):
            from ehbackend.LogFileWriter import detect_reaction_coordinates_from_log
            detected = detect_reaction_coordinates_from_log(os.path.join(source, "output.log")) or {}

        def coordinate(spec, key):
            if spec is not None:
                return with_k(self._rc(spec, vobject, f, system), spec)
            data = detected.get(key)
            if not data:
                return None
            if data.get("rc_type") == "advanced":
                return with_k({"rc_type": "advanced", "RC": [list(r) for r in data["RC"]],
                               "nsteps": 0, "dincre": 0.0, "dminimum": 0.0}, None)
            out = {"rc_type": data["rc_type"], "ATOMS": list(data["ATOMS"]),
                   "ATOM_NAMES": list(data.get("ATOM_NAMES") or []),
                   "sigma_pk1pk3": data.get("sigma_pk1pk3", 1.0 if data["rc_type"].startswith("multiple") else None),
                   "sigma_pk3pk1": data.get("sigma_pk3pk1", -1.0 if data["rc_type"].startswith("multiple") else None),
                   "dminimum": data.get("dminimum") or 0.0, "nsteps": 0, "dincre": 0.0}
            return with_k(out, None)

        RC1 = coordinate(rc1, "RC1")
        if RC1 is None:
            raise APIError("No reaction coordinate found in {}/output.log: give rc1=.".format(source))
        RC2 = coordinate(rc2, "RC2") if (rc2 is not None or detected.get("RC2")) else None
        two_d = RC2 is not None
        if from_trajectory and two_d != any(re.match(r"frame\d+_\d+\.pkl$", fr) for fr in frames):
            raise APIError("The trajectory is {} but {} reaction coordinate(s) were given.".format(
                "2D" if not two_d else "1D", 2 if two_d else 1))
        md = {"simulation_type": "Umbrella_Sampling", "integrator": md_integrator, "logFrequency": int(log_frequency),
              "seed": int(seed) if seed is not None else random.randint(1, 10 ** 6), "normal_deviate_generator": None,
              "steps_eq": int(steps_eq), "steps_dc": int(steps_dc), "timeStep": float(time_step),
              "trajectory_frequency": int(save_frequency), "trajectory_frequency_dc_ptRes": 1,
              "trajectory_frequency_dc_ptGeo": int(save_frequency), "temperatureScaleFrequency": 10,
              "temperatureStart": float(temperature), "pressure": None, "pressureControl": False,
              "pressureCoupling": None, "temperature": float(temperature), "temperatureControl": True,
              "temperatureCoupling": float(temperature_coupling) if md_integrator != "Verlet" else None,
              "collisionFrequency": float(collision_frequency) if md_integrator == "Langevin" else None}
        parameters = {
            "simulation_type": "Umbrella_Sampling", "input_type": 1 if from_trajectory else 0,
            "vobj": None if from_trajectory else vobject.name, "source_folder": source if from_trajectory else None,
            "folder": folder, "RC1": RC1, "RC2": RC2,
            "NmaxThreads": int(cpus) if (from_trajectory or two_d) else 1,
            "OPT_parm": {"optimizer": "ConjugatedGradient", "maximumIterations": int(opt_max_iterations),
                         "rmsGradientTolerance": float(opt_rms_gradient)} if optimize else None,
            "MD_parm": md, "traj_folder_name": name,
        }
        if adaptive:
            if insertion_mode not in ("point", "row_column"):
                raise APIError("insertion_mode must be 'point' or 'row_column'.")
            parameters["simulation_type"] = "Adaptive_Umbrella_Sampling"
            parameters["adaptive"] = {
                "overlap_tolerance": float(overlap_tolerance), "d_tolerance": float(d_tolerance),
                "alpha": float(alpha), "k_max_factor": float(k_max_factor),
                "max_iterations": int(max_adaptive_iterations), "max_new_windows": int(max_new_windows),
                "insertion_mode": insertion_mode,
            }
        self._remote_args(parameters, locals())
        job_info = self._start(parameters, vobject, system)
        job_info["windows"] = len(frames) if from_trajectory else None
        job_info["us_folder"] = os.path.join(folder, name)
        job_info["hint"] = "wait(sys={0}, job={1}) then us_check(sys={0}, job={1}) and wham(sys={0}, job={1})".format(
            system.e_id, job_info["job"])
        if adaptive:
            job_info["hint"] += "; adaptive_summary.json in the run folder records what was added/adjusted"
        return job_info

    @off_main_thread
    def us_check(self, folder=None, sys=None, job=None, halves=True, detail=None):
        """ Diagnostics of an umbrella sampling run.

        Per window: target, mean, std, deviation (|mean - target| in units of
        the restraint width sqrt(kT/2k); above 3 the window slid away), drift
        between halves, samples. Neighbour overlaps (below 0.03 WHAM cannot
        connect them). With halves, the PMF of each half of the data
        on a shared WHAM grid, each shifted to its minimum on common support
        (within targets for 1D), and their largest difference.

        Args:
          folder: the run folder (or sys and job of the umbrella sampling)
          halves: compute the convergence test (a few seconds 1D, about a minute 2D)
          detail: "summary" (only the windows and pairs with problems) or "full" (default: the AI settings)
        """
        import numpy as np
        from ehbackend.us_data import USRun
        folder = self._us_folder(folder, sys, job)
        run = USRun(folder)
        stats = run.stats()
        windows, deviating = [], []
        for key in run.keys:
            st = stats.get(key) or {}
            row = {"window": list(key), "samples": st.get("n", 0)}
            if st.get("n"):
                row.update({"target": None if st.get("target") is None else np.round(st["target"], 4).tolist(),
                            "mean": np.round(st["mean"], 4).tolist(), "std": np.round(st["std"], 4).tolist(),
                            "drift": np.round(st["drift"], 4).tolist(),
                            "deviation": round(float(st["deviation"]), 2)})
                if st["deviation"] > 3.0:
                    deviating.append(list(key))
            windows.append(row)
        pairs = run.overlap_1d()[0] if run.dims == 1 else run.overlap_2d()
        overlaps = [{"pair": [list(a), list(b)], "overlap": round(o, 3)} for a, b, o in pairs]
        low = [p for p in overlaps if p["overlap"] < 0.03]
        out = {"folder": folder, "dims": run.dims, "shape": list(run.shape), "windows_found": len(run.keys),
               "temperature": run.temperature, "windows": windows,
               "overlaps": overlaps, "min_overlap": min((p["overlap"] for p in overlaps), default=None),
               "low_overlap_pairs": low, "deviating_windows": deviating}
        issues, warnings = [], []
        if deviating:
            issues.append("{} window(s) more than 3 sigma from their target: the restraint did not hold the "
                          "coordinate (raise the force constant, or add windows on the steep part)".format(len(deviating)))
        if low:
            issues.append("{} neighbour pair(s) with overlap < 0.03: gaps WHAM cannot bridge (add windows or "
                          "lower the force constant)".format(len(low)))
        if halves:
            centers, F1 = run.wham(part=(0.0, 0.5), shared_grid=True)
            _, F2 = run.wham(part=(0.5, 1.0), shared_grid=True)
            # Compare identical coordinates. Reference both profiles to their minima
            # on the same supported domain so a sparse tail cannot set either zero.
            inside = np.isfinite(F1) & np.isfinite(F2)
            if run.dims == 1:
                targets = sorted(t[0] for t in (run.target(k) for k in run.keys) if t)
                inside &= (centers >= targets[0]) & (centers <= targets[-1])
            whole = largest = None
            if inside.any():
                D = np.abs((F2 - F2[inside].min()) - (F1 - F1[inside].min()))
                whole = float(np.nanmax(D))
                largest = float(D[inside].max())
            else:
                issues.append("no common sampled bins for the two PMF halves")
            out["halves_largest_difference"] = None if whole is None else round(whole, 2)
            out["halves_difference_within_targets"] = None if largest is None else round(largest, 2)
            if largest is not None and largest > 4.0:
                warnings.append("the PMFs of the two halves differ by up to {:.1f} kJ/mol: compare it with the "
                                "barrier; a longer data collection reduces it".format(largest))
        out["issues"] = issues
        out["warnings"] = warnings
        out["verdict"] = "fail" if issues else ("warning" if warnings else "OK")
        if self._summary(detail):
            bad = {tuple(k) for k in deviating}
            out["windows"] = [w for w in windows if tuple(w["window"]) in bad]
            out["overlaps"] = low
            out["note"] = "summary: only windows and pairs with problems; detail='full' lists all"
        return out

    @off_main_thread
    def mbar(self, folder=None, sys=None, job=None, bins=100, temperature=None, name="mbar", resamples=0,
             discard=0.0, stride=1, blocks=True, convergence=True, wham=False, reference="minimum",
             reference_value=None, detail=None):
        """ PMF of an umbrella sampling run by MBAR (multistate Bennett acceptance ratio), as numbers.

        The same analysis as Analysis > MBAR Free Energy: every window at once, the zero at the lowest
        well-sampled point, the reactant, barrier top and product with the barrier and the reaction
        free energy (with bootstrap errors when resamples > 1), the overlap of neighbouring windows,
        the correlation of the samples, the PMF of each half of the data, and warnings. Report the
        warnings with the numbers. Writes <run>/mbar/<name>_pmf.dat and <name>_windows.dat.
        1D runs only.

        Args:
          folder: the run folder (or sys and job of the umbrella sampling)
          bins: bins of the PMF along RC1
          temperature: K (default: that of the run)
          resamples: bootstrap resamples for the error bars (0 = none; 50 is enough, about 1-3 min)
          discard: fraction (0-1) of each window's samples dropped at its start (equilibration)
          stride: use every n-th sample
          blocks: bootstrap in blocks of g correlated samples (true, recommended) or single samples
          convergence: also the PMF of each half of the data and of growing fractions
          wham: also WHAM on the same samples and bins, for comparison (false: pDynamo's WHAM file, if any)
          reference: where the PMF is zero: "minimum" (lowest well-sampled bin), "global" or "value"
          reference_value: the RC value for reference="value"
          detail: "summary" (no PMF arrays; they are in pmf_file) or "full" (default: the AI settings)
        """
        import numpy as np
        from util import mbar_analysis as MA
        folder = self._us_folder(folder, sys, job)
        try:
            r = MA.analyse(folder, bins=int(bins), resamples=int(resamples), temperature=temperature,
                           discard=float(discard), stride=int(stride), reference=reference,
                           reference_value=reference_value, blocks=bool(blocks), convergence=bool(convergence),
                           wham=bool(wham))
        except ValueError as error:
            raise APIError(str(error))
        pmf_file, windows_file = MA.write_outputs(r, name=name)
        P, L, C = r["pmf"], r["landmarks"], r["convergence"]
        rnd = lambda v, n=3: None if v is None else round(float(v), n)
        g = [w["g"] for w in r["windows"]]
        out = {"pmf_file": pmf_file, "windows_file": windows_file, "unit": "kJ/mol", "rc": r["rc_label"],
               "windows": len(r["windows"]), "temperature": r["temperature"], "converged": bool(r["converged"]),
               "solver": r["solver"], "iterations": r["iterations"], "zero_at": rnd(P["reference_rc"], 4),
               "bootstrap": {"resamples": r["resamples"], "blocks": r["blocks"]} if r["resamples"] > 1 else None,
               "lowest_neighbour_overlap": rnd(min(r["overlap"]["neighbour"])),
               "statistical_inefficiency": [rnd(min(g), 1), rnd(max(g), 1)],
               "independent_samples": int(sum(w["n_eff"] for w in r["windows"])),
               "warnings": r["warnings"] or None}
        if L:
            out["barrier"] = rnd(L["barrier"], 2)
            out["reaction_free_energy"] = rnd(L["reaction"], 2)
            if "barrier_se" in L:
                out["barrier_error"] = rnd(L["barrier_se"], 2)
                out["reaction_free_energy_error"] = rnd(L["reaction_se"], 2)
            out["reactant_rc"], out["ts_rc"], out["product_rc"] = (rnd(L[k]["rc"], 4) for k in ("reactant", "ts", "product"))
        if C and L:
            out["halves"] = {k: {"barrier": rnd(v["barrier"], 2), "reaction_free_energy": rnd(v["reaction"], 2)}
                             for k, v in C["halves"].items()}
        if r["wham"] is not None:
            out["wham"] = {"source": r["wham"].get("source"),
                           "max_difference_from_mbar": rnd(r["wham"].get("max_difference"), 2)}
        ok = np.isfinite(P["F"])
        out.update(_profile_1d(P["x"][ok], P["F"][ok]))
        if not self._summary(detail):
            out.update({"RC1": np.round(P["x"][ok], 4).tolist(), "PMF": np.round(P["F"][ok], 3).tolist(),
                        "window_free_energies": [rnd(w["f"]) for w in r["windows"]],
                        "bar_differences": [rnd(w["bar_next"]) for w in r["windows"][:-1]]})
            if P["se"] is not None:
                out["PMF_error"] = np.round(P["se"][ok], 3).tolist()
        return out

    def wham(self, folder=None, sys=None, job=None, bins=100, bins_rc2=None, temperature=None,
             max_iterations=1000, rms_gradient=0.001, resamples=0, name="wham", path_from=None, path_to=None,
             detail=None):
        """ PMF of an umbrella sampling run with pDynamo's WHAM (Analysis > WHAM), as numbers.

        Writes <run>/wham/<name>_pmf.log. 1D: RC, PMF, extremes, local
        maxima (barriers) and minima. 2D: matrix (rows = RC1, columns = RC2)
        and the lowest-barrier path between the two minima.

        Args:
          folder: the run folder (or sys and job of the umbrella sampling)
          bins: histogram bins (RC1); bins_rc2: RC2 bins of a 2D run (default = bins)
          temperature: K (default: that of the run)
          resamples: bootstrap resamples for error bars (0 = none)
          path_from, path_to: 2D only, end cells [i, j] of the path
          detail: "summary" (no PMF arrays; they are in pmf_file) or "full" (default: the AI settings)
        """
        import glob
        import numpy as np
        from ehbackend.p_methods import WHAMAnalysis
        from ehbackend.us_data import USRun, read_pmf
        folder = self._us_folder(folder, sys, job)
        run = USRun(folder)
        files = sorted(glob.glob(os.path.join(folder, "data_collection", "window*.ptRes")))
        out_folder = os.path.join(folder, "wham")
        os.makedirs(out_folder, exist_ok=True)
        two_d = run.dims == 2
        parameters = {"analysis_type": "wham", "system": None, "file_names": files, "type": 1 if two_d else 0,
                      "logFrequency": 1, "maximumIterations": int(max_iterations),
                      "rmsGradientTolerance": float(rms_gradient),
                      "temperature": float(temperature or run.temperature),
                      "bins": [int(bins_rc2 or bins), int(bins)] if two_d else [int(bins)],
                      "resamples": int(resamples), "folder": out_folder, "logfile": name}
        ok, results = WHAMAnalysis().run(parameters)
        if not ok:
            raise APIError(str(results))
        dims, axes, F = read_pmf(results["pmf"])
        out = {"pmf_file": results["pmf"], "unit": "kJ/mol", "windows": len(files),
               "converged": "did not converge" not in results.get("msg", ""),
               "errors_file": results.get("pmf_errors")}
        if dims == 1:
            x = np.asarray(axes)
            out.update({"RC1": np.round(x, 4).tolist(), "PMF": np.round(F, 3).tolist()})
            out.update(_profile_1d(x, F))
            # . the histogram ends are thinly sampled: the PMF at the targets of
            #   the first and last windows is the better reference for the states
            targets = sorted(t[0] for t in (run.target(k) for k in run.keys) if t)
            ok = np.isfinite(F)
            if targets and ok.sum() > 1:
                at = lambda t: round(float(np.interp(t, x[ok], F[ok])), 3)
                out["first_window"] = {"rc": round(targets[0], 4), "energy": at(targets[0])}
                out["last_window"] = {"rc": round(targets[-1], 4), "energy": at(targets[-1])}
                if out.get("local_maxima"):
                    top = max(out["local_maxima"], key=lambda m: m["energy"])
                    out["barrier_from_first_window"] = round(top["energy"] - out["first_window"]["energy"], 3)
                    out["reaction_free_energy"] = round(out["last_window"]["energy"] - out["first_window"]["energy"], 3)
        else:
            xs, ys = axes
            out.update({"RC1": np.round(xs, 4).tolist(), "RC2": np.round(ys, 4).tolist(),
                        "PMF": [[None if not np.isfinite(v) else round(float(v), 3) for v in row] for row in F],
                        "note": "rows follow RC1, columns RC2"})
            out.update(_surface_2d(F, lambda i, j: xs[i], lambda i, j: ys[j], path_from, path_to))
        if self._summary(detail):
            _drop_arrays(out, ("RC1", "RC2", "PMF"), keep_short=False)
        return out

    def us_browser(self, folder=None, sys=None, job=None):
        """ Opens the Umbrella Sampling Browser on a run (to look at it with screenshot).

        Args:
          folder: the run folder (or sys and job of the umbrella sampling)
        """
        folder = self._us_folder(folder, sys, job)
        self.main.open_umbrella_browser(folder=folder)
        return {"opened": folder, "window": "Umbrella Sampling Browser"}

    # ============================================================ docking (dyffdock)
    def _on_main(self, fn, timeout=600):
        """ fn() in the GTK main thread, from a command running in its own thread. """
        import threading
        from gi.repository import GLib
        box, done = {}, threading.Event()

        def run():
            try:
                box["value"] = fn()
            except Exception as error:
                box["error"] = error
            finally:
                done.set()
            return False
        GLib.idle_add(run)
        if not done.wait(timeout):
            raise APIError("The window did not answer in {} s.".format(timeout))
        if "error" in box:
            raise box["error"]
        return box.get("value")

    @off_main_thread
    def dock(self, ligands=None, ligand_atoms=None, sys=None, obj=None, frame=None, frames=None, center=None,
             size=None, padding=6.0, charges="system", search="anchor_grow", runs=None, poses=9, processes=None,
             seed=None, dielectric="distance", options=None, leave_out="water", pocket=None, pocket_margin=None,
             folder=None, name="dyffdock", show_poses=True, wait=True):
        """ Docks ligands into a receptor system with dyffdock (pDynamo + DYFF; Extras > Run DYFFDock).

        The receptor system needs the DYFF model (System > Force Field > DYFF + residue library
        gives the CM5 charges). Energies in kJ/mol. With wait=false the run goes on in the
        background: read it later with dock_results(folder).

        Args:
          ligands: .mol2 file path(s), list or comma-separated (docked with the charges of the file)
          ligand_atoms: atoms of the receptor system that are a ligand ("6133-6173"); left out of the receptor
          sys: receptor system (default: the active system)
          obj: object with the receptor coordinates (default: the last object of the system)
          frame: frame of obj (default: the last)
          frames: ensemble docking: "first-last:stride" frames of obj, each a rigid receptor
          center: box center [x, y, z] (A); default: around the ligands, or around pocket
          size: box size [x, y, z] (A); default: ligands + padding, at least 16 A
          padding: A added around the ligands for the default box
          pocket: box around pocket(s) of the receptor, numbers as listed by pockets (1 = largest): 2, [1, 3] or "1,3"
          pocket_margin: A added around the pocket points (default 6)
          charges: charges of ligand_atoms: "system" (MM model) or "cm5" (xTB)
          search: anchor_grow (default) or monte_carlo
          runs: runs per anchor (anchor_grow) or runs (monte_carlo)
          poses: distinct poses kept per ligand
          processes: processes (default: every CPU)
          seed: random seed
          dielectric: distance (4r), sigmoid or constant
          options: other options of the search algorithm, e.g. {"beam": 50}
          leave_out: residues left out of the receptor, comma-separated: water, ions, other
          folder: where the run folder <name>_<n> goes (default: the system's working folder)
          name: run folder name
          show_poses: when finished, load each ligand with its poses as frames of a new system
          wait: wait for the end
        """
        import numpy as np
        import dyffdock as dd
        from util import dyffdock_session as DS
        e_id, system = self._system(sys)
        vobject = self._vobject(obj, e_id)
        all_frames = np.asarray(vobject.frames)
        if frames:
            span, _, stride = str(frames).partition(":")
            lo, _, hi = span.partition("-")
            labels = list(range(int(lo), int(hi or lo) + 1, int(stride or 1)))
            if not labels or labels[-1] >= len(all_frames):
                raise APIError("Object {} has frames 0-{}.".format(vobject.index, len(all_frames) - 1))
        else:
            labels = [self._frame_index(vobject, frame)]
        coords = [np.asarray(all_frames[f], dtype=float).reshape(-1, 3) for f in labels]
        entries = []
        if isinstance(ligands, str):
            ligands = [p.strip() for p in ligands.split(",") if p.strip()]
        for path in ligands or []:
            entries += DS.ligands_from_mol2(os.path.expanduser(path))
        atoms = parse_indices(ligand_atoms)
        if atoms:
            entries.append(DS.ligand_from_atoms(system, atoms, coords[0], charges=charges))
        if not entries:
            raise APIError("Give ligands (.mol2 files) or ligand_atoms.")
        keep = self._dock_receptor(vobject, system, leave_out, atoms)
        found = None
        if pocket is not None and center is None:
            ids = parse_indices(pocket)
            found = DS.find_pockets(system, coords[0], keep, ligands=entries)
            chosen = [p for p in found if p["id"] in set(ids)]
            if len(chosen) != len(set(ids)):
                raise APIError("The receptor has pockets 1-{}.".format(len(found)))
            margin = DS.POCKET_MARGIN if pocket_margin is None else float(pocket_margin)
            box = DS.pocket_box(chosen, margin=margin, ligands=entries)
        elif center is not None:
            box = dd.Box(center, size or [22.0, 22.0, 22.0])
        else:
            box = dd.Box.around(np.vstack([np.asarray(l["coordinates"]) for l in entries]), padding=float(padding))
            if size is not None:
                box = dd.Box(box.center, size)
        settings = DS.default_settings()
        settings.update(search=search, dielectric=dielectric, poses=int(poses), seed=seed,
                        processes=int(processes or os.cpu_count() or 1))
        search_options = dict(options or {})
        if runs:
            defaults = type(dd.get_search_algorithm(search)).defaults
            search_options["runs_per_anchor" if "runs_per_anchor" in defaults else "runs"] = int(runs)
        settings["search_options"] = search_options
        base = os.path.expanduser(folder) if folder else (getattr(system, "e_working_folder", None) or os.getcwd())
        run_folder = DS.new_run_folder(base, name)
        DS.prepare_run(run_folder, system, coords, labels, keep, entries, box, settings,
                       info={"vobject_index": vobject.index, "vobject_name": vobject.name})
        run = DS.DockingRun(run_folder, settings).start()
        if not hasattr(self, "_dock_runs"):
            self._dock_runs = {}
        self._dock_runs[run_folder] = run
        out = {"folder": run_folder, "ligands": [l["name"] for l in entries], "receptor_atoms": len(keep),
               "frames": labels, "box": box.to_dict(), "settings": settings}
        if found is not None:
            out["pockets"] = [self._pocket_row(p, entries) for p in found if p["id"] in set(ids)]
        if not wait:
            out["note"] = "running: call dock_results(folder) later"
            return out
        code = run.wait()
        out.update(self.dock_results(run_folder, show_poses=show_poses))
        out["exit_code"] = code
        return out

    def _dock_receptor(self, vobject, system, leave_out, exclude):
        from util import dyffdock_session as DS
        leave = {w.strip() for w in str(leave_out or "").split(",") if w.strip()}
        return DS.receptor_atoms(vobject, len(system.atoms), water="water" in leave, ions="ions" in leave,
                                 other="other" in leave, exclude=exclude or ())

    @staticmethod
    def _pocket_row(p, ligands):
        row = {"pocket": p["id"], "volume": round(p["volume"], 1), "depth_max": round(p["depth_max"], 1),
               "buried": p["buried"], "centre": [round(v, 2) for v in p["centre"]],
               "residues": [r.split(":", 1)[-1] for r in p["residues"]]}
        if ligands:
            row["ligand_overlap"] = [round(v, 2) for v in p["ligand_overlap"]]
        return row

    @off_main_thread
    def pockets(self, sys=None, obj=None, frame=None, leave_out="water", ligand_atoms=None, ligands=None,
                pocket_margin=None, detail=None):
        """ Pockets of a receptor system, largest first (the cavities of Analysis > Cavities and
        Pockets, of the atoms docked into), with the docking box of each: dock(pocket=n) uses it.

        Args:
          sys: receptor system (default: the active system)
          obj: object with the receptor coordinates (default: the last object of the system)
          frame: frame of obj (default: the last)
          leave_out: residues left out of the receptor, comma-separated: water, ions, other
          ligand_atoms: atoms of a ligand in the system: left out, and its overlap with each pocket is given
          ligands: .mol2 file(s): overlap of each with the pockets, and the box fits the largest
          pocket_margin: A added around the pocket points for the box (default 6)
          detail: "full" for every pocket (default: the largest ten)
        """
        import numpy as np
        from util import dyffdock_session as DS
        e_id, system = self._system(sys)
        vobject = self._vobject(obj, e_id)
        f = self._frame_index(vobject, frame)
        coords = np.asarray(vobject.frames[f], dtype=float).reshape(-1, 3)
        entries = []
        if isinstance(ligands, str):
            ligands = [p.strip() for p in ligands.split(",") if p.strip()]
        for path in ligands or []:
            entries += DS.ligands_from_mol2(os.path.expanduser(path))
        atoms = parse_indices(ligand_atoms)
        if atoms:
            entries.append(DS.ligand_from_atoms(system, atoms, coords))
        keep = self._dock_receptor(vobject, system, leave_out, atoms)
        found = DS.find_pockets(system, coords, keep, ligands=entries)
        margin = DS.POCKET_MARGIN if pocket_margin is None else float(pocket_margin)
        rows = []
        for p in found[:None if not self._summary(detail) else 10]:
            row = self._pocket_row(p, entries)
            row["box"] = {k: [round(v, 2) for v in vals] for k, vals in
                          DS.pocket_box(p, margin=margin, ligands=entries).to_dict().items()}
            if self._summary(detail):
                row["residues"] = row["residues"][:12]
            rows.append(row)
        return {"sys": e_id, "obj": vobject.index, "frame": f, "receptor_atoms": len(keep), "n_pockets": len(found),
                "margin": margin, "pockets": rows}

    def interactions(self, sys=None, obj=None, frame=None, ligand=None, atoms=None, options=None, path=None,
                     detail=None):
        """ LigPlot-style analysis of a ligand in a complex (Analysis > Ligand Interactions): hydrogen
        bonds, salt bridges, pi stacking and hydrophobic contacts between the ligand and the protein,
        with a text report of the findings (saved to `path` when given).

        Args:
          sys: system of the complex (default: the active system)
          obj: object with the complex (default: the last object of the system)
          frame: frame analysed (default: the last)
          ligand: residue label of the ligand, e.g. "LIG 301 A" (default: the only ligand of the object)
          atoms: instead of a residue, the ligand as 0-based atom indices, e.g. [120, 121, 130] or
            "120-130" (the atoms selected in EasyHybrid, see select)
          options: criteria, all optional: hbond_distance (3.5 A), hbond_angle (120 deg),
            salt_distance (4.0 A), pi_distance (5.5 A), pi_angle (30 deg), hydrophobic_distance (4.5 A),
            extended_distance (3.8 A: N-H...Cl, N-H...S, C-H...O), polar_distance (3.5 A: N/O/S contacts),
            reactive_distance (2.5 A: close approach of a ligand heavy atom to any other heavy atom, solvent
            included; a reactive contact is one where that bond forms, breaks or changes order), reactive_track
            (4.0 A: distance followed for those pairs)
            disabled (list of families to leave out: hbond, hbond_extended, polar, salt_bridge,
            pi_stacking, hydrophobic, reactive), extended (list of extended H-bond ids to keep, e.g. ["N-H...Cl",
            "C-H...N"]; default all), custom_rules (list of {id, donors, acceptors, need_h, distance, angle})
          path: file for the text report (e.g. ~/analysis/ligand.txt)
          detail: "full" for every contact (default: the first 30)
        """
        from util import interactions as IX
        e_id, system = self._system(sys)
        vobject = self._vobject(obj, e_id)
        result, s, mask = IX.analyse_vobject(vobject, frame=frame, ligand=ligand, options=options,
                                             atoms=parse_indices(atoms))
        report = IX.report_text(result, {"system": getattr(system, "label", None) or str(e_id),
                                         "object": vobject.name, "frame": result["frame"]})
        if path:
            target = os.path.expanduser(str(path))
            with open(target, "w") as handle:
                handle.write(report)
        contacts = result["contacts"][:30] if self._summary(detail) else result["contacts"]
        counts = {}
        for c in result["contacts"]:
            counts[c["type"]] = counts.get(c["type"], 0) + 1
        out = {"sys": e_id, "obj": vobject.index, "frame": result["frame"], "ligand": result["ligand"],
               "counts": counts, "residues": sorted(result["residues"]), "notes": result["notes"],
               "contacts": [{k: v for k, v in c.items() if k not in ("ligand_index", "receptor_index")}
                            for c in contacts],
               "report": report}
        if path:
            out["path"] = os.path.expanduser(str(path))
        return out

    def interactions_trajectory(self, sys=None, obj=None, ligand=None, atoms=None, first=None, last=None,
                                step=None, options=None, path=None, detail=None):
        """ Average LigPlot-style interactions of a ligand over the frames of a trajectory: for each
        contact its frequency (fraction of the frames where it exists) and mean distance; for each
        residue the fraction of frames with any contact. The report is saved to `path` when given.

        Args:
          sys: system of the complex (default: the active system)
          obj: object with the trajectory (default: the last object of the system)
          ligand: residue label of the ligand, e.g. "LIG 301 A" (default: the only ligand)
          atoms: instead of a residue, the ligand as 0-based atom indices (e.g. the atoms selected in EasyHybrid)
          first: first frame (default 0)
          last: last frame (default: the last one)
          step: every how many frames (default 1)
          options: criteria, as in interactions (hbond_distance, hbond_angle, salt_distance,
            pi_distance, pi_angle, hydrophobic_distance)
          path: file for the text report
          detail: "full" for every contact (default: the first 30)
        """
        from util import interactions as IX
        e_id, system = self._system(sys)
        vobject = self._vobject(obj, e_id)
        traj = IX.analyse_trajectory(vobject, ligand=ligand, first=0 if first is None else int(first),
                                     last=None if last is None else int(last),
                                     step=1 if step is None else int(step), options=options,
                                     atoms=parse_indices(atoms))
        report = IX.trajectory_report_text(traj, {"system": getattr(system, "label", None) or str(e_id),
                                                  "object": vobject.name})
        if path:
            target = os.path.expanduser(str(path))
            with open(target, "w") as handle:
                handle.write(report)
        contacts = traj["contacts"][:30] if self._summary(detail) else traj["contacts"]
        out = {"sys": e_id, "obj": vobject.index, "ligand": traj["ligand"], "n_frames": traj["n_frames"],
               "first": traj["frames"][0], "last": traj["frames"][-1], "step": traj["frames"][1] - traj["frames"][0]
               if len(traj["frames"]) > 1 else 1,
               "contacts": [{k: v for k, v in c.items() if k not in ("ligand_index", "receptor_index", "template")}
                            for c in contacts],
               "residues": traj["residues"], "notes": traj["notes"], "report": report,
               "clusters": [{"id": c["id"], "size": c["size"], "fraction": c["fraction"],
                             "representative": c["representative"],
                             "top": [[cid, f] for cid, f in c["top"][:3]]}
                            for c in IX.cluster_frames(traj, threshold=0.5)["clusters"]]}
        if path:
            out["path"] = os.path.expanduser(str(path))
        return out

    @off_main_thread
    def interactions_transitions(self, sys=None, obj=None, ligand=None, atoms=None, first=None, last=None,
                                 step=None, min_frames=None, by=None, options=None, path=None, detail=None):
        """ Interactions that form or break along a trajectory: for each contact (or residue) the
        formation and breaking events with their frames and distances, the bound fraction, the mean
        lifetime of complete episodes and a class (persistent, intermittent, transient). State changes
        shorter than min_frames are treated as noise (edge episodes are censored). The text section is
        saved to `path` when given.

        Args:
          sys: system of the complex (default: the active system)
          obj: object with the trajectory (default: the last object of the system)
          ligand: residue label of the ligand, e.g. "LIG 301 A" (default: the only ligand)
          atoms: instead of a residue, the ligand as 0-based atom indices
          first: first frame (default 0)
          last: last frame (default: the last one)
          step: every how many frames (default 1)
          min_frames: a change must last this many frames to count (default 2)
          by: "contact" (default) or "residue"
          options: criteria, as in interactions
          path: file for the text section
          detail: "full" for every event (default: the first 50)
        """
        from util import interactions as IX
        e_id, system = self._system(sys)
        vobject = self._vobject(obj, e_id)
        traj = IX.analyse_trajectory(vobject, ligand=ligand, first=0 if first is None else int(first),
                                     last=None if last is None else int(last),
                                     step=1 if step is None else int(step), options=options,
                                     atoms=parse_indices(atoms))
        m = 2 if min_frames is None else int(min_frames)
        items = IX.transitions(traj, min_frames=m, by="residue" if by == "residue" else "contact")
        text = IX.transitions_text(items, traj["n_frames"], m, traj["frames"])
        if path:
            with open(os.path.expanduser(str(path)), "w") as handle:
                handle.write(text)
        limit = 50 if self._summary(detail) else None
        rows = []
        for it in items:
            rows.append({"label": it["label"], "type": it["type"], "class": it["class"],
                         "formed": it["formed"], "broken": it["broken"],
                         "bound_fraction": it["bound_fraction"], "mean_lifetime": it["mean_lifetime"],
                         "distance_on": it["distance_on"], "distance_off": it["distance_off"],
                         "events": it["events"][:limit] if limit else it["events"]})
        out = {"sys": e_id, "obj": vobject.index, "ligand": traj["ligand"], "n_frames": traj["n_frames"],
               "min_frames": m, "by": "residue" if by == "residue" else "contact", "items": rows,
               "text": text}
        if path:
            out["path"] = os.path.expanduser(str(path))
        return out

    @off_main_thread
    def dock_results(self, folder, show_poses=False, detail=None):
        """ Results of a dyffdock run folder: per ligand the best poses (score, interaction,
        LJ, electrostatics, strain in kJ/mol; receptor frame; contacts).

        Args:
          folder: the run folder (from dock, the DYFFDock window or the command line)
          show_poses: load each ligand with its poses as frames of a new system
          detail: "full" for every pose (default: the best three per ligand)
        """
        import numpy as np
        from dyffdock import prepare as P
        from util import dyffdock_session as DS
        run = getattr(self, "_dock_runs", {}).get(folder)
        if run is not None and run.running:
            return {"folder": folder, "status": "running", "log": run.lines[-3:]}
        results, job = P.read_results(folder)
        if not results:
            raise APIError("No results in {}.".format(folder))
        labels = (job or {}).get("frame_labels") or []
        keep = None if not self._summary(detail) else 3
        out = {"folder": folder, "status": "finished", "ligands": []}
        for r in results:
            item = {"name": r["ligand"]["name"], "status": r.get("status"), "rotatable": r["ligand"].get("rotatable_bonds"),
                    "charge": r["ligand"].get("total_charge"), "seconds": round(r.get("seconds", 0.0), 1)}
            if r.get("status") != "ok":
                item["error"] = r.get("error")
            else:
                item["poses"] = [{"rank": p["rank"], "score": round(p["score"], 2), "inter": round(p["inter"], 2),
                                  "lj": round(p["lj"], 2), "elec": round(p["elec"], 2),
                                  "strain": None if p.get("strain") is None else round(p["strain"], 2),
                                  "frame": labels[p["frame"]] if p["frame"] < len(labels) else p["frame"],
                                  "rmsd_input": round(p.get("rmsd_input", float("nan")), 2),
                                  "contacts": [c[0] for c in p.get("contacts", [])[:8]]} for p in r["poses"][:keep]]
            out["ligands"].append(item)
        if show_poses:
            def load():
                made = []
                for r in results:
                    if r.get("status") != "ok" or not r["poses"]:
                        continue
                    system, frames = DS.pose_system(r)
                    system = self.p_session.add_prepared_pdynamo_system(system, name=system.label, tag="DYFFDock",
                                                                        working_folder=DS.run_folder_of(folder) or folder)
                    vobject = self.main.get_active_vobject(system.e_id)
                    vobject.frames = np.asarray(frames, dtype=np.float32)
                    self.p_session._apply_QC_representation_to_vobject(vismol_object=vobject)
                    made.append({"sys": system.e_id, "obj": vobject.index, "name": system.label, "frames": len(frames)})
                return made
            out["pose_systems"] = self._on_main(load)
        return out

    @off_main_thread
    def grow(self, seed_mol2=None, seed_atoms=None, sys=None, obj=None, frame=None, center=None, size=None,
             padding=6.0, charges="system", leave_out="water", pocket=None, pocket_margin=None,
             max_steps=4, beam=6, max_sites=3, max_heavy_atoms=40, keep=6, options=None, seed=None,
             show_best=1, name="denovo"):
        """ De novo growth: builds ligands by attaching fragments of the built-in library
        (fragments/ and linkers/ of src/dyffdock/library) onto a seed, scored the same way
        as dock() (Extras > Run DYFFDock > De Novo Growth). The seed is placed in the box and
        relaxed, then grown one fragment at a time, beam-search style; see
        dyffdock.search.denovo_grow's own module docstring for the algorithm and its current
        limitations (candidate fragments filtered only by the remaining atom budget, no
        pocket-complementarity or synthesizability filtering yet).

        Args:
          seed_mol2: .mol2 file of the seed fragment to grow from (its own charges)
          seed_atoms: atoms of the receptor system used as the seed instead ("6133-6150");
            left out of the receptor. Give seed_mol2 or seed_atoms, not both.
          sys: receptor system (default: the active system)
          obj: object with the receptor coordinates (default: the last object of the system)
          frame: frame of obj (default: the last)
          center: box center [x, y, z] (A); default: around the seed, or around pocket
          size: box size [x, y, z] (A); default: around the seed + padding, at least 16 A
          padding: A added around the seed for the default box
          charges: charges of seed_atoms: "system" (MM model) or "cm5" (xTB)
          leave_out: residues left out of the receptor, comma-separated: water, ions, other
          pocket: box around pocket(s) of the receptor, as in dock()
          pocket_margin: A added around the pocket points (default 6)
          max_steps: fragments added per branch at most
          beam: candidates kept between steps
          max_sites: open valences tried per candidate per step (at most)
          max_heavy_atoms: heavy-atom budget of a grown ligand (seed included)
          keep: distinct final candidates returned, best first
          options: other options of dyffdock.search.denovo_grow.grow, e.g. {"polish": 5}
          seed: random seed
          show_best: load the best `show_best` candidates as new systems (0: none)
          name: label prefix of the systems grown
        """
        import numpy as np
        import dyffdock as dd
        from dyffdock import prepare as P
        from util import dyffdock_session as DS
        e_id, system = self._system(sys)
        vobject = self._vobject(obj, e_id)
        f = self._frame_index(vobject, frame)
        coords = np.asarray(vobject.frames[f], dtype=float).reshape(-1, 3)

        if bool(seed_mol2) == bool(seed_atoms):
            raise APIError("Give exactly one of seed_mol2, seed_atoms.")
        atoms = parse_indices(seed_atoms) if seed_atoms else []
        if seed_mol2:
            seed_ligand = dd.Ligand.from_mol2(os.path.expanduser(seed_mol2))
        else:
            entry = DS.ligand_from_atoms(system, atoms, coords, charges=charges)
            seed_ligand = dd.Ligand.from_mol2_text(entry["mol2"], default_name=entry["name"])
        if seed_ligand.warnings:
            raise APIError("The seed: " + "; ".join(seed_ligand.warnings))

        rkeep = self._dock_receptor(vobject, system, leave_out, atoms)
        found, chosen_ids = None, None
        if pocket is not None and center is None:
            chosen_ids = parse_indices(pocket)
            found = DS.find_pockets(system, coords, rkeep)
            chosen = [p for p in found if p["id"] in set(chosen_ids)]
            if len(chosen) != len(set(chosen_ids)):
                raise APIError("The receptor has pockets 1-{}.".format(len(found)))
            margin = DS.POCKET_MARGIN if pocket_margin is None else float(pocket_margin)
            box = DS.pocket_box(chosen, margin=margin)
        elif center is not None:
            box = dd.Box(center, size or [22.0, 22.0, 22.0])
        else:
            box = dd.Box.around(seed_ligand.coordinates, padding=float(padding))
            if size is not None:
                box = dd.Box(box.center, size)

        receptor_system = P.receptor_system(system, rkeep, coords, label="{} receptor".format(system.label))
        receptor = dd.Receptor(receptor_system, label=system.label)
        library = dd.FragmentLibrary()
        scoring = dd.get_scoring_function("dyff")
        rng = np.random.default_rng(seed)
        log_lines = []
        results = dd.grow(receptor, seed_ligand, box, library, scoring, rng, frame=0,
                          max_steps=int(max_steps), beam=int(beam), max_sites=int(max_sites),
                          max_heavy_atoms=int(max_heavy_atoms), keep=int(keep),
                          log=log_lines.append, **dict(options or {}))
        rows, ligands_coords = [], []
        for rank, (e, ligand, x) in enumerate(results, start=1):
            label = "{}_{}".format(ligand.name, rank)                # . ligand.name repeats within a growth step
            rows.append({"name": label, "score": round(float(e), 2), "atoms": ligand.n_atoms,
                        "heavy_atoms": len(ligand.heavy_atoms), "charge": round(ligand.total_charge, 3),
                        "rotatable_bonds": len(ligand.rotatable_bonds)})
            ligands_coords.append((ligand, x))
        out = {"sys": e_id, "obj": vobject.index, "seed": seed_ligand.summary(), "box": box.to_dict(),
               "receptor_atoms": len(rkeep), "candidates": rows, "log": log_lines[-10:]}
        if found is not None:
            out["pockets"] = [self._pocket_row(p, []) for p in found if p["id"] in set(chosen_ids)]
        if show_best:
            def load():
                made = []
                for r, (ligand, x) in list(zip(rows, ligands_coords))[:int(show_best)]:
                    ligand_system = ligand.system
                    c = ligand_system.coordinates3
                    for i in range(len(x)):
                        c[i, 0], c[i, 1], c[i, 2] = float(x[i, 0]), float(x[i, 1]), float(x[i, 2])
                    ligand_system.label = "{}_{}".format(name, r["name"])
                    new_system = self.p_session.add_prepared_pdynamo_system(
                        ligand_system, name=ligand_system.label, tag="DYFFDock de novo",
                        working_folder=getattr(system, "e_working_folder", None))
                    new_vobject = self.main.get_active_vobject(new_system.e_id)
                    self.p_session._apply_QC_representation_to_vobject(vismol_object=new_vobject)
                    made.append({"sys": new_system.e_id, "obj": new_vobject.index, "name": new_system.label, "score": r["score"]})
                return made
            out["systems"] = self._on_main(load)
        return out

    # ============================================================ remote machines
    def remotes(self):
        """ Remote machines (Simulate > Remote Machines) and where simulations run now. """
        from remote import profiles as remote_profiles
        out = []
        for p in remote_profiles.load_all().values():
            out.append({"name": p["name"], "host": p["host"], "scheduler": p["scheduler"], "workdir": p["workdir"],
                        "cpus": p["cpus"], "partition": (p.get("slurm") or {}).get("partition") or None})
        return {"remotes": out, "run_on": getattr(self.p_session, "remote_target", None) or "this computer"}

    def remote_save(self, name, host, workdir, python="python3", setup="", scheduler="direct", cpus=1,
                    partition="", account="", time="24:00:00", mem="", fetch_exclude=None,
                    orca="", xtb="", dftb="", pdynamo_home="", sync_pdynamo=False):
        """ Adds or changes a remote machine (as Simulate > Remote Machines... does).

        Args:
          name: short name
          host: ssh destination: an alias of ~/.ssh/config, or user@host (keys only, no passwords)
          workdir: remote folder for the code and the jobs (on clusters, the scratch)
          python: interpreter that imports pDynamo after the setup lines
          setup: shell lines run first ("module load ...\nsource .../environment_bash.com")
          scheduler: "direct" (background process) or "slurm"
          partition, account, time, mem: SLURM options
          fetch_exclude: rsync patterns not fetched back, e.g. ["*.dcd"]
          orca, xtb, dftb: full paths of the QC programs there (parallel ORCA: load its MPI module in setup)
          pdynamo_home: the pDynamo folder there
          sync_pdynamo: jobs use a copy of it with this computer's pDynamo .py files and parameters
        """
        from remote import profiles as remote_profiles
        try:
            saved = remote_profiles.save({"name": name, "host": host, "workdir": workdir, "python": python,
                                          "setup": setup, "scheduler": scheduler, "cpus": int(cpus),
                                          "slurm": {"partition": partition, "account": account, "time": time, "mem": mem},
                                          "fetch_exclude": list(fetch_exclude or []),
                                          "qc_programs": {"orca": orca, "xtb": xtb, "dftb": dftb},
                                          "pdynamo_home": pdynamo_home, "sync_pdynamo": bool(sync_pdynamo)})
        except ValueError as error:
            raise APIError(str(error))
        try:
            self.main.refresh_run_on_menu()
        except Exception:
            pass
        return {"saved": saved["name"], "hint": "remote_test(name={!r})".format(saved["name"])}

    @off_main_thread
    def remote_test(self, name):
        """ Tests a remote machine: ssh, folder, scheduler, Python + pDynamo, and a real energy there.

        Args:
          name: the machine
        """
        from remote.jobs import RemoteJobs, RemoteError
        try:
            results = RemoteJobs().test(RemoteJobs().profile(name))
        except RemoteError as error:
            raise APIError(str(error))
        return {"ready": bool(results) and all(r["ok"] for r in results), "checks": results}

    @off_main_thread
    def remote_detect(self, host, name=None, save=False):
        """ Asks a machine (ssh) for what a remote profile needs and proposes one.

        Scheduler, partitions, accounts, scratch, the Python that really
        imports pDynamo, ORCA/xTB/DFTB+ (run to check them), the MPI module
        for parallel ORCA. Review the proposal; save=true stores it.

        Args:
          host: ssh alias of ~/.ssh/config, or user@host (the key must already work)
          name: profile name (default: the host)
          save: store the proposed profile (then remote_test)
        """
        from remote.discover import discover
        from remote import profiles as remote_profiles
        from remote import transport as remote_transport
        try:
            result = discover(host, name=name)
        except remote_transport.TransportError as error:
            raise APIError(str(error))
        if save:
            remote_profiles.save(result["profile"])
            result["saved"] = result["profile"]["name"]
        return result

    @off_main_thread
    def remote_partitions(self, name):
        """ The SLURM partitions of a remote machine (sinfo): time limit, nodes, idle CPUs, GPUs.

        Args:
          name: the machine
        """
        from remote import schedulers
        from remote import transport as remote_transport
        from remote.jobs import RemoteJobs, RemoteError
        try:
            profile = RemoteJobs().profile(name)
            return {"partitions": schedulers.get("slurm").partitions(remote_transport.make(profile))}
        except (RemoteError, RuntimeError, remote_transport.TransportError) as error:
            raise APIError(str(error))

    def run_on(self, remote=None):
        """ Where the next simulations run (Simulate > Run Simulations On).

        Args:
          remote: a machine name, or none / "local" for this computer
        """
        from remote import profiles as remote_profiles
        if remote in (None, "", "local", "this computer"):
            remote = None
        elif remote not in remote_profiles.load_all():
            raise APIError("No remote machine '{}' (see remotes).".format(remote))
        self.p_session.remote_target = remote
        try:
            self.main.refresh_run_on_menu()
        except Exception:
            pass
        return {"run_on": remote or "this computer"}

    @off_main_thread
    def remote_jobs(self, refresh=True, all=False):
        """ Remote jobs with their state (asks the machines first).

        Finished jobs are fetched automatically while EasyHybrid runs; use
        remote_fetch for a job of an earlier session.

        Args:
          refresh: ask the machines now (a few seconds)
          all: also the jobs that ended and were fetched
        """
        from remote.jobs import RemoteJobs, FINAL_STATES
        manager = RemoteJobs()
        records = manager.refresh() if refresh else list(manager.jobs().values())
        pending = [r["id"] for r in records if r.get("state") in ("finished", "error") and not r.get("fetched")]
        rows = getattr(self.p_session, "_remote_rows", {}) if self.p_session is not None else {}
        if pending and rows:
            self.p_session.remote_refresh_now([i for i in pending if i in rows])
        out = []
        for r in records:
            if not all and r.get("fetched") and r.get("state") in FINAL_STATES:
                continue
            out.append({k: r.get(k) for k in ("id", "name", "remote", "simulation_type", "state", "scheduler",
                                              "scheduler_id", "scheduler_state", "submitted", "local_folder",
                                              "logfile", "error", "fetched")})
            out[-1]["system_job"] = [r.get("system", {}).get("e_id"), r.get("system", {}).get("step")]
        return {"jobs": out}

    @off_main_thread
    def remote_fetch(self, remote_job):
        """ Copies the results of a remote job into its output folder now.

        Args:
          remote_job: remote job id (see remote_jobs)
        """
        from remote.jobs import RemoteJobs, RemoteError
        job = str(remote_job)
        try:
            record = RemoteJobs().fetch(job)
        except RemoteError as error:
            raise APIError(str(error))
        rows = getattr(self.p_session, "_remote_rows", {}) if self.p_session is not None else {}
        if job in rows:
            from gi.repository import GLib
            GLib.idle_add(self.p_session._remote_done, record)
        return {k: record.get(k) for k in ("id", "state", "local_folder", "logfile", "final_coordinates", "error")}

    def remote_cancel(self, remote_job):
        """ Cancels a remote job (scancel / kill).

        Args:
          remote_job: remote job id (see remote_jobs)
        """
        self.p_session.remote_cancel(str(remote_job))
        return {"cancelling": str(remote_job)}

    # ==================================================================== view
    def terminal(self, command):
        """ Runs an EasyHybrid terminal command (show, hide, color, center, select, zoom, dyff, opls, solvate...).

        "help" lists them, "help show" explains one. The reply is the text
        the terminal would print.

        Args:
          command: e.g. "show sticks obj=1 resn=HIS", "color obj=1 color=green symbol=C", "center obj=1 resi=10"
        """
        return {"output": self._cmd.run(str(command))}

    def set_visible(self, obj, visible=True, only=False):
        """ Shows/hides an object (the V checkbox of the Objects panel).

        Args:
          obj: object id
          visible: true/false
          only: hide every other object
        """
        target = self._vobject(obj)
        changed = []

        def walk(rows):
            for row in rows:
                yield row
                yield from walk(row.iterchildren())

        for row in walk(self.main.main_treeview.treestore):
            try:
                oid = int(row[1])
            except (TypeError, ValueError):
                continue
            if oid not in self.vm_session.vm_objects_dic or row.parent is None:
                continue
            want = bool(visible) if oid == target.index else (False if only else bool(row[6]))
            if bool(row[6]) != want:
                self.main.main_treeview.on_cell_visible_toggled(None, str(row.path))
                changed.append(oid)
        return {"changed": changed, "visible": [v.index for v in self.vm_session.vm_objects_dic.values() if v.active]}

    def set_system_visible(self, sys=None, visible=True):
        """ Shows/hides every visualizable object of a system at once (surfaces included).
        Same as the "Show / Hide Objects" entry of the system's right-click menu.

        Args:
          sys: system id (default: the active system)
          visible: true/false
        """
        e_id, _ = self._system(sys)
        changed = self.main.main_treeview.set_system_objects_visible(e_id, bool(visible))
        return {"system": e_id, "changed": changed,
                "visible": [v.index for v in self.vm_session.vm_objects_dic.values() if v.active]}

    def set_all_visible(self, visible=True):
        """ Shows/hides EVERY visualizable object, of every system (View > Show/Hide All Objects).

        Args:
          visible: true/false
        """
        changed = self.main.main_treeview.set_all_objects_visible(bool(visible))
        return {"changed": changed,
                "visible": [v.index for v in self.vm_session.vm_objects_dic.values() if v.active]}

    def glycans(self, obj=None, sys=None, color=False, diagram=None):
        """ Glycan (SNFG) analysis of an object: sugar residues, glycosidic linkages, the tree.

        Sugars are recognised by residue name (NAG, MAN, BMA, GAL, FUC, SIA, XYP, ...); the
        linkages come from geometry (anomeric C1, or C2 for sialic acid, within bonding distance
        of an O of another sugar). Options colour the sugar carbons with the SNFG colours and
        write the 2D SNFG diagram (PNG).

        Args:
          obj: object id (default: the active system's object)
          sys: system id (used when obj is not given)
          color: true to colour the sugar carbons in the 3D view
          diagram: PNG path for the 2D SNFG diagram
        """
        from util import glycan_snfg as gs
        vobject = self._vobject(obj, sys)
        tree = gs.snfg_tree(vobject)
        sugars = tree["sugars"]
        name = lambda i: "{} {}".format(sugars[i]["resn"], sugars[i]["resi"])
        out = {
            "sugars": [name(i) for i in range(len(sugars))],
            "links": [{"parent": name(l["parent"]), "child": name(l["child"]),
                       "linkage": ("{}-{}".format("2" if sugars[l["child"]]["cls"] == "Neu5Ac" else "1",
                                                  l["position"]) if l["position"] is not None else "?")}
                      for l in tree["links"]],
            "roots": [name(i) for i in tree["roots"]],
        }
        if color:
            groups = gs.carbon_colour_groups(tree)
            for indexes, colour in groups:
                self.vm_session.set_color_by_index(vobject, indexes, colour)
            out["coloured_atoms"] = sum(len(indexes) for indexes, _ in groups)
        if diagram:
            out["diagram"] = gs.draw_diagram(tree, os.path.abspath(os.path.expanduser(str(diagram))))
        return out

    def set_frame(self, frame):
        """ Shows a frame (all objects; trajectories and scans).

        Args:
          frame: frame number (0-based)
        """
        self.vm_session.set_frame(int(frame))
        try:
            self.main.main_treeview.refresh_trajectory_scalebar()
        except Exception:
            pass
        return {"frame": int(frame)}

    def _render_preset(self, style="none", ao=False, halo=False, transparent_background=False, preset=None):
        """RenderStylePreset from the export options (or a saved preset by name)."""
        from vismol.gui.vismol_gtkwidget import FILTER_MODES, RENDER_PRESETS_DIR, RenderStylePreset
        if preset:
            preset_path = os.path.join(RENDER_PRESETS_DIR, "{}.json".format(preset))
            if not os.path.isfile(preset_path):
                raise APIError("No render preset '{}' (see {}).".format(preset, RENDER_PRESETS_DIR))
            return RenderStylePreset.load(preset_path)
        if style not in FILTER_MODES:
            raise APIError("style must be one of {}.".format(", ".join(FILTER_MODES)))
        return RenderStylePreset(name="api", filter_mode=style, filter_params={
            "ao": bool(ao), "halo": bool(halo), "transparent_background": bool(transparent_background)})

    @staticmethod
    def _scale(scale):
        scale = int(scale)
        if not 1 <= scale <= 4:
            raise APIError("scale must be between 1 and 4.")
        return scale

    def export_movie(self, path, obj=None, sys=None, first=0, last=None, stride=1, fps=10, scale=1,
                     style="none", ao=False, halo=False, transparent_background=False, preset=None):
        """ Exports a movie of a trajectory (View > Export Movie): one rendered frame per
        trajectory frame, with the same styles and effects as export_image.

        The format follows the path: .gif (always), .mp4 or .webm (need the ffmpeg program),
        or a folder path for a PNG sequence. The 3D view shows every active object at the
        frame being rendered; the view is restored to the original frame afterwards.

        Args:
          path: output file (.gif, .mp4, .webm) or folder (PNG sequence)
          obj, sys: the object whose frames are rendered (default: the active system's object)
          first, last, stride: frame range (0-based, last inclusive) and step
          fps: frames per second
          scale: resolution multiple (1-4)
          style, ao, halo, transparent_background, preset: as export_image
        """
        from vismol.utils import render_export as rx
        vobject = self._vobject(obj, sys)
        render = self._render_preset(style, ao, halo, transparent_background, preset)
        vsession = self.vm_session

        def set_frame(i):
            vsession.set_frame(int(i))

        return rx.save_movie(self._capture, render, vobject.frames.shape[0], path, set_frame,
                             current_frame=int(vsession.frame), first=first, last=last,
                             stride=stride, fps=fps, scale=self._scale(scale))

    def _capture(self, scale, needs_depth):
        """The 3D view at `scale` (see VismolGTKWidget.capture_screenshot); GTK main thread."""
        return self.vm_session.vm_widget.capture_screenshot(scale_factor=int(scale), return_depth=needs_depth)

    def export(self, kind="image", path=None, obj=None, sys=None, scale=2, style="none", ao=False,
               halo=False, transparent_background=False, preset=None, first=0, last=None, stride=1,
               fps=10, region=None, frames=None, title=None):
        """ Exports the 3D view or a figure: one entry point for the Export window's three outputs.

        kind="image": the view as PNG, with a render style and effects (see export_image).
        kind="movie": a trajectory as GIF / MP4 / WebM / PNG sequence (see export_movie).
        kind="figure": the flat ball-and-stick figure of a region, one panel per frame (see render_structure).

        Args:
          kind: "image", "movie" or "figure"
          path: output file (a folder for a PNG sequence of a movie)
          obj, sys: the object (movie, figure)
          scale: resolution multiple (image, movie: 1-4)
          style, ao, halo, transparent_background, preset: render options (image, movie)
          first, last, stride, fps: frame range and playback (movie)
          region, frames, title: figure options (see render_structure)
        """
        if kind == "image":
            return self.export_image(path=path, scale=scale, style=style, ao=ao, halo=halo,
                                     transparent_background=transparent_background, preset=preset)
        if kind == "movie":
            return self.export_movie(path=path, obj=obj, sys=sys, first=first, last=last, stride=stride,
                                     fps=fps, scale=scale, style=style, ao=ao, halo=halo,
                                     transparent_background=transparent_background, preset=preset)
        if kind == "figure":
            return self.render_structure(obj=obj, sys=sys, region=region, frames=frames, title=title,
                                         path=path)
        raise APIError("kind must be 'image', 'movie' or 'figure'.")

    def export_image(self, path, scale=2, style="none", ao=False, halo=False,
                     transparent_background=False, preset=None):
        """ Exports the 3D view with a render style: the same styles and effects as the
        preview window (Export), without opening it.

        Styles: "none" (raw view), "contour" (outline from the geometry), "pencil" (contour +
        hatching), "outline" (black outline, original colours), "cartoon" (posterised + outline).
        Effects combine with any style: ao (ambient occlusion), halo (depth halo),
        transparent_background. A preset saved in the preview window (by name, see
        ~/.VisMol/render_presets) overrides style and effects.

        Args:
          path: PNG file
          scale: resolution multiple (1-4)
          style: one of the styles above
          ao, halo, transparent_background: true/false
          preset: name of a saved render preset (overrides style and effects)
        """
        from vismol.utils import render_export as rx
        render = self._render_preset(style, ao, halo, transparent_background, preset)
        scale = self._scale(scale)
        result = rx.save_still(self._capture, render, path, scale)
        result["style"] = render.filter_mode
        result["effects"] = [k for k in rx.EFFECTS if render.filter_params.get(k)]
        result["preset"] = preset
        return result

    def export_script(self, path=None):
        """ Writes the commands sent to the control server this session as a Python script that
        replays them (the session journal, see automation/journal.py).

        Read-only commands (state, atoms, screenshot...) are left out. Actions done by clicking in
        the GUI are not journaled. Simulations are replayed with wait=true.

        Args:
          path: script file (default ~/.easyhybrid/scripts/session_<time>.py)
        """
        from automation import journal
        if not path:
            folder = os.path.join(os.path.expanduser("~"), ".easyhybrid", "scripts")
            path = os.path.join(folder, "session_{}.py".format(time.strftime("%Y%m%d_%H%M%S")))
        path = os.path.abspath(os.path.expanduser(str(path)))
        return {"path": path, "commands": journal.export(path)}

    def journal_clear(self):
        """ Empties the session journal (the commands export_script would write). """
        from automation import journal
        journal.clear()
        return {"cleared": True}

    def screenshot(self, path=None, target="viewer", scale=1, max_width=None):
        """ Saves a PNG of the 3D view or of a window (the AI can then look at it).

        Args:
          path: PNG file (default ~/.easyhybrid/shots/<time>.png)
          target: "viewer" (3D view only), "main" (main window) or part of a window title, e.g. "PES Analysis"
          scale: resolution multiple for the viewer (1-4)
          max_width: scale the PNG down to this width, 0 = full size (default: the AI settings)
        """
        if not path:
            shots = os.path.join(os.path.expanduser("~"), ".easyhybrid", "shots")
            os.makedirs(shots, exist_ok=True)
            path = os.path.join(shots, "{}_{}.png".format(time.strftime("%Y%m%d_%H%M%S"), target.replace(" ", "_")[:20]))
        path = os.path.abspath(os.path.expanduser(path))
        if target == "viewer":
            if not self.vm_session.vm_widget.save_image(path, scale_factor=int(scale)):
                raise APIError("Could not capture the 3D view.")
        else:
            from gi.repository import Gtk
            if target == "main":
                window = self.main.window
            else:
                matches = [w for w in Gtk.Window.list_toplevels()
                           if w.get_visible() and target.lower() in (w.get_title() or "").lower()]
                if not matches:
                    titles = [w.get_title() for w in Gtk.Window.list_toplevels() if w.get_visible() and w.get_title()]
                    raise APIError("No open window titled '{}'. Open: {}".format(target, titles))
                window = matches[0]
            self._draw_window_png(window, path)
        width = self._settings().get("screenshot_width", 0) if max_width is None else max_width
        size = None
        try:
            from PIL import Image
            image = Image.open(path)
            if width and image.width > int(width):
                height = round(image.height * int(width) / image.width)
                image = image.convert("RGB").resize((int(width), height), Image.LANCZOS)
                image.save(path)
            size = list(image.size)
        except ImportError:
            pass
        return {"path": path, "size": size}

    def render_structure(self, obj=None, sys=None, region=None, frames=None, distances=None, shell=2.3,
                         title=None, path=None, dpi=150, split_bonds=False, depth_fade=False,
                         halo=False, shadow=False):
        """ Ball-and-stick figure (white background) of a region of a system, one panel per frame.

        The region is a selection you already have, so the QC region does not need to be redefined.
        Panels share one projection plane (fitted to the first frame), so their geometry is comparable.

        Args:
          obj, sys: object / system (defaults: last object of the active system)
          region: atoms to draw, "0-10,15" (0-based). Default: the QC region of the system
          frames: frame indices, "0,12,-1" (default: first and last frame)
          distances: pairs to annotate, "0-5,4-6" (0-based atoms; drawn as d(label-label) in each panel)
          shell: also draw atoms within this distance (A) of the region, 0 = region only (default 2.3)
          title: figure title
          path: PNG file (default ~/.easyhybrid/shots/structure_<time>.png)
          dpi: resolution of the PNG
          split_bonds: split each bond at its midpoint so nearer atoms hide bonds correctly
          depth_fade: mix far atoms and bonds towards white (depth cue)
          halo: white ring around each atom
          shadow: soft drop shadow under each atom
        """
        import numpy as np
        from util.structure_figure import render
        vobject = self._vobject(obj, sys)
        e_id, system = self._system(getattr(vobject, "e_id", None))
        nframes = len(vobject.frames)
        if nframes == 0:
            raise APIError("Object {} has no coordinates.".format(vobject.index))
        symbols = [a.symbol for a in system.atoms]
        labels = [a.label for a in system.atoms]
        qc = sorted(set(int(i) for i in (getattr(system, "e_qc_table", None) or [])))
        if region is None:
            if not qc:
                raise APIError("The system has no QC region; pass region='0-10,15' or define the QC region first.")
            chosen = qc
        else:
            chosen = sorted(set(int(i) for i in self._select_atoms(vobject, atoms=region)))
        if not chosen:
            raise APIError("The region selects no atoms.")
        if frames is None:
            frame_list = [0] if nframes == 1 else [0, nframes - 1]
        else:
            items = frames if isinstance(frames, (list, tuple)) else str(frames).split(",")
            frame_list = [self._frame_index(vobject, int(f)) for f in items if str(f).strip()]
        pairs = []
        if isinstance(distances, (list, tuple)):
            pairs = [(int(p[0]), int(p[1])) for p in distances]
        elif distances:
            for item in str(distances).split(","):
                a, b = [int(x) for x in item.strip().split("-")]
                pairs.append((a, b))
        panels = [("frame %d" % f, self._coords(vobject, f)) for f in frame_list]
        if not path:
            shots = os.path.join(os.path.expanduser("~"), ".easyhybrid", "shots")
            os.makedirs(shots, exist_ok=True)
            path = os.path.join(shots, "structure_{}.png".format(time.strftime("%Y%m%d_%H%M%S")))
        path = os.path.abspath(os.path.expanduser(path))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        drawn = render(symbols, labels, panels, chosen, marked=qc or chosen, pairs=pairs, shell=shell,
                       title=title, path=path, dpi=dpi, split_bonds=bool(split_bonds),
                       depth_fade=bool(depth_fade), halo=bool(halo), shadow=bool(shadow))
        return {"path": path, "system": e_id, "region_atoms": len(chosen), "drawn_atoms": len(drawn),
                "frames": frame_list, "distances": [list(p) for p in pairs]}

    def _draw_window_png(self, window, path):
        """ PNG of a window drawn by GTK itself (no X11 grab: also Wayland/macOS);
            the OpenGL view, which GTK cannot draw, is pasted from its own capture. """
        import cairo
        import numpy as np
        alloc = window.get_allocation()
        surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, alloc.width, alloc.height)
        cr = cairo.Context(surface)
        window.draw(cr)
        gl = getattr(self.vm_session, "vm_widget", None)
        if gl is not None and gl.get_mapped() and gl.is_ancestor(window):
            image = gl.capture_screenshot()
            if image is not None:
                h, w = image.shape[:2]
                bgra = np.ascontiguousarray(image[..., [2, 1, 0, 3]])
                bgra[..., 3] = 255
                stride = cairo.ImageSurface.format_stride_for_width(cairo.FORMAT_ARGB32, w)
                if stride != 4 * w:
                    padded = np.zeros((h, stride // 4, 4), dtype=np.uint8)
                    padded[:, :w] = bgra
                    bgra = padded
                gl_surface = cairo.ImageSurface.create_for_data(memoryview(bgra), cairo.FORMAT_ARGB32, w, h, stride)
                x, y = gl.translate_coordinates(window, 0, 0)
                ga = gl.get_allocation()
                cr.save()
                cr.translate(x, y)
                cr.scale(ga.width / float(w), ga.height / float(h))
                cr.set_source_surface(gl_surface, 0, 0)
                cr.paint()
                cr.restore()
        surface.write_to_png(path)

    def windows(self):
        """ Titles of the open windows (for screenshot target= and dialogs). """
        from gi.repository import Gtk
        return {"windows": [w.get_title() for w in Gtk.Window.list_toplevels() if w.get_visible() and w.get_title()]}

    # ================================================================= dialogs
    def dialogs(self):
        """ Open dialogs (modal questions waiting for an answer), with their text and buttons. """
        try:
            from gi.repository import Gtk
        except ImportError:
            return []
        out = []
        for w in Gtk.Window.list_toplevels():
            if not isinstance(w, Gtk.Dialog) or not w.get_visible():
                continue
            texts, entries = [], []

            def walk(widget):
                if isinstance(widget, Gtk.Button):
                    return                      # . button labels are listed in "buttons"
                if isinstance(widget, Gtk.Label) and widget.get_visible():
                    t = widget.get_text().strip()
                    if t:
                        texts.append(t)
                if isinstance(widget, Gtk.Entry):
                    entries.append(widget.get_text())
                if isinstance(widget, Gtk.Container):
                    for child in widget.get_children():
                        walk(child)

            walk(w.get_content_area())
            buttons = []
            for b in w.get_action_area().get_children() if w.get_action_area() else []:
                if isinstance(b, Gtk.Button):
                    buttons.append({"label": (b.get_label() or "").replace("_", ""),
                                    "response": int(w.get_response_for_widget(b))})
            out.append({"id": id(w) & 0xFFFFFFFF, "title": w.get_title(), "modal": w.get_modal(),
                        "text": texts, "entries": entries, "buttons": buttons})
        return out

    def dialog_respond(self, button=None, dialog=None, response=None, text=None):
        """ Answers an open dialog (see dialogs): clicks a button by label or response id.

        Args:
          button: button label, e.g. "Yes", "No", "OK", "Import..."
          dialog: dialog id from `dialogs` (default: the most recent dialog)
          response: or the GTK response id
          text: text for the first entry of the dialog, if it has one
        """
        from gi.repository import Gtk
        dialogs = [w for w in Gtk.Window.list_toplevels() if isinstance(w, Gtk.Dialog) and w.get_visible()]
        if dialog is not None:
            dialogs = [w for w in dialogs if id(w) & 0xFFFFFFFF == int(dialog)]
        if not dialogs:
            raise APIError("No open dialog.")
        dialog = dialogs[-1]
        if text is not None:
            def first_entry(widget):
                if isinstance(widget, Gtk.Entry):
                    return widget
                if isinstance(widget, Gtk.Container):
                    for child in widget.get_children():
                        found = first_entry(child)
                        if found:
                            return found
                return None
            entry = first_entry(dialog.get_content_area())
            if entry is None:
                raise APIError("The dialog has no text entry.")
            entry.set_text(str(text))
        if response is None:
            if button is None:
                raise APIError("Give button= (label) or response=.")
            for b in dialog.get_action_area().get_children():
                if isinstance(b, Gtk.Button) and (b.get_label() or "").replace("_", "").lower() == str(button).lower():
                    response = dialog.get_response_for_widget(b)
                    break
            else:
                raise APIError("No button '{}' in the dialog.".format(button))
        dialog.response(int(response))
        return {"answered": dialog.get_title(), "response": int(response)}

    def events(self, since=0, kinds=None):
        """ Recorded events: finished jobs, errors, messages that dialogs would have shown.

        Args:
          since: only events with seq > since
          kinds: e.g. ["finished", "job_error", "error"]
        """
        from automation import events
        return {"events": events.since(int(since), kinds), "last": events.last_seq()}

    def python(self, code):
        """ Runs Python inside EasyHybrid (advanced; full access).

        Names available: main, p_session, vm_session, api, np. Assign the
        value to return to `result`; printed text is returned too.

        Args:
          code: Python source
        """
        import numpy as np
        namespace = {"main": self.main, "p_session": getattr(self.main, "p_session", None),
                     "vm_session": getattr(self.main, "vm_session", None), "api": self, "np": np, "result": None}
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            exec(compile(str(code), "<automation>", "exec"), namespace)
        return {"result": _jsonable(namespace.get("result")), "stdout": buffer.getvalue()[-20000:]}


# ====================================================================== schema
_PY_TYPES = {int: "integer", float: "number", bool: "boolean", str: "string", list: "array", dict: "object"}

# . arguments whose default is None: type and a default description
_KNOWN_ARGS = {
    "reference_value": ({"type": "number"}, None),
    "tangent": ({"type": "string"}, None), "force_metric": ({"type": "string"}, None), "resume_from": ({"type": "string"}, None),
    "region":    ({"type": ["array", "string"]}, "0-based atoms to draw: [0, 4] or \"0-10,15\" (default: the QC region)"),
    "frames":    ({"type": ["array", "string"]}, "frame indices: [0, -1] or \"0,12,-1\" (default: first and last)"),
    "distances": ({"type": ["array", "string"]}, "pairs to annotate: [[0, 5]] or \"0-5,4-6\" (0-based)"),
    "shell":     ({"type": "number"}, "also draw atoms within this distance (A) of the region; 0 = region only"),
    "dpi":       ({"type": "integer"}, "PNG resolution"),
    "split_bonds": ({"type": "boolean"}, "split bonds at the midpoint so nearer atoms hide them correctly"),
    "depth_fade": ({"type": "boolean"}, "mix far atoms and bonds towards white (depth cue)"),
    "halo":     ({"type": "boolean"}, "white ring around each atom"),
    "shadow":   ({"type": "boolean"}, "soft drop shadow under each atom"),
    "title":     ({"type": "string"}, "figure title"),
    "sys":       ({"type": ["integer", "string"]}, "system id (default: the active system)"),
    "obj":       ({"type": "integer"}, "object id (default: the last object of the system)"),
    "frame":     ({"type": "integer"}, "frame of the object (default: the last)"),
    "folder":    ({"type": "string"}, "output folder (default: the system's working folder)"),
    "atoms":     ({"type": ["array", "string"]}, "0-based atom indices: [0, 4, 7] or \"0-10,15\""),
    "of":        ({"type": ["array", "string"]}, "reference atoms for within="),
    "rc1":       ({"type": "object"}, None), "rc2": ({"type": "object"}, None),
    "parameters": ({"type": ["object", "array"]}, None),
    "job":       ({"type": "integer"}, "job number (default: the last job of the system)"),
    "name":      ({"type": "string"}, None), "path": ({"type": "string"}, None),
    "identifier": ({"type": "string"}, "PDB id (e.g. 1AKI) or UniProt accession (e.g. P69905)"),
    "preset":    ({"type": "string"}, "name of a saved render preset (overrides style and effects)"),
    "last":      ({"type": "integer"}, "last frame, 0-based and inclusive (default: the last one)"),
    "diagram":   ({"type": "string"}, "PNG file for the 2D SNFG diagram (default: none)"),
    "chain":     ({"type": "string"}, None), "resi": ({"type": ["string", "integer"]}, None),
    "resn":      ({"type": "string"}, None), "symbol": ({"type": "string"}, None),
    "within":    ({"type": "number"}, None), "free_within": ({"type": "number"}, None),
    "kinds":     ({"type": "array", "items": {"type": "string"}}, None),
    "reactant":  ({"type": "integer"}, None), "product": ({"type": "integer"}, None),
    "reactant_frame": ({"type": "integer"}, None), "product_frame": ({"type": "integer"}, None),
    "frames":    ({"type": "string"}, None), "logfile": ({"type": "string"}, None),
    "band":      ({"type": "string"}, None), "cartesian": ({"type": ["array", "string"]}, None),
    "seed":      ({"type": "integer"}, None), "temperature_end": ({"type": "number"}, None),
    "pressure":  ({"type": "number"}, None), "response": ({"type": "integer"}, None),
    "dialog":    ({"type": "integer"}, None), "button": ({"type": "string"}, None),
    "text":      ({"type": "string"}, None), "topology": ({"type": "string"}, None),
    "parameter_folder": ({"type": "string"}, None), "scratch": ({"type": "string"}, None),
    "coordinates": ({"type": "string"}, None), "code": ({"type": "string"}, None),
    "command":   ({"type": "string"}, None),
    "wait":      ({"type": "boolean"}, "wait for the job and return its result in this call (default: the AI settings)"),
    "detail":    ({"type": "string", "enum": ["summary", "full"]}, "\"summary\" or \"full\" (default: the AI settings)"),
    "max_width": ({"type": "integer"}, None),
    "remote":    ({"type": "string"}, "remote machine name (see remotes); default: Simulate > Run Simulations On"),
    "remote_cpus": ({"type": "integer"}, None), "remote_job": ({"type": "string"}, None),
    "bias_factor": ({"type": "number"}, None),
    "cv": ({"type": "string"}, "collective variable: distance, angle, dihedral, com_distance, distance_difference, coordination, gyration, axis_distance or rmsd"),
    "array_tasks": ({"type": "integer"}, "umbrella windows split over this many SLURM array tasks on the remote machine"),
    "save": ({"type": "boolean"}, None),
    "host": ({"type": "string"}, None), "workdir": ({"type": "string"}, None), "fetch_exclude": ({"type": "array", "items": {"type": "string"}}, None),
    "source":    ({"type": "string"}, None), "force_constant": ({"type": "number"}, None),
    "bins_rc2":  ({"type": "integer"}, None), "temperature": ({"type": "number"}, None),
    "path_from": ({"type": "array", "items": {"type": "integer"}}, "2D only: start cell [i, j]"),
    "path_to":   ({"type": "array", "items": {"type": "integer"}}, "2D only: end cell [i, j]"),
    "ligands":   ({"type": ["array", "string"]}, None), "ligand_atoms": ({"type": ["array", "string"]}, None),
    "center":    ({"type": "array", "items": {"type": "number"}}, None),
    "size":      ({"type": "array", "items": {"type": "number"}}, None),
    "lines":     ({"type": ["array", "string"]}, None), "line": ({"type": "integer"}, None),
    "ligand":    ({"type": "string"}, "residue label of the ligand, e.g. \"LIG 301 A\" (default: the only ligand)"),
    "first":     ({"type": "integer"}, "first frame of the trajectory (default 0)"),
    "last":      ({"type": "integer"}, "last frame of the trajectory (default: the last one)"),
    "step":      ({"type": "integer"}, "every how many frames (default 1)"),
    "min_frames": ({"type": "integer"}, "a change must last this many frames to count (default 2)"),
    "by":        ({"type": "string"}, "\"contact\" (default) or \"residue\""),
    "runs":      ({"type": "integer"}, None), "processes": ({"type": "integer"}, None),
    "options":   ({"type": "object"}, None),
    "pocket":    ({"type": ["array", "integer", "string"]}, None), "pocket_margin": ({"type": "number"}, None),
    "seed_mol2": ({"type": "string"}, None), "seed_atoms": ({"type": ["array", "string"]}, None),
    "images":    ({"type": "integer"}, "override nsteps on rc1 (and rc2) with a single shared image count"),
}


def _arg_docs(doc):
    """ {"name": "description"} from the "Args:" block of a docstring;
        a line "a, b: text" documents both. """
    out, in_args, current = {}, False, None
    for line in (doc or "").splitlines():
        stripped = line.strip()
        if stripped.lower().startswith("args:"):
            in_args = True
            continue
        if not in_args:
            continue
        if not stripped:
            continue
        m = re.match(r"^([A-Za-z_][\w, *]*):\s*(.*)$", stripped)
        if m and len(line) - len(line.lstrip()) <= 10:
            names = [n.strip().rstrip("*").strip() for n in m.group(1).split(",")]
            current = names
            for n in names:
                out[n] = m.group(2)
        elif current:
            for n in current:
                out[n] += " " + stripped
    return out


def command_schemas():
    """ [{name, description, inputSchema}] of every public AutomationAPI method. """
    schemas = []
    for name, method in inspect.getmembers(AutomationAPI, predicate=inspect.isfunction):
        if name.startswith("_"):
            continue
        doc = inspect.getdoc(method) or ""
        summary = doc.split("\n\n")[0].replace("\n", " ").strip()
        body = doc.split("Args:")[0].strip()
        arg_docs = _arg_docs(doc)
        props, required = {}, []
        for pname, p in inspect.signature(method).parameters.items():
            if pname == "self":
                continue
            prop = {}
            default = p.default
            if default is inspect.Parameter.empty:
                required.append(pname)
            else:
                if type(default) in _PY_TYPES:
                    prop["type"] = _PY_TYPES[type(default)]
                if default is not None:
                    prop["default"] = default
            if "type" not in prop and pname in _KNOWN_ARGS:
                prop.update(_KNOWN_ARGS[pname][0])
            if pname in arg_docs:
                prop["description"] = arg_docs[pname]
            elif pname in _KNOWN_ARGS and _KNOWN_ARGS[pname][1]:
                prop["description"] = _KNOWN_ARGS[pname][1]
            props[pname] = prop
        schemas.append({"name": name, "summary": summary, "description": body,
                        "inputSchema": {"type": "object", "properties": props, "required": required}})
    return schemas
