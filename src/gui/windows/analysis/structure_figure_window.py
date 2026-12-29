"""
Data source of the Figure mode of the Export window.

The Export window (vismol.gui.export_window) asks the host for the figure through
glwidget.flat_figure_source. This class answers from what the 3D view is showing: the visible
object that holds the viewing selection (or else the visible object of the active system), drawn
at the frame that object displays, with the view's orientation.
"""
from collections import Counter

import numpy as np

from util.structure_figure import render_image

KIND_NAMES = {2: "distance", 3: "angle", 4: "dihedral"}


class StructureFigureSource:

    def __init__(self, p_session, vm_session):
        self.p_session = p_session
        self.vm_session = vm_session

    def _selected_atoms(self):
        selection = self.vm_session.selections.get(self.vm_session.current_selection)
        return list(selection.selected_atoms) if selection is not None else []

    def _picked_atoms(self):
        """ Atoms of the picking selection, in the order they were picked (pk1, pk2, ...). """
        picks = getattr(self.vm_session, "picking_selections", None)
        if picks is None:
            return []
        return [a for a in picks.picking_selections_list if a is not None]

    def _displayed_object(self):
        """ The object the 3D view shows for the figure: (vobject, system). Raises ValueError. """
        psystem = self.p_session.psystem
        visible = [v for v in self.vm_session.vm_objects_dic.values()
                   if getattr(v, "active", False) and len(v.frames) > 0 and psystem.get(v.e_id) is not None]

        # 1. the visible object that holds the viewing selection
        owners = Counter(a.vm_object for a in self._selected_atoms() if a.vm_object in visible)
        if owners:
            vobject = owners.most_common(1)[0][0]
        else:
            # 2. the visible object of the active system (the last one drawn), then any visible object
            active = [v for v in visible if v.e_id == self.p_session.active_id]
            candidates = active or visible
            if not candidates:
                raise ValueError("No object is shown in the 3D view.")
            vobject = candidates[-1]
        return vobject, psystem[vobject.e_id]

    def _frame(self, vobject):
        """ The frame the 3D view shows for this object (same rule as VismolGLCore). """
        n = len(vobject.frames)
        if getattr(vobject, "_frame_override", None) is not None:
            frame = int(vobject._frame_override)
        else:
            frame = max(int(self.vm_session.frame), 0)
        return min(frame, n - 1)

    def selection_atoms(self):
        """ 0-based indices of the viewing selection, for the object the figure is drawn from. """
        try:
            vobject, _ = self._displayed_object()
        except ValueError:
            return []
        return sorted(a.index - 1 for a in self._selected_atoms() if a.vm_object is vobject)

    def picking_atoms(self):
        """ 0-based indices of the picking selection (in pick order) on the object the figure is drawn
            from. Picks on other objects are left out. """
        try:
            vobject, _ = self._displayed_object()
        except ValueError:
            return []
        return [a.index - 1 for a in self._picked_atoms() if a.vm_object is vobject]

    def render(self, options, dpi=150):
        """ The figure for the options of the Export window (see ExportWindow._flat_options). """
        vobject, system = self._displayed_object()
        symbols = [a.symbol for a in system.atoms]
        labels = [a.label for a in system.atoms]
        qc = sorted(set(int(i) for i in (getattr(system, "e_qc_table", None) or [])))
        if options.get("region") == "qc":
            region = qc
            if not region:
                raise ValueError("The system has no QC region.")
            shell = 2.3  # the QC region with its neighbours, as in the report figures
        else:
            region = sorted(set(int(i) for i in options.get("atoms") or []))
            if not region:
                raise ValueError("Import the viewing selection first.")
            shell = 0.0  # exactly the atoms selected
        monitored = []
        for item in options.get("monitored", []):
            item = [int(i) for i in item]
            if len(item) not in KIND_NAMES or len(set(item)) != len(item):
                raise ValueError("A monitored item needs 2, 3 or 4 different atoms.")
            monitored.append(tuple(item))
        label_atoms = options.get("label_atoms")
        frame = self._frame(vobject)
        coords = np.asarray(vobject.frames[frame], dtype=float).reshape(-1, 3)
        img, _ = render_image(symbols, labels, [("frame %d" % frame, coords)], region,
                              marked=qc or region, shell=shell, dpi=dpi,
                              show_labels=bool(options.get("labels", True)),
                              label_size=float(options.get("label_size", 7.0)),
                              view=self._view_matrix(vobject),
                              hydrogens=options.get("hydrogens", "all"),
                              monitored=monitored,
                              monitor_color=options.get("monitor_color", "#f5c400"),
                              atom_scale=float(options.get("atom_scale", 1.0)),
                              hydrogen_scale=float(options.get("hydrogen_scale", 1.0)),
                              label_atoms=None if label_atoms is None else [int(i) for i in label_atoms],
                              atom_colors=self._object_colors(vobject, system)
                              if options.get("colors") == "object" else None,
                              distance_size=float(options.get("distance_size", 7.5)),
                              split_bonds=bool(options.get("split_bonds", False)),
                              depth_fade=bool(options.get("depth_fade", False)),
                              halo=bool(options.get("halo", False)),
                              shadow=bool(options.get("shadow", False)),
                              canvas=options.get("canvas"))
        return img

    def _object_colors(self, vobject, system):
        """ One colour per atom of the system, as the 3D object shows it (atom.color, which the user
            sets per part of the object). Atoms the object does not hold keep the element colour. """
        by_index = {a.index - 1: a for a in vobject.atoms.values()}
        colors = []
        for i in range(len(system.atoms)):
            atom = by_index.get(i)
            if atom is None or getattr(atom, "color", None) is None:
                colors.append(None)
                continue
            rgb = np.asarray(atom.color, dtype=float)[:3]
            if rgb.max() > 1.0:
                rgb = rgb / 255.0
            colors.append(tuple(float(c) for c in np.clip(rgb, 0.0, 1.0)))
        return colors

    def describe_atom(self, index):
        """ "C5(2034)" for the lists of the window (labels of the active system). """
        system = self.p_session.psystem.get(self.p_session.active_id)
        if system is None or not (0 <= index < len(system.atoms)):
            return str(index)
        return "%s(%d)" % (system.atoms[index].label, index)

    def describe_item(self, indices):
        """ "angle: C5(2034) - O7(2037) - C1(2026)" for a monitored item of 2, 3 or 4 atoms. """
        kind = KIND_NAMES.get(len(indices), "item")
        return "%s: %s" % (kind, " - ".join(self.describe_atom(i) for i in indices))

    def export_info(self):
        """ Where a quick export goes: the project folder of the system the figure is drawn from
            (its working folder), its tag and the frame index shown. Raises ValueError. """
        vobject, system = self._displayed_object()
        return {"folder": getattr(system, "e_working_folder", None),
                "tag": getattr(system, "e_tag", None) or "",
                "frame": self._frame(vobject)}

    def state_key(self):
        """ A cheap identifier of what the figure would show now: the displayed object, its frame,
            the 3D view matrix, the coordinates of that frame and both selections. The flat style's
            auto-refresh compares it to decide whether to redraw. None if no object is shown. """
        try:
            vobject, _ = self._displayed_object()
        except ValueError:
            return None
        frame = self._frame(vobject)
        view = self._view_matrix(vobject)
        view_key = None if view is None else tuple(np.round(view, 4).ravel().tolist())
        coords = np.asarray(vobject.frames[frame], dtype=float)
        return (id(vobject), frame, view_key, hash(coords.tobytes()),
                tuple(self.selection_atoms()), tuple(self.picking_atoms()))

    def _view_matrix(self, vobject):
        """ The model x view matrix the 3D view draws with (None if the view is not available). """
        try:
            view = self.vm_session.vm_glcore.glcamera.view_matrix
            model = vobject.model_mat
        except AttributeError:
            return None
        return np.asarray(model, dtype=float) @ np.asarray(view, dtype=float)
