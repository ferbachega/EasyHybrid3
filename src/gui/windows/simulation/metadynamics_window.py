#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Metadynamics window
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Description:
#      Simulate > Metadynamics... Gaussian hills on a collective variable, added during a Langevin MD
#      of the active system (the same command as the automation API `metadynamics`).
#
#      Start      runs the job (one job per system, as for any simulation)
#      Results    reads hills.dat and fes.dat of a finished run and plots the free energy along
#                 the collective variable and its value along the run
#
#      The atoms are typed as 0-based indices in order. For the atom variables: "1, 4" (distance),
#      "0, 1, 2" (angle, the middle atom is the vertex), "0, 1, 2, 3" (dihedral). For the group variables
#      the groups are separated by ";", e.g. "0-4; 10, 11".
#

import os

import gi
gi.require_version("Gtk", "3.0")
from gi.repository import GLib, Gtk
from util.window_parent import make_independent

from util.analysis_plot import AnalysisPlot

BLUE, ORANGE, GREY = (0.08, 0.40, 0.75), (0.90, 0.45, 0.05), (0.55, 0.55, 0.55)

# . key, label, atoms hint, unit, default atoms, default sigma
CVS = [
    ("distance", "Distance", "two atoms, e.g. 1, 4", "Å", "1, 4", "0.08"),
    ("angle", "Angle", "three atoms, e.g. 0, 1, 2 (the middle one is the vertex)", "°", "0, 1, 2", "3.0"),
    ("dihedral", "Dihedral", "four atoms, e.g. 0, 1, 2, 3", "°", "0, 1, 2, 3", "10.0"),
    ("com_distance", "Centre-of-mass distance", "two groups, e.g. 0-4; 10, 11", "Å", "0-2; 9-10", "0.1"),
    ("distance_difference", "Distance difference d(a,b)-d(c,d)", "four atoms, e.g. 0, 1, 3, 7", "Å", "0, 1, 3, 7", "0.08"),
    ("coordination", "Coordination number", "two groups, e.g. 0-4; 10, 11", "", "0-1; 4-5", "0.05"),
    ("gyration", "Radius of gyration", "one group, e.g. 0-17", "Å", "0-5", "0.1"),
    ("axis_distance", "Distance along an axis", "two atoms, e.g. 2, 7", "Å", "2, 7", "0.1"),
    ("rmsd", "RMSD to the start", "one group, e.g. 0-17", "Å", "0-5", "0.05"),
]
CV_BY_KEY = {c[0]: c for c in CVS}


class MetadynamicsWindow:

    def __init__(self, main=None):
        self.main = main
        self.window = None
        self.last_results = None
        self.last_dt = 0.001
        self.last_cv = "distance"

    # ------------------------------------------------------------------ window
    def open_window(self):
        if self.window is not None:
            self.window.present()
            return
        self.window = Gtk.Window(title="Metadynamics")
        self.window.set_default_size(820, 640)
        make_independent(self.window)
        self.window.connect("destroy", self._on_destroy)
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=10)
        self.window.add(box)

        notebook = Gtk.Notebook()
        notebook.append_page(self._build_setup_page(), Gtk.Label(label="Setup"))
        notebook.append_page(self._build_results_page(), Gtk.Label(label="Results"))
        box.pack_start(notebook, True, True, 0)
        self.window.show_all()

    def _build_setup_page(self):
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=8)
        intro = Gtk.Label(xalign=0)
        intro.set_line_wrap(True)
        intro.set_markup("<b>Metadynamics on a collective variable.</b> A Gaussian hill is added to the bias every "
                         "<i>pace</i> steps at the current value of the variable, during a Langevin MD of the active "
                         "system. The free energy is -V(s) (standard) or -(&#947;/(&#947;-1))V(s) (well-tempered). "
                         "Atoms are 0-based indices, EasyHybrid selection criteria, or the picked and viewing "
                         "selections of the 3D view.")
        page.pack_start(intro, False, False, 0)
        page.pack_start(self._build_inputs(), False, False, 0)

        # . the status text on the left, Start at the bottom right
        run = Gtk.Box(spacing=8)
        self.label_status = Gtk.Label(xalign=0)
        self.label_status.set_line_wrap(True)
        run.pack_start(self.label_status, True, True, 0)
        self.btn_start = Gtk.Button(label="Start")
        self.btn_start.connect("clicked", self._on_start)
        run.pack_end(self.btn_start, False, False, 0)
        page.pack_start(run, False, False, 0)
        return page

    def _build_results_page(self):
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=8)
        top = Gtk.Box(spacing=8)
        btn = Gtk.Button(label="Show results")
        btn.set_tooltip_text("Plot hills.dat and fes.dat of the last run and summarise them")
        btn.connect("clicked", self._on_results)
        top.pack_start(btn, False, False, 0)
        top.pack_start(Gtk.Label(label="Run folder: the last started run, or the one you finished", xalign=0),
                       True, True, 0)
        page.pack_start(top, False, False, 0)

        scroll = Gtk.ScrolledWindow()
        scroll.set_size_request(-1, 175)
        self.text_results = Gtk.TextView()
        self.text_results.set_editable(False)
        self.text_results.set_cursor_visible(False)
        self.text_results.set_monospace(True)
        self.text_results.set_left_margin(6)
        scroll.add(self.text_results)
        page.pack_start(scroll, False, False, 0)

        paned = Gtk.Paned(orientation=Gtk.Orientation.VERTICAL)
        self.plot_fes = AnalysisPlot()
        self.plot_fes.set_size_request(-1, 220)
        self.plot_dist = AnalysisPlot()
        self.plot_dist.set_size_request(-1, 180)
        paned.pack1(self.plot_fes, True, False)
        paned.pack2(self.plot_dist, True, False)
        page.pack_start(paned, True, True, 0)
        return page

    def _build_inputs(self):
        grid = Gtk.Grid(column_spacing=10, row_spacing=6)
        grid.set_halign(Gtk.Align.START)          # . the inputs keep their width; the window can be wider
        self.entries = {}

        def add(row, label, key, value, tip, width=14):
            grid.attach(Gtk.Label(label=label, xalign=0), 0, row, 1, 1)
            e = Gtk.Entry()
            e.set_text(str(value))
            e.set_width_chars(width)
            e.set_tooltip_text(tip)
            grid.attach(e, 1, row, 1, 1)
            self.entries[key] = e
            return e

        grid.attach(Gtk.Label(label="Collective variable:", xalign=0), 0, 0, 1, 1)
        self.combo_cv = Gtk.ComboBoxText()
        for key, label, *_ in CVS:
            self.combo_cv.append(key, label)
        self.combo_cv.set_active_id("distance")
        self.combo_cv.set_tooltip_text("The variable whose free energy is computed")
        grid.attach(self.combo_cv, 1, 0, 1, 1)

        self.label_atoms = Gtk.Label(label="Atoms (0-based):", xalign=0)
        self.label_atoms.set_valign(Gtk.Align.START)          # . aligned with the entry, not the buttons
        grid.attach(self.label_atoms, 0, 1, 1, 1)
        atoms_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=4)
        self.entries["atoms"] = Gtk.Entry()
        self.entries["atoms"].set_width_chars(34)
        self.entries["atoms"].connect("changed", self._on_atoms_changed)
        atoms_box.pack_start(self.entries["atoms"], False, False, 0)
        # . the atoms of the 3D view: the picked atoms #1-#4, or the viewing selection
        sources = Gtk.Box(spacing=6)
        btn_picked = Gtk.Button(label="Use picked atoms")
        btn_picked.set_tooltip_text("The atoms picked in the 3D view (#1 to #4, in order)")
        btn_picked.connect("clicked", lambda *_: self._use_selection("picking"))
        btn_viewing = Gtk.Button(label="Use viewing selection")
        btn_viewing.set_tooltip_text("The atoms selected in the 3D view (Viewing mode)")
        btn_viewing.connect("clicked", lambda *_: self._use_selection("viewing"))
        sources.pack_start(btn_picked, False, False, 0)
        sources.pack_start(btn_viewing, False, False, 0)
        atoms_box.pack_start(sources, False, False, 0)
        # . what the text selects in the active system (EasyHybrid criteria, see util/atom_selection.py)
        self.label_atoms_preview = Gtk.Label(xalign=0)
        self.label_atoms_preview.set_line_wrap(True)
        self.label_atoms_preview.set_max_width_chars(44)
        atoms_box.pack_start(self.label_atoms_preview, False, False, 0)
        grid.attach(atoms_box, 1, 1, 1, 1)

        self.label_sigma = Gtk.Label(label="Hill width sigma:", xalign=0)
        grid.attach(self.label_sigma, 0, 2, 1, 1)
        self.entries["sigma"] = Gtk.Entry()
        self.entries["sigma"].set_width_chars(14)
        self.entries["sigma"].set_tooltip_text("Width of each Gaussian hill, in the units of the variable")
        grid.attach(self.entries["sigma"], 1, 2, 1, 1)
        add(3, "Hill height (kJ/mol):", "height", "1.5", "Height of the first hill (kJ/mol)")
        add(4, "Pace (steps):", "pace", "25", "A hill every this many MD steps")
        add(5, "Steps:", "steps", "6000", "Length of the MD run")
        add(6, "Time step (ps):", "time_step", "0.001", "MD time step (0.001 ps = 1 fs)")
        add(7, "Temperature (K):", "temperature", "300", "Thermostat temperature")
        add(8, "Name:", "name", "metadynamics", "Folder name of the run; a suffix is added if it exists")

        self.check_wt = Gtk.CheckButton(label="Well-tempered, bias factor γ:")
        self.check_wt.set_tooltip_text("Hills shrink as the bias grows; the free energy is -(γ/(γ-1))V")
        self.check_wt.connect("toggled", lambda b: self.spin_gamma.set_sensitive(b.get_active()))
        grid.attach(self.check_wt, 0, 9, 1, 1)
        self.spin_gamma = Gtk.SpinButton.new_with_range(1.01, 1000.0, 0.5)
        self.spin_gamma.set_value(8.0)
        self.spin_gamma.set_sensitive(False)
        grid.attach(self.spin_gamma, 1, 9, 1, 1)

        # . coordination parameters and the axis: enabled only for the variables that use them
        self.label_coord = Gtk.Label(label="Coordination r0 (Å), n, m:", xalign=0)
        grid.attach(self.label_coord, 0, 10, 1, 1)
        coord_box = Gtk.Box(spacing=6)
        self.entries["cv_r0"] = Gtk.Entry()
        self.entries["cv_r0"].set_text("3.0")
        self.entries["cv_r0"].set_width_chars(6)
        self.entries["cv_n"] = Gtk.Entry()
        self.entries["cv_n"].set_text("6")
        self.entries["cv_n"].set_width_chars(4)
        self.entries["cv_m"] = Gtk.Entry()
        self.entries["cv_m"].set_text("12")
        self.entries["cv_m"].set_width_chars(4)
        for e in (self.entries["cv_r0"], self.entries["cv_n"], self.entries["cv_m"]):
            coord_box.pack_start(e, False, False, 0)
        grid.attach(coord_box, 1, 10, 1, 1)
        self.label_axis = Gtk.Label(label="Axis:", xalign=0)
        grid.attach(self.label_axis, 0, 11, 1, 1)
        self.combo_axis = Gtk.ComboBoxText()
        for a in ("x", "y", "z"):
            self.combo_axis.append(a, a)
        self.combo_axis.set_active_id("z")
        grid.attach(self.combo_axis, 1, 11, 1, 1)

        self.label_hint = Gtk.Label(xalign=0)
        self.label_hint.set_line_wrap(True)
        grid.attach(self.label_hint, 0, 12, 2, 1)
        self.combo_cv.connect("changed", self._on_cv_changed)
        self._on_cv_changed(self.combo_cv)
        return grid

    def _on_cv_changed(self, combo):
        """ Labels, the default atoms and sigma, and the parameters that the chosen variable uses. """
        key = combo.get_active_id() or "distance"
        _, label, hint, unit, atoms, sigma = CV_BY_KEY[key]
        if self.entries["atoms"].get_text().strip() in ("", *(c[4] for c in CVS)):
            self.entries["atoms"].set_text(atoms)           # . only the defaults are replaced, never typed atoms
            self.entries["sigma"].set_text(sigma)
        self.entries["atoms"].set_tooltip_text(hint + "\n\nOr EasyHybrid criteria, one slot per atom (or group) "
                                               "separated by ';', e.g. resi=1 name=CA ; resi=4 name=CA. Keys: chain, "
                                               "resi, resn, name, symbol; not_<key> excludes.")
        self._on_atoms_changed(self.entries["atoms"])
        self.label_atoms.set_text("Atoms (0-based):" if key in ("distance", "angle", "dihedral", "distance_difference",
                                                                 "axis_distance")
                                  else "Atoms / groups (0-based):")
        self.label_sigma.set_text("Hill width sigma (%s):" % unit if unit else "Hill width sigma (dimensionless):")
        is_coord = key == "coordination"
        for w in (self.label_coord, self.entries["cv_r0"], self.entries["cv_n"], self.entries["cv_m"]):
            w.set_sensitive(is_coord)
        is_axis = key == "axis_distance"
        self.label_axis.set_sensitive(is_axis)
        self.combo_axis.set_sensitive(is_axis)
        self.label_hint.set_markup("<small>%s. The run uses the active system. Typical: height 0.5-2 kJ/mol, pace "
                                   "25-100 steps. Check the result with the free energy plot before using it.</small>"
                                   % hint.capitalize())

    # ----------------------------------------------------------------- actions
    def _values(self):
        def num(key, kind=float):
            try:
                return kind(self.entries[key].get_text().strip())
            except ValueError:
                raise ValueError("'%s' must be a number." % key.replace("_", " "))
        key = self.combo_cv.get_active_id() or "distance"
        values = {"atoms": self.entries["atoms"].get_text().strip(), "cv": key,
                  "sigma": num("sigma"), "height": num("height"),
                  "pace": num("pace", int), "steps": num("steps", int), "time_step": num("time_step"),
                  "temperature": num("temperature"), "name": self.entries["name"].get_text().strip() or "metadynamics",
                  "bias_factor": self.spin_gamma.get_value() if self.check_wt.get_active() else None,
                  "cv_axis": self.combo_axis.get_active_id() or "z"}
        if key == "coordination":
            values.update(cv_r0=num("cv_r0"), cv_n=num("cv_n", int), cv_m=num("cv_m", int))
        if not values["atoms"]:
            raise ValueError("Give the atoms of the variable (see the hint below).")
        return values

    def _api(self):
        from automation.api import AutomationAPI
        return AutomationAPI(self.main)

    def _use_selection(self, source):
        """ Fills the atoms with the picked atoms or with the viewing selection of the active system. """
        from util.atom_selection import picked_atoms, viewing_atoms
        vobject = self._active_vobject()
        if vobject is None:
            self._error("Load the system first: the atoms are read from its 3D object.")
            return
        try:
            ids = (picked_atoms if source == "picking" else viewing_atoms)(self.main.vm_session, vobject)
        except ValueError as exc:
            self._error(str(exc))
            return
        if not ids:
            self._error("No atoms in the %s." % ("picking selection: pick the atoms in order, #1 to #4"
                                                 if source == "picking" else "viewing selection"))
            return
        self.entries["atoms"].set_text(", ".join(str(i) for i in ids))

    def _active_vobject(self):
        """ The VisMol object of the active system (the one the run uses by default), or None. """
        e_id = self.main.p_session.active_id
        for vobject in self.main.vm_session.vm_objects_dic.values():
            if getattr(vobject, "e_id", None) == e_id:
                return vobject
        return None

    def _on_atoms_changed(self, entry):
        """ Shows the atoms that the text selects: indices for the 0-based list, criteria for EasyHybrid's. """
        from util.atom_selection import resolve_slots
        text = entry.get_text().strip()
        label = self.label_atoms_preview
        if not text:
            label.set_markup("")
            return
        if "=" not in text:
            label.set_markup("<small>indices (0-based)</small>")
            return
        vobject = self._active_vobject()
        if vobject is None:
            label.set_markup("<small>load a system to check the criteria</small>")
            return
        try:
            slots = resolve_slots(text, vobject)
        except ValueError as exc:
            label.set_markup('<span foreground="#b00020"><small>%s</small></span>' % GLib.markup_escape_text(str(exc)))
            return
        from ehbackend.p_methods.metadynamics import CV_SPECS
        key = self.combo_cv.get_active_id() or "distance"
        one_atom = CV_SPECS[key][0] == "atoms"             # . atom variables: each slot is exactly one atom
        parts, bad = [], []
        for number, slot in enumerate(slots, start=1):
            shown = ", ".join(str(i) for i in slot[:8]) + (" ..." if len(slot) > 8 else "")
            parts.append("slot %d: %d atom%s (%s)" % (number, len(slot), "" if len(slot) == 1 else "s", shown))
            if one_atom and len(slot) != 1:
                bad.append(str(number))
        if bad:
            label.set_markup('<span foreground="#b00020"><small>%s; each slot of this variable must be one atom '
                             '(slot %s): add name=, symbol= or resi=</small></span>' % (
                                 GLib.markup_escape_text("; ".join(parts)), ", ".join(bad)))
            return
        label.set_markup("<small>%s</small>" % GLib.markup_escape_text("; ".join(parts)))

    def _on_start(self, *_):
        try:
            values = self._values()
            job = self._api().metadynamics(**values)
        except Exception as exc:          # . APIError and input errors are shown, not raised
            self._error(str(exc))
            return
        self.last_results = job.get("results")
        self.last_dt = values["time_step"]
        self.last_cv = values["cv"]
        self.label_status.set_text("Started job %s on system %s. When it finishes: Show results." %
                                   (job.get("job"), job.get("system")))

    def _on_results(self, *_):
        folder = self.last_results
        if not folder or not os.path.isdir(folder):
            self._error("No finished metadynamics run to show. Start one, or give its folder in the results.")
            return
        try:
            hills = self._load(os.path.join(folder, "hills.dat"))
            fes = self._load(os.path.join(folder, "fes.dat"), columns=2)
        except (OSError, ValueError) as exc:
            self._error("Could not read the run in %s: %s" % (folder, exc))
            return
        if not len(hills) or not len(fes):
            self._error("The run in %s has no hills yet." % folder)
            return
        _, name, _, unit, _, _ = CV_BY_KEY[self.last_cv]
        unit_text = "(%s)" % unit if unit else "(dimensionless)"
        self.plot_fes.set_lines([{"x": fes[:, 0], "y": fes[:, 1], "label": "free energy", "color": BLUE,
                                  "style": "line"}],
                                xlabel="%s %s" % (name.lower(), unit_text), ylabel="free energy (kJ/mol)",
                                title="Free energy along the %s (fes.dat)" % name.lower())
        self.plot_dist.set_lines([{"x": hills[:, 0] * self.last_dt, "y": hills[:, 1], "label": "hill centres",
                                   "color": ORANGE, "style": "points"}],
                                 xlabel="time (ps)", ylabel="%s %s" % (name.lower(), unit_text),
                                 title="%s at each hill (hills.dat)" % name)
        self.label_status.set_text("Showing %s (%d hills)" % (folder, len(hills)))
        self.text_results.get_buffer().set_text(self._summary_text(folder, hills, fes, unit_text, name))

    def _summary_text(self, folder, hills, fes, unit_text, name):
        """ The numbers of the run as text: the hills, the minimum and the range of the free energy. """
        low = fes[int(fes[:, 1].argmin())]
        lines = [
            "Run: %s" % folder,
            "Variable: %s %s" % (name, unit_text),
            "Hills: %d, from %.3f to %.3f ps" % (len(hills), hills[0, 0] * self.last_dt, hills[-1, 0] * self.last_dt),
            "Hill centres: %.4f to %.4f" % (hills[:, 1].min(), hills[:, 1].max()),
            "Last bias: %.2f kJ/mol" % hills[-1, 2],
            "",
            "Free energy (minimum = 0 kJ/mol)",
            "  minimum at %.4f %s" % (low[0], unit_text),
            "  highest value in the profile: %.2f kJ/mol" % fes[:, 1].max(),
        ]
        return "\n".join(lines)

    @staticmethod
    def _load(path, columns=None):
        import numpy as np
        rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
        data = np.array([[float(v) for v in r] for r in rows], dtype=float) if rows else np.zeros((0, 2))
        return data[:, :columns] if columns else data

    def _error(self, text):
        dialog = Gtk.MessageDialog(transient_for=self.window, modal=True, message_type=Gtk.MessageType.ERROR,
                                   buttons=Gtk.ButtonsType.OK, text="Metadynamics")
        dialog.format_secondary_text(text)
        dialog.run()
        dialog.destroy()

    def _on_destroy(self, *_):
        self.window = None
