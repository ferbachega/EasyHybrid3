"""
dyffdock_window
===============

Extras > Run DYFFDock... (2026-10-31): docking with pDynamo + DYFF
(src/dyffdock, docs/DYFFDOCK.md).

- Receptor: a loaded system with the DYFF model (DYFF + residue library gives
  the CM5 charges), one frame of one of its objects, or several frames (rigid
  ensemble docking). Water, ions, other residues and the ligands taken from it
  can be left out.
- Ligands: .mol2 files (their charges) or atoms selected in the 3D view
  (charges of the system or CM5 from xTB).
- Binding site: the pockets of the receptor (util/cavities.py, as Analysis >
  Cavities and Pockets); choosing one or more sets the box around them plus a
  margin. Or the box from the selection or around a ligand. Drawn in the view.
- Settings: the scoring functions and search algorithms of the dyffdock
  registries; Advanced lists every option of the chosen algorithm.
- The run is "python3 -m dyffdock" in its own process (Stop ends it), in a run
  folder (receptor.pkl, frames/, ligands.mol2, job.json, results/, dyffdock.log).
- Results: one row per pose. Show Poses loads each ligand as a system with one
  frame per pose (selecting a row shows that pose, and the receptor frame of
  ensemble runs); Import Complex adds receptor + pose as a new DYFF system.
- De Novo Growth: builds ligands by attaching fragments of the built-in library
  (src/dyffdock/library: fragments/ and linkers/) onto a seed fragment, scored
  against the same receptor/box as docking (Receptor and Ligands, Binding Site
  tabs). Runs in a background thread, not a subprocess (dyffdock.search.
  denovo_grow.grow() -- see its own module docstring for the algorithm and its
  current limitations). Import Selected as New System adds the grown, relaxed
  candidate as a new DYFF system.

The work without GTK is in util/dyffdock_session.py (shared with the control
server's `dock` command).
"""

import json
import os
import re
import subprocess
import threading
import traceback

import numpy as np

import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk, GLib
from util.window_parent import make_independent

from gui.widgets.custom_widgets import SystemComboBox, CoordinatesComboBox


class DYFFDockWindow:

    PAGE_RESULTS = 3

    def __init__(self, main):
        self.main = main
        self.p_session = main.p_session
        self.vm_session = main.vm_session
        self.window = None
        self.Visible = False
        self.ligands = []            # . entries of util.dyffdock_session
        self.run = None              # . DockingRun
        self.run_folder = None
        self.results = []            # . results.json of each ligand
        self.job = None              # . job.json of the results shown
        self.rows = []
        self.pose_objects = {}       # . ligand index -> vobject with the poses
        self._box_object = None
        self._advanced = {}
        self.pockets = []            # . util.dyffdock_session.find_pockets of the receptor
        self.pocket_object = None    # . their surfaces (cavities_window.add_cavity_object)
        self._pocket_thread = None
        # . de novo growth (page 5)
        self.growth_seed = None            # . dyffdock Ligand to grow from
        self.growth_seed_atoms = None      # . its atoms in the receptor system, if From Selection (left out)
        self.growth_thread = None
        self.growth_stop_flag = False
        self.growth_results = []           # . [ ( score, Ligand, coordinates ) ], as denovo_grow.grow() returns
        self.growth_objects = {}           # . candidate row -> vobject, of an imported system

    # ------------------------------------------------------------------ window
    def open_window(self):
        if self.window is not None:
            self.window.present()
            return
        import dyffdock as dd
        self.dd = dd
        self.window = Gtk.Window(title="DYFFDock")
        self.window.set_default_size(980, 760)
        make_independent(self.window)
        self.window.connect("destroy", self._on_destroy)
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=10)
        self.window.add(box)

        self.notebook = Gtk.Notebook()
        self.notebook.append_page(self._build_input_page(), Gtk.Label(label="Receptor and Ligands"))
        self.notebook.append_page(self._build_site_page(), Gtk.Label(label="Binding Site"))
        self.notebook.append_page(self._build_settings_page(), Gtk.Label(label="Settings"))
        self.notebook.append_page(self._build_results_page(), Gtk.Label(label="Results"))
        self.notebook.append_page(self._build_growth_page(), Gtk.Label(label="De Novo Growth"))
        box.pack_start(self.notebook, True, True, 0)

        run = Gtk.Box(spacing=8)
        self.btn_run = Gtk.Button(label="Run Docking")
        self.btn_run.connect("clicked", lambda *_: self._safe(self.start))
        self.btn_stop = Gtk.Button(label="Stop")
        self.btn_stop.set_sensitive(False)
        self.btn_stop.connect("clicked", lambda *_: self._safe(self.stop))
        self.progress = Gtk.ProgressBar(show_text=True)
        self.progress.set_text("")
        self.progress.set_valign(Gtk.Align.CENTER)
        run.pack_start(self.btn_run, False, False, 0)
        run.pack_start(self.btn_stop, False, False, 0)
        run.pack_start(self.progress, True, True, 0)
        box.pack_start(run, False, False, 0)

        expander = Gtk.Expander(label="Log")
        self.textview_log = Gtk.TextView(editable=False, monospace=True, cursor_visible=False)
        sw = Gtk.ScrolledWindow()
        sw.set_size_request(-1, 130)
        sw.add(self.textview_log)
        expander.add(sw)
        box.pack_start(expander, False, False, 0)

        bottom = Gtk.Box(spacing=8)
        self.label_status = Gtk.Label(xalign=0)
        self.label_status.set_ellipsize(3)
        bottom.pack_start(self.label_status, True, True, 0)
        close = Gtk.Button(label="Close")
        close.connect("clicked", lambda *_: self.window.destroy())
        bottom.pack_end(close, False, False, 0)
        box.pack_start(bottom, False, False, 0)

        self.window.show_all()
        self.Visible = True
        receptor_id = self._default_receptor_id()
        if receptor_id is not None:
            self.combobox_systems.set_active_system(e_id=receptor_id)
        self._on_search_changed()
        self._on_ensemble_toggled()
        self._describe_box()
        self._refresh_ligands()
        if self.results:
            self._fill_results()
        if self.run is not None and self.run.running:
            self._set_running(True)

    def _frame(self, label):
        frame = Gtk.Frame(label=" {} ".format(label))
        grid = Gtk.Grid(column_spacing=8, row_spacing=6, margin=8)
        frame.add(grid)
        return frame, grid

    def _spin(self, lo, hi, step, value, digits=0, tip=None):
        spin = Gtk.SpinButton.new_with_range(lo, hi, step)
        spin.set_digits(digits)
        spin.set_value(value)
        if tip:
            spin.set_tooltip_text(tip)
        return spin

    # ------------------------------------------------------------------ page 1
    def _build_input_page(self):
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=8)

        frame, grid = self._frame("Receptor")
        self.coordinates_combobox = CoordinatesComboBox()
        self.coordinates_combobox.connect("changed", self._on_object_changed)
        self.combobox_systems = SystemComboBox(self.main, coord_combobox=self.coordinates_combobox)
        self.combobox_systems.connect("changed", lambda *_: self._check_receptor())
        self.spin_frame = self._spin(0, 0, 1, 0, tip="The frame of the object used as the receptor.")
        grid.attach(Gtk.Label(label="System", xalign=0), 0, 0, 1, 1)
        grid.attach(self.combobox_systems, 1, 0, 1, 1)
        grid.attach(Gtk.Label(label="Object", xalign=0), 2, 0, 1, 1)
        grid.attach(self.coordinates_combobox, 3, 0, 1, 1)
        grid.attach(Gtk.Label(label="Frame", xalign=0), 4, 0, 1, 1)
        grid.attach(self.spin_frame, 5, 0, 1, 1)
        self.label_receptor = Gtk.Label(xalign=0)
        self.label_receptor.set_line_wrap(True)
        grid.attach(self.label_receptor, 0, 1, 6, 1)

        leave = Gtk.Box(spacing=10)
        leave.pack_start(Gtk.Label(label="Leave out:"), False, False, 0)
        self.check_water = Gtk.CheckButton(label="water", active=True)
        self.check_ions = Gtk.CheckButton(label="ions", active=False)
        self.check_ions.set_tooltip_text("One-atom residues outside the protein (Na+, Cl-; also metal ions of the site).")
        self.check_other = Gtk.CheckButton(label="other residues", active=False)
        self.check_other.set_tooltip_text("Residues that are neither protein nor water, e.g. a ligand already in the pocket. "
                                          "Ligands added from this system are always left out.")
        for w in (self.check_water, self.check_ions, self.check_other):
            leave.pack_start(w, False, False, 0)
        grid.attach(leave, 0, 2, 6, 1)

        ensemble = Gtk.Box(spacing=8)
        self.check_ensemble = Gtk.CheckButton(label="Several frames (rigid ensemble):")
        self.check_ensemble.set_tooltip_text("Each frame of the object (e.g. an MD trajectory) is docked as a rigid "
                                             "receptor; every pose remembers its frame.")
        self.check_ensemble.connect("toggled", lambda *_: self._on_ensemble_toggled())
        self.spin_first = self._spin(0, 0, 1, 0, tip="First frame.")
        self.spin_last = self._spin(0, 0, 1, 0, tip="Last frame.")
        self.spin_stride = self._spin(1, 100000, 1, 10, tip="Every n-th frame.")
        ensemble.pack_start(self.check_ensemble, False, False, 0)
        for text, w in (("first", self.spin_first), ("last", self.spin_last), ("stride", self.spin_stride)):
            ensemble.pack_start(Gtk.Label(label=text), False, False, 0)
            ensemble.pack_start(w, False, False, 0)
        self.label_frames = Gtk.Label(xalign=0)
        ensemble.pack_start(self.label_frames, False, False, 0)
        grid.attach(ensemble, 0, 3, 6, 1)
        page.pack_start(frame, False, False, 0)

        frame, grid = self._frame("Ligands")
        self.store_ligands = Gtk.ListStore(str, int, int, str, int, str)
        self.view_ligands = Gtk.TreeView(model=self.store_ligands)
        self.view_ligands.get_selection().set_mode(Gtk.SelectionMode.MULTIPLE)
        for title, index in (("Name", 0), ("Atoms", 1), ("Heavy", 2), ("Charge", 3), ("Rotatable", 4), ("Source", 5)):
            cell = Gtk.CellRendererText(xalign=1.0 if index in (1, 2, 3, 4) else 0.0)
            if index == 5:
                cell.set_property("ellipsize", 1)
            column = Gtk.TreeViewColumn(title, cell, text=index)
            column.set_expand(index == 5)
            self.view_ligands.append_column(column)
        sw = Gtk.ScrolledWindow()
        sw.set_size_request(-1, 160)
        sw.set_hexpand(True)
        sw.set_vexpand(True)
        sw.add(self.view_ligands)
        grid.attach(sw, 0, 0, 1, 1)
        buttons = Gtk.Box(spacing=6)
        b = Gtk.Button(label="Add mol2 Files...")
        b.set_tooltip_text("Every molecule of each file is docked, with the partial charges of the file. "
                           "Hydrogens are needed (DYFF is all-atom).")
        b.connect("clicked", lambda *_: self._safe(self.add_mol2))
        buttons.pack_start(b, False, False, 0)
        b = Gtk.Button(label="Add Selection")
        b.set_tooltip_text("The atoms selected in the 3D view (one whole molecule with its hydrogens). "
                           "Its bond orders come from the system.")
        b.connect("clicked", lambda *_: self._safe(self.add_selection))
        buttons.pack_start(b, False, False, 0)
        buttons.pack_start(Gtk.Label(label="charges"), False, False, 0)
        self.combo_charges = Gtk.ComboBoxText()
        self.combo_charges.append("system", "of the system")
        self.combo_charges.append("cm5", "CM5 (xTB)")
        self.combo_charges.set_active_id("system")
        self.combo_charges.set_tooltip_text("Charges of a ligand taken from a system: those of its MM model (DYFF + residue "
                                            "library: CM5), or CM5 from GFN1-xTB in implicit water for the ligand alone "
                                            "(total = sum of the formal charges).")
        buttons.pack_start(self.combo_charges, False, False, 0)
        b = Gtk.Button(label="Remove")
        b.connect("clicked", lambda *_: self._safe(self.remove_ligands))
        buttons.pack_end(b, False, False, 0)
        b = Gtk.Button(label="Clear")
        b.connect("clicked", lambda *_: self._safe(self.clear_ligands))
        buttons.pack_end(b, False, False, 0)
        grid.attach(buttons, 0, 1, 1, 1)
        page.pack_start(frame, True, True, 0)
        return page

    # ------------------------------------------------------------------ page 2
    def _build_site_page(self):
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=8)

        frame, grid = self._frame("Pockets of the receptor")
        top = Gtk.Box(spacing=6)
        self.btn_pockets = Gtk.Button(label="Find Pockets")
        self.btn_pockets.set_tooltip_text("Cavities of the receptor as it is docked into (the frame and the atoms left out "
                                          "of the Receptor and Ligands tab), with the method and default parameters of "
                                          "Analysis > Cavities and Pockets. Choosing pockets in the table sets the box.")
        self.btn_pockets.connect("clicked", lambda *_: self._safe(self.find_pockets))
        top.pack_start(self.btn_pockets, False, False, 0)
        top.pack_start(Gtk.Label(label="margin (Å)"), False, False, 0)
        from util import dyffdock_session as DS
        self.spin_pocket_margin = self._spin(0, 20, 0.5, DS.POCKET_MARGIN, 1,
                                             "Added on every side of the pocket points (Å). The points stop short of the "
                                             "mouth, so a ligand that reaches out of the pocket needs more. Each edge is "
                                             "at least the span of the largest ligand + 2 Å.")
        self.spin_pocket_margin.connect("value-changed", lambda *_: self._safe(self._on_pockets_selected))
        top.pack_start(self.spin_pocket_margin, False, False, 0)
        self.check_show_pockets = Gtk.CheckButton(label="show the chosen pockets", active=True)
        self.check_show_pockets.connect("toggled", lambda *_: self._safe(self._show_pockets))
        top.pack_start(self.check_show_pockets, False, False, 0)
        self.label_pockets = Gtk.Label(xalign=0)
        self.label_pockets.set_ellipsize(3)
        top.pack_start(self.label_pockets, True, True, 0)
        grid.attach(top, 0, 0, 1, 1)
        # . id, volume, depth, buried, ligand overlap, n residues, residues, colour
        self.store_pockets = Gtk.ListStore(int, float, str, str, str, int, str, str)
        self.view_pockets = Gtk.TreeView(model=self.store_pockets)
        self.view_pockets.get_selection().set_mode(Gtk.SelectionMode.MULTIPLE)
        columns = (("#", 0), ("Volume (Å³)", 1), ("Depth (Å)", 2), ("Buried", 3), ("Ligand", 4), ("Residues", 5),
                   ("Lining residues", 6))
        for title, index in columns:
            cell = Gtk.CellRendererText(xalign=0.0 if index == 6 else 1.0)
            if index == 0:
                column = Gtk.TreeViewColumn(title, cell, text=0, background=7)
            elif index == 1:
                column = Gtk.TreeViewColumn(title, cell)
                column.set_cell_data_func(cell, lambda c, cell, m, it, _: cell.set_property("text", "{:.0f}".format(m[it][1])))
            else:
                column = Gtk.TreeViewColumn(title, cell, text=index)
            if index == 6:
                cell.set_property("ellipsize", 3)
                column.set_expand(True)
            if index == 4:
                column.get_button().set_tooltip_text("Heavy atoms of the ligands in the list (input coordinates) "
                                                     "within 1.5 Å of the pocket: a ligand taken from the structure "
                                                     "shows its own pocket.")
            self.view_pockets.append_column(column)
        self.view_pockets.set_tooltip_text("Largest first. Choose one pocket, or several (Ctrl/Shift) for a box around "
                                           "all of them; double-click centers the view on it.")
        self.view_pockets.get_selection().connect("changed", lambda *_: self._safe(self._on_pockets_selected))
        self.view_pockets.connect("row-activated", lambda *_: self._safe(self._center_pocket))
        sw = Gtk.ScrolledWindow()
        sw.set_size_request(-1, 170)
        sw.set_hexpand(True)
        sw.set_vexpand(True)
        sw.add(self.view_pockets)
        grid.attach(sw, 0, 1, 1, 1)
        page.pack_start(frame, True, True, 0)

        frame, grid = self._frame("Box (Å)")
        self.spin_center = [self._spin(-9999, 9999, 0.5, 0.0, 3) for _ in range(3)]
        self.spin_size = [self._spin(4, 200, 1.0, 22.0, 2) for _ in range(3)]
        grid.attach(Gtk.Label(label="Center", xalign=0), 0, 0, 1, 1)
        grid.attach(Gtk.Label(label="Size", xalign=0), 0, 1, 1, 1)
        for k, axis in enumerate("xyz"):
            grid.attach(Gtk.Label(label=axis), 1 + 2 * k, 0, 1, 1)
            grid.attach(self.spin_center[k], 2 + 2 * k, 0, 1, 1)
            grid.attach(Gtk.Label(label=axis), 1 + 2 * k, 1, 1, 1)
            grid.attach(self.spin_size[k], 2 + 2 * k, 1, 1, 1)
        actions = Gtk.Box(spacing=6)
        b = Gtk.Button(label="Around Ligand")
        b.set_tooltip_text("Around the ligand selected in the list (its input coordinates), padding on every side.")
        b.connect("clicked", lambda *_: self._safe(self.box_around_ligand))
        actions.pack_start(b, False, False, 0)
        b = Gtk.Button(label="From Selection")
        b.set_tooltip_text("Around the atoms selected in the 3D view (e.g. the pocket residues), padding on every side.")
        b.connect("clicked", lambda *_: self._safe(self.box_from_selection))
        actions.pack_start(b, False, False, 0)
        actions.pack_start(Gtk.Label(label="padding"), False, False, 0)
        self.spin_padding = self._spin(0, 30, 0.5, 6.0, 1, "Added on every side of the atoms (Å); the box is at least 16 Å.")
        actions.pack_start(self.spin_padding, False, False, 0)
        b = Gtk.Button(label="Show Box")
        b.connect("clicked", lambda *_: self._safe(self.show_box))
        actions.pack_start(b, False, False, 0)
        b = Gtk.Button(label="Hide Box")
        b.connect("clicked", lambda *_: self._safe(self.hide_box))
        actions.pack_start(b, False, False, 0)
        grid.attach(actions, 0, 2, 7, 1)
        self.label_box = Gtk.Label(xalign=0)
        self.label_box.set_line_wrap(True)
        grid.attach(self.label_box, 0, 3, 7, 1)
        for spin in self.spin_center + self.spin_size:
            spin.connect("value-changed", lambda *_: self._describe_box())
        page.pack_start(frame, False, False, 0)
        return page

    # ------------------------------------------------------------------ page 3
    def _build_settings_page(self):
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=8)

        frame, grid = self._frame("Settings")
        self.combo_search = Gtk.ComboBoxText()
        for name, text in self.dd.search_algorithms().items():
            self.combo_search.append(name, name)
        self.combo_search.set_active_id("anchor_grow")
        self.combo_search.connect("changed", lambda *_: self._on_search_changed())
        self.label_search = Gtk.Label(xalign=0)
        self.label_search.set_line_wrap(True)
        self.combo_scoring = Gtk.ComboBoxText()
        for name, text in self.dd.scoring_functions().items():
            self.combo_scoring.append(name, name)
            self.combo_scoring.set_tooltip_text(text)
        self.combo_scoring.set_active_id("dyff")
        self.combo_dielectric = Gtk.ComboBoxText()
        for key, text in (("distance", "4r (distance)"), ("sigmoid", "sigmoid"), ("constant", "constant")):
            self.combo_dielectric.append(key, text)
        self.combo_dielectric.set_active_id("distance")
        self.combo_dielectric.connect("changed", lambda *_: self.spin_eps.set_sensitive(
            self.combo_dielectric.get_active_id() != "sigmoid"))
        self.spin_eps = self._spin(1, 80, 1, 4, 1, "4r: ε = value × r; constant: ε = value.")
        self.label_runs = Gtk.Label(label="Runs", xalign=0)
        self.spin_runs = self._spin(1, 1000, 1, 3)
        self.spin_poses = self._spin(1, 100, 1, 9, tip="Distinct poses kept per ligand (2 Å apart).")
        self.spin_procs = self._spin(1, os.cpu_count() or 1, 1, os.cpu_count() or 1, tip="Processes on this computer.")
        self.check_seed = Gtk.CheckButton(label="Seed")
        self.spin_seed = self._spin(0, 2 ** 31 - 1, 1, 1)
        self.check_seed.connect("toggled", lambda *_: self.spin_seed.set_sensitive(self.check_seed.get_active()))
        self.spin_seed.set_sensitive(False)
        self.check_refine = Gtk.CheckButton(label="Refine (full DYFF, Cartesian)", active=True)
        self.check_refine.set_tooltip_text("The best poses are minimized with every ligand atom free (DYFF bonded terms "
                                           "of pDynamo + exact receptor sums); score = interaction + strain.")
        self.check_amides = Gtk.CheckButton(label="Rotate amide bonds", active=False)
        rows = (("Search", self.combo_search), ("Scoring", self.combo_scoring), ("Dielectric", self.combo_dielectric),
                ("ε", self.spin_eps), (self.label_runs, self.spin_runs), ("Poses", self.spin_poses),
                ("Processes", self.spin_procs))
        for k, (text, w) in enumerate(rows):
            label = text if isinstance(text, Gtk.Label) else Gtk.Label(label=text, xalign=0)
            grid.attach(label, 2 * (k % 4), k // 4, 1, 1)
            grid.attach(w, 2 * (k % 4) + 1, k // 4, 1, 1)
        grid.attach(self.check_seed, 6, 1, 1, 1)
        grid.attach(self.spin_seed, 7, 1, 1, 1)
        grid.attach(self.check_refine, 0, 2, 4, 1)
        grid.attach(self.check_amides, 4, 2, 4, 1)
        grid.attach(self.label_search, 0, 3, 8, 1)
        self.expander_advanced = Gtk.Expander(label="Advanced (options of the search algorithm)")
        self.grid_advanced = Gtk.Grid(column_spacing=8, row_spacing=4, margin=6)
        self.expander_advanced.add(self.grid_advanced)
        grid.attach(self.expander_advanced, 0, 4, 8, 1)
        page.pack_start(frame, False, False, 0)

        frame, grid = self._frame("Output")
        from gui.widgets.custom_widgets import FolderChooserButton
        self._folder_chosen = False
        self.folder_chooser = FolderChooserButton(self.main, "folder", os.environ.get("HOME"), parent=self.window,
                                                  on_folder_selected=lambda *_: setattr(self, "_folder_chosen", True))
        self.entry_name = Gtk.Entry(text="dyffdock")
        self.entry_name.set_tooltip_text("Run folder: <folder>/<name>_<n> (a new number each run).")
        grid.attach(Gtk.Label(label="Folder", xalign=0), 0, 0, 1, 1)
        grid.attach(self.folder_chooser.btn, 1, 0, 1, 1)
        grid.attach(Gtk.Label(label="Name", xalign=0), 2, 0, 1, 1)
        grid.attach(self.entry_name, 3, 0, 1, 1)
        self.combo_run_on = Gtk.ComboBoxText()
        self.combo_run_on.append("", "this computer")
        try:
            from remote import profiles as remote_profiles
            for name in remote_profiles.load_all():
                self.combo_run_on.append(name, name)
        except Exception as error:
            print("DYFFDock: remote machines not read:", error)
        target = getattr(self.p_session, "remote_target", None) or ""
        if not self.combo_run_on.set_active_id(target):
            self.combo_run_on.set_active_id("")
        if target:
            GLib.idle_add(lambda: self._on_run_on_changed() and False)
        self.combo_run_on.set_tooltip_text("Where dyffdock runs. A remote machine (Simulate > Remote Machines) gets the "
                                           "run folder and Processes CPUs; the results come back into the run folder "
                                           "and are shown here when they arrive (Process Manager follows the job).")
        self.combo_run_on.connect("changed", lambda *_: self._on_run_on_changed())
        grid.attach(Gtk.Label(label="Run on", xalign=0), 4, 0, 1, 1)
        grid.attach(self.combo_run_on, 5, 0, 1, 1)
        page.pack_start(frame, False, False, 0)
        return page

    # ------------------------------------------------------------------ page 4
    COLUMNS = (("Ligand", "ligand", None), ("Rank", "rank", "{:d}"), ("Score (kJ/mol)", "score", "{:.1f}"),
               ("kcal/mol", "kcal", "{:.1f}"), ("Inter", "inter", "{:.1f}"), ("LJ", "lj", "{:.1f}"),
               ("Elec", "elec", "{:.1f}"), ("Strain", "strain", "{:.1f}"), ("Frame", "frame", "{:d}"),
               ("RMSD input (Å)", "rmsd_input", "{:.2f}"), ("Contacts", "contacts", None))

    def _build_results_page(self):
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin=6)
        self.label_results = Gtk.Label(xalign=0)
        self.label_results.set_line_wrap(True)
        page.pack_start(self.label_results, False, False, 0)
        # . the row index into self.rows
        self.store_results = Gtk.ListStore(int, str, int, float, float, float, float, float, float, int, float, str)
        self.view_results = Gtk.TreeView(model=self.store_results)
        for k, (title, key, fmt) in enumerate(self.COLUMNS):
            cell = Gtk.CellRendererText(xalign=0.0 if fmt is None else 1.0)
            column = Gtk.TreeViewColumn(title, cell)
            if fmt is None:
                column.add_attribute(cell, "text", k + 1)
            else:
                column.set_cell_data_func(cell, self._format_cell, (k + 1, fmt))
            column.set_sort_column_id(k + 1)
            column.set_expand(key == "contacts")
            self.view_results.append_column(column)
        self.view_results.get_selection().connect("changed", lambda *_: self._safe(self._on_result_selected))
        self.view_results.set_tooltip_text("Show Poses first: then selecting a row shows that pose (and its receptor frame).")
        sw = Gtk.ScrolledWindow()
        sw.add(self.view_results)
        page.pack_start(sw, True, True, 0)
        actions = Gtk.Box(spacing=6)
        for text, tip, callback in (
                ("Show Poses", "Each ligand as a new system with one frame per pose (best first).", self.show_poses),
                ("Import Complex", "Receptor + the selected pose as a new system with the DYFF model (ready to "
                                   "optimize, run MD or set up QC/MM).", self.import_complex),
                ("Load Results...", "A run folder of an earlier docking (from this window or from the command line).",
                 self.load_results_dialog),
                ("Open Folder", "The run folder in the file manager.", self.open_folder)):
            b = Gtk.Button(label=text)
            b.set_tooltip_text(tip)
            b.connect("clicked", lambda _b, c=callback: self._safe(c))
            actions.pack_start(b, False, False, 0)
        page.pack_start(actions, False, False, 0)
        return page

    def _format_cell(self, _column, cell, model, it, data):
        index, fmt = data
        value = model[it][index]
        if isinstance(value, float) and np.isnan(value):
            cell.set_property("text", "")
        else:
            cell.set_property("text", fmt.format(value))

    # ------------------------------------------------------------------ page 5 (de novo growth)
    GROWTH_COLUMNS = (("#", "rank", "{:d}"), ("Name", "name", None), ("Score (kJ/mol)", "score", "{:.1f}"),
                      ("Atoms", "atoms", "{:d}"), ("Heavy", "heavy", "{:d}"), ("Charge", "charge", "{:+.2f}"))

    def _build_growth_page(self):
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=8)

        frame, grid = self._frame("Seed fragment")
        self.label_seed = Gtk.Label(xalign=0, label="No seed yet: pick one below.")
        self.label_seed.set_line_wrap(True)
        grid.attach(self.label_seed, 0, 0, 4, 1)
        buttons = Gtk.Box(spacing=6)
        b = Gtk.Button(label="From Selection")
        b.set_tooltip_text("The atoms selected in the 3D view become the seed to grow from (left out of the "
                           "receptor); charges of the system.")
        b.connect("clicked", lambda *_: self._safe(self.set_growth_seed_from_selection))
        buttons.pack_start(b, False, False, 0)
        b = Gtk.Button(label="From mol2 File...")
        b.set_tooltip_text("A small, already-complete molecule (its own charges) as the seed.")
        b.connect("clicked", lambda *_: self._safe(self.set_growth_seed_from_mol2))
        buttons.pack_start(b, False, False, 0)
        b = Gtk.Button(label="Box Around Seed")
        b.connect("clicked", lambda *_: self._safe(self.box_around_seed))
        buttons.pack_end(b, False, False, 0)
        grid.attach(buttons, 0, 1, 4, 1)
        page.pack_start(frame, False, False, 0)

        frame, grid = self._frame("Growth parameters")
        self.spin_grow_steps = self._spin(1, 10, 1, 4, tip="Fragments added per branch, at most.")
        self.spin_grow_beam = self._spin(1, 30, 1, 6, tip="Candidates kept between steps.")
        self.spin_grow_sites = self._spin(1, 10, 1, 3, tip="Open valences tried per candidate per step, at most.")
        self.spin_grow_heavy = self._spin(5, 200, 1, 40, tip="Heavy-atom budget of a grown ligand (seed included).")
        self.spin_grow_keep = self._spin(1, 30, 1, 6, tip="Distinct final candidates kept, best first.")
        for col, (label, widget) in enumerate((
                ("Max fragments", self.spin_grow_steps), ("Beam", self.spin_grow_beam),
                ("Sites/step", self.spin_grow_sites), ("Max heavy atoms", self.spin_grow_heavy),
                ("Keep", self.spin_grow_keep))):
            grid.attach(Gtk.Label(label=label, xalign=0), col, 0, 1, 1)
            grid.attach(widget, col, 1, 1, 1)
        expander = Gtk.Expander(label="Advanced")
        adv_grid = Gtk.Grid(column_spacing=8, row_spacing=6, margin=8)
        self.spin_grow_seed_samples = self._spin(10, 2000, 10, 200, tip="Random poses tried to place the seed.")
        self.spin_grow_seed_beam = self._spin(1, 30, 1, 10, tip="Diverse relaxed seed poses kept.")
        self.spin_grow_step_steps = self._spin(5, 500, 5, 60, tip="BFGS steps of each growth-step relaxation.")
        self.spin_grow_final_steps = self._spin(5, 1000, 5, 200, tip="BFGS steps of the final, full relaxation.")
        self.spin_grow_polish = self._spin(0, 20, 1, 3, tip="Best final candidates given a short Monte Carlo polish.")
        for col, (label, widget) in enumerate((
                ("Seed samples", self.spin_grow_seed_samples), ("Seed beam", self.spin_grow_seed_beam),
                ("Step BFGS steps", self.spin_grow_step_steps), ("Final BFGS steps", self.spin_grow_final_steps),
                ("Polish (best N)", self.spin_grow_polish))):
            adv_grid.attach(Gtk.Label(label=label, xalign=0), col, 0, 1, 1)
            adv_grid.attach(widget, col, 1, 1, 1)
        expander.add(adv_grid)
        grid.attach(expander, 0, 2, 5, 1)
        page.pack_start(frame, False, False, 0)

        run = Gtk.Box(spacing=8)
        self.btn_run_growth = Gtk.Button(label="Run Growth")
        self.btn_run_growth.connect("clicked", lambda *_: self._safe(self.start_growth))
        self.btn_stop_growth = Gtk.Button(label="Stop")
        self.btn_stop_growth.set_sensitive(False)
        self.btn_stop_growth.connect("clicked", lambda *_: self._safe(self.stop_growth))
        self.label_growth_status = Gtk.Label(xalign=0)
        self.label_growth_status.set_ellipsize(3)
        run.pack_start(self.btn_run_growth, False, False, 0)
        run.pack_start(self.btn_stop_growth, False, False, 0)
        run.pack_start(self.label_growth_status, True, True, 0)
        page.pack_start(run, False, False, 0)

        frame, grid = self._frame("Candidates")
        self.store_growth = Gtk.ListStore(int, str, float, int, int, float)
        self.view_growth = Gtk.TreeView(model=self.store_growth)
        for k, (title, key, fmt) in enumerate(self.GROWTH_COLUMNS):
            cell = Gtk.CellRendererText(xalign=0.0 if fmt is None else 1.0)
            column = Gtk.TreeViewColumn(title, cell)
            if fmt is None:
                column.add_attribute(cell, "text", k)
            else:
                column.set_cell_data_func(cell, self._format_cell, (k, fmt))
            column.set_sort_column_id(k)
            self.view_growth.append_column(column)
        sw = Gtk.ScrolledWindow()
        sw.set_size_request(-1, 160)
        sw.set_hexpand(True)
        sw.set_vexpand(True)
        sw.add(self.view_growth)
        grid.attach(sw, 0, 0, 1, 1)
        actions = Gtk.Box(spacing=6)
        b = Gtk.Button(label="Import Selected as New System")
        b.set_tooltip_text("The selected candidate, in its grown and relaxed pose, as a new DYFF system.")
        b.connect("clicked", lambda *_: self._safe(self.import_growth_candidate))
        actions.pack_start(b, False, False, 0)
        grid.attach(actions, 0, 1, 1, 1)
        page.pack_start(frame, True, True, 0)
        return page

    # ------------------------------------------------------------------ receptor
    def _vobject(self, quiet=False):
        try:
            return self.vm_session.vm_objects_dic[self.coordinates_combobox.get_vobject_id()]
        except Exception:
            if quiet:
                return None
            raise ValueError("Choose the receptor system and object.")

    def _system(self):
        system_id = self.combobox_systems.get_system_id()
        if system_id is None or self.p_session.psystem.get(system_id) is None:
            raise ValueError("Choose the receptor system.")
        return self.p_session.psystem[system_id]

    def _on_object_changed(self, *_):
        vobject = self._vobject(quiet=True)
        n = len(vobject.frames) if vobject is not None else 1
        for spin in (self.spin_frame, self.spin_first, self.spin_last):
            spin.set_range(0, max(0, n - 1))
        try:
            self.spin_frame.set_value(min(int(self.vm_session.get_frame() or 0), n - 1))
        except Exception:
            self.spin_frame.set_value(0)
        self.spin_last.set_value(max(0, n - 1))
        self.check_ensemble.set_sensitive(n > 1)
        if n <= 1:
            self.check_ensemble.set_active(False)
        self._check_receptor()
        if self.pockets and vobject is not getattr(self, "_pocket_vobject", None):
            self._clear_pockets()

    def _clear_pockets(self):
        """ The pockets of another receptor object: gone from the table and the view. """
        from gui.windows.analysis import cavities_window as CW
        CW.hide_cavity_object(self.main, self.pocket_object)
        self.pocket_object = None
        self.pockets = []
        self.store_pockets.clear()
        self.label_pockets.set_text("")

    def _default_receptor_id(self):
        """ The active system when it has the DYFF model, else the first system that has
            it (never the docking box: Show Box adds it as a system and makes it active). """
        systems = {k: s for k, s in self.p_session.psystem.items()
                   if s is not None and getattr(s, "e_tag", None) != "docking_box"}
        dyff = [k for k, s in systems.items()
                if type(getattr(s, "mmModel", None)).__name__.startswith("MMModelDYFF")]
        active = self.p_session.active_id
        if active in dyff:
            return active
        if dyff:
            return dyff[0]
        return active if active in systems else next(iter(systems), None)

    def _check_receptor(self):
        try:
            system = self._system()
        except ValueError:
            self.label_receptor.set_text("")
            return
        folder = getattr(system, "e_working_folder", None)
        if folder and os.path.isdir(folder) and hasattr(self, "folder_chooser") and not self._folder_chosen:
            self.folder_chooser.set_folder(folder)
        model = getattr(system, "mmModel", None)
        name = type(model).__name__ if model is not None else None
        if name is None:
            text = "No MM model: prepare the system with DYFF (System > Force Field > DYFF + residue library)."
        elif not name.startswith("MMModelDYFF"):
            text = "Force field {}: dyffdock needs the DYFF model (System > Force Field > DYFF).".format(
                getattr(model, "forceField", name))
        else:
            q = [system.mmState.charges[i] for i in range(len(system.atoms))]
            text = "DYFF, {} atoms, total charge {:+.2f}".format(len(system.atoms), sum(q))
            if not any(q):
                text += ". No partial charges: use DYFF + residue library for CM5 charges (electrostatics are zero)."
        self.label_receptor.set_text(text)

    def _on_ensemble_toggled(self):
        active = self.check_ensemble.get_active()
        for w in (self.spin_first, self.spin_last, self.spin_stride):
            w.set_sensitive(active)
        self.spin_frame.set_sensitive(not active)

    def _frames(self, vobject):
        if self.check_ensemble.get_active():
            first, last, stride = (int(w.get_value()) for w in (self.spin_first, self.spin_last, self.spin_stride))
            labels = list(range(first, last + 1, max(1, stride)))
        else:
            labels = [int(self.spin_frame.get_value())]
        frames = np.asarray(vobject.frames)
        if not labels:
            raise ValueError("No frames: check first, last and stride.")
        return [np.asarray(frames[f], dtype=float) for f in labels], labels

    # ------------------------------------------------------------------ ligands
    def _refresh_ligands(self):
        if self.window is None:
            return
        self.store_ligands.clear()
        for l in self.ligands:
            self.store_ligands.append([l["name"], l["atoms_count"], l["heavy_atoms"], "{:+.2f}".format(l["charge"]),
                                       l["rotatable"], "{} ({})".format(l["source"], l["note"]) if l["note"] else l["source"]])

    def add_mol2(self):
        dialog = Gtk.FileChooserDialog(title="Ligand mol2 files", parent=self.window, action=Gtk.FileChooserAction.OPEN)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK)
        dialog.set_select_multiple(True)
        flt = Gtk.FileFilter()
        flt.set_name("mol2 files")
        flt.add_pattern("*.mol2")
        dialog.add_filter(flt)
        paths = dialog.get_filenames() if dialog.run() == Gtk.ResponseType.OK else []
        dialog.destroy()
        from util import dyffdock_session as DS
        added, errors, warnings = 0, [], []
        for path in paths:
            try:
                for entry in DS.ligands_from_mol2(path):
                    self.ligands.append(entry)
                    added += 1
                    warnings += ["{}: {}".format(entry["name"], w) for w in entry["warnings"]]
            except Exception as error:
                traceback.print_exc()
                errors.append("{}: {}".format(os.path.basename(path), error))
        self._refresh_ligands()
        self.label_status.set_text("{} ligand(s) added, {} in the list.".format(added, len(self.ligands)))
        if errors or warnings:
            self._message("\n".join(errors + warnings))

    def _selection(self):
        """ ( vobject, [ atom indices ] ) of the 3D-view selection (one object). """
        selection = self.vm_session.selections[self.vm_session.current_selection]
        by_object = {}
        for atom in selection.selected_atoms:
            by_object.setdefault(atom.vm_object, []).append(atom.index - 1)
        if not by_object:
            raise ValueError("No atoms are selected in the 3D view.")
        if len(by_object) > 1:
            raise ValueError("The selection has atoms of {} objects: select atoms of one object.".format(len(by_object)))
        vobject, atoms = next(iter(by_object.items()))
        return vobject, sorted(set(atoms))

    def add_selection(self):
        vobject, atoms = self._selection()
        system = self.p_session.psystem.get(vobject.e_id)
        if system is None:
            raise ValueError("The selected object has no system.")
        frame = min(int(self.vm_session.get_frame() or 0), len(vobject.frames) - 1)
        coordinates = np.asarray(vobject.frames[frame], dtype=float)
        method = self.combo_charges.get_active_id()
        from util import dyffdock_session as DS
        if method == "cm5":
            self.label_status.set_text("CM5 charges (xTB) of the selection...")

            def work():
                try:
                    entry = DS.ligand_from_atoms(system, atoms, coordinates, charges="cm5")
                    GLib.idle_add(self._ligand_added, entry, None)
                except Exception as error:
                    traceback.print_exc()
                    GLib.idle_add(self._ligand_added, None, str(error))
            threading.Thread(target=work, daemon=True).start()
        else:
            self._ligand_added(DS.ligand_from_atoms(system, atoms, coordinates, charges="system"), None)

    def _ligand_added(self, entry, error):
        if error:
            self.label_status.set_text("")
            self._message(error)
            return False
        self.ligands.append(entry)
        self._refresh_ligands()
        self.label_status.set_text("Ligand {} added ({} atoms, charge {:+.2f}, {}).".format(
            entry["name"], entry["atoms_count"], entry["charge"], entry["note"]))
        if entry["warnings"]:
            self._message("\n".join(entry["warnings"]))
        return False

    def _selected_ligand_rows(self):
        model, paths = self.view_ligands.get_selection().get_selected_rows()
        return [p.get_indices()[0] for p in paths]

    def remove_ligands(self):
        rows = set(self._selected_ligand_rows())
        self.ligands = [l for k, l in enumerate(self.ligands) if k not in rows]
        self._refresh_ligands()

    def clear_ligands(self):
        self.ligands = []
        self._refresh_ligands()

    # ------------------------------------------------------------------ box
    def _set_box(self, box):
        for k in range(3):
            self.spin_center[k].set_value(float(box.center[k]))
            self.spin_size[k].set_value(float(box.size[k]))
        if self._box_object is not None:
            self.show_box()

    def _box(self):
        return self.dd.Box([s.get_value() for s in self.spin_center], [s.get_value() for s in self.spin_size])

    def box_around_ligand(self):
        rows = self._selected_ligand_rows() or ([0] if self.ligands else [])
        if not rows:
            raise ValueError("Add a ligand first (or use From Selection).")
        x = np.vstack([np.asarray(self.ligands[k]["coordinates"]) for k in rows])
        self._set_box(self.dd.Box.around(x, padding=self.spin_padding.get_value()))

    def box_from_selection(self):
        vobject, atoms = self._selection()
        frame = min(int(self.vm_session.get_frame() or 0), len(vobject.frames) - 1)
        x = np.asarray(vobject.frames[frame], dtype=float)[atoms]
        self._set_box(self.dd.Box.around(x, padding=self.spin_padding.get_value()))

    def show_box(self):
        from util import pdbqt_parser, vismol_pdbqt_builder
        box = self._box()
        spec = {"center_x": box.center[0], "center_y": box.center[1], "center_z": box.center[2],
                "size_x": box.size[0], "size_y": box.size[1], "size_z": box.size[2]}
        self._box_object = vismol_pdbqt_builder.create_or_update_docking_box(
            self.p_session, self.vm_session, pdbqt_parser, self._box_object, spec, "dyffdock_box")

    def hide_box(self):
        if self._box_object is not None:
            self.vm_session.hide_cell(self._box_object)

    LARGE_EDGE = 30.0   # . A: a larger box makes the grids and the search slow

    def _describe_box(self):
        size = [s.get_value() for s in self.spin_size]
        text = "Volume {:.0f} Å³, largest edge {:.1f} Å.".format(float(np.prod(size)), max(size))
        if max(size) > self.LARGE_EDGE:
            text += (" A box this large makes the grids and the search slower and the result less certain: "
                     "raise Runs per anchor, or choose a smaller part of the pocket (From Selection).")
        self.label_box.set_text(text)

    # ------------------------------------------------------------------ pockets
    def _receptor_keep(self, system, vobject):
        """ The receptor atoms: the "leave out" options and the ligands taken from it. """
        from util import dyffdock_session as DS
        exclude = set()
        for l in self.ligands:
            if l.get("e_id") == system.e_id and l.get("atoms"):
                exclude.update(l["atoms"])
        return DS.receptor_atoms(vobject, len(system.atoms), water=self.check_water.get_active(),
                                 ions=self.check_ions.get_active(), other=self.check_other.get_active(), exclude=exclude)

    def find_pockets(self):
        if self._pocket_thread is not None:
            return
        from util import dyffdock_session as DS
        system = self._system()
        vobject = self._vobject()
        frames, labels = self._frames(vobject)
        keep = self._receptor_keep(system, vobject)
        ligands = list(self.ligands)
        self.btn_pockets.set_sensitive(False)
        self.label_pockets.set_text("finding pockets in frame {}...".format(labels[0]))

        def work():
            try:
                pockets = DS.find_pockets(system, frames[0], keep, ligands=ligands, meshes=True)
                meshes = {p["id"]: (p.pop("mesh"), None) for p in pockets}
                GLib.idle_add(self._pockets_found, pockets, meshes, vobject, labels[0], len(keep), None)
            except Exception as error:
                traceback.print_exc()
                GLib.idle_add(self._pockets_found, None, None, vobject, labels[0], len(keep), str(error))

        self._pocket_thread = threading.Thread(target=work, daemon=True)
        self._pocket_thread.start()

    def _pockets_found(self, pockets, meshes, vobject, frame, n_atoms, error):
        self._pocket_thread = None
        self.btn_pockets.set_sensitive(True)
        if error:
            self.label_pockets.set_text("failed")
            self._message(error)
            return False
        from gui.windows.analysis import cavities_window as CW
        from util import cavities as CV
        CW.hide_cavity_object(self.main, self.pocket_object)
        self.pocket_object = None
        self.pockets = pockets
        self._pocket_vobject = vobject
        self.store_pockets.clear()
        for p in pockets:
            overlap = max(p["ligand_overlap"]) if p["ligand_overlap"] else 0.0
            self.store_pockets.append([p["id"], p["volume"], "-" if p["buried"] else "{:.1f}".format(p["depth_max"]),
                                       "yes" if p["buried"] else "no",
                                       "{:.0f} %".format(100 * overlap) if self.ligands else "",
                                       len(p["residues"]), " ".join(r.split(":", 1)[-1] for r in p["residues"]),
                                       CW._rgb_hex(CV.CAVITY_COLORS[(p["id"] - 1) % len(CV.CAVITY_COLORS)])])
        self.label_pockets.set_text("{} pockets in frame {} of {} ({} receptor atoms)".format(
            len(pockets), frame, vobject.name, n_atoms))
        if not pockets:
            self._message("No pockets found: set the box From Selection or Around Ligand.")
            return False
        self.pocket_object = CW.add_cavity_object(self.main, vobject, frame, meshes, "Pockets (frame {})".format(frame))
        # . the pocket of a ligand in the list (redocking), else the largest
        best = max(range(len(pockets)), key=lambda k: max(pockets[k]["ligand_overlap"] or [0.0]))
        if not max(pockets[best]["ligand_overlap"] or [0.0]):
            best = 0
        self.view_pockets.get_selection().unselect_all()
        self.view_pockets.get_selection().select_path(Gtk.TreePath(best))
        self.view_pockets.scroll_to_cell(Gtk.TreePath(best), None, False, 0, 0)
        return False

    def _chosen_pockets(self):
        model, paths = self.view_pockets.get_selection().get_selected_rows()
        ids = {model[p][0] for p in paths}
        return [p for p in self.pockets if p["id"] in ids]

    def _on_pockets_selected(self):
        """ The box around the chosen pockets + margin; drawn, with the pockets. """
        if not self.pockets:
            return
        chosen = self._chosen_pockets()
        self._show_pockets()
        if not chosen:
            return
        from util import dyffdock_session as DS
        self._set_box(DS.pocket_box(chosen, margin=self.spin_pocket_margin.get_value(), ligands=self.ligands))
        if self._box_object is None:
            self.show_box()
        self.label_status.set_text("Box around pocket{} {} ({:.0f} Å³) + {:.1f} Å.".format(
            "s" if len(chosen) > 1 else "", ", ".join(str(p["id"]) for p in chosen),
            sum(p["volume"] for p in chosen), self.spin_pocket_margin.get_value()))

    def _show_pockets(self):
        if self.pocket_object is None:
            return
        from gui.windows.analysis import cavities_window as CW
        shown = {p["id"] for p in self._chosen_pockets()} if self.check_show_pockets.get_active() else set()
        CW.show_cavities(self.main, self.pocket_object, shown, alpha=0.5)

    def _center_pocket(self):
        chosen = self._chosen_pockets()
        if chosen:
            centre = np.mean([p["centre"] for p in chosen], axis=0)
            self.vm_session.vm_glcore.center_on_coordinates(self._pocket_vobject, np.asarray(centre, dtype=np.float32))

    # ------------------------------------------------------------------ settings
    def _on_search_changed(self):
        name = self.combo_search.get_active_id() or "anchor_grow"
        cls = type(self.dd.get_search_algorithm(name))
        self.label_search.set_text(cls.description)
        defaults = dict(cls.defaults)
        self._runs_key = "runs_per_anchor" if "runs_per_anchor" in defaults else "runs" if "runs" in defaults else None
        if self._runs_key:
            self.label_runs.set_text("Runs per anchor" if self._runs_key == "runs_per_anchor" else "Runs")
            self.spin_runs.set_value(int(defaults[self._runs_key]))
            tip = ("Independent runs for each of the anchors (anchors × runs per anchor in all)."
                   if self._runs_key == "runs_per_anchor" else "Independent Monte Carlo runs per receptor frame.")
            self.spin_runs.set_tooltip_text(tip)
        self.spin_runs.set_sensitive(self._runs_key is not None)
        for child in self.grid_advanced.get_children():
            self.grid_advanced.remove(child)
        self._advanced = {}
        keys = [k for k in defaults if k != self._runs_key]
        for n, key in enumerate(keys):
            value = defaults[key]
            if isinstance(value, bool):
                w = Gtk.CheckButton(active=value)
            elif isinstance(value, int):
                w = self._spin(0, 10 ** 7, 1, value)
            elif isinstance(value, float):
                w = self._spin(-1e6, 1e6, 0.1, value, 3)
            else:
                w = Gtk.Entry(text=json.dumps(value))
                w.set_width_chars(10)
            w.set_tooltip_text("default {}".format(json.dumps(value)))
            self._advanced[key] = (w, value)
            self.grid_advanced.attach(Gtk.Label(label=key, xalign=0), 2 * (n % 4), n // 4, 1, 1)
            self.grid_advanced.attach(w, 2 * (n % 4) + 1, n // 4, 1, 1)
        self.grid_advanced.show_all()

    def _on_run_on_changed(self):
        """ Processes: the CPUs of this computer, or those of the remote machine's profile. """
        name = self.combo_run_on.get_active_id()
        cpus = os.cpu_count() or 1
        if name:
            try:
                from remote import profiles as remote_profiles
                cpus = int(remote_profiles.get(name).get("cpus") or 1)
            except Exception:
                pass
            self.spin_procs.set_range(1, 4096)
            self.spin_procs.set_tooltip_text("CPUs requested on {} (one node).".format(name))
        else:
            self.spin_procs.set_range(1, os.cpu_count() or 1)
            self.spin_procs.set_tooltip_text("Processes on this computer.")
        self.spin_procs.set_value(cpus)

    def _search_options(self):
        out = {}
        if self._runs_key:
            out[self._runs_key] = int(self.spin_runs.get_value())
        for key, (w, default) in self._advanced.items():
            if isinstance(w, Gtk.CheckButton):
                value = w.get_active()
            elif isinstance(w, Gtk.SpinButton):
                value = int(w.get_value()) if isinstance(default, int) else float(w.get_value())
            else:
                value = json.loads(w.get_text())
            if value != default:
                out[key] = value
        return out

    def _settings(self):
        dielectric = self.combo_dielectric.get_active_id()
        return {"search": self.combo_search.get_active_id(), "scoring": self.combo_scoring.get_active_id(),
                "dielectric": dielectric,
                "dielectric_constant": None if dielectric == "sigmoid" else self.spin_eps.get_value(),
                "poses": int(self.spin_poses.get_value()), "processes": int(self.spin_procs.get_value()),
                "seed": int(self.spin_seed.get_value()) if self.check_seed.get_active() else None,
                "refine": self.check_refine.get_active(), "rotate_amides": self.check_amides.get_active(),
                "search_options": self._search_options()}

    # ------------------------------------------------------------------ run
    def start(self):
        if self.run is not None and self.run.running:
            raise ValueError("A docking is running: Stop it first.")
        from util import dyffdock_session as DS
        if not self.ligands:
            raise ValueError("Add at least one ligand (Receptor and Ligands tab).")
        system = self._system()
        vobject = self._vobject()
        frames, labels = self._frames(vobject)
        keep = self._receptor_keep(system, vobject)
        box = self._box()
        settings = self._settings()
        base = self.folder_chooser.get_folder() or os.environ.get("HOME")
        folder = DS.new_run_folder(base, (self.entry_name.get_text().strip() or "dyffdock").replace(" ", "_"))
        info = {"vobject_index": vobject.index, "vobject_name": vobject.name}
        self._set_running(True)
        self._clear_log()
        self._log("Run folder: {}\nReceptor: {} atoms of {} ({} left out), {} frame(s)\n".format(
            folder, len(keep), system.label, len(system.atoms) - len(keep), len(frames)))
        self._progress_state = {"ligand": 0, "ligands": len(self.ligands)}
        ligands = list(self.ligands)

        remote = self.combo_run_on.get_active_id() or None
        if remote:
            info["remote"] = remote

        def work():
            try:
                DS.prepare_run(folder, system, frames, labels, keep, ligands, box, settings, info=info)
                if remote:
                    GLib.idle_add(self._send_remote, system, folder, settings, remote)
                else:
                    GLib.idle_add(self._launch, folder, settings)
            except Exception as error:
                traceback.print_exc()
                GLib.idle_add(self._finished, None, "Could not prepare the run: {}".format(error))
        threading.Thread(target=work, daemon=True).start()

    def _send_remote(self, system, folder, settings, remote):
        """ The run folder to a remote machine (pRemote.run_remote_docking); the results are
            loaded when the session has fetched them. """
        self.run_folder = folder
        self._set_running(False)
        try:
            job = self.p_session.run_remote_docking(system, folder, settings, remote, cpus=settings["processes"],
                                                    on_done=lambda record, f=folder: self._remote_finished(f, record))
        except Exception as error:
            traceback.print_exc()
            self._finished(None, "Could not send the run to {}: {}".format(remote, error))
            return False
        self.progress.set_fraction(0.0)
        self.progress.set_text("sent to {}".format(remote))
        self.label_status.set_text("Sent to {} as job {} ({} CPUs). The Process Manager follows it; the results come "
                                   "back to {} and are shown here.".format(remote, job["id"], job.get("cpus"), folder))
        self._log("Remote job {} on {}\n".format(job["id"], remote))
        return False

    def _remote_finished(self, folder, record):
        if self.window is None:
            return
        if record.get("state") != "finished":
            return
        self.progress.set_fraction(1.0)
        self.progress.set_text("finished on {}".format(record.get("remote")))
        self._safe(lambda: self.load_results(folder))
        self.notebook.set_current_page(self.PAGE_RESULTS)

    def _launch(self, folder, settings):
        from util import dyffdock_session as DS
        self.run_folder = folder
        self.run = DS.DockingRun(folder, settings,
                                 on_line=lambda line: GLib.idle_add(self._on_line, line),
                                 on_exit=lambda code: GLib.idle_add(self._finished, code, None))
        self.run.start()
        self.label_status.set_text("Docking... ({})".format(folder))
        return False

    def stop(self):
        if self.run is not None and self.run.running:
            self.run.stop()
            self.label_status.set_text("Stopping...")

    def _set_running(self, running):
        if self.window is None:
            return
        self.btn_run.set_sensitive(not running)
        self.btn_stop.set_sensitive(running)

    def _on_line(self, line):
        self._log(line + "\n")
        state = getattr(self, "_progress_state", {"ligand": 0, "ligands": 1})
        if line.startswith("Ligand "):
            state["ligand"] += 1
            state["name"] = line.split(":")[0][7:]
            self._set_progress(0.0, "{} ({}/{}): grids".format(state["name"], state["ligand"], state["ligands"]))
        m = re.match(r"\s+(search runs|refined poses) (\d+)/(\d+)", line)
        if m:
            done, total = int(m.group(2)), int(m.group(3))
            phase = 0.85 * done / total if m.group(1) == "search runs" else 0.85 + 0.15 * done / total
            self._set_progress(phase, "{} ({}/{}): {} {}/{}".format(state.get("name", ""), state["ligand"], state["ligands"],
                                                                    "search" if m.group(1) == "search runs" else "refinement",
                                                                    done, total))
        return False

    def _set_progress(self, phase, text):
        if self.window is None:
            return
        state = self._progress_state
        fraction = (max(0, state["ligand"] - 1) + phase) / max(1, state["ligands"])
        self.progress.set_fraction(min(1.0, fraction))
        self.progress.set_text(text)

    def _finished(self, code, error):
        self._set_running(False)
        if self.window is None:
            return False
        if error:
            self.label_status.set_text("Failed.")
            self.progress.set_text("")
            self._message(error)
            return False
        stopped = self.run is not None and self.run.stopped
        if stopped:
            self.label_status.set_text("Stopped.")
            self.progress.set_text("stopped")
            return False
        if code != 0 and not os.path.isfile(os.path.join(self.run_folder, "results", "summary.csv")):
            self.label_status.set_text("Failed (exit code {}): see the log.".format(code))
            self.progress.set_text("failed")
            tail = "\n".join(self.run.lines[-12:]) if self.run else ""
            self._message("dyffdock failed (exit code {}).\n\n{}".format(code, tail))
            return False
        self.progress.set_fraction(1.0)
        self.progress.set_text("finished")
        self.load_results(self.run_folder)
        self.notebook.set_current_page(self.PAGE_RESULTS)
        return False

    # ------------------------------------------------------------------ results
    def load_results(self, folder):
        from dyffdock import prepare as P
        from util import dyffdock_session as DS
        results, job = P.read_results(folder)
        if not results:
            raise ValueError("No results in {} (results/<ligand>/results.json).".format(folder))
        self.run_folder = DS.run_folder_of(os.path.dirname(results[0]["folder"])) or folder
        self.results, self.job = results, job or {}
        self.pose_objects = {}
        self._fill_results()

    def _fill_results(self):
        from util import dyffdock_session as DS
        self.rows = DS.pose_rows(self.results)
        self.store_results.clear()
        nan = float("nan")
        for k, r in enumerate(self.rows):
            if "error" in r:
                self.store_results.append([k, "{} (failed: {})".format(r["ligand"], r["error"][:60]), 0,
                                           nan, nan, nan, nan, nan, nan, 0, nan, ""])
                continue
            self.store_results.append([k, r["ligand"], r["rank"], r["score"], r["kcal"], r["inter"], r["lj"], r["elec"],
                                       nan if r["strain"] is None else r["strain"], self._frame_label(r["frame"]),
                                       nan if r["rmsd_input"] is None else r["rmsd_input"], r["contacts"]])
        ok = [r for r in self.results if r.get("status") == "ok" and r["poses"]]
        text = "Run {}: {} ligand(s)".format(os.path.basename(os.path.normpath(self.run_folder)), len(self.results))
        self.label_results.set_tooltip_text(self.run_folder)
        if ok:
            best = min(ok, key=lambda r: r["poses"][0]["score"])
            text += "; best {} {:.1f} kJ/mol ({:.1f} kcal/mol)".format(best["ligand"]["name"], best["poses"][0]["score"],
                                                                        best["poses"][0]["score"] / 4.184)
        failed = len(self.results) - len(ok)
        if failed:
            text += "; {} failed".format(failed)
        text += ". Frame = frame of the receptor object."
        self.label_results.set_text(text)
        self.label_status.set_text("{} pose(s) of {} ligand(s).".format(len(self.rows), len(self.results)))

    def _frame_label(self, frame):
        labels = (self.job or {}).get("frame_labels") or []
        return int(labels[frame]) if frame < len(labels) else int(frame)

    def _selected_row(self):
        model, it = self.view_results.get_selection().get_selected()
        if it is None:
            return None
        return self.rows[model[it][0]]

    def show_poses(self):
        from util import dyffdock_session as DS
        if not self.results:
            raise ValueError("No results: run a docking or load a run folder.")
        made = []
        for k, r in enumerate(self.results):
            if r.get("status") != "ok" or not r["poses"]:
                continue
            existing = self.pose_objects.get(k)
            if existing is not None and existing in self.vm_session.vm_objects_dic.values():
                continue
            system, frames = DS.pose_system(r)
            system = self.p_session.add_prepared_pdynamo_system(system, name=system.label, tag="DYFFDock",
                                                                working_folder=self.run_folder)
            vobject = self.main.get_active_vobject(system.e_id)
            vobject.frames = np.asarray(frames, dtype=np.float32)
            self.p_session._apply_QC_representation_to_vobject(vismol_object=vobject)
            self.pose_objects[k] = vobject
            made.append("{} ({} poses)".format(system.label, len(frames)))
        self.vm_session.vm_glcore.updated_coords = True
        self.vm_session.vm_widget.queue_draw()
        self.label_status.set_text("New systems: {}. Select a row to show its pose.".format(", ".join(made)) if made
                                   else "The poses are already shown.")

    def _on_result_selected(self):
        row = self._selected_row()
        if row is None or "error" in row:
            return
        vobject = self.pose_objects.get(row["ligand_index"])
        if vobject is not None and vobject in self.vm_session.vm_objects_dic.values():
            vobject.pin_frame(row["rank"] - 1)
        receptor = self.vm_session.vm_objects_dic.get((self.job or {}).get("vobject_index"))
        if receptor is not None and (self.job or {}).get("frames"):
            receptor.pin_frame(self._frame_label(row["frame"]))
        self.vm_session.vm_glcore.updated_coords = True
        self.vm_session.vm_widget.queue_draw()

    def import_complex(self):
        from util import dyffdock_session as DS
        row = self._selected_row()
        if row is None or "error" in row:
            raise ValueError("Select a pose in the table.")
        result = self.results[row["ligand_index"]]
        system, pose = DS.complex_from_pose(self.run_folder, result, row["rank"])
        system = self.p_session.add_prepared_pdynamo_system(system, name=system.label, tag="DYFFDock",
                                                            working_folder=self.run_folder)
        self.label_status.set_text("New system {}: {} atoms, receptor frame {}, score {:.1f} kJ/mol.".format(
            system.label, len(system.atoms), self._frame_label(pose["frame"]), pose["score"]))

    def load_results_dialog(self):
        dialog = Gtk.FileChooserDialog(title="DYFFDock run folder", parent=self.window,
                                       action=Gtk.FileChooserAction.SELECT_FOLDER)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK)
        if self.run_folder:
            dialog.set_current_folder(os.path.dirname(self.run_folder))
        folder = dialog.get_filename() if dialog.run() == Gtk.ResponseType.OK else None
        dialog.destroy()
        if folder:
            self.load_results(folder)
            self.notebook.set_current_page(self.PAGE_RESULTS)

    def open_folder(self):
        if not self.run_folder:
            raise ValueError("No run folder yet.")
        subprocess.Popen(["xdg-open", self.run_folder], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    # ------------------------------------------------------------------ de novo growth
    def set_growth_seed_from_selection(self):
        vobject, atoms = self._selection()
        system = self.p_session.psystem.get(vobject.e_id)
        if system is None:
            raise ValueError("The selected object has no system.")
        frame = min(int(self.vm_session.get_frame() or 0), len(vobject.frames) - 1)
        coordinates = np.asarray(vobject.frames[frame], dtype=float)
        from util import dyffdock_session as DS
        entry = DS.ligand_from_atoms(system, atoms, coordinates, charges="system")
        ligand = self.dd.Ligand.from_mol2_text(entry["mol2"], default_name=entry["name"])
        self._set_growth_seed(ligand, atoms)

    def set_growth_seed_from_mol2(self):
        dialog = Gtk.FileChooserDialog(title="Seed .mol2 file", parent=self.window, action=Gtk.FileChooserAction.OPEN)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK)
        flt = Gtk.FileFilter()
        flt.set_name("mol2 files")
        flt.add_pattern("*.mol2")
        dialog.add_filter(flt)
        path = dialog.get_filename() if dialog.run() == Gtk.ResponseType.OK else None
        dialog.destroy()
        if not path:
            return
        self._set_growth_seed(self.dd.Ligand.from_mol2(path), None)

    def _set_growth_seed(self, ligand, atoms):
        if ligand.warnings:
            raise ValueError("The seed: " + "; ".join(ligand.warnings))
        self.growth_seed = ligand
        self.growth_seed_atoms = atoms
        self.label_seed.set_text("{}: {} atoms, {} heavy, charge {:+.2f}.".format(
            ligand.name, ligand.n_atoms, len(ligand.heavy_atoms), ligand.total_charge))

    def box_around_seed(self):
        if self.growth_seed is None:
            raise ValueError("Set a seed fragment first.")
        self._set_box(self.dd.Box.around(self.growth_seed.coordinates, padding=self.spin_padding.get_value()))

    def _growth_options(self):
        return dict(max_steps=int(self.spin_grow_steps.get_value()), beam=int(self.spin_grow_beam.get_value()),
                   max_sites=int(self.spin_grow_sites.get_value()), max_heavy_atoms=int(self.spin_grow_heavy.get_value()),
                   keep=int(self.spin_grow_keep.get_value()), seed_samples=int(self.spin_grow_seed_samples.get_value()),
                   seed_beam=int(self.spin_grow_seed_beam.get_value()), step_local_steps=int(self.spin_grow_step_steps.get_value()),
                   final_local_steps=int(self.spin_grow_final_steps.get_value()), polish=int(self.spin_grow_polish.get_value()))

    def start_growth(self):
        if self.growth_thread is not None:
            raise ValueError("A growth is running: Stop it first.")
        if self.growth_seed is None:
            raise ValueError("Set a seed fragment first (From Selection or From mol2 File).")
        from util import dyffdock_session as DS
        from dyffdock import prepare as P
        system = self._system()
        vobject = self._vobject()
        frames, _labels = self._frames(vobject)
        keep = DS.receptor_atoms(vobject, len(system.atoms), water=self.check_water.get_active(),
                                 ions=self.check_ions.get_active(), other=self.check_other.get_active(),
                                 exclude=set(self.growth_seed_atoms or ()))
        box = self._box()
        receptor_system = P.receptor_system(system, keep, frames[0], label="{} receptor".format(system.label))
        receptor = self.dd.Receptor(receptor_system, label=system.label)
        library = self.dd.FragmentLibrary()
        scoring = self.dd.get_scoring_function("dyff")
        rng_seed = int(self.spin_seed.get_value()) if self.check_seed.get_active() else None
        options = self._growth_options()
        seed_ligand = self.growth_seed

        self.growth_stop_flag = False
        self.btn_run_growth.set_sensitive(False)
        self.btn_stop_growth.set_sensitive(True)
        self.label_growth_status.set_text("Growing... (seed: {} atoms, receptor: {} atoms)".format(
            seed_ligand.n_atoms, len(keep)))
        self._clear_log()

        def work():
            import numpy as np
            rng = np.random.default_rng(rng_seed)
            try:
                results = self.dd.grow(receptor, seed_ligand, box, library, scoring, rng, frame=0,
                                       log=lambda line: GLib.idle_add(self._log, line + "\n"),
                                       should_stop=lambda: self.growth_stop_flag, **options)
                GLib.idle_add(self._growth_finished, results, None)
            except Exception as error:
                traceback.print_exc()
                GLib.idle_add(self._growth_finished, None, str(error))
        self.growth_thread = threading.Thread(target=work, daemon=True)
        self.growth_thread.start()

    def stop_growth(self):
        if self.growth_thread is not None:
            self.growth_stop_flag = True
            self.label_growth_status.set_text("Stopping (after the current step)...")

    def _growth_finished(self, results, error):
        self.growth_thread = None
        if self.window is None:
            return False
        self.btn_run_growth.set_sensitive(True)
        self.btn_stop_growth.set_sensitive(False)
        if error:
            self.label_growth_status.set_text("Growth failed.")
            self._message(error)
            return False
        self.growth_results = results
        self.growth_objects = {}
        self.store_growth.clear()
        for rank, (e, ligand, _x) in enumerate(results, start=1):
            self.store_growth.append([rank, ligand.name, float(e), ligand.n_atoms, len(ligand.heavy_atoms),
                                      float(ligand.total_charge)])
        self.label_growth_status.set_text("{} candidate(s), best {:.1f} kJ/mol.".format(
            len(results), results[0][0]) if results else "No candidates survived.")
        return False

    def _selected_growth_row(self):
        model, it = self.view_growth.get_selection().get_selected()
        return model[it][0] - 1 if it is not None else None

    def import_growth_candidate(self):
        row = self._selected_growth_row()
        if row is None:
            raise ValueError("Select a candidate in the Candidates table.")
        e, ligand, x = self.growth_results[row]
        system = ligand.system
        c = system.coordinates3
        for i in range(len(x)):
            c[i, 0], c[i, 1], c[i, 2] = float(x[i, 0]), float(x[i, 1]), float(x[i, 2])
        label = "{}_grow{}".format(ligand.name, row + 1)
        system.label = label
        folder = self.folder_chooser.get_folder() if hasattr(self, "folder_chooser") else None
        new_system = self.p_session.add_prepared_pdynamo_system(system, name=label, tag="DYFFDock de novo",
                                                                 working_folder=folder)
        new_vobject = self.main.get_active_vobject(new_system.e_id)
        self.p_session._apply_QC_representation_to_vobject(vismol_object=new_vobject)
        self.growth_objects[row] = new_vobject
        self.label_growth_status.set_text("New system {} ({} atoms, score {:.1f} kJ/mol).".format(
            label, len(system.atoms), e))

    # ------------------------------------------------------------------ misc
    def _clear_log(self):
        self.textview_log.get_buffer().set_text("")

    def _log(self, text):
        if self.window is None:
            return
        buf = self.textview_log.get_buffer()
        buf.insert(buf.get_end_iter(), text)
        self.textview_log.scroll_to_iter(buf.get_end_iter(), 0.0, False, 0.0, 0.0)

    def update(self, *args, **kwargs):
        """ Called by the main window when systems or objects change. """
        if not self.Visible:
            return
        sid = self.combobox_systems.get_system_id()
        if sid is not None and sid in self.main.vobject_liststore_dict:
            self.coordinates_combobox.set_model(self.main.vobject_liststore_dict[sid])

    def _safe(self, callback):
        try:
            callback()
        except Exception as error:
            traceback.print_exc()
            self._message(str(error))

    def _message(self, text):
        from automation import events as automation_events
        if automation_events.active():
            automation_events.record("info", text, title="DYFFDock")
            return
        dialog = Gtk.MessageDialog(transient_for=self.window, modal=True, message_type=Gtk.MessageType.INFO,
                                   buttons=Gtk.ButtonsType.OK, text=text)
        dialog.run()
        dialog.destroy()

    def _on_destroy(self, *_):
        for vobject in list(self.pose_objects.values()):
            try:
                vobject.unpin_frame()
            except Exception:
                pass
        receptor = self.vm_session.vm_objects_dic.get((self.job or {}).get("vobject_index"))
        if receptor is not None:
            try:
                receptor.unpin_frame()
            except Exception:
                pass
        self.window = None
        self.Visible = False
