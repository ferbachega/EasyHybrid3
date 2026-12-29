#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: FENEB (free-energy nudged elastic band) window
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program; if not, write to the Free Software
#  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston,
#  MA 02110-1301, USA.
#
#  Maintainer:
#      Fernando Bachega <ferbachega@gmail.com> or <easyhybrid3@gmail.com>
#
#  Description:
#      GUI window for addOns.pyFENEB (Simulate > FENEB). Four ways to build
#      the initial band, modeled on Umbrella_Sampling's own "Input Setup"
#      frame (combobox_input_type / get_input_setup_box_info /
#      _write_object_frames in umbrella_sampling_window.py):
#        0 "From Coordinates"      -- one structure, manual dminimum/dincre/
#                                      nsteps range per reaction coordinate
#                                      (RC fields sensitive).
#        1 "From Trajectory"       -- an existing ".ptGeo" folder (a prior
#                                      scan/NEB run): one image per frame,
#                                      each coordinate's reference value
#                                      read off that frame's own geometry.
#        2 "From Multi-frame Object" -- a picked object with several frames;
#                                      resolved into mode 1 here (writes
#                                      frame<i>.pkl the same way
#                                      UmbrellaSamplingWindow._write_object_frames
#                                      does -- that folder shape IS a valid
#                                      pBabel SystemGeometryTrajectory, same
#                                      "frame<i>.pkl" naming, nothing FENEB-
#                                      specific needed there).
#        3 "Reactant / Product"    -- two structures; the backend
#                                      interpolates an initial path with
#                                      pSimulation.GrowingStringInitialPath,
#                                      the same routine Nudged_Elastic_Band
#                                      and Conjugate_Peak_Refinement use.
#      Reaction coordinate space (RCS), "Reaction Coordinates" tab: either
#      collective variables (RC1/RC2 boxes: distances, dihedrals, ...) or
#      the paper's literal RCS, the Cartesian x,y,z of a set of selected
#      atoms (rc_type "cartesian_tether", FENEBCoordinate.MultipleTether).
#      The collective-variable mode also offers Umbrella_Sampling's own
#      "advanced" (arbitrary weighted-distance list) box alongside the
#      "simple" (fixed-shape) one, toggled by checkbtn_advanced_mode -- the
#      backend (feneb.py) already accepts the advanced "RC" list shape.
#
import os

import gi

gi.require_version("Gtk", "3.0")
from gi.repository import Gdk, Gtk, GLib

from gui.widgets.custom_widgets import FolderChooserButton
from gui.widgets.custom_widgets import CoordinatesComboBox
from gui.widgets.custom_widgets import ReactionCoordinateBox
from gui.widgets.custom_widgets import AdvancedReactionCoordinateBox

from gui.windows.setup.windows_and_dialogs import ExportScriptDialog

HOME = os.environ.get('HOME')


# . Every field of this window is in one of three levels:
# .   Basic    -- set for every run (always visible);
# .   Advanced -- change when the situation asks for it (collapsed section);
# .   Expert   -- normally leave as the method sets it (collapsed section).
# . Tooltips say which, the default, and when (or whether) to change it.
_LEVEL_TEXT = {
    "basic"   : "<b>Basic</b> - set it for every run.",
    "advanced": "<b>Advanced</b> - the default works for most systems.",
    "expert"  : "<b>Expert</b> - normally leave it as the method sets it.",
}


def _tip(widget, level, what, default=None, when=None):
    """Tooltip in the window's common format: level, what, default, when to change."""
    text = _LEVEL_TEXT[level] + "\n" + what
    if default is not None:
        text += "\n<b>Default:</b> " + default
    if when is not None:
        text += "\n<b>When to change:</b> " + when
    widget.set_tooltip_markup(text)
    return widget


def _label(text, xalign=1.0):
    label = Gtk.Label(label=text)
    label.set_xalign(xalign)
    return label


def _note(text):
    label = Gtk.Label()
    label.set_markup('<span size="small" foreground="#666666">' + text + '</span>')
    label.set_line_wrap(True)
    label.set_max_width_chars(80)
    label.set_xalign(0.0)
    return label


def _section(level, title, note=None):
    """A collapsed section for Advanced or Expert settings: (expander, grid)."""
    expander = Gtk.Expander()
    expander.set_use_markup(True)
    expander._base_label = "<b>{}</b>  {}".format("Advanced" if level == "advanced" else "Expert", title)
    expander.set_label(expander._base_label)
    box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin_start=18, margin_top=4, margin_bottom=4)
    if note:
        box.pack_start(_note(note), False, False, 0)
    grid = Gtk.Grid(column_spacing=6, row_spacing=6)
    box.pack_start(grid, False, False, 0)
    expander.add(box)
    return expander, grid


def _detach(widget):
    parent = widget.get_parent()
    if parent is not None:
        parent.remove(widget)
    return widget


##====================================================================================
from util.window_parent import attach_to_main


class FENEBWindow(Gtk.Window):
    """ Class doc """

    def __init__(self, main=None):
        """ Class initialiser """
        self.main       = main
        self.home       = main.home
        self.p_session  = main.p_session
        self.vm_session = main.vm_session
        self.Visible    = False
        self.sym_tag    = "feneb"
        self.input_types = {
            0: 'From Coordinates',
            1: 'From Trajectory',
            2: 'From Multi-frame Object',
            3: 'Reactant / Product',
            4: 'Continue a previous run',
        }

        # . Advanced (weighted-distance) RC boxes -- same 6-column ListStore
        # . shape as UmbrellaSamplingWindow's own rc_liststore1/2.
        self.rc_liststore1 = Gtk.ListStore(str, str, str, str, str, str)
        self.rc_liststore2 = Gtk.ListStore(str, str, str, str, str, str)
        self.rc_liststore1.connect("row-inserted", self.on_row_inserted)
        self.rc_liststore1.connect("row-deleted", self.on_row_deleted)
        self.rc_liststore2.connect("row-inserted", self.on_row_inserted)
        self.rc_liststore2.connect("row-deleted", self.on_row_deleted)

    def open_window(self):
        """ Function doc """
        if self.Visible == False:
            self.builder = Gtk.Builder()
            self.builder.add_from_file(os.path.join(self.home, 'src/gui/windows/simulation/feneb_window.glade'))
            self.builder.connect_signals(self)

            self.window = self.builder.get_object('feneb_window')
            self.window.set_title('FENEB - Free-Energy Nudged Elastic Band')
            attach_to_main(self.window, self.main)
            self.window.connect("destroy", self.close_window)

            # . Input type combobox.
            self.input_type_combo = self.builder.get_object('combobox_input_type')
            self.input_type_store = Gtk.ListStore(str)
            for key in sorted(self.input_types):
                self.input_type_store.append([self.input_types[key]])
            renderer_text = Gtk.CellRendererText()
            self.input_type_combo.set_model(self.input_type_store)
            self.input_type_combo.pack_start(renderer_text, True)
            self.input_type_combo.add_attribute(renderer_text, "text", 0)
            self.input_type_combo.connect("changed", self.on_combobox_inputtype)

            # . Mode 0/2: single structure picker.
            self.box_coordinates = self.builder.get_object('box_coordinates')
            self.combobox_starting_coordinates = CoordinatesComboBox()
            self.box_coordinates.pack_start(self.combobox_starting_coordinates, True, True, 0)
            _single_label = self.builder.get_object('label_mode_single')
            _single_label.set_width_chars(24); _single_label.set_xalign(0.0)

            # . Mode 1: trajectory folder.
            self.folder_chooser_button_trajectory = FolderChooserButton(main=self.main, sel_type='folder', home=self.home)
            self.builder.get_object('folder_chooser_box_trajectory').pack_start(
                self.folder_chooser_button_trajectory.btn, True, True, 0)

            # . Mode 3: reactant/product.
            # . Reactant and product rows: labels of one width, comboboxes
            # . stretched over the rest of the row (as the intermediate one).
            self.combobox_reactant = CoordinatesComboBox()
            self.builder.get_object('box_coordinates_reactant').pack_start(self.combobox_reactant, True, True, 0)
            self.combobox_product = CoordinatesComboBox()
            self.builder.get_object('box_coordinates_product').pack_start(self.combobox_product, True, True, 0)
            for row in ('box_reactant_row', 'box_product_row', 'box_number_of_images'):
                label = self.builder.get_object(row).get_children()[0]
                label.set_width_chars(24)
                label.set_xalign(0.0)

            self._build_resume_widgets()
            self._starting_coordinates_model_update(init=True)

            # . Reaction coordinates 1 and 2: simple + advanced boxes, one
            # . vertical pair per RC (only one of each pair visible at a
            # . time -- see on_advanced_mode_toggled), same pattern as
            # . UmbrellaSamplingWindow.
            self.RC_box1     = ReactionCoordinateBox(main=self.main, mode=1)
            self.RC_box1_adv = AdvancedReactionCoordinateBox(main=self.main, liststore=self.rc_liststore1, mode=0)
            rc1_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
            rc1_box.pack_start(self.RC_box1, True, True, 0)
            rc1_box.pack_start(self.RC_box1_adv, True, True, 0)
            self.builder.get_object("rc1_aligment").add(rc1_box)

            self.RC_box2     = ReactionCoordinateBox(main=self.main, mode=1)
            self.RC_box2_adv = AdvancedReactionCoordinateBox(main=self.main, liststore=self.rc_liststore2, mode=0)
            rc2_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
            rc2_box.pack_start(self.RC_box2, True, True, 0)
            rc2_box.pack_start(self.RC_box2_adv, True, True, 0)
            self.builder.get_object("rc2_aligment").add(rc2_box)
            self.RC_box2.set_sensitive(False)
            self.RC_box2_adv.set_sensitive(False)

            self.builder.get_object('checkbox_reaction_coordinate2').connect(
                "clicked", self.on_checkbox_reaction_coordinate2)
            self.builder.get_object('checkbtn_advanced_mode').connect(
                "toggled", self.on_advanced_mode_toggled)
            self.build_advanced_treeviews()
            self._build_rcs_type_widgets()
            self._build_band_optimization_widgets()
            self._build_reactant_product_widgets()
            self._starting_coordinates_model_update()

            # . Number of processes: images in the same iteration are
            # . independent of each other (see FENEB_Optimize's own
            # . docstring), so more than one can be sampled in parallel --
            # . same range/defaults as Umbrella Sampling's own
            # . ncpus_spinbutton.
            self.ncpus_spinbutton = self.builder.get_object('feneb_ncpus_spinbutton')
            try:
                self._max_cpus = len(os.sched_getaffinity(0))
            except AttributeError:
                self._max_cpus = os.cpu_count() or 1
            self.ncpus_spinbutton.set_range(1, self._max_cpus)
            self.ncpus_spinbutton.set_increments(1, 10)
            self.ncpus_spinbutton.set_digits(0)
            self.ncpus_spinbutton.set_value(self._max_cpus)
            self._reorganize_sampling_tab()
            _tip(self.builder.get_object('entry_traj_name'), "basic", "Name of the job folder and of the result object.")

            # . Working folder.
            self.folder_chooser_button = FolderChooserButton(main=self.main, sel_type='folder', home=self.home)
            self.builder.get_object('folder_chooser_box').pack_start(self.folder_chooser_button.btn, True, True, 0)
            self.update_working_folder_chooser()

            self.builder.get_object('button_run').connect("clicked", self.run)
            self.builder.get_object('button_cancel').connect('clicked', self.close_window)
            self.builder.get_object('button_export').connect('clicked', self.on_btn_export)

            self.window.show_all()

            self.RC_box1.set_rc_mode(rc_mode=0)
            self.RC_box2.set_rc_mode(rc_mode=0)
            self.RC_box1_adv.set_rc_mode(rc_mode=0)
            self.RC_box2_adv.set_rc_mode(rc_mode=0)
            self.RC_box1.set_rc_type(0)
            self.RC_box2.set_rc_type(0)

            # . Simple mode by default (unlike Umbrella Sampling, which
            # . defaults to advanced for historical reasons -- FENEB has no
            # . such precedent, and simple is the easier starting point).
            self.builder.get_object('checkbtn_advanced_mode').set_active(False)
            self.on_advanced_mode_toggled(None)

            if self.p_session.psystem[self.p_session.active_id]:
                output_name = self.p_session.get_output_filename_from_system(self.sym_tag)
                self.builder.get_object('entry_traj_name').set_text(output_name)

            # . Defaults: Reactant / Product input and the Cartesian reaction coordinate space
            # . (paper's RCS). Input type first: the RCS handler then leaves it alone.
            self.input_type_combo.set_active(3)
            self.rcs_type_combo.set_active(1)
            self.optimizer_combo.set_active(0)
            self.band_scheme_combo.set_active(0)
            self.tangent_combo.set_active(0)
            self.interpolation_combo.set_active(1)     # . linear RCS interpolation, as the Cartesian RCS uses
            self._update_cartesian_info()
            self._watch_modified()

            # . GtkNotebook requests enough height for its TALLEST page by
            # . default (here, "Reaction Coordinates", with two full RC
            # . panels) regardless of which page is showing -- resize back
            # . down to a sane starting size once all setup above is done
            # . (anything that changes widget visibility/content can make
            # . GTK re-assert its natural size, so this must run last); the
            # . window stays resizable and GTK will still grow it again if
            # . truly needed.
            GLib.idle_add(lambda: self.window.resize(620, 480))

            self.Visible = True
        else:
            self.window.present()

    def close_window(self, button, data=None):
        """ Function doc """
        self.window.destroy()
        self.Visible = False

    def _starting_coordinates_model_update(self, init=False):
        """ Function doc """
        e_id = self.p_session.active_id
        if e_id in self.main.vobject_liststore_dict:
            model = self.main.vobject_liststore_dict[e_id]
            size = len(model)
            for combobox in (self.combobox_starting_coordinates, self.combobox_reactant, self.combobox_product,
                             getattr(self, "combobox_middle", None)):
                if combobox is None:
                    continue
                combobox.set_model(model)
                if size > 0:
                    combobox.set_active(size - 1)

    def update_working_folder_chooser(self, folder=None):
        """ Function doc """
        if folder:
            self.folder_chooser_button.set_folder(folder=folder)
            return
        try:
            folder = self.p_session.psystem[self.p_session.active_id].e_working_folder
            if folder:
                self.folder_chooser_button.set_folder(folder=folder)
            else:
                self.folder_chooser_button.set_folder(folder=self.home)
        except Exception:
            self.folder_chooser_button.set_folder(folder=self.home)

    def update(self, parameters=None):
        """ Called by MainWindow.uptade_interface_windows_and_dialogs() whenever
            the system or its working folder changes, like the other simulation
            windows. Without it that loop stops at this window. """
        if self.Visible:
            self.update_working_folder_chooser()

    def on_checkbox_reaction_coordinate2(self, button):
        """ Function doc """
        active = button.get_active()
        self.RC_box2.set_sensitive(active)
        self.RC_box2_adv.set_sensitive(active)

    def on_advanced_mode_toggled(self, widget) -> None:
        """Switches both RC boxes between "simple" (fixed-shape) and
        "advanced" (weighted distance list) mode. Ported from
        UmbrellaSamplingWindow.on_advanced_mode_toggled."""
        advanced = self.builder.get_object('checkbtn_advanced_mode').get_active()
        self.RC_box1.set_visible(not advanced)
        self.RC_box1_adv.set_visible(advanced)
        self.RC_box2.set_visible(not advanced)
        self.RC_box2_adv.set_visible(advanced)

    def build_advanced_treeviews(self):
        """Editable weighted-distance tables for the advanced RC boxes.
        Ported from UmbrellaSamplingWindow.build_advanced_treeviews."""
        self.treeview1 = Gtk.TreeView(model=self.rc_liststore1)
        self.treeview2 = Gtk.TreeView(model=self.rc_liststore2)

        columns = {"atm1": 0, "idx1": 1, "atm2": 2, "idx2": 3, "weight": 4, "dist": 5}
        for title, i in columns.items():
            renderer = Gtk.CellRendererText()
            renderer.set_property("editable", True)
            renderer.connect("edited", self.on_cell_edited1, i)
            self.treeview1.append_column(Gtk.TreeViewColumn(title, renderer, text=i))
        for title, i in columns.items():
            renderer = Gtk.CellRendererText()
            renderer.set_property("editable", True)
            renderer.connect("edited", self.on_cell_edited2, i)
            self.treeview2.append_column(Gtk.TreeViewColumn(title, renderer, text=i))

        self.treeview1.connect("key-press-event", self.on_key_press)
        self.treeview2.connect("key-press-event", self.on_key_press)

        self.RC_box1_adv.scrolledbox.add(self.treeview1)
        self.RC_box2_adv.scrolledbox.add(self.treeview2)
        self.RC_box1_adv.treeview = self.treeview1
        self.RC_box2_adv.treeview = self.treeview2

    def on_row_inserted(self, model, path, iter):
        (self.RC_box1_adv if model is self.rc_liststore1 else self.RC_box2_adv).refresh_dmininum()

    def on_row_deleted(self, model, path):
        (self.RC_box1_adv if model is self.rc_liststore1 else self.RC_box2_adv).refresh_dmininum()

    def on_cell_edited1(self, widget, path, new_text, column_index):
        self.rc_liststore1[path][column_index] = new_text

    def on_cell_edited2(self, widget, path, new_text, column_index):
        self.rc_liststore2[path][column_index] = new_text

    def on_key_press(self, widget, event):
        if event.keyval == Gdk.KEY_Delete:
            selection = widget.get_selection()
            model, treeiter = selection.get_selected()
            if treeiter is not None:
                model.remove(treeiter)
            return True
        return False

    # . ==========================================================================
    # . Reaction coordinate space: collective variables or Cartesian atoms.
    # . ==========================================================================
    _rcs_type_descriptions = {
        0: ("Collective variables: one or two scalar coordinates (distance, "
            "multiple distance, dihedral, ...), as in Umbrella Sampling. The "
            "band lives in that 1D/2D space. Units: Angstrom or degrees; the "
            "restraint is E = k (xi - xi0)^2 (pDynamo convention, no 1/2)."),
        1: ("Cartesian coordinates of the selected atoms: the reaction "
            "coordinate space of Semelak et al., JCTC 2023 (3 dimensions per "
            "atom, no alignment between images). Each atom is restrained to "
            "its own reference position with E = k |r - r0|^2 (pDynamo "
            "convention; the paper writes 1/2 kref dx^2, so kref = 2k). Pick "
            "the atoms that define the process (e.g. the Ramachandran atoms, "
            "or the atoms forming/breaking bonds and their hydrogens). Needs "
            "real per-image structures: Reactant / Product, From Trajectory "
            "or From Multi-frame Object."),
    }

    def _build_rcs_type_widgets(self):
        box = self.builder.get_object('box_reaction_coordinates')

        row = Gtk.Box(orientation=Gtk.Orientation.HORIZONTAL, spacing=6)
        row.pack_start(Gtk.Label(label="Reaction coordinate space:"), False, False, 0)
        self.rcs_type_combo = Gtk.ComboBoxText()
        self.rcs_type_combo.append_text("Collective variables (distances, dihedrals)")
        self.rcs_type_combo.append_text("Cartesian coordinates of selected atoms (Semelak et al. 2023)")
        self.rcs_type_combo.connect("changed", self.on_rcs_type_changed)
        row.pack_start(self.rcs_type_combo, True, True, 0)
        box.pack_start(row, False, False, 0)
        box.reorder_child(row, 0)

        self.label_rcs_description = Gtk.Label(label="")
        self.label_rcs_description.set_line_wrap(True)
        self.label_rcs_description.set_max_width_chars(80)
        self.label_rcs_description.set_xalign(0.0)
        box.pack_start(self.label_rcs_description, False, False, 0)
        box.reorder_child(self.label_rcs_description, 1)

        # . Cartesian RCS frame.
        self.frame_cartesian = Gtk.Frame(label="Cartesian reaction coordinate space")
        grid = Gtk.Grid(column_spacing=6, row_spacing=6, margin=6)
        self.frame_cartesian.add(grid)

        grid.attach(Gtk.Label(label="Atom indices (0-based):", xalign=1.0), 0, 0, 1, 1)
        self.entry_rcs_atoms = Gtk.Entry()
        self.entry_rcs_atoms.set_placeholder_text("e.g. 4 6 8 14 16")
        self.entry_rcs_atoms.set_hexpand(True)
        self.entry_rcs_atoms.connect("changed", lambda w: self._update_cartesian_info())
        grid.attach(self.entry_rcs_atoms, 1, 0, 1, 1)
        button = Gtk.Button(label="Use current selection")
        button.connect("clicked", self.on_rcs_atoms_from_selection)
        grid.attach(button, 2, 0, 1, 1)

        self.label_rcs_atoms = Gtk.Label(label="", xalign=0.0)
        self.label_rcs_atoms.set_line_wrap(True)
        self.label_rcs_atoms.set_max_width_chars(80)
        grid.attach(self.label_rcs_atoms, 1, 1, 2, 1)

        grid.attach(Gtk.Label(label="Force constant k (kJ mol-1 A-2):", xalign=1.0), 0, 2, 1, 1)
        self.entry_rcs_force_constant = Gtk.Entry()
        self.entry_rcs_force_constant.set_text("1046.0")
        self.entry_rcs_force_constant.set_tooltip_text(
            "E = k |r - r0|^2 per atom. 1046 kJ mol-1 A-2 = the paper's kref = 500 kcal/(mol A^2) "
            "(1/2 kref convention), used for the band in its alanine-dipeptide cases.")
        self.entry_rcs_force_constant.connect("changed", lambda w: self._update_cartesian_info())
        grid.attach(self.entry_rcs_force_constant, 1, 2, 1, 1)

        self.label_rcs_k_info = Gtk.Label(label="", xalign=0.0)
        self.label_rcs_k_info.set_line_wrap(True)
        self.label_rcs_k_info.set_max_width_chars(80)
        grid.attach(self.label_rcs_k_info, 1, 3, 2, 1)

        _tip(self.entry_rcs_atoms, "basic",
             "The atoms whose x, y, z form the reaction coordinate space (0-based indices).",
             when="pick the atoms that define the process: the atoms of the dihedrals that change, or the "
                  "atoms forming and breaking bonds and the hydrogens on them. Fewer atoms = cheaper, smoother "
                  "band; every atom you add is 3 more dimensions.")
        _tip(self.entry_rcs_force_constant, "basic",
             "Force constant of the restraint holding each atom at its position in an image: E = k |r - r0|^2 "
             "(no 1/2; the FENEB paper writes 1/2 kref, so kref = 2k).",
             default="1046 kJ mol-1 A-2 (= the paper's 500 kcal mol-1 A-2).",
             when="the thermal width below should stay well under the distance between images. Increase k if the "
                  "MD of an image near the top visits both sides of the barrier; decrease it if the force is very "
                  "noisy. Typical range 500-2000.")

        self.checkbox_align_images = Gtk.CheckButton(
            label="Remove rigid-body drift (superimpose every image on the first one)")
        _tip(self.checkbox_align_images, "advanced",
             "After every update each image (reference, structure and velocities) is rotated and translated "
             "rigidly onto the first image, through these atoms. A Cartesian band lives in the laboratory frame "
             "and otherwise slowly drifts with motion that costs no free energy (alanine dipeptide: band 3-4 A "
             "instead of 1.4 A, barrier biased by 1-3 kcal/mol).",
             default="on for an isolated molecule; not available with a periodic box or with fixed atoms "
                     "(the fixed environment already sets the frame, and aligning would rotate it "
                     "differently in every image).",
             when="turn it off only to reproduce a run made without it. Needed with the Semelak et al. "
                  "optimizer; with FIRE it changes little.")
        try:
            psystem  = self.p_session.psystem[self.p_session.active_id]
            periodic = getattr(psystem, "symmetry", None) is not None
            free     = getattr(psystem, "freeAtoms", None)
            hasFixed = free is not None and len(free) < len(psystem.atoms)
        except Exception:
            periodic, hasFixed = False, False
        allowed = not (periodic or hasFixed)
        self.checkbox_align_images.set_active(allowed)
        self.checkbox_align_images.set_sensitive(allowed)
        self.section_rcs_advanced, advanced = _section("advanced", "rigid-body motion")
        advanced.attach(self.checkbox_align_images, 0, 0, 1, 1)
        grid.attach(self.section_rcs_advanced, 0, 4, 3, 1)

        box.pack_start(self.frame_cartesian, False, False, 0)
        box.reorder_child(self.frame_cartesian, 2)
        self.builder.get_object('entry_temperature').connect("changed", lambda w: self._update_cartesian_info())

    def _cartesian_atoms(self):
        text = self.entry_rcs_atoms.get_text().replace(",", " ").split()
        try:
            return sorted(set(int(t) for t in text))
        except ValueError:
            return None

    def _update_cartesian_info(self):
        if not hasattr(self, "label_rcs_atoms"):
            return
        atoms = self._cartesian_atoms()
        system = self.p_session.psystem.get(self.p_session.active_id) if hasattr(self.p_session.psystem, "get") else None
        if atoms is None:
            self.label_rcs_atoms.set_text("Invalid list: use integers separated by spaces or commas.")
        elif not atoms:
            self.label_rcs_atoms.set_text("No atoms yet: select them in the 3D view and press \"Use current selection\".")
        else:
            names = []
            for i in atoms:
                try:
                    names.append("{}:{}".format(i, system.atoms[i].label))
                except Exception:
                    names.append(str(i))
            self.label_rcs_atoms.set_text("{} atom(s), {} dimensions: {}".format(len(atoms), 3 * len(atoms), " ".join(names)))
        try:
            k = float(self.entry_rcs_force_constant.get_text())
            T = float(self.builder.get_object('entry_temperature').get_text())
            sigma = (8.314462618e-3 * T / (2.0 * k)) ** 0.5
            self.label_rcs_k_info.set_text(
                "Paper convention (1/2 kref dx^2): kref = 2k = {:.0f} kcal/(mol A^2). Thermal width "
                "sqrt(kT/2k) = {:.3f} A per axis at {:.0f} K.".format(2.0 * k / 4.184, sigma, T))
        except (ValueError, ZeroDivisionError):
            self.label_rcs_k_info.set_text("")

    def on_rcs_atoms_from_selection(self, button):
        """ Atoms of the current viewing selection that belong to the active system. """
        try:
            selection = self.vm_session.selections[self.vm_session.current_selection]
            e_id = self.p_session.active_id
            indices = sorted({ a.index - 1 for a in selection.selected_atoms
                               if getattr(a.vm_object, "e_id", None) == e_id })
        except Exception:
            indices = []
        if not indices:
            self.main.simple_dialog.error(msg="No atoms of the active system are selected. Select the "
                                              "reaction-coordinate atoms in the 3D view first.")
            return
        self.entry_rcs_atoms.set_text(" ".join(str(i) for i in indices))

    def on_rcs_type_changed(self, combobox):
        cartesian = combobox.get_active() == 1
        self.label_rcs_description.set_text(self._rcs_type_descriptions.get(combobox.get_active(), ""))
        for name in ('checkbtn_advanced_mode', 'frame_reaction_coordinate1', 'frame_reaction_coordinate2'):
            self.builder.get_object(name).set_visible(not cartesian)
        self.frame_cartesian.set_visible(cartesian)
        if cartesian and self.input_type_combo.get_active() == 0:
            self.input_type_combo.set_active(3)
        if hasattr(self, "interpolation_combo"):
            self.interpolation_combo.set_active(1 if cartesian else 0)
        if hasattr(self, "optimizer_combo") and self.optimizer_combo.get_active() >= 0:
            self.on_optimizer_changed(self.optimizer_combo)

    # . ==========================================================================
    # . Band optimization: optimizer, band scheme, tangent, convergence.
    # . ==========================================================================
    def _build_band_optimization_widgets(self):
        """Band Optimization tab: Basic fields on top, then an Advanced
        section (convergence and statistics) and an Expert section (band
        representation, set by the method). The glade grid is replaced by a
        vertical box; its own entries are reused."""
        old = self.builder.get_object('grid_band_optimization')
        entry_iterations = _detach(self.builder.get_object('entry_max_iterations'))
        entry_tolerance  = _detach(self.builder.get_object('entry_force_tolerance'))
        entry_spring     = _detach(self.builder.get_object('entry_spring_force_constant'))
        _detach(self.builder.get_object('checkbox_write_every_iteration'))   # . moved to Sampling > output
        notebook = self.builder.get_object('notebook')
        position = notebook.page_num(old)
        tab = notebook.get_tab_label(old)
        _detach(tab)
        notebook.remove_page(position)
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=8)
        notebook.insert_page(page, tab, position)

        # . Basic ---------------------------------------------------------------
        basic = Gtk.Grid(column_spacing=6, row_spacing=6)
        basic.attach(_label("Method:"), 0, 0, 1, 1)
        self.optimizer_combo = Gtk.ComboBoxText()
        self.optimizer_combo.append_text("Standard: FIRE with automatic step (recommended)")
        self.optimizer_combo.append_text("Semelak et al. 2023 protocol: steepest descent from the mean")
        self.optimizer_combo.connect("changed", self.on_optimizer_changed)
        _tip(self.optimizer_combo, "basic",
             "How the images move each iteration. Choosing a method also sets the Expert settings below to "
             "the values that go with it.",
             default="Standard (FIRE): converges in fewer iterations; its step size is chosen automatically "
                     "from the restraint stiffness.",
             when="choose the Semelak et al. protocol to reproduce or compare with the FENEB paper.")
        basic.attach(self.optimizer_combo, 1, 0, 3, 1)
        basic.attach(_label("Max. iterations:"), 0, 1, 1, 1)
        _tip(entry_iterations, "basic", "Upper limit of band iterations; each one runs the MD of every image.",
             default="50.", when="always: 50-150 is typical (the paper uses 100). The run stops earlier if it converges.")
        basic.attach(entry_iterations, 1, 1, 1, 1)
        basic.attach(_label("Force tolerance:"), 2, 1, 1, 1)
        _tip(entry_tolerance, "basic",
             "The run stops when the perpendicular force on every image, averaged over the convergence window, "
             "is below this (kJ/mol per A or per degree, in the force metric of the Advanced section).",
             when="always: set it a little above the 'noise' column that output.log prints for each iteration "
                  "(the force cannot go below the noise). A negative value runs all iterations.")
        basic.attach(entry_tolerance, 3, 1, 1, 1)
        self.label_force_units = _note("")
        basic.attach(self.label_force_units, 0, 2, 4, 1)
        page.pack_start(basic, False, False, 0)
        page.pack_start(_note("The settings in the sections below are optional: their defaults (or the values "
                              "the method sets) work for most systems. A section title shows "
                              "<i>modified</i> when a value in it differs from its default."), False, False, 0)

        # . Advanced: convergence and statistics -----------------------------------
        self.section_convergence, grid = _section("advanced", "convergence and statistics")
        grid.attach(_label("Convergence window:"), 0, 0, 1, 1)
        self.entry_convergence_window = _tip(Gtk.Entry(text="10"), "advanced",
             "The force is averaged over this many iterations before it is compared with the tolerance: "
             "sampling noise averages out, a real residual force does not.",
             default="10.", when="use 1 to stop on the force of a single iteration (only with long MD per image).")
        grid.attach(self.entry_convergence_window, 1, 0, 1, 1)
        grid.attach(_label("Displacement tolerance:"), 2, 0, 1, 1)
        self.entry_displacement_tolerance = _tip(Gtk.Entry(text=""), "advanced",
             "Optional second stop test: converged when no image moved more than this (A or degrees) over "
             "the convergence window.",
             default="off (empty).", when="set it (e.g. 0.002 A, 0.5 degree) to stop a band that no longer moves "
                                         "even if the noisy force stays above the tolerance.")
        self.entry_displacement_tolerance.set_placeholder_text("off")
        grid.attach(self.entry_displacement_tolerance, 3, 0, 1, 1)
        grid.attach(_label("Profile averaging:"), 0, 1, 1, 1)
        self.entry_profile_averaging = _tip(Gtk.Entry(text="20"), "advanced",
             "The reported free-energy profile is the mean (and SD) of the profiles of this many last iterations.",
             default="20.", when="lower it for short runs; one iteration alone is noisy.")
        grid.attach(self.entry_profile_averaging, 1, 1, 1, 1)
        grid.attach(_label("Random seed:"), 2, 1, 1, 1)
        self.entry_seed = _tip(Gtk.Entry(), "advanced",
             "Master seed of the random numbers of the MD; every image and iteration gets its own stream.",
             default="automatic (a new seed every run, written to output.log).",
             when="set a number to repeat a run exactly, or different numbers for independent replicas.")
        self.entry_seed.set_placeholder_text("Automatic")
        grid.attach(self.entry_seed, 3, 1, 1, 1)
        grid.attach(_label("Force metric:"), 0, 2, 1, 1)
        self.force_metric_combo = Gtk.ComboBoxText()
        for key, label in (("auto", "Method default"), ("atom_max", "Largest atomic force (MALBECC code)"),
                           ("atom_rms", "RMS over atoms"), ("component_rms", "RMS over components")):
            self.force_metric_combo.append(key, label)
        self.force_metric_combo.set_active(0)
        _tip(self.force_metric_combo, "advanced",
             "How the force of an image is reduced to one number for the tolerance and the log.",
             default="the method's: RMS over components (Standard), RMS over atoms (Semelak et al. protocol).",
             when="to compare force values with another program or paper, use the metric they report.")
        grid.attach(self.force_metric_combo, 1, 2, 3, 1)
        page.pack_start(self.section_convergence, False, False, 0)

        # . Expert: band representation --------------------------------------------
        self.section_band, grid = _section("expert", "band representation",
             "Set by the Method above. Change these only to reproduce a specific implementation or to test "
             "the method itself.")
        grid.attach(_label("Band scheme:"), 0, 0, 1, 1)
        self.band_scheme_combo = Gtk.ComboBoxText()
        self.band_scheme_combo.append_text("Re-space images evenly after each step (uncoupled)")
        self.band_scheme_combo.append_text("Spring forces (coupled NEB)")
        self.band_scheme_combo.connect("changed", self.on_band_scheme_changed)
        _tip(self.band_scheme_combo, "expert", "How the images are kept evenly spaced along the band.",
             default="re-spacing (the paper's uncoupled scheme; required by the Semelak et al. method).",
             when="spring forces only to compare with a classic coupled NEB; with noisy forces they converge worse.")
        grid.attach(self.band_scheme_combo, 1, 0, 3, 1)
        grid.attach(_label("Spring force constant:"), 0, 1, 1, 1)
        _tip(entry_spring, "expert", "Spring constant between neighbouring images (coupled band scheme only).",
             default="10.", when="only with spring forces; same units as the restraint force constant.")
        grid.attach(entry_spring, 1, 1, 1, 1)
        grid.attach(_label("Tangent:"), 0, 2, 1, 1)
        self.tangent_combo = Gtk.ComboBoxText()
        self.tangent_combo.append_text("Improved (Henkelman-Jonsson)")
        self.tangent_combo.append_text("Bisector")
        self.tangent_combo.append_text("Central secant (FENEB paper, eq. 6)")
        _tip(self.tangent_combo, "expert",
             "The direction along the band at each image; the force along it is removed.",
             default="improved (Standard); central secant (Semelak et al.).",
             when="only to reproduce another implementation (the authors' program used the central secant "
                  "until 2022 and the bisector since).")
        grid.attach(self.tangent_combo, 1, 2, 3, 1)
        grid.attach(_label("Projection:"), 0, 3, 1, 1)
        self.projection_combo = Gtk.ComboBoxText()
        self.projection_combo.append("full", "Whole reaction coordinate space (paper text, eqs. 5-7)")
        self.projection_combo.append("per_atom", "Per atom (the authors' program)")
        self.projection_combo.set_active_id("full")
        _tip(self.projection_combo, "expert",
             "Semelak et al. method with a Cartesian RCS: whether each atom gets its own tangent, perpendicular "
             "force and spring, as the authors' Fortran computes them.",
             default="per atom with the Semelak et al. method (reproduces the force plateau of the paper's "
                     "Fig. 4); whole space otherwise.",
             when="whole space to follow the equations as written in the paper. The barrier is the same.")
        grid.attach(self.projection_combo, 1, 3, 3, 1)
        grid.attach(_label("Step rule:"), 0, 4, 1, 1)
        self.step_rule_combo = Gtk.ComboBoxText()
        self.step_rule_combo.append("text", "Paper text: 0.005 / 0.002 / 0.0001 above 5 / 2.5 kcal/(mol A)")
        self.step_rule_combo.append("code", "Authors' code: 0.005 / 0.002 / 0.001 / 0.0001 above 11.5 / 2.3 / 0.23")
        self.step_rule_combo.set_active_id("text")
        _tip(self.step_rule_combo, "expert",
             "Semelak et al. method: the step length (A) chosen from the size of the force.",
             default="the authors' code with that method.",
             when="'paper text' to follow the thresholds written in the paper instead of those in the program.")
        grid.attach(self.step_rule_combo, 1, 4, 3, 1)
        page.pack_start(self.section_band, False, False, 0)
        page.show_all()

    def on_optimizer_changed(self, combobox):
        """The method is also a preset: it sets the Expert settings and the
        force metric that go with it (the user can change them afterwards)."""
        paper = combobox.get_active() == 1
        cartesian = hasattr(self, "rcs_type_combo") and self.rcs_type_combo.get_active() == 1
        self.band_scheme_combo.set_active(0)
        self.band_scheme_combo.set_sensitive(not paper)
        self.tangent_combo.set_active(2 if paper else 0)
        self.projection_combo.set_active_id("per_atom" if (paper and cartesian) else "full")
        self.step_rule_combo.set_active_id("code" if paper else "text")
        self.projection_combo.set_sensitive(paper and cartesian)
        self.step_rule_combo.set_sensitive(paper)
        self.force_metric_combo.set_active_id("auto")
        self.label_force_units.set_markup(
            '<span size="small" foreground="#666666">' + (
            "Semelak et al.: every image moves to its sampled mean, then a small step along the perpendicular "
            "force. Its force levels off (about 5 kcal/(mol A) for alanine dipeptide) while the profile is "
            "already converged: the paper runs a fixed number of iterations (tolerance -1). Use it with "
            "<i>Remove rigid-body drift</i> (Reaction Coordinates tab)." if paper else
            "Standard: the tolerance is in kJ/mol per A (Cartesian) or per degree / A (collective variables), "
            "RMS over components. Set it a little above the noise printed in output.log; the run then stops "
            "when the band stops improving.") + '</span>')
        self._refresh_modified()

    def on_band_scheme_changed(self, combobox):
        self.builder.get_object('entry_spring_force_constant').set_sensitive(combobox.get_active() == 1)

    # . ==========================================================================
    # . "modified" marks on the collapsed sections.
    # . ==========================================================================
    def _section_defaults(self):
        """(section, [(current, default)]) for every collapsed section."""
        paper     = self.optimizer_combo.get_active() == 1
        cartesian = self.rcs_type_combo.get_active() == 1
        sections = []
        if hasattr(self, "section_convergence"):
            sections.append((self.section_convergence, [
                (self.entry_convergence_window.get_text(), "10"),
                (self.entry_displacement_tolerance.get_text(), ""),
                (self.entry_profile_averaging.get_text(), "20"),
                (self.entry_seed.get_text(), ""),
                (self.force_metric_combo.get_active_id(), "auto") ]))
            sections.append((self.section_band, [
                (self.band_scheme_combo.get_active(), 0),
                (self.builder.get_object('entry_spring_force_constant').get_text(), "10.0"),
                (self.tangent_combo.get_active(), 2 if paper else 0),
                (self.projection_combo.get_active_id(), "per_atom" if (paper and cartesian) else "full"),
                (self.step_rule_combo.get_active_id(), "code" if paper else "text") ]))
        if hasattr(self, "section_integrator"):
            sections.append((self.section_integrator, [
                (self.builder.get_object('entry_time_step').get_text(), "0.001"),
                (self.builder.get_object('entry_collision_frequency').get_text(), "25.0") ]))
            sections.append((self.section_trajectories, [
                (self.builder.get_object('entry_ptres_frequency').get_text(), "1"),
                (self.builder.get_object('entry_ptgeo_frequency').get_text(), "100"),
                (self.builder.get_object('checkbox_write_geometry_trajectory').get_active(), True),
                (self.builder.get_object('checkbox_write_every_iteration').get_active(), False) ]))
        if hasattr(self, "section_rcs_advanced"):
            sections.append((self.section_rcs_advanced, [
                (self.checkbox_align_images.get_active(), self.checkbox_align_images.get_sensitive()) ]))
        if hasattr(self, "section_band_construction"):
            sections.append((self.section_band_construction, [ (self.checkbox_middle.get_active(), False) ]))
            sections.append((self.section_extremes, [
                (self.entry_endpoint_k.get_text(), "209.2"), (self.entry_endpoint_iterations.get_text(), "50"),
                (self.entry_endpoint_steps.get_text(), "200000"), (self.entry_endpoint_tolerance.get_text(), "10.46") ]))
        return sections

    def _refresh_modified(self, *args):
        if not hasattr(self, "rcs_type_combo") or not hasattr(self, "optimizer_combo"):
            return
        try:
            for section, pairs in self._section_defaults():
                modified = any(current != default for current, default in pairs)
                section.set_label(section._base_label + (
                    '   <span foreground="#c05000"><i>modified</i></span>' if modified else ""))
        except Exception:
            pass

    def _watch_modified(self):
        """Refresh the marks whenever a field of a collapsed section changes."""
        widgets = [ self.entry_convergence_window, self.entry_displacement_tolerance, self.entry_profile_averaging,
                    self.entry_seed, self.force_metric_combo, self.band_scheme_combo, self.tangent_combo,
                    self.projection_combo, self.step_rule_combo, self.checkbox_align_images, self.checkbox_middle,
                    self.entry_endpoint_k, self.entry_endpoint_iterations, self.entry_endpoint_steps,
                    self.entry_endpoint_tolerance, self.rcs_type_combo ]
        for name in ('entry_spring_force_constant', 'entry_time_step', 'entry_collision_frequency',
                     'entry_ptres_frequency', 'entry_ptgeo_frequency'):
            widgets.append(self.builder.get_object(name))
        for name in ('checkbox_write_geometry_trajectory', 'checkbox_write_every_iteration'):
            widgets.append(self.builder.get_object(name))
        for widget in widgets:
            signal = "toggled" if isinstance(widget, Gtk.CheckButton) else "changed"
            widget.connect(signal, self._refresh_modified)
        self._refresh_modified()

    # . ==========================================================================
    # . Sampling tab: integrator details and trajectory output collapsed.
    # . ==========================================================================
    def _reorganize_sampling_tab(self):
        grid = self.builder.get_object('grid_sampling')
        eq, prod = self.builder.get_object('entry_number_of_steps_eq'), self.builder.get_object('entry_number_of_steps_dc')
        temperature = self.builder.get_object('entry_temperature')
        _tip(eq, "basic", "MD steps run first in every image and iteration, then discarded (the system adapts "
                          "to its moved restraint).",
             default="2000.", when="always: about 1-5 ps; the paper discards 5 ps.")
        _tip(prod, "basic", "MD steps of every image and iteration whose average gives the mean force.",
             default="5000.", when="always: the main cost and accuracy knob. Longer runs lower the noise of the "
                                   "force (and of the profile); 5-10 ps is typical, 200 ps for reference quality.")
        _tip(temperature, "basic", "Temperature of the Langevin dynamics (K).", default="300.")
        # . time step, collision frequency, integrator -> Advanced section
        moved = []
        for left, top in ((0, 1), (1, 1), (0, 2), (1, 2), (2, 2), (3, 2)):
            child = grid.get_child_at(left, top)
            if child is not None:
                moved.append((child, left, top))
        temperature_label = grid.get_child_at(2, 1)
        for child, left, top in moved:
            grid.remove(child)
        grid.remove(temperature_label); grid.remove(temperature)
        grid.attach(temperature_label, 0, 1, 1, 1); grid.attach(temperature, 1, 1, 1, 1)
        frame = self.builder.get_object('frame_sampling')
        inner = frame.get_child()
        self.section_integrator, advanced = _section("advanced", "integrator")
        for child, left, top in moved:
            advanced.attach(child, left, top - 1, 1, 1)
        _tip(self.builder.get_object('entry_time_step'), "advanced", "MD time step (ps).",
             default="0.001 (1 fs).", when="only with bond constraints (not available here); keep 0.001 with hydrogens.")
        _tip(self.builder.get_object('entry_collision_frequency'), "advanced",
             "Langevin collision frequency (ps-1): how strongly the thermostat couples to the system.",
             default="25.", when="5 to follow the FENEB paper; lower values perturb the dynamics less, higher "
                                 "ones thermalize faster.")
        if isinstance(inner, Gtk.Grid):
            inner.attach(self.section_integrator, 0, 20, 4, 1)      # . below every row of the glade grid
        else:
            inner.pack_start(self.section_integrator, False, False, 0)
        _tip(self.ncpus_spinbutton, "basic", "Number of CPU cores used: the images of one iteration run in parallel, one process per image.",
             default="all available cores ({}).".format(self._max_cpus),
             when="lower it to leave cores free for other jobs. More processes than images brings no gain.")
        # . data collection frame -> Advanced section (with the per-iteration copies)
        data = self.builder.get_object('frame_data_collection')
        box = data.get_parent()
        position = box.child_get_property(data, "position")
        _detach(data)
        self.section_trajectories, advanced = _section("advanced", "trajectory output",
             "What is written for each image: the restraint values (.ptRes, for the Umbrella Sampling Browser "
             "and WHAM) and the structures (.ptGeo) of its last production run.")
        advanced.attach(data, 0, 0, 1, 1)
        every = self.builder.get_object('checkbox_write_every_iteration')
        advanced.attach(every, 0, 1, 1, 1)
        _tip(self.builder.get_object('entry_ptres_frequency'), "advanced",
             "Save the restraint values every this many production steps.", default="1 (every step).",
             when="raise it only to save disk space; the mean force always uses every step.")
        _tip(self.builder.get_object('entry_ptgeo_frequency'), "advanced",
             "Save a structure every this many production steps.", default="100.",
             when="lower it to watch an image in more detail.")
        _tip(self.builder.get_object('checkbox_write_geometry_trajectory'), "advanced",
             "Write the structures of each image's last production run (data_collection_traj/).", default="on.")
        _tip(every, "advanced", "Also keep numbered copies of the band and of every image's data for every "
                                "iteration (iterations/ subfolders).",
             default="off.", when="to follow the evolution of the band in detail; uses much more disk.")
        box.pack_start(self.section_trajectories, False, False, 0)
        box.reorder_child(self.section_trajectories, position)
        self.section_integrator.show_all(); self.section_trajectories.show_all()

    # . ==========================================================================
    # . Reactant / Product: interpolation, intermediate point, extremes.
    # . ==========================================================================
    def _build_reactant_product_widgets(self):
        box = self.builder.get_object('box_mode_reactant_product')
        _tip(self.builder.get_object('entry_number_of_images'), "basic",
             "Number of band images, the two ends included.", default="11.",
             when="always: more images resolve the barrier better and cost proportionally more (15 in the paper).")
        grid = Gtk.Grid(column_spacing=6, row_spacing=6)

        initial_label = _label("Initial band:", xalign=0.0)
        initial_label.set_width_chars(24)
        grid.attach(initial_label, 0, 0, 1, 1)
        self.interpolation_combo = Gtk.ComboBoxText()
        self.interpolation_combo.set_hexpand(True)
        self.interpolation_combo.append_text("Growing string (pDynamo, all atoms, relaxed)")
        self.interpolation_combo.append_text("Linear in the RCS, other atoms from the reactant (Semelak et al. 2023)")
        self.interpolation_combo.connect("changed", self.on_interpolation_changed)
        _tip(self.interpolation_combo, "basic", "How the images between the two ends are made.",
             default="linear in the RCS for a Cartesian RCS (as in the paper); growing string otherwise.",
             when="growing string gives relaxed structures for every image (better when the two ends differ a lot); "
                  "linear is the paper's choice and is cheap.")
        grid.attach(self.interpolation_combo, 1, 0, 1, 1)

        self.checkbox_optimize_endpoints = Gtk.CheckButton(
            label="Optimize the reactant and product on the free-energy surface first")
        _tip(self.checkbox_optimize_endpoints, "basic",
             "Before the band, each end is moved to the nearest free-energy minimum (restrained MD, then a "
             "steepest-descent move of its reference, repeated until the mean force on it is small). The ends "
             "are then kept fixed.",
             default="off.", when="turn it on when the two structures are not equilibrated minima (for example MD "
                                 "snapshots or energy minima of a different surface), as the paper does.")
        self.checkbox_optimize_endpoints.connect("toggled", self.on_optimize_endpoints_toggled)
        grid.attach(self.checkbox_optimize_endpoints, 0, 1, 2, 1)

        # . Advanced: intermediate structure
        self.section_band_construction, middle = _section("advanced", "intermediate structure")
        self.checkbox_middle = Gtk.CheckButton(label="Intermediate structure (two linear segments):")
        self.checkbox_middle.connect("toggled", lambda w: self.combobox_middle.set_sensitive(w.get_active()))
        _tip(self.checkbox_middle, "advanced",
             "The linear band goes from the reactant to this structure (placed in the middle image) and from it to "
             "the product.", default="off.",
             when="when the straight line between the ends crosses a high-energy region, e.g. a snapshot near the "
                  "transition state from a scan or umbrella sampling (the paper's cases 2 and 3).")
        middle.attach(self.checkbox_middle, 0, 0, 1, 1)
        self.combobox_middle = CoordinatesComboBox()
        self.combobox_middle.set_sensitive(False)
        self.combobox_middle.set_hexpand(True)
        middle.attach(self.combobox_middle, 1, 0, 1, 1)
        grid.attach(self.section_band_construction, 0, 2, 2, 1)

        # . Advanced: settings of the extremes optimization
        self.section_extremes, self.box_endpoint_options = _section("advanced", "settings of the extremes optimization",
             "Used only when the optimization of the reactant and product is on.")
        options = self.box_endpoint_options
        options.attach(_label("k for the extremes:"), 0, 0, 1, 1)
        self.entry_endpoint_k = _tip(Gtk.Entry(text="209.2"), "advanced",
             "Restraint force constant during the optimization of the ends (same units as on the Reaction "
             "Coordinates tab).", default="209.2 kJ mol-1 A-2 (the paper's 100 kcal mol-1 A-2).",
             when="for collective variables use a value like the band's.")
        options.attach(self.entry_endpoint_k, 1, 0, 1, 1)
        options.attach(_label("Max. iterations:"), 2, 0, 1, 1)
        self.entry_endpoint_iterations = _tip(Gtk.Entry(text="50"), "advanced",
             "Upper limit of optimization steps of each end.", default="50 (usually 2-5 are needed).")
        options.attach(self.entry_endpoint_iterations, 3, 0, 1, 1)
        options.attach(_label("Production steps:"), 0, 1, 1, 1)
        self.entry_endpoint_steps = _tip(Gtk.Entry(text="200000"), "advanced",
             "MD steps averaged per optimization step of an end.", default="200000 (200 ps, as in the paper).",
             when="lower it for an expensive Hamiltonian (QC/MM); the ends need fewer steps than reference quality.")
        options.attach(self.entry_endpoint_steps, 1, 1, 1, 1)
        options.attach(_label("Tolerance (kJ/mol/unit):"), 2, 1, 1, 1)
        self.entry_endpoint_tolerance = _tip(Gtk.Entry(text="10.46"), "advanced",
             "An end is optimized when its mean force (metric of the Band Optimization tab) is below this.",
             default="10.46 kJ mol-1 A-1 (the paper's 2.5 kcal mol-1 A-1).")
        options.attach(self.entry_endpoint_tolerance, 3, 1, 1, 1)
        self.section_extremes.set_sensitive(False)
        grid.attach(self.section_extremes, 0, 3, 2, 1)

        box.pack_start(grid, False, False, 0)
        grid.show_all()

    def on_interpolation_changed(self, combobox):
        linear = combobox.get_active() == 1
        self.checkbox_middle.set_sensitive(linear)
        self.combobox_middle.set_sensitive(linear and self.checkbox_middle.get_active())

    def on_optimize_endpoints_toggled(self, button):
        self.section_extremes.set_sensitive(button.get_active())

    def _set_rc_input_fields_sensitive(self, sensitive):
        """Enables/disables the per-image dminimum/step-size/nsteps fields
        on all four RC boxes (simple + advanced, RC1 + RC2) -- irrelevant
        whenever the initial band comes from real structures (modes 1/2/3)
        instead of a typed-in range (mode 0). Ported from
        UmbrellaSamplingWindow._set_rc_input_fields_sensitive."""
        for rc_box in (self.RC_box1, self.RC_box1_adv, self.RC_box2, self.RC_box2_adv):
            rc_box.entry_step_size .set_sensitive(sensitive)
            rc_box.entry_nsteps    .set_sensitive(sensitive)
            rc_box.entry_dmin_coord.set_sensitive(sensitive)
            rc_box.label_step_size .set_sensitive(sensitive)

    # . One explanation per input type -- how the initial band is actually
    # . built from it -- shown in label_input_type_description and swapped
    # . in as the combobox selection changes.
    _input_type_descriptions = {
        0: ("Every image starts from the same structure above. Each image's "
            "reaction-coordinate target is set from the Reaction Coordinates "
            "tab's start value and step (dminimum + i x dincre), and the "
            "restrained MD sampling itself drags each image to its target "
            "before the free-energy band relaxation begins."),
        1: ("Each frame of the chosen .ptGeo folder becomes one band image, "
            "in order, starting from that frame's own geometry. Every "
            "image's reaction-coordinate target is read directly off its "
            "frame (no manual range needed) -- e.g. a prior scan, NEB, or "
            "another FENEB run's output."),
        2: ("Each frame of the chosen multi-frame object becomes one band "
            "image, in order, the same way as \"From Trajectory\" -- the "
            "object's frames are written to a temporary trajectory first. "
            "Use this for a scan/NEB/trajectory already loaded in the 3D "
            "view instead of one saved to disk."),
        3: ("An initial band is built between the reactant and product "
            "structures below, with the number of images set here: either "
            "pDynamo's growing-string interpolation (all atoms, relaxed, as "
            "NEB uses) or the paper's linear interpolation of the reaction "
            "coordinate space, every other atom copied from the reactant "
            "(optionally through an intermediate structure). The extremes "
            "can first be optimized on the free-energy surface."),
        4: ("Continues a run from its last completed iteration (feneb.restart in "
            "its folder): images, structures, velocities, optimizer state and every "
            "setting that defines the band are read from that file, so the greyed "
            "fields of the other tabs do not apply. You choose how many MORE "
            "iterations to do, the force tolerance, the number of processes and the "
            "output name."),
    }

    # . ==========================================================================
    # . "Continue a previous run"
    # . ==========================================================================
    def _build_resume_widgets(self):
        self.box_resume = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        row = Gtk.Box(spacing=6)
        label = _label("Previous run folder:", xalign=0.0); label.set_width_chars(24)
        row.pack_start(label, False, False, 0)
        self.folder_chooser_button_resume = FolderChooserButton(main=self.main, sel_type='folder', home=self.home,
                                                                on_folder_selected=self.on_resume_folder_selected)
        self.folder_chooser_button_resume.set_tooltop("Folder of the run to continue (the one holding feneb.restart).")
        row.pack_start(self.folder_chooser_button_resume.btn, True, True, 0)
        self.box_resume.pack_start(row, False, False, 0)
        self.label_resume_info = _label("No folder chosen yet.", xalign=0.0)
        self.label_resume_info.set_line_wrap(True)
        self.label_resume_info.set_selectable(True)
        self.box_resume.pack_start(self.label_resume_info, False, False, 0)
        self._resume_info = None
        reference = self.builder.get_object('box_mode_single')
        parent = reference.get_parent()
        parent.pack_start(self.box_resume, False, False, 0)
        parent.reorder_child(self.box_resume, parent.child_get_property(reference, "position"))
        self.box_resume.show_all()
        self.box_resume.hide()
        self.box_resume.set_no_show_all(True)

    def on_resume_folder_selected(self, folder):
        """ Reads feneb.restart and describes the run; proposes the output name. """
        self._resume_info = None
        restart = os.path.join(folder, "feneb.restart")
        if not os.path.isfile(restart):
            self.label_resume_info.set_text("{} has no feneb.restart: it cannot be continued.".format(folder))
            return
        try:
            from addOns.pyFENEB import LoadResume
            coordinates, options, info = LoadResume(restart)
        except Exception as error:
            self.label_resume_info.set_text("Could not read the checkpoint: {}".format(error))
            return
        self._resume_info = info
        force = info["averagedForce"] if info["averagedForce"] is not None else info["rmsForce"]
        self.label_resume_info.set_text(
            "{} iterations done; {} images; {} atoms; {} reaction coordinate(s); optimizer {}; "
            "{} + {} MD steps per image at {:g} K; last force {}.".format(
                info["nextIteration"], info["numberOfImages"], len(info["atomicNumbers"]), len(coordinates),
                info["optimizer"], info["equilibrationSteps"], info["productionSteps"], info["temperature"],
                "-" if force is None else "{:.3g}".format(force)))
        name = os.path.basename(os.path.normpath(folder))
        self.builder.get_object('entry_traj_name').set_text(name + "_cont")
        self.folder_chooser_button.set_folder(os.path.dirname(os.path.normpath(folder)))

    def _set_resume_mode(self, resume):
        """ Greys out every field that is read from the checkpoint. """
        names = ('entry_number_of_steps_eq', 'entry_number_of_steps_dc', 'entry_time_step', 'entry_temperature',
                 'entry_collision_frequency', 'entry_spring_force_constant')
        widgets = [ self.builder.get_object(name) for name in names ]
        widgets += [ getattr(self, name, None) for name in (
            'optimizer_combo', 'band_scheme_combo', 'tangent_combo', 'entry_convergence_window', 'entry_profile_averaging',
            'force_metric_combo', 'checkbox_align_images', 'projection_combo', 'step_rule_combo', 'entry_seed',
            'rcs_type_combo', 'frame_cartesian') ]
        widgets += [ self.builder.get_object(name) for name in
                     ('checkbtn_advanced_mode', 'frame_reaction_coordinate1', 'frame_reaction_coordinate2') ]
        for widget in widgets:
            if widget is not None: widget.set_sensitive(not resume)
        if not resume and getattr(self, "optimizer_combo", None) is not None and self.optimizer_combo.get_active() >= 0:
            self.on_optimizer_changed(self.optimizer_combo)   # . restores the optimizer-dependent states

    def on_combobox_inputtype(self, combobox):
        """ Function doc """
        input_type = combobox.get_active()

        box_single          = self.builder.get_object('box_mode_single')
        box_trajectory       = self.builder.get_object('box_mode_trajectory')
        box_reactant_product = self.builder.get_object('box_mode_reactant_product')
        label_single          = self.builder.get_object('label_mode_single')
        label_description     = self.builder.get_object('label_input_type_description')

        box_single.hide()
        box_trajectory.hide()
        box_reactant_product.hide()

        label_description.set_text(self._input_type_descriptions.get(input_type, ""))
        if getattr(self, "box_resume", None) is not None:
            resume = input_type == 4
            self.box_resume.set_visible(resume)
            if resume or getattr(self, "_was_resume", False):
                self._set_resume_mode(resume)
            self._was_resume = resume

        if input_type == 0:
            label_single.set_text("Starting Structure:")
            box_single.show()
            self._set_rc_input_fields_sensitive(True)
        elif input_type == 1:
            box_trajectory.show()
            self._set_rc_input_fields_sensitive(False)
        elif input_type == 2:
            label_single.set_text("Multi-frame Object:")
            box_single.show()
            self._set_rc_input_fields_sensitive(False)
        elif input_type == 3:
            box_reactant_product.show()
            self._set_rc_input_fields_sensitive(False)

    def _resume_parameters(self):
        """ "Continue a previous run": only what is not read from the checkpoint. """
        name = self.builder.get_object('entry_traj_name').get_text()
        displacement = self.entry_displacement_tolerance.get_text().strip()
        return {
            "simulation_type": "FENEB", "input_type": 4,
            "trajectory_name": name, "vobject_name": name,
            "folder"         : self.folder_chooser_button.get_folder(),
            "resume_folder"  : self.folder_chooser_button_resume.get_folder(),
            "maxIterations"  : int(self.builder.get_object('entry_max_iterations').get_text()),
            "forceTolerance" : float(self.builder.get_object('entry_force_tolerance').get_text()),
            "displacementTolerance"  : float(displacement) if displacement else None,
            "writeTrajectoriesEveryIteration": self.builder.get_object('checkbox_write_every_iteration').get_active(),
            "ptResFrequency"         : int(self.builder.get_object('entry_ptres_frequency').get_text()),
            "ptGeoFrequency"         : int(self.builder.get_object('entry_ptgeo_frequency').get_text()),
            "writeGeometryTrajectory": self.builder.get_object('checkbox_write_geometry_trajectory').get_active(),
            "NmaxThreads"            : int(self.ncpus_spinbutton.get_value()),
        }

    def get_parameters(self):
        """ Function doc """
        if self.input_type_combo.get_active() == 4:
            return self._resume_parameters()
        parameters = {
            "simulation_type": "FENEB",
            "trajectory_name": self.builder.get_object('entry_traj_name').get_text(),
            "vobject_name"   : self.builder.get_object('entry_traj_name').get_text(),
            "folder"         : self.folder_chooser_button.get_folder(),

            "equilibrationSteps": int(self.builder.get_object('entry_number_of_steps_eq').get_text()),
            "productionSteps"  : int(self.builder.get_object('entry_number_of_steps_dc').get_text()),
            "timeStep"          : float(self.builder.get_object('entry_time_step').get_text()),
            "temperature"       : float(self.builder.get_object('entry_temperature').get_text()),
            "collisionFrequency": float(self.builder.get_object('entry_collision_frequency').get_text()),

            "maxIterations"      : int(self.builder.get_object('entry_max_iterations').get_text()),
            "forceTolerance"      : float(self.builder.get_object('entry_force_tolerance').get_text()),
            "springForceConstant" : float(self.builder.get_object('entry_spring_force_constant').get_text()),
            "writeTrajectoriesEveryIteration": self.builder.get_object('checkbox_write_every_iteration').get_active(),

            "ptResFrequency"         : int(self.builder.get_object('entry_ptres_frequency').get_text()),
            "ptGeoFrequency"         : int(self.builder.get_object('entry_ptgeo_frequency').get_text()),
            "writeGeometryTrajectory": self.builder.get_object('checkbox_write_geometry_trajectory').get_active(),

            "NmaxThreads": int(self.ncpus_spinbutton.get_value()),

            "optimizer"  : "paper" if self.optimizer_combo.get_active() == 1 else "fire",
            "bandScheme" : "coupled" if self.band_scheme_combo.get_active() == 1 else "redistribute",
            "tangent"    : ("improved", "bisector", "central")[self.tangent_combo.get_active()],
            "convergenceWindow"         : int(self.entry_convergence_window.get_text() or 1),
            "profileAveragingIterations": int(self.entry_profile_averaging.get_text() or 10),
        }
        metric = self.force_metric_combo.get_active_id()
        parameters["forceMetric"] = None if metric == "auto" else metric
        parameters["alignImages"] = (self.rcs_type_combo.get_active() == 1 and
                                     self.checkbox_align_images.get_active() and
                                     self.checkbox_align_images.get_sensitive())
        paper = parameters["optimizer"] == "paper"
        parameters["projection"] = self.projection_combo.get_active_id() if paper else "full"
        parameters["stepRule"]   = self.step_rule_combo.get_active_id() if paper else "text"
        if parameters["projection"] == "per_atom":
            # . MALBECC's spring loop: maxdist 0.001 A, up to 50000 cycles.
            parameters["spacingTolerance"], parameters["spacingIterations"] = 0.001, 50000
        seed = self.entry_seed.get_text().strip()
        parameters["seed"] = int(seed) if seed else None
        displacement = self.entry_displacement_tolerance.get_text().strip()
        parameters["displacementTolerance"] = float(displacement) if displacement else None

        advanced = self.builder.get_object('checkbtn_advanced_mode').get_active()
        rc_box1  = self.RC_box1_adv if advanced else self.RC_box1
        rc_box2  = self.RC_box2_adv if advanced else self.RC_box2
        if self.rcs_type_combo.get_active() == 1:
            atoms = self._cartesian_atoms() or []
            system = self.p_session.psystem[self.p_session.active_id]
            names = []
            for i in atoms:
                try:
                    names.append(system.atoms[i].label)
                except Exception:
                    names.append(str(i))
            parameters["RC1"] = { "rc_type": "cartesian_tether", "ATOMS": atoms, "ATOM_NAMES": names,
                                  "force_constant": float(self.entry_rcs_force_constant.get_text()),
                                  "dminimum": 0.0 }
            parameters["RC2"] = None
        else:
            parameters["RC1"] = rc_box1.get_rc_data()
            parameters["RC2"] = rc_box2.get_rc_data() if self.RC_box2.get_sensitive() else None

        input_type = self.input_type_combo.get_active()
        parameters['input_type'] = input_type

        if input_type in (0, 2):
            tree_iter = self.combobox_starting_coordinates.get_active_iter()
            if tree_iter is not None:
                model = self.combobox_starting_coordinates.get_model()
                name, vobject_id = model[tree_iter][:2]
                if input_type == 0:
                    vobject = self.main.vm_session.vm_objects_dic[vobject_id]
                    self.main.p_session.set_psystem_coordinates_from_vobject(vobject)
                    parameters['obj1_key6'] = vobject.key6
                else:
                    # . Resolved into input_type=1 by run()'s _write_object_frames().
                    parameters['vobj_frames'] = vobject_id

        elif input_type == 1:
            parameters['source_folder'] = self.folder_chooser_button_trajectory.get_folder()

        elif input_type == 3:
            parameters['numberOfImages'] = int(self.builder.get_object('entry_number_of_images').get_text())
            tree_iter = self.combobox_reactant.get_active_iter()
            if tree_iter is not None:
                model = self.combobox_reactant.get_model()
                name, vobject_id = model[tree_iter][:2]
                vobject = self.main.vm_session.vm_objects_dic[vobject_id]
                self.main.p_session.set_psystem_coordinates_from_vobject(vobject)
                import copy
                parameters['reac_coordinates'] = copy.deepcopy(
                    self.main.p_session.psystem[self.main.p_session.active_id].coordinates3)
                parameters['obj1_key6'] = vobject.key6
            tree_iter = self.combobox_product.get_active_iter()
            if tree_iter is not None:
                model = self.combobox_product.get_model()
                name, vobject_id = model[tree_iter][:2]
                vobject = self.main.vm_session.vm_objects_dic[vobject_id]
                self.main.p_session.set_psystem_coordinates_from_vobject(vobject)
                import copy
                parameters['prod_coordinates'] = copy.deepcopy(
                    self.main.p_session.psystem[self.main.p_session.active_id].coordinates3)
                parameters['obj2_key6'] = vobject.key6
            parameters['band_interpolation'] = "linear_rcs" if self.interpolation_combo.get_active() == 1 else "growing_string"
            if self.interpolation_combo.get_active() == 1 and self.checkbox_middle.get_active():
                tree_iter = self.combobox_middle.get_active_iter()
                if tree_iter is not None:
                    model = self.combobox_middle.get_model()
                    name, vobject_id = model[tree_iter][:2]
                    vobject = self.main.vm_session.vm_objects_dic[vobject_id]
                    self.main.p_session.set_psystem_coordinates_from_vobject(vobject)
                    import copy
                    parameters['mid_coordinates'] = copy.deepcopy(
                        self.main.p_session.psystem[self.main.p_session.active_id].coordinates3)
            parameters['optimize_endpoints'] = self.checkbox_optimize_endpoints.get_active()
            if parameters['optimize_endpoints']:
                parameters['endpoint_force_constant']   = float(self.entry_endpoint_k.get_text())
                parameters['endpoint_max_iterations']   = int(self.entry_endpoint_iterations.get_text())
                parameters['endpoint_production_steps'] = int(self.entry_endpoint_steps.get_text())
                parameters['endpoint_force_tolerance']  = float(self.entry_endpoint_tolerance.get_text())

        return parameters

    def _write_object_frames(self, parameters):
        """ "From Multi-frame Object": every frame of the picked object
        becomes frame<i>.pkl in <folder>/<name>_input_frames -- the exact
        same file naming/content pBabel's SystemGeometryTrajectory itself
        uses (addOns.pyFENEB's _band_from_trajectory reads this folder with
        pBabel.ImportTrajectory directly). Ported from
        UmbrellaSamplingWindow._write_object_frames; False when nothing
        should run. """
        vobject = self.main.vm_session.vm_objects_dic.get(parameters.pop('vobj_frames', None))
        n_frames = len(vobject.frames) if vobject is not None and vobject.frames is not None else 0
        if n_frames < 2:
            self.main.simple_dialog.error(
                msg="The object has {} frame(s). \"From Multi-frame Object\" makes one FENEB image per "
                    "frame: choose an object with several frames (a scan, NEB or imported trajectory), "
                    "or use \"From Coordinates\".".format(n_frames))
            return False
        base = os.path.join(parameters['folder'], parameters['trajectory_name'] + '_input_frames')
        folder, k = base, 1
        while os.path.exists(folder):
            folder, k = '{}_{}'.format(base, k), k + 1
        try:
            from pCore import Clone, Pickle
            system = self.main.p_session.psystem[self.main.p_session.active_id]
            backup = Clone(system.coordinates3)
            os.makedirs(folder)
            for frame in range(n_frames):
                self.main.p_session.set_psystem_coordinates_from_vobject(vobject, frame=frame)
                Pickle(os.path.join(folder, 'frame{}.pkl'.format(frame)), system.coordinates3)
            system.coordinates3 = backup
        except Exception as error:
            self.main.simple_dialog.error(msg="Could not write the frames of {}:\n{}".format(vobject.name, error))
            return False
        parameters['input_type'] = 1
        parameters['source_folder'] = folder
        return True

    def run(self, button):
        """ Function doc """
        parameters = self.get_parameters()
        if not os.path.exists(parameters['folder']):
            dialog = Gtk.MessageDialog(transient_for=self.window, flags=0, message_type=Gtk.MessageType.ERROR,
                                        buttons=Gtk.ButtonsType.OK, text="Working folder does not exist.")
            dialog.run()
            dialog.destroy()
            return None

        if parameters['input_type'] == 4:
            error = None
            if self._resume_info is None:
                error = "Choose the folder of the run to continue (it must hold a readable feneb.restart)."
            else:
                system = self.p_session.psystem[self.p_session.active_id]
                if tuple(a.atomicNumber for a in system.atoms) != self._resume_info["atomicNumbers"]:
                    error = ("The active system ({} atoms) is not the one of that run ({} atoms or other elements): "
                             "make the right system active.".format(len(system.atoms), len(self._resume_info["atomicNumbers"])))
            if error:
                self.main.simple_dialog.error(msg=error)
                return None
            self.p_session.run_simulation(parameters=parameters)
            self.window.destroy()
            self.Visible = False
            return None

        if parameters.get('projection') == 'per_atom' and parameters['RC1'].get('rc_type') != 'cartesian_tether':
            self.main.simple_dialog.error(msg="The per-atom projection needs the Cartesian reaction coordinate space "
                                              "(Reaction Coordinates tab).")
            return None
        if parameters['RC1'].get('rc_type') == 'cartesian_tether':
            if not parameters['RC1']['ATOMS']:
                self.main.simple_dialog.error(msg="The Cartesian reaction coordinate space has no atoms: "
                                                  "select them in the 3D view and press \"Use current selection\".")
                return None
            if parameters['input_type'] == 0:
                self.main.simple_dialog.error(msg="A Cartesian reaction coordinate space needs real per-image "
                                                  "structures: use Reactant / Product, From Trajectory or From "
                                                  "Multi-frame Object (not From Coordinates).")
                return None

        if parameters['input_type'] == 2 and not self._write_object_frames(parameters):
            return None

        self.main.p_session.run_simulation(parameters=parameters)
        self.window.destroy()
        self.Visible = False

    def on_btn_export(self, button):
        """ Function doc """
        parameters = self.get_parameters()
        try:
            parameters.pop('vobject_name')
        except Exception:
            pass
        ExportScriptDialog(self.main, parameters=parameters)
