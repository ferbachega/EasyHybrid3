#!/usr/bin/env python
# -*- coding: utf-8 -*-
#  
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Selection utilities for pDynamo systems
#
#  Copyright 2022-2025 Fernando Bachega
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
#      Provides functions for selecting atoms and residues in pDynamo systems
#      to facilitate QC/MM partitioning and molecular simulations.
#
from util.debug import dprint
import os
import pprint
import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk, Gdk
#from GTKGUI.gtkWidgets.filechooser import FileChooser
#from easyhybrid.pDynamoMethods.pDynamo2Vismol import *
import gc
from gui.widgets.custom_widgets import FolderChooserButton
from gui.widgets.custom_widgets import CoordinatesComboBox
from gui.widgets.custom_widgets import ReactionCoordinateBox
from gui.widgets.custom_widgets import AdvancedReactionCoordinateBox
from gui.windows.setup.windows_and_dialogs import ExportScriptDialog

#from gui.windows.geometry_optimization_window import  FolderChooserButton
VISMOL_HOME = os.environ.get('VISMOL_HOME')
HOME        = os.environ.get('HOME')




from util.window_parent import dialog_parent, make_independent


class PotentialEnergyScanWindow:
    """GTK-based window for configuring and launching Potential Energy Scan (PES)."""

    def __init__(self, main=None) -> None:
        """Class initializer."""
        self.main = main
        self.home = main.home
        self.p_session = self.main.p_session
        self.vm_session = main.vm_session
        self.Visible: bool = False

        self.residue_liststore = Gtk.ListStore(str, str, str)
        self.opt_methods: dict[int, str] = {
            0: "ConjugatedGradient",
            1: "SteepestDescent",
            2: "LFBGS",
            3: "QuasiNewton",
            4: "FIRE",
        }

        # Backing stores for the "Advanced mode" (weighted distance list) RC
        # boxes -- see AdvancedReactionCoordinateBox / build_advanced_treeviews.
        # Columns: atom1 name, atom1 index, atom2 name, atom2 index, weight, dist.
        self.rc_liststore1 = Gtk.ListStore(str, str, str, str, str, str)
        self.rc_liststore2 = Gtk.ListStore(str, str, str, str, str, str)
        self.rc_liststore1.connect("row-inserted", self.on_row_inserted)
        self.rc_liststore1.connect("row-deleted", self.on_row_deleted)
        self.rc_liststore2.connect("row-inserted", self.on_row_inserted)
        self.rc_liststore2.connect("row-deleted", self.on_row_deleted)

        self.sym_tag: str = "PES_scan"
        self.last_parameters: dict | None = None  # store last used parameters

    def open_window(self, advanced: bool = False) -> None:
        """Open the PES setup window.

        `advanced=True` opens it already switched to Advanced mode
        (weighted distance list) -- used by the "Advanced Reaction
        Coordinate Scans" menu entry, which used to open a separate
        window (AdvancedPotentialEnergyScanWindow) before the two were
        merged into this one via the checkbtn_advanced_mode toggle.
        """
        if self.Visible:
            self.window.present()
            self.builder.get_object("checkbtn_advanced_mode").set_active(advanced)
            return

        self.builder = Gtk.Builder()
        self.builder.add_from_file(
            os.path.join(self.home, "src/gui/windows/simulation/PES_scan_window.glade")
        )
        self.builder.connect_signals(self)

        self.window = self.builder.get_object("pes_scan_window")
        self.window.set_title("Reaction Coordinate Scans")
        make_independent(self.window)
        #self.window.set_default_size(700, 750)
        # Reaction coordinate boxes -- "simple" (fixed-shape: distance/
        # multiple-distance/dihedral) and "advanced" (arbitrary weighted
        # distance list) share the same Alignment placeholder; only one
        # of each pair is visible at a time (see on_advanced_mode_toggled).
        self.RC_box1 = ReactionCoordinateBox(self.main)
        self.RC_box1_adv = AdvancedReactionCoordinateBox(main=self.main, liststore=self.rc_liststore1)
        rc1_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        rc1_box.pack_start(self.RC_box1, True, True, 0)
        rc1_box.pack_start(self.RC_box1_adv, True, True, 0)
        self.builder.get_object("rc1_aligment").add(rc1_box)

        self.RC_box2 = ReactionCoordinateBox(self.main)
        self.RC_box2_adv = AdvancedReactionCoordinateBox(main=self.main, liststore=self.rc_liststore2)
        rc2_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        rc2_box.pack_start(self.RC_box2, True, True, 0)
        rc2_box.pack_start(self.RC_box2_adv, True, True, 0)
        self.builder.get_object("rc2_aligment").add(rc2_box)
        self.build_advanced_treeviews()

        # Optimizer methods combobox
        self.method_store = Gtk.ListStore(str)
        # . 2026-10-24: same order as self.opt_methods (the index picks the optimizer)
        methods = ["Conjugate Gradient", "Steepest Descent", "L-BFGS", "Quasi-Newton", "FIRE"]
        for method in methods:
            self.method_store.append([method])
        self.methods_combo = self.builder.get_object("combobox_methods")
        self.methods_combo.set_model(self.method_store)
        renderer_text = Gtk.CellRendererText()
        self.methods_combo.pack_start(renderer_text, True)
        self.methods_combo.add_attribute(renderer_text, "text", 0)
        self.methods_combo.set_active(0)

        # Coordinates combobox
        self.box_coordinates = self.builder.get_object("box_coordinates")
        self.combobox_starting_coordinates = CoordinatesComboBox()
        self.box_coordinates.pack_start(
            self.combobox_starting_coordinates, False, False, 0
        )
        self._starting_coordinates_model_update(init=True)
        size = len(self.main.vobject_liststore_dict[self.main.p_session.active_id])
        self.combobox_starting_coordinates.set_active(size - 1)

        # Folder chooser
        self.folder_chooser_button = FolderChooserButton(
            main=self.main, sel_type="folder", home=self.home
        )
        self.builder.get_object("folder_chooser_box").pack_start(
            self.folder_chooser_button.btn, True, True, 0
        )
        if self.main.p_session.psystem[self.p_session.active_id]:
            folder = (
                self.main.p_session.psystem[self.p_session.active_id].e_working_folder
                or os.environ.get("HOME")
            )
            self.folder_chooser_button.set_folder(folder=folder)

        # Trajectory name
        if self.p_session.psystem[self.p_session.active_id]:
            output_name = self.p_session.get_output_filename_from_system(self.sym_tag)
            self.builder.get_object("traj_name").set_text(output_name)



        # Buttons
        self.builder.get_object("button_cancel").connect("clicked", self.close_window)
        self.builder.get_object("button_export").connect("clicked", self.on_btn_export)
        self.builder.get_object("checkbtn_TS-centered_mode").connect(
            "toggled", self.change_check_button_TS_centered_mode
        )
        self.builder.get_object("checkbtn_advanced_mode").connect(
            "toggled", self.on_advanced_mode_toggled
        )

        self.change_check_button_reaction_coordinate(None)

        self.window.show_all()
        # Configure RC boxes
        self.RC_box1.set_rc_mode(rc_mode=0)
        self.RC_box2.set_rc_mode(rc_mode=0)
        self.RC_box1.set_rc_type(0)
        self.RC_box2.set_rc_type(0)
        self.RC_box1_adv.set_rc_mode(rc_mode=0)
        self.RC_box2_adv.set_rc_mode(rc_mode=0)

        self.builder.get_object("checkbtn_advanced_mode").set_active(advanced)
        self.on_advanced_mode_toggled(None)
        self.Visible = True

    def close_window(self, *args) -> None:
        """Close the PES window."""
        self.window.destroy()
        self.Visible = False

    def change_check_button_TS_centered_mode(self, widget: Gtk.ToggleButton) -> None:
        """Enable/disable TS-centered mode."""
        active = self.builder.get_object("checkbtn_TS-centered_mode").get_active()
        mode = 1 if active else 0
        self.RC_box1.set_rc_mode(rc_mode=mode)
        self.RC_box2.set_rc_mode(rc_mode=mode)

    def change_check_button_reaction_coordinate(self, widget):
        """Enable/disable second reaction coordinate."""
        active = self.builder.get_object("label_check_button_reaction_coordinate2").get_active()
        self.RC_box2.set_sensitive(active)
        self.RC_box2_adv.set_sensitive(active)
        self.builder.get_object("n_CPUs_spinbutton").set_sensitive(active)
        self.builder.get_object("n_CPUs_label").set_sensitive(active)

    def on_advanced_mode_toggled(self, widget) -> None:
        """Switches both RC boxes between "simple" (fixed-shape) and
        "advanced" (weighted distance list) mode."""
        advanced = self.builder.get_object("checkbtn_advanced_mode").get_active()

        self.RC_box1.set_visible(not advanced)
        self.RC_box1_adv.set_visible(advanced)
        self.RC_box2.set_visible(not advanced)
        self.RC_box2_adv.set_visible(advanced)

        # TS-centered mode has no meaning for the advanced (weighted-list)
        # RC, and Advanced_Relaxed_Surface_Scan's own backend doesn't
        # implement it either (see p_methods/surface_scan.py --
        # _is_ts_centered=True combined with RC2 set is a silent no-op
        # there). Hide it in advanced mode -- same as the old standalone
        # advanced window did -- and force it off so a stale checked
        # state left over from simple mode can't leak into an advanced run.
        ts_checkbtn = self.builder.get_object("checkbtn_TS-centered_mode")
        ts_checkbtn.set_visible(not advanced)
        if advanced:
            ts_checkbtn.set_active(False)

    def build_advanced_treeviews(self) -> None:
        """Builds the two weighted-distance-list treeviews backing the
        "advanced" RC boxes (ported from the old standalone
        AdvancedPotentialEnergyScanWindow -- see
        AdvancedReactionCoordinateBox.get_rc_data for the row shape)."""
        self.treeview1 = Gtk.TreeView(model=self.rc_liststore1)
        self.treeview2 = Gtk.TreeView(model=self.rc_liststore2)

        columns = {
            "atm1": 0,
            "idx1": 1,
            "atm2": 2,
            "idx2": 3,
            "weight": 4,
            "dist": 5,
        }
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

    def on_key_press(self, widget, event):
        """Deletes the selected row of an advanced RC treeview on Delete."""
        if event.keyval == Gdk.KEY_Delete:
            selection = widget.get_selection()
            model, treeiter = selection.get_selected()
            if treeiter is not None:
                model.remove(treeiter)
            return True
        return False

    def on_row_inserted(self, model, path, iter):
        """Function doc"""
        if model is self.rc_liststore1:
            self.RC_box1_adv.refresh_dmininum()
        else:
            self.RC_box2_adv.refresh_dmininum()

    def on_row_deleted(self, model, path):
        """Function doc"""
        if model is self.rc_liststore1:
            self.RC_box1_adv.refresh_dmininum()
        else:
            self.RC_box2_adv.refresh_dmininum()

    def on_cell_edited1(self, widget, path, new_text, column_index):
        """Function doc"""
        self.rc_liststore1[path][column_index] = new_text

    def on_cell_edited2(self, widget, path, new_text, column_index):
        """Function doc"""
        self.rc_liststore2[path][column_index] = new_text

    def run_dialog(self, text = None, secondary_text = None):
        """Show error dialog."""
        if text is None:
             text="Folder not found"

        secondary_text = secondary_text or (
            "The folder you have selected does not appear to be valid. "
            "Please select a different folder or create a new one."
        )
        dialog = Gtk.MessageDialog(
            transient_for=dialog_parent(self.main),
            message_type=Gtk.MessageType.ERROR,
            buttons=Gtk.ButtonsType.OK,
            text=text,
        )
        dialog.format_secondary_text(secondary_text)
        dialog.run()
        dialog.destroy()

    def run_scan(self, button: Gtk.Button) -> None:
        """Collect parameters and launch PES scan."""
        parameters = self.get_parameters()
        pprint.pprint(parameters)

        if not os.path.exists(parameters["folder"]):
            self.run_dialog()
            return

        traj_path = os.path.join(parameters["folder"], parameters["traj_folder_name"] + ".ptGeo")
        if os.path.exists(traj_path):
            self.run_dialog(
                text="Trajectory name not valid!",
                secondary_text="Please provide a new trajectory name as the specified folder already exists",
            )
            return

        # Save last run parameters
        self.last_parameters = parameters.copy()

        self.p_session.run_simulation(parameters=parameters)

    def get_parameters(self) -> dict:
        """Extract user-defined PES scan parameters from GUI."""
        advanced = self.builder.get_object("checkbtn_advanced_mode").get_active()

        parameters: dict = {
            "simulation_type": "Advanced_Relaxed_Surface_Scan" if advanced else "Relaxed_Surface_Scan",
            "logFrequency": 50,
        }
        parameters["optimizer"] = self.opt_methods[self.methods_combo.get_active()]
        parameters["folder"] = self.folder_chooser_button.get_folder()
        parameters["maximumIterations"] = float(
            self.builder.get_object("entry_max_int").get_text()
        )
        parameters["rmsGradientTolerance"] = float(
            self.builder.get_object("entry_rmsd_tol").get_text()
        )
        parameters["traj_folder_name"] = self.builder.get_object("traj_name").get_text()
        parameters["vobject_name"] = self.builder.get_object("traj_name").get_text()

        vobject_id = self.combobox_starting_coordinates.get_vobject_id()
        vobject = self.main.vm_session.vm_objects_dic[vobject_id]
        parameters['obj1_key6'] = vobject.key6

        self.main.p_session.set_psystem_coordinates_from_vobject(vobject)
        parameters["initial_coordinates"] = vobject.name

        # TS-centered mode isn't available in advanced mode (hidden/forced
        # off -- see on_advanced_mode_toggled).
        ts_mode = False if advanced else self.builder.get_object("checkbtn_TS-centered_mode").get_active()
        parameters["_is_ts_centered"] = ts_mode

        rc_box1 = self.RC_box1_adv if advanced else self.RC_box1
        rc_box2 = self.RC_box2_adv if advanced else self.RC_box2
        parameters["RC1"] = rc_box1.get_rc_data(ts_mode)

        if self.builder.get_object("label_check_button_reaction_coordinate2").get_active():
            parameters["RC2"] = rc_box2.get_rc_data(ts_mode)
            parameters["NmaxThreads"] = int(
                self.builder.get_object("n_CPUs_spinbutton").get_value()
            )
            parameters["traj_type"] = "pklfolder2D"
        else:
            parameters["RC2"] = None
            parameters["NmaxThreads"] = 1
            parameters["traj_type"] = "pklfolder"

        return parameters

    def _starting_coordinates_model_update(self, init: bool = False) -> None:
        """Update coordinates combobox model."""
        e_id = self.main.p_session.active_id
        model = self.main.vobject_liststore_dict[e_id]
        self.combobox_starting_coordinates.set_model(model)
        if model:
            self.combobox_starting_coordinates.set_active(len(model) - 1)

    def update(self, parameters = None) -> None:
        """Refresh window contents when system state changes."""
        
        if self.Visible:
            self._starting_coordinates_model_update()
            self.update_working_folder_chooser()
            if self.p_session.psystem[self.p_session.active_id]:
                output_name = self.p_session.get_output_filename_from_system(self.sym_tag)
                self.builder.get_object("traj_name").set_text(output_name)

    def update_working_folder_chooser(self, folder = None) -> None:
        """Update folder chooser button to current working folder."""
        if folder:
            self.folder_chooser_button.set_folder(folder=folder)
        else:
            folder = self.main.p_session.psystem[self.main.p_session.active_id].e_working_folder
            if folder:
                self.folder_chooser_button.set_folder(folder=folder)

    def on_btn_export(self, widget: Gtk.Button) -> None:
        """Export PES setup as script."""
        parameters = self.get_parameters()
        parameters.pop("vobject_name", None)
        ExportScriptDialog(self.main, parameters=parameters)

    def restore_the_parameters_to_the_window(self, parameters = None) -> None:
        """
        Reapply previously used scan parameters back into the GUI.
        If parameters are not provided, use the last stored ones.
        """
        pprint.pprint(parameters)
        if parameters is None:
            parameters = self.last_parameters

        if not parameters:
            dprint("No previous PES scan parameters available to rerun.")
            return

        advanced = parameters.get("simulation_type") == "Advanced_Relaxed_Surface_Scan"
        self.builder.get_object("checkbtn_advanced_mode").set_active(advanced)
        self.on_advanced_mode_toggled(None)

        #--------------------------------------------------------------
        self.combobox_starting_coordinates.set_active(parameters['cb1_active'])
        #--------------------------------------------------------------

        # Optimizer
        opt_map = {v: k for k, v in self.opt_methods.items()}
        self.methods_combo.set_active(opt_map.get(parameters["optimizer"], 0))

        # Numeric fields
        self.builder.get_object("entry_max_int").set_text(
            str(parameters["maximumIterations"])
        )
        self.builder.get_object("entry_rmsd_tol").set_text(
            str(parameters["rmsGradientTolerance"])
        )
        self.builder.get_object("traj_name").set_text(parameters["traj_folder_name"])

        # Folder chooser
        self.folder_chooser_button.set_folder(parameters["folder"])

        # TS-centered mode (simple mode only -- see on_advanced_mode_toggled)
        if not advanced:
            self.builder.get_object("checkbtn_TS-centered_mode").set_active(
                parameters.get("_is_ts_centered", False)
            )

        # Reaction coordinates
        rc_box1 = self.RC_box1_adv if advanced else self.RC_box1
        rc_box2 = self.RC_box2_adv if advanced else self.RC_box2

        if parameters.get("RC1"):
            if advanced:
                self._restore_advanced_rc_data(rc_box1, self.rc_liststore1, parameters["RC1"])
            else:
                rc_box1.set_rc_data(parameters["RC1"])
        if parameters.get("RC2"):
            self.builder.get_object("label_check_button_reaction_coordinate2").set_active(True)
            if advanced:
                self._restore_advanced_rc_data(rc_box2, self.rc_liststore2, parameters["RC2"])
            else:
                rc_box2.set_rc_data(parameters["RC2"])
            self.builder.get_object("n_CPUs_spinbutton").set_value(
                parameters.get("NmaxThreads", 1)
            )
        else:
            self.builder.get_object("label_check_button_reaction_coordinate2").set_active(False)

    def _restore_advanced_rc_data(self, rc_box, liststore, data) -> None:
        """Repopulates an AdvancedReactionCoordinateBox's weighted-distance
        table and summary fields from a previously saved RC1/RC2 dict (see
        AdvancedReactionCoordinateBox.get_rc_data for the shape)."""
        liststore.clear()
        for row in data.get("RC", []):
            liststore.append(list(row))
        rc_box.builder.get_object("entry_dmin_coord1").set_text(str(data.get("dminimum", 0.0)))
        rc_box.builder.get_object("entry_nsteps1").set_text(str(data.get("nsteps", 0)))
        rc_box.builder.get_object("entry_FORCE_coord1").set_text(str(data.get("force_constant", 0.0)))
        step_size_entry = rc_box.builder.get_object("entry_step_size1")
        if step_size_entry:
            step_size_entry.set_text(str(data.get("dincre", 0.0)))




class PotentialEnergyScanWindow_old():

    
    def __init__(self, main = None):
        """ Class initialiser """
        self.main                = main
        self.home                = main.home
        self.p_session           = self.main.p_session
        self.vm_session          = main.vm_session
        self.Visible             =  False        
        self.residue_liststore   = Gtk.ListStore(str, str, str)
        self.opt_methods = { 0 : 'ConjugatedGradient',
                             1 : 'SteepestDescent'   ,
                             2 : 'LFBGS'             ,
                             3 : 'QuasiNewton'       ,
                             4 : 'FIRE'              }
        
        self.sym_tag = 'PES_scan'

    def open_window (self):
        """ Function doc """
        if self.Visible  ==  False:
            self.builder = Gtk.Builder()
            self.builder.add_from_file(os.path.join(self.home,'src/gui/windows/simulation/PES_scan_window.glade'))
            self.builder.connect_signals(self)
            #
            self.window = self.builder.get_object('pes_scan_window')
            self.window.set_title('Reaction Coordinate Scans')
            make_independent(self.window)
            
         
            ##'''--------------------------------------------------------------------------------------------'''
            self.RC_box1 = ReactionCoordinateBox(self.main)
            self.builder.get_object('rc1_aligment').add(self.RC_box1)
            self.RC_box2 = ReactionCoordinateBox(self.main)
            self.builder.get_object('rc2_aligment').add(self.RC_box2)
            #'''--------------------------------------------------------------------------------------------'''
            

            #-----------------------------------------------------------------------------------------------
            #                                   CB       -        M E T H O D S
            #'''--------------------------------------------------------------------------------------------'''
            self.method_store = Gtk.ListStore(str)
            methods = [ "Conjugate Gradient" ,
                        "FIRE"               ,
                        "L-BFGS"             ,
                        "Steepest Descent"   ]
            
            for method in methods:
                self.method_store.append([method])
            
            self.methods_combo = self.builder.get_object('combobox_methods')
            self.methods_combo.set_model(self.method_store)
            self.methods_combo.set_model(self.method_store)
            renderer_text = Gtk.CellRendererText()
            self.methods_combo.pack_start(renderer_text, True)
            self.methods_combo.add_attribute(renderer_text, "text", 0)
            self.methods_combo.set_active(0)                     
            #'''--------------------------------------------------------------------------------------------'''
            
            
            #----------------------------------------------------------------------------------------------
            self.box_coordinates = self.builder.get_object('box_coordinates')
            self.combobox_starting_coordinates = CoordinatesComboBox() #self.builder.get_object('coordinates_combobox')
            #self.combobox_starting_coordinates.connect("changed", self.on_name_combo_changed)
            self.box_coordinates.pack_start(self.combobox_starting_coordinates, False, False, 0)
            self._starting_coordinates_model_update(init = True)
            #----------------------------------------------------------------------------------------------
            
            size = len(self.main.vobject_liststore_dict[self.main.p_session.active_id])
            self.combobox_starting_coordinates.set_active(size-1)
            
            
            '''--------------------------------------------------------------------------------------------'''     
            self.folder_chooser_button = FolderChooserButton(main =  self.main, sel_type = 'folder', home =  self.home)
            self.builder.get_object('folder_chooser_box').pack_start(self.folder_chooser_button.btn, True, True, 0)
            system_id      = self.p_session.active_id
            
            #------------------------------------------------------------------------------------------------
            if self.main.p_session.psystem[self.p_session.active_id]:
                if self.main.p_session.psystem[self.p_session.active_id].e_working_folder == None:
                    folder = HOME
                else:
                    folder = self.main.p_session.psystem[self.p_session.active_id].e_working_folder
                self.folder_chooser_button.set_folder(folder = folder)
            #------------------------------------------------------------------------------------------------
            
            
            #------------------------------------------------------------------------------------------------
            if  self.p_session.psystem[self.p_session.active_id]:
                output_name = self.p_session.get_output_filename_from_system(self.sym_tag)
                self.builder.get_object('traj_name').set_text(output_name)
            else:
                pass
            #------------------------------------------------------------------------------------------------
            

            self.window.show_all()
            
            # - - - - - - - - - - - - - - - - - - - - - - -
            # means that normal scan, not TS-centered mode
            self.RC_box1.set_rc_mode (rc_mode = 0)
            self.RC_box2.set_rc_mode (rc_mode = 0)
            # - - - - - - - - - - - - - - - - - - - - - - -
            
            
            
            self.change_check_button_reaction_coordinate (None)
            

            self.builder.get_object('button_cancel').connect('clicked', self.close_window)
            self.builder.get_object('button_export').connect('clicked', self.on_btn_export)
            self.builder.get_object('checkbtn_TS-centered_mode').connect('toggled', self.change_check_button_TS_centered_mode)
            #self.builder.get_object('checkbtn_TS-centered_mode').hide()
            
            # - - - - - - - - - - - - - - - - - - - - - - -
            # setting the rc type as "simple distance" 
            self.RC_box1.set_rc_type(0)
            self.RC_box2.set_rc_type(0)
            # - - - - - - - - - - - - - - - - - - - - - - -
            
            self.Visible  = True

        else:
            self.window.present()
            
    def close_window (self, button, data  = None):
        """ Function doc """
        self.window.destroy()
        self.Visible    =  False
    

    def change_check_button_TS_centered_mode (self, widget):
        """ Function doc """
        #print('aqui')
        if self.builder.get_object('checkbtn_TS-centered_mode').get_active():
            # - - - - - - - - - - - - - - - - - - - - - - -
            # means that normal scan, not TS-centered mode
            self.RC_box1.set_rc_mode (rc_mode = 1)
            self.RC_box2.set_rc_mode (rc_mode = 1)
            # - - - - - - - - - - - - - - - - - - - - - - -
        else:
            # - - - - - - - - - - - - - - - - - - - - - - -
            # means that normal scan, not TS-centered mode
            self.RC_box1.set_rc_mode (rc_mode = 0)
            self.RC_box2.set_rc_mode (rc_mode = 0)
            # - - - - - - - - - - - - - - - - - - - - - - -

    def change_check_button_reaction_coordinate (self, widget):
        """ Function doc """
        #radiobutton_bidimensional = self.builder.get_object('radiobutton_bidimensional')
        if self.builder.get_object('label_check_button_reaction_coordinate2').get_active():
            self.RC_box2.set_sensitive(True)
            self.builder.get_object('n_CPUs_spinbutton').set_sensitive(True)
            self.builder.get_object('n_CPUs_label').set_sensitive(True)
        else:
            self.RC_box2.set_sensitive(False)
            self.builder.get_object('n_CPUs_spinbutton').set_sensitive(False)
            self.builder.get_object('n_CPUs_label')     .set_sensitive(False)


    def run_dialog (self, text = None, secondary_text = None):
        """ Function doc """
        
        if text == None:
            text="Folder not found"
        if secondary_text == None:
            secondary_text = "The folder you have selected does not appear to be valid. Please select a different folder or create a new one."
        
        dialog = Gtk.MessageDialog(
                    transient_for=dialog_parent(self.main),
                    message_type=Gtk.MessageType.ERROR,
                    buttons=Gtk.ButtonsType.OK,
                    text=text,
                    )
        dialog.format_secondary_text(secondary_text)
        dialog.run()
        dialog.destroy()

    #======================================================================================
    def run_scan(self,button):
        parameters = self.get_parameters()
        
        pprint.pprint(parameters)

        '''    
        # Create a PrettyPrinter instance
        pp = pprint.PrettyPrinter(indent=4)
        # Format the dictionary using pformat
        formatted_data = pp.pformat(parameters)

        # Write the formatted string to a text file
        with open('output.txt', 'w') as file:
            file.write(formatted_data)
        '''
        
        isExist = os.path.exists(parameters['folder'])
        if isExist:
            pass
        else:
            self.run_dialog()
            return None
        
        
        isExist = os.path.exists(os.path.join( parameters['folder'], parameters['traj_folder_name']+".ptGeo"))
        if isExist:

            self.run_dialog(text = 'Trajectory name not valid!', secondary_text ='Please provide a new trajectory name as the specified folder already exists' )
            return None
        else:
            pass
        
        #here!
        self.p_session.run_simulation( parameters = parameters )
       
    
    def get_parameters (self):
        """ Function doc """
        '''
        Get infotmation 
        '''         
        parameters = {"simulation_type":"Relaxed_Surface_Scan"             ,
                      #"ndim":1                                             ,
                      #"dialog":True                                        ,                      
                      #"system":self.p_session.psystem[self.p_session.active_id],
                      #"system_name":self.p_session.psystem[self.p_session.active_id].label,
                      #"initial_coordinates": None                          ,                       
                      #"traj_type":'pklfolder'                              ,
                      #"second_coordinate": False                           ,
                      #"ATOMS_RC1":None                                     ,
                      #"ATOMS_RC2":None                                     ,
                      #"ATOMS_RC1_NAMES":None                               ,
                      #"ATOMS_RC2_NAMES":None                               ,                      
                      #"nsteps_RC1":0                                       ,
                      #"nsteps_RC2":0                                       ,
                      #"force_constant_1":4000.0                            ,
                      #"force_constant_2":4000.0                            ,
                      #'maximumIterations':1000                                 ,
                      #"dincre_RC1":0.1                                     ,
                      #"dincre_RC2":0.1                                     ,
                      #"dminimum_RC1":0.0                                   ,
                      #"dminimum_RC2":0.0                                   ,
                      #"sigma_pk1pk3_rc1":1.0                               ,
                      #"sigma_pk3pk1_rc1":-1.0                              ,
                      #"sigma_pk1pk3_rc2":1.0                               ,
                      #"sigma_pk3pk1_rc2":-1.0                              ,
                      #"rc_type_1":"simple_distance"                        ,
                      #"rc_type_2":"simple_distance"                        ,
                      #"adaptative":False                                   , 
                      #"save_format":".dcd"                                 ,
                      #'rmsGradientTolerance':0.1                                    ,
                      #"optimizer":"ConjugatedGradient"                     ,
                      #"MC_RC1":False                                       ,
                      #"MC_RC2":False                                       ,
                      "logFrequency":50                                   ,
                      #"contour_lines":10                                   ,
                      #"NmaxThreads":1                                      ,
                      #"show":False                                         
                      }
        
        parameters["optimizer"]        = self.opt_methods[self.methods_combo.get_active()]
        parameters["folder"]           = self.folder_chooser_button.get_folder()        
        parameters['maximumIterations']    = float(self.builder.get_object('entry_max_int').get_text() )
        parameters['rmsGradientTolerance']      = float(self.builder.get_object('entry_rmsd_tol').get_text() )
        parameters["traj_folder_name"] = self.builder.get_object('traj_name').get_text()        
        parameters["vobject_name"]     = self.builder.get_object('traj_name').get_text()        
        

        
        vobject_id = self.combobox_starting_coordinates.get_vobject_id()
        vobject = self.main.vm_session.vm_objects_dic[vobject_id]
        '''This function imports the coordinates of a vobject into the dynamo system in memory.'''
        self.main.p_session.set_psystem_coordinates_from_vobject(vobject)
        #----------------------------------------------------------------------------------               
        parameters["initial_coordinates"] = vobject.name
        #----------------------------------------------------------------------------------               
                

        # Check if the TS-centered mode is active.
        if self.builder.get_object('checkbtn_TS-centered_mode').get_active():
            _is_ts_centered = True
            parameters["_is_ts_centered"] = True
        else:
            _is_ts_centered = False
            parameters["_is_ts_centered"] = False
            
        parameters["RC1"] = self.RC_box1.get_rc_data(_is_ts_centered)
        
        if self.builder.get_object('label_check_button_reaction_coordinate2').get_active():
            parameters["RC2"] = self.RC_box2.get_rc_data(_is_ts_centered)
            
            parameters["NmaxThreads"] =  int(self.builder.get_object('n_CPUs_spinbutton').get_value())
            parameters["traj_type"]   = 'pklfolder2D'
        else:
            parameters["RC2"] = None
            parameters["NmaxThreads"] = 1
            parameters["traj_type"]   = 'pklfolder'
        
        return parameters


    def _starting_coordinates_model_update (self, init = False):
        """ Function doc """
        #------------------------------------------------------------------------------------
        '''The combobox accesses, according to the id of the active system, 
        listostore of the dictionary object_list state_dict'''
        if self.Visible:

            e_id = self.main.p_session.active_id 
            self.combobox_starting_coordinates.set_model(self.main.vobject_liststore_dict[e_id])
            #------------------------------------------------------------------------------------
            size = len(self.main.vobject_liststore_dict[e_id])
            self.combobox_starting_coordinates.set_active(size-1)
            #------------------------------------------------------------------------------------
        else:
            if init:
                e_id = self.main.p_session.active_id 
                self.combobox_starting_coordinates.set_model(self.main.vobject_liststore_dict[e_id])
                #------------------------------------------------------------------------------------
                size = len(self.main.vobject_liststore_dict[e_id])
                self.combobox_starting_coordinates.set_active(size-1)
                #------------------------------------------------------------------------------------
            else:
                pass
        

    def update (self, parameters = None):
        """ Function doc """
        self._starting_coordinates_model_update()
        if self.Visible:
            self.update_working_folder_chooser()
            #------------------------------------------------------------------------------------------------
            if  self.p_session.psystem[self.p_session.active_id]:
                output_name = self.p_session.get_output_filename_from_system(self.sym_tag)
                self.builder.get_object('traj_name').set_text(output_name)
            else:
                pass
            #------------------------------------------------------------------------------------------------

    def update_working_folder_chooser (self, folder = None):
        """ Function doc """
        if folder:
            #print('update_working_folder_chooser')
            self.folder_chooser_button.set_folder(folder = folder)
        else:
            
            folder = self.main.p_session.psystem[self.main.p_session.active_id].e_working_folder
            if folder:
                self.folder_chooser_button.set_folder(folder = folder)
            else:
                pass


    def on_btn_export (self, widget):
        """ Function doc """

        parameters = self.get_parameters()
        parameters.pop('vobject_name')
        export_dialog =  ExportScriptDialog(self.main, parameters = parameters)


    def restore_the_parameters_to_the_window(self, parameters):
        """
        Restore exported parameters into the GTK window.
        """

        # ---------------------------------------------------------------
        # Select optimization method
        e_id = parameters['system']

        
        # Invert the opt_methods dictionary to get tag -> key
        self.opt_tags = {value: key for key, value in self.opt_methods.items()}

        
        # Set the optimizer method in the combo box
        optimizer_key = self.opt_tags.get(parameters['optimizer'])
        if optimizer_key is not None:
            self.methods_combo.set_active(optimizer_key)

        # ---------------------------------------------------------------
        # Configure basic parameters
        self.builder.get_object('entry_log_frequence').set_text(
            str(parameters['logFrequency'])
        )
        self.builder.get_object('entry_max_int').set_text(
            str(parameters['maximumIterations'])
        )
        self.builder.get_object('entry_rmsd_tol').set_text(
            str(parameters['rmsGradientTolerance'])
        )


        parameters["optimizer"]        = self.opt_methods[self.methods_combo.get_active()]
        parameters["folder"]           = self.folder_chooser_button.get_folder()        
        parameters['maximumIterations']    = float(self.builder.get_object('entry_max_int').get_text() )
        parameters['rmsGradientTolerance']      = float(self.builder.get_object('entry_rmsd_tol').get_text() )
        parameters["traj_folder_name"] = self.builder.get_object('traj_name').get_text()        
        parameters["vobject_name"]     = self.builder.get_object('traj_name').get_text()        
        

        
        vobject_id = self.combobox_starting_coordinates.get_vobject_id()
        vobject = self.main.vm_session.vm_objects_dic[vobject_id]
        '''This function imports the coordinates of a vobject into the dynamo system in memory.'''
        self.main.p_session.set_psystem_coordinates_from_vobject(vobject)
        #----------------------------------------------------------------------------------               
        parameters["initial_coordinates"] = vobject.name
        #----------------------------------------------------------------------------------   






def get_distance (vobject, index1, index2):
    """ Function doc """
    dprint( index1, index2)
    atom1 = vobject.atoms[index1]
    atom2 = vobject.atoms[index2]
    a1_coord = atom1.coords()
    a2_coord = atom2.coords()
    
    dx = a1_coord[0] - a2_coord[0]
    dy = a1_coord[1] - a2_coord[1]
    dz = a1_coord[2] - a2_coord[2]
    dist = (dx**2+dy**2+dz**2)**0.5
    dprint('distance a1 - a2:', dist)
    return dist
#===========================================================
def get_angle (vobject, index1, index2, index3):
    """ Function doc """
#===========================================================
def get_dihedral (vobject, index1, index2, index3, index4):
    """ Function doc """
#===========================================================
def compute_sigma_a1_a3 (vobject, index1, index3):

    """ example:
        pk1 ---> pk2 ---> pk3
         N  ---   H  ---  O	    
         
         where H is the moving atom
         calculation only includes N and O ! 
    """
    periodic_table = vobject.vm_session.periodic_table 
    atom1 = vobject.atoms[index1]
    atom3 = vobject.atoms[index3]
    
    symbol1 = atom1.symbol
    symbol3 = atom3.symbol    
    
    mass1 = periodic_table.get_atomic_mass(symbol1)
    mass3 = periodic_table.get_atomic_mass(symbol3)
    #mass1 = atomic_dic[symbol1][4]
    #mass3 = atomic_dic[symbol3][4]
    dprint(atom1.name, symbol1, mass1)
    dprint(atom3.name, symbol3, mass3)

    ##pk1_name
    ##pk3_name
    #mass1 = atomic_dic[pk1_name][4]
    #mass3 = atomic_dic[pk3_name][4]
    #
    sigma_pk1_pk3 =  mass1/(mass1+mass3)
    dprint ("sigma_pk1_pk3: ",sigma_pk1_pk3)
    #
    sigma_pk3_pk1 =  mass3/(mass1+mass3)
    sigma_pk3_pk1 = sigma_pk3_pk1*-1
    #
    dprint ("sigma_pk3_pk1: ", sigma_pk3_pk1)
    return(sigma_pk1_pk3, sigma_pk3_pk1)
