#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Prepare CHARMM System window
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Maintainer:
#      Fernando Bachega <ferbachega@gmail.com> or <easyhybrid3@gmail.com>
#
#  Description:
#      System > Force Field > Define Force Field > Prepare CHARMM System.
#      A trimmed sibling of prepare_opls_system.py: same residue table,
#      protonation editing, rebuild/truncate choice and Replace-this-system/
#      New-system/Undo machinery, but no ligand tab and no solvation step --
#      pDynamo3's native CHARMM parameter set (c36a2, see pdynamo/charmm/
#      prep.py) only covers the 20 standard amino acids, water and Na/K/Cl;
#      a residue outside that scope is reported and blocks preparation
#      instead of being parametrized.
#

import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk, GLib

import os
import threading
import traceback

from gui.widgets.custom_widgets import SystemComboBox
from gui.widgets.custom_widgets import CoordinatesComboBox
from gui.widgets.custom_widgets import FolderChooserButton
from gui.widgets.custom_widgets import ParameterSetComboBox


_VARIANT_TEXT = { None                 : "default",
                  "Delta Protonated"   : "HID (delta)",
                  "Epsilon Protonated" : "HIE (epsilon)",
                  "Doubly Protonated"  : "HIP (+1)",
                  "Deprotonated"       : "deprotonated",
                  "Protonated"         : "protonated",
                  "Neutral"            : "neutral" }

_FILTERS = [ ( "all", "All residues" ), ( "attention", "Needs attention" ),
             ( "titratable", "Titratable (HIS/ASP/GLU/LYS/CYS)" ), ( "unsupported", "Unsupported (no CHARMM template)" ) ]

( _COL_INDEX, _COL_LABEL, _COL_KIND, _COL_STATUS, _COL_VARIANT, _COL_EDITABLE, _COL_ATTENTION ) = range ( 7 )


class PrepareCHARMMSystemWindow:
    """ "Prepare CHARMM System" window. """

    def __init__ ( self, main = None ):
        self.main       = main
        self.vm_session = main.vm_session
        self.p_session  = main.p_session
        self.home       = main.home
        self.Visible    = False
        self.analysis   = None
        self.running    = False
        self._undo      = None        # ( e_id, old system, vobject ) of the last replacement
        self._run_target = None       # e_id to replace in the running preparation (None = new system)

    #-------------------------------------------------------------------------
    #  W I N D O W   L I F E C Y C L E
    #-------------------------------------------------------------------------
    def open_window ( self ):
        if self.Visible:
            self.window.present ( )
            return
        self.builder = Gtk.Builder ( )
        self.builder.add_from_file ( os.path.join ( self.home, 'src/gui/windows/setup/prepare_charmm_system_window.glade' ) )
        self.builder.connect_signals ( self )
        self.window = self.builder.get_object ( 'window' )

        get = self.builder.get_object
        self.treeview          = get ( 'treeview_residues' )
        self.combo_filter      = get ( 'combo_filter' )
        self.label_count       = get ( 'label_count' )
        self.label_summary     = get ( 'label_summary' )
        self.label_status      = get ( 'label_status' )
        self.spinner           = get ( 'spinner' )
        self.button_run        = get ( 'button_run' )
        self.button_analyze    = get ( 'button_analyze' )
        self.radio_rebuild     = get ( 'radio_rebuild' )
        self.radio_truncate    = get ( 'radio_truncate' )
        self.entry_system_name = get ( 'entry_system_name' )
        self.checkbox_open_parameters = get ( 'checkbox_open_parameters' )

        # . system / coordinates / folder widgets
        self.combobox_systems = SystemComboBox ( self.main )
        self.combobox_systems.connect ( "changed", self.on_combobox_systems_changed )
        get ( 'box_system' ).pack_start ( self.combobox_systems, False, False, 0 )
        self.coordinates_combobox = CoordinatesComboBox ( )
        get ( 'box_coordinates' ).pack_start ( self.coordinates_combobox, False, False, 0 )
        self.work_folder_chooser = FolderChooserButton ( self.main, 'folder', self.home )
        get ( 'box_work_folder' ).pack_start ( self.work_folder_chooser.btn, False, False, 0 )
        from ehbackend.charmm import prep
        self.parameter_set_box = ParameterSetComboBox ( self.window, prep.list_parameter_sets,
                                                         prep.validate_parameter_set_folder, default = prep.DEFAULT_PARAMETER_SET )
        get ( 'box_parameter_set' ).pack_start ( self.parameter_set_box, True, True, 0 )

        # . residue table
        self._build_residue_table ( )
        self._build_target_bar ( )
        for key, text in _FILTERS:
            self.combo_filter.append ( key, text )
        self.combo_filter.set_active ( 0 )

        if self.p_session.psystem:
            self.combobox_systems.set_active_system ( e_id = self.p_session.active_id )
        self.window.show_all ( )
        self.spinner.hide ( )
        self.button_undo.set_sensitive ( self._undo is not None )
        self.window.connect ( 'destroy', self.close_window )
        self.Visible = True

    def close_window ( self, button = None, data = None ):
        if not self.Visible: return
        self.window.destroy ( )
        self.Visible  = False
        self.analysis = None

    #-------------------------------------------------------------------------
    #  R E S U L T :   R E P L A C E   O R   N E W   S Y S T E M
    #-------------------------------------------------------------------------
    def _build_target_bar ( self ):
        """ "Result: (o) New system ( ) Replace this system  [Undo]" before Close/Prepare. """
        bar = self.button_run.get_parent ( )
        self.radio_new     = Gtk.RadioButton.new_with_label_from_widget ( None, "New system" )
        self.radio_replace = Gtk.RadioButton.new_with_label_from_widget ( self.radio_new, "Replace this system" )
        self.button_undo   = Gtk.Button ( label = "Undo replace" )
        self.button_undo.set_tooltip_text ( "Put back the system as it was before the last replacement." )
        self.button_undo.connect ( "clicked", self.on_button_undo_clicked )
        widgets = [ Gtk.Label ( label = "Result:" ), self.radio_new, self.radio_replace, self.button_undo ]
        position = [ c for c in bar.get_children ( ) ].index ( self.builder.get_object ( 'button_cancel' ) )
        for k, widget in enumerate ( widgets ):
            bar.pack_start ( widget, False, False, 0 )
            bar.reorder_child ( widget, position + k )
        self.label_name = self.builder.get_object ( 'grid_output' ).get_child_at ( 0, 1 )
        self.radio_replace.connect ( "toggled", self._on_target_toggled )

    def _update_target ( self, system_id ):
        """ Replacement allowed when the system has a single coordinate object.
            The default is always a new system. """
        from util import system_remap
        system = self.p_session.psystem.get ( system_id )
        if system is None: return
        history = system_remap.system_history ( self.main, system_id )
        allowed = history['n_objects'] <= 1
        prepared = getattr ( system, 'mmModel', None ) is not None
        if not allowed:
            reason = ( "Replacing is not available: this system has other coordinate objects ({}). "
                       "They would no longer match the atoms.".format ( ", ".join ( history['objects'][:4] ) ) )
        elif history['jobs']:
            reason = ( "{} job(s) were run on this system: their logs and trajectory files refer to the "
                       "current atoms. A new system is safer.".format ( history['jobs'] ) )
        elif prepared:
            reason = ("New system (default): the original is kept. Replace this system: re-prepared in place "
                      "(QC region, selections and restraints are kept).")
        else:
            reason = "New system (default): the original structure is kept and the prepared system is added as a new one."
        self.radio_replace.set_sensitive ( allowed )
        if not allowed or history['jobs']:
            self.label_status.set_text ( reason )
        self.radio_replace.set_tooltip_text ( reason )
        self.radio_new.set_tooltip_text ( reason )
        self._target_label = system.label or "system"
        self.radio_new.set_active ( True )
        self._on_target_toggled ( self.radio_replace )

    def _on_target_toggled ( self, widget ):
        label = getattr ( self, "_target_label", None ) or "system"
        if self.radio_replace.get_active ( ):
            self.label_name.set_text ( "System name:" )
            self.entry_system_name.set_text ( label.replace ( " ", "_" ) )
        else:
            self.label_name.set_text ( "New system name:" )
            self.entry_system_name.set_text ( "{}_CHARMM".format ( label.replace ( " ", "_" ) ) )

    def _system_vobjects ( self, e_id ):
        return [ v for v in self.vm_session.vm_objects_dic.values ( )
                 if getattr ( v, "e_id", None ) == e_id and not getattr ( v, "is_surface", False ) ]

    def _ask_replace ( self, label, lines ):
        """ -> "replace" | "new" | "cancel" """
        dialog = Gtk.MessageDialog ( transient_for = self.window, modal = True, message_type = Gtk.MessageType.QUESTION,
                                     buttons = Gtk.ButtonsType.NONE, text = 'Replace "{}" with the prepared system?'.format ( label ) )
        dialog.format_secondary_text ( "\n".join ( lines ) )
        dialog.add_button ( "Cancel", Gtk.ResponseType.CANCEL )
        dialog.add_button ( "Add as a new system", 1 )
        dialog.add_button ( "Replace", Gtk.ResponseType.OK )
        dialog.set_default_response ( Gtk.ResponseType.OK )
        response = dialog.run ( )
        dialog.destroy ( )
        return { Gtk.ResponseType.OK: "replace", 1: "new" }.get ( response, "cancel" )

    def _install_system ( self, e_id, system, vobject ):
        """ psystem[e_id] = system, shown by `vobject` (rebuilt in place). """
        self.p_session.psystem[e_id] = system
        self.p_session._refresh_vobject_from_pdynamo_system ( vm_object = vobject, system = system )
        for method in ( "_apply_fixed_representation_to_vobject", "_apply_QC_representation_to_vobject" ):
            try:
                getattr ( self.p_session, method ) ( vismol_object = vobject )
            except Exception:
                traceback.print_exc ( )
        try:
            self.p_session.update_restaint_representation ( e_id = e_id )
        except Exception:
            traceback.print_exc ( )
        self.main.main_treeview.refresh ( )
        self.main.refresh_widgets ( )
        if getattr ( self.vm_session, "vm_glcore", None ) is not None:
            self.vm_session.vm_glcore.queue_draw ( )

    def _replace_system ( self, e_id, new_system, analysis, name, folder, input_files ):
        """ -> "replaced" | "new" (add it as a new system instead) | "cancel" """
        from ehbackend.charmm import prep
        from util import system_remap
        old_system = self.p_session.psystem.get ( e_id )
        vobjects = self._system_vobjects ( e_id )
        if old_system is None or len ( vobjects ) != 1:
            return "new"
        history = system_remap.system_history ( self.main, e_id )
        mapping = prep.source_atom_map ( analysis, new_system )
        remap = system_remap.remap_session_data ( old_system, new_system, mapping )
        lines = system_remap.remap_summary ( remap )
        if history['jobs']:
            lines.insert ( 0, "{} job(s) were run on this system: their logs and trajectories refer to the old atoms.".format ( history['jobs'] ) )
        if lines:
            lines += [ "", "The current system can be put back with Undo replace." ]
            answer = self._ask_replace ( old_system.label, lines )
            if answer != "replace":
                return answer
        new_system.label = name
        new_system.e_tag = "CHARMM"
        new_system.e_id  = e_id
        new_system.e_logfile_data = { }
        if folder:
            new_system.e_working_folder = folder
        new_system.e_input_files = dict ( getattr ( old_system, "e_input_files", None ) or { }, **input_files )
        if new_system.e_fixed_table:
            from pCore import Selection
            new_system.freeAtoms = Selection.FromIterable ( new_system.e_fixed_table ).Complement ( upperBound = len ( new_system.atoms ) )
        vobject = vobjects[0]
        self._install_system ( e_id, new_system, vobject )
        ff = getattr ( new_system.mmModel, "forceField", "None" )
        try:
            self.main.bottom_notebook.status_teeview_add_new_item (
                    message = "System replaced:  {} ({}) - Force Field:  {}".format ( new_system.label, new_system.e_tag, ff ), system = new_system )
        except Exception:
            traceback.print_exc ( )
        self._undo = ( e_id, old_system, vobject )
        self.button_undo.set_sensitive ( True )
        self._remap_lines = lines
        return "replaced"

    def on_button_undo_clicked ( self, widget = None ):
        if self._undo is None: return
        e_id, old_system, vobject = self._undo
        if vobject not in self.vm_session.vm_objects_dic.values ( ) or self.p_session.psystem.get ( e_id ) is None:
            self.main.simple_dialog.info ( msg = "The system is no longer available: cannot undo." )
            self._undo = None
            self.button_undo.set_sensitive ( False )
            return
        self._install_system ( e_id, old_system, vobject )
        self._undo = None
        self.button_undo.set_sensitive ( False )
        self.label_status.set_text ( 'Undone: "{}" is back as it was.'.format ( old_system.label ) )
        self.on_combobox_systems_changed ( None )

    #-------------------------------------------------------------------------
    #  R E S I D U E   T A B L E
    #-------------------------------------------------------------------------
    def _build_residue_table ( self ):
        self.liststore = Gtk.ListStore ( int, str, str, str, str, bool, bool )
        self.filter_model = self.liststore.filter_new ( )
        self.filter_model.set_visible_func ( self._row_visible )
        self.treeview.set_model ( self.filter_model )
        for title, column in ( ( "Residue", _COL_LABEL ), ( "Kind", _COL_KIND ), ( "Status", _COL_STATUS ) ):
            renderer = Gtk.CellRendererText ( )
            col = Gtk.TreeViewColumn ( title, renderer, text = column )
            col.set_resizable ( True )
            col.set_sort_column_id ( column )
            self.treeview.append_column ( col )
        renderer = Gtk.CellRendererCombo ( )
        renderer.set_property ( "text-column", 0 )
        renderer.set_property ( "has-entry", False )
        renderer.connect ( "edited", self.on_variant_edited )
        col = Gtk.TreeViewColumn ( "Protonation", renderer, text = _COL_VARIANT, editable = _COL_EDITABLE )
        col.set_cell_data_func ( renderer, self._variant_cell_data )
        self.treeview.append_column ( col )
        self._variant_models = { }

    def _variant_model ( self, residue_name ):
        from pdynamo.structure_prep import PROTONATION_CHOICES
        model = self._variant_models.get ( residue_name )
        if model is None:
            model = Gtk.ListStore ( str )
            for variant in PROTONATION_CHOICES.get ( residue_name, [ ] ):
                model.append ( [ _VARIANT_TEXT.get ( variant, variant ) ] )
            self._variant_models[residue_name] = model
        return model

    def _variant_cell_data ( self, column, renderer, model, tree_iter, data = None ):
        index = model[tree_iter][_COL_INDEX]
        if self.analysis is not None and 0 <= index < len ( self.analysis.residues ):
            renderer.set_property ( "model", self._variant_model ( self.analysis.residues[index].library_name ) )

    def on_variant_edited ( self, renderer, path, text ):
        from pdynamo.structure_prep import PROTONATION_CHOICES
        child_path = self.filter_model.convert_path_to_child_path ( Gtk.TreePath ( path ) )
        row = self.liststore[child_path]
        residue = self.analysis.residues[row[_COL_INDEX]]
        for variant in PROTONATION_CHOICES.get ( residue.library_name, [ ] ):
            if _VARIANT_TEXT.get ( variant, variant ) == text:
                residue.variant, residue.variant_source = variant, "user"
                row[_COL_VARIANT] = text
                break

    def _row_visible ( self, model, tree_iter, data = None ):
        key = self.combo_filter.get_active_id ( ) or "all"
        if key == "all": return True
        if self.analysis is None: return True
        residue = self.analysis.residues[model[tree_iter][_COL_INDEX]]
        if key == "attention":  return model[tree_iter][_COL_ATTENTION]
        if key == "titratable":
            from pdynamo.structure_prep import PROTONATION_CHOICES
            return residue.library_name in PROTONATION_CHOICES
        if key == "unsupported": return residue.kind == "unsupported"
        return True

    def on_combo_filter_changed ( self, widget ):
        if hasattr ( self, "filter_model" ):
            self.filter_model.refilter ( )
            self._update_count ( )

    def _update_count ( self ):
        self.label_count.set_text ( "{} of {} shown".format ( len ( self.filter_model ), len ( self.liststore ) ) )

    def _fill_table ( self ):
        from pdynamo.structure_prep import PROTONATION_CHOICES
        self.liststore.clear ( )
        a = self.analysis
        breaks = { j for ( i, j, d ) in a.chain_breaks }
        for index, r in enumerate ( a.residues ):
            status, attention = [ ], False
            if r.kind == "unsupported":
                status.append ( "no CHARMM template: not supported" ); attention = True
            if r.notes:
                status.append ( r.notes )
            if r.missing_heavy:
                status.append ( "missing heavy atoms: " + " ".join ( r.missing_heavy ) ); attention = True
            if r.added_atoms:
                status.append ( "placed: " + " ".join ( r.added_atoms ) )
            if r.disulfide_partner is not None:
                status.append ( "disulfide with " + a.residues[r.disulfide_partner].label )
            if index in breaks:
                status.append ( "chain break before" ); attention = True
            if r.n_hydrogens == 0 and r.kind in ( "amino acid", "water", "other" ):
                status.append ( "hydrogens will be built" )
            editable = r.library_name in PROTONATION_CHOICES and r.disulfide_partner is None
            self.liststore.append ( [ index, r.label, r.kind, "; ".join ( status ) or "ok",
                                      _VARIANT_TEXT.get ( r.variant, r.variant ) if editable else "",
                                      editable, attention ] )
        self._update_count ( )
        s = a.summary ( )
        lines = [ "{} residues: {}.".format ( len ( a.residues ), ", ".join ( "{} {}".format ( n, k ) for k, n in s["kinds"].items ( ) ) ),
                  "Segments: {}.  Disulfide bridges: {}.  Chain breaks: {}.".format (
                        ", ".join ( s["segments"] ), len ( a.disulfides ), len ( a.chain_breaks ) ) ]
        if a.unsupported:
            lines.append ( "Without CHARMM template (not supported by this tool): {}.".format (
                    ", ".join ( sorted ( { a.residues[i].name for i in a.unsupported } ) ) ) )
        if s["missing_heavy"]:
            lines.append ( "Incomplete residues: {} -- rebuilt or truncated as chosen above.".format ( ", ".join ( s["missing_heavy"] ) ) )
        self.label_summary.set_text ( "\n".join ( lines ) )

    #-------------------------------------------------------------------------
    #  S I G N A L S
    #-------------------------------------------------------------------------
    def on_combobox_systems_changed ( self, widget ):
        system_id = self.combobox_systems.get_system_id ( )
        if system_id is not None:
            self.coordinates_combobox.set_model ( self.main.vobject_liststore_dict[system_id] )
            size = len ( list ( self.main.vobject_liststore_dict[system_id] ) )
            self.coordinates_combobox.set_active ( size - 1 )
            system = self.p_session.psystem[system_id]
            if hasattr ( self, "radio_replace" ):
                self._update_target ( system_id )
            else:
                self.entry_system_name.set_text ( "{}_CHARMM".format ( ( system.label or "system" ).replace ( " ", "_" ) ) )
            folder = getattr ( system, "e_working_folder", None ) or os.environ.get ( 'PDYNAMO3_SCRATCH' )
            if folder and os.path.isdir ( folder ):
                self.work_folder_chooser.set_folder ( folder = folder )
        self.analysis = None
        if hasattr ( self, "liststore" ):
            self.liststore.clear ( )
            self.label_summary.set_text ( "Press Analyze." )

    def on_button_cancel_clicked ( self, widget ):
        if not self.running: self.close_window ( )

    def _selected_system_and_coordinates ( self ):
        from pScientific.Geometry3 import Coordinates3
        system_id = self.combobox_systems.get_system_id ( )
        if system_id is None: return None, None, None
        system = self.p_session.psystem[system_id]
        vobject_id = self.coordinates_combobox.get_vobject_id ( )
        vobject = self.vm_session.vm_objects_dic.get ( vobject_id ) if vobject_id is not None else None
        coordinates3 = None
        if vobject is not None and len ( vobject.atoms ) == len ( system.atoms ):
            xyz = self.p_session.get_coordinates_from_vobject ( vobject = vobject, frame = -1 )
            coordinates3 = Coordinates3.WithExtent ( len ( xyz ) )
            for i, ( x, y, z ) in enumerate ( xyz ):
                coordinates3[i, 0], coordinates3[i, 1], coordinates3[i, 2] = x, y, z
        return system_id, system, coordinates3

    def on_button_analyze_clicked ( self, widget = None ):
        from pdynamo.structure_prep import analyze_system
        system_id, system, coordinates3 = self._selected_system_and_coordinates ( )
        if system is None:
            self.main.simple_dialog.info ( msg = 'Please select a system.' )
            return False
        try:
            self.analysis = analyze_system ( system, coordinates3 = coordinates3 )
        except Exception as error:
            traceback.print_exc ( )
            self.analysis = None
            self.main.simple_dialog.error ( msg = 'Analysis failed:\n{}'.format ( error ) )
            return False
        self._fill_table ( )
        self.label_status.set_text ( 'Analysis done. Review the residues, then press Prepare.' )
        return True

    #-------------------------------------------------------------------------
    #  R U N
    #-------------------------------------------------------------------------
    def on_button_run_clicked ( self, widget ):
        from pdynamo.structure_prep import truncate_residue
        if self.running: return
        if self.analysis is None and not self.on_button_analyze_clicked ( ):
            return
        system_id, system, _ = self._selected_system_and_coordinates ( )
        a = self.analysis
        if a.unsupported:
            self.main.simple_dialog.info ( msg = 'Residues without a CHARMM (c36a2) template: {}.\n'
                    'Not supported by this tool (ligands, cofactors and metal ions need a different force field, '
                    'e.g. AMBER/tleap for metalloproteins or OPLS for small-molecule parametrization).'.format (
                    ", ".join ( sorted ( { a.residues[i].name for i in a.unsupported } ) ) ) )
            return
        incomplete = [ i for i, r in enumerate ( a.residues ) if r.missing_heavy ]
        complete_truncated = bool ( incomplete ) and self.radio_rebuild.get_active ( )
        name = self.entry_system_name.get_text ( ).strip ( ) or 'system_CHARMM'
        folder = self.work_folder_chooser.get_folder ( )
        if not folder or not os.path.isdir ( folder ):
            self.main.simple_dialog.info ( msg = 'Please choose a working folder (Output tab).' )
            return
        safe = "".join ( c if c.isalnum ( ) or c in "_-." else "_" for c in name )
        work_dir = os.path.join ( folder, safe + "_charmm" )
        self._run_target = system_id if ( self.radio_replace.get_active ( ) and self.radio_replace.get_sensitive ( ) ) else None
        if incomplete and not complete_truncated:
            for i in incomplete:
                truncate_residue ( a, i )

        self.running = True
        self.button_run.set_sensitive ( False )
        self.button_analyze.set_sensitive ( False )
        self.spinner.show ( ); self.spinner.start ( )
        self.label_status.set_text ( 'Preparing...' )

        self._start_worker ( system, a, work_dir, name, folder, complete_truncated )

    def _start_worker ( self, system, a, work_dir, name, folder, complete_truncated ):
        from ehbackend.charmm import prep
        parameter_set = self.parameter_set_box.get_parameter_set ( ) or prep.DEFAULT_PARAMETER_SET

        def progress ( text ):
            GLib.idle_add ( self.label_status.set_text, text )

        def worker ( ):
            try:
                new_system, report = prep.prepare_charmm_system ( system, parameter_set = parameter_set, analysis = a, work_dir = work_dir,
                                                                   label = name, progress = progress, complete_truncated = complete_truncated )
                error = None
            except Exception as exc:
                traceback.print_exc ( )
                new_system, report, error = None, None, exc
            GLib.idle_add ( self._finish, new_system, report, error, name, folder, work_dir )

        threading.Thread ( target = worker, daemon = True ).start ( )

    def _finish ( self, new_system, report, error, name, folder, work_dir ):
        from ehbackend.charmm import prep
        self.running = False
        self.spinner.stop ( ); self.spinner.hide ( )
        self.button_run.set_sensitive ( True )
        self.button_analyze.set_sensitive ( True )
        analysis, self.analysis = self.analysis, None          # consumed (truncations applied)
        if error is not None:
            self.label_status.set_text ( 'Failed.' )
            self.main.simple_dialog.error_details ( parent = self.window, msg = 'The CHARMM preparation failed:\n{}'.format ( error ),
                                                    details = traceback.format_exception_only ( type ( error ), error )[-1],
                                                    title = 'Prepare CHARMM System' )
            return False
        text = prep.report_markdown ( report, analysis, title = "CHARMM system preparation: {}".format ( name ) )
        report_path = os.path.join ( work_dir, "prepare_charmm_report.md" )
        try:
            os.makedirs ( work_dir, exist_ok = True )
            with open ( report_path, "w" ) as handle: handle.write ( text )
        except OSError:
            report_path = None
        if not report["ok"]:
            self.label_status.set_text ( 'Not ready -- see the details.' )
            self.main.simple_dialog.error_details ( parent = self.window, msg = 'The system could not be fully typed with CHARMM.',
                                                    details = text, title = 'Prepare CHARMM System' )
            return False
        input_files = { 'report': report_path }
        outcome, self._remap_lines = "new", [ ]
        try:
            if self._run_target is not None:
                outcome = self._replace_system ( self._run_target, new_system, analysis, name, folder, input_files )
            if outcome == "cancel":
                self.label_status.set_text ( 'Not applied: the system was left unchanged.' )
                return False
            if outcome == "new":
                self.p_session.add_prepared_pdynamo_system ( new_system, name = name, tag = 'CHARMM', working_folder = folder,
                                                             input_files = input_files )
        except Exception as exc:
            traceback.print_exc ( )
            self.main.simple_dialog.error ( msg = 'The system was prepared but could not be added:\n{}'.format ( exc ) )
            return False
        verb = "replaced" if outcome == "replaced" else "added"
        extra = ""
        if report.get ( "rebuilt_residues" ):
            extra += "\nRebuilt residues ({} heavy atoms placed geometrically -- minimize and check them): {}.".format (
                    len ( report.get ( "completed", [ ] ) ), ", ".join ( report["rebuilt_residues"] ) )
        if outcome == "replaced" and self._remap_lines:
            extra += "\n\n" + "\n".join ( l for l in self._remap_lines if l )
        self.label_status.set_text ( 'Done: "{}" {} ({} atoms).'.format ( name, verb, report["atoms"] ) )
        if self.checkbox_open_parameters.get_active ( ) and hasattr ( self.main, "opls_parameters_window" ):
            try:
                self.main.opls_parameters_window.open_window ( e_id = getattr ( new_system, "e_id", None ) )
            except Exception:
                traceback.print_exc ( )
        self.main.simple_dialog.info ( msg = '"{}" was {}: {} atoms, total charge {:+d}.{}\n\nReport: {}'.format (
                name, verb, report["atoms"], report.get ( "total_charge", report.get ( "formal_charge", 0 ) ), extra, report_path ), title = 'Prepare CHARMM System' )
        return False
