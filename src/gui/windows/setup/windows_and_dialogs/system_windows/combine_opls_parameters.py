#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Combine OPLS Parameters window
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
#      System > Force Field > Define Force Field > Combine OPLS Parameters.
#      GUI over pdynamo/opls/combine.py: merges a user-supplied Tinker .key
#      (parameters) + .xyz (structure) pair -- e.g. LigParGen's TINKER
#      output -- into a copy of a native pDynamo OPLS parameter set, writing
#      a new folder usable right away from the "Parameter set" picker
#      (Import folder...) in Prepare OPLS System.
#

import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk, GLib

import os
import threading
import traceback

from gui.widgets.custom_widgets import FolderChooserButton
from gui.widgets.custom_widgets import ParameterSetComboBox


class CombineOPLSParametersWindow:
    """ "Combine OPLS Parameters" window. """

    def __init__ ( self, main = None ):
        self.main    = main
        self.home    = main.home
        self.Visible = False
        self.running = False

    #-------------------------------------------------------------------------
    #  W I N D O W   L I F E C Y C L E
    #-------------------------------------------------------------------------
    def open_window ( self ):
        if self.Visible:
            self.window.present ( )
            return
        self.builder = Gtk.Builder ( )
        self.builder.add_from_file ( os.path.join ( self.home, 'src/gui/windows/setup/combine_opls_parameters_window.glade' ) )
        self.builder.connect_signals ( self )
        self.window = self.builder.get_object ( 'window' )

        get = self.builder.get_object
        self.entry_key          = get ( 'entry_key' )
        self.entry_xyz          = get ( 'entry_xyz' )
        self.entry_residue_name = get ( 'entry_residue_name' )
        self.entry_output_name  = get ( 'entry_output_name' )
        self.textview_report    = get ( 'textview_report' )
        self.label_status       = get ( 'label_status' )
        self.spinner            = get ( 'spinner' )
        self.button_run         = get ( 'button_run' )
        self.button_analyze     = get ( 'button_analyze' )

        from ehbackend.opls import prep
        self.parameter_set_box = ParameterSetComboBox ( self.window, prep.list_parameter_sets,
                                                         prep.validate_parameter_set_folder, default = prep.DEFAULT_PARAMETER_SET )
        self.parameter_set_box.combo.connect ( "changed", self._on_inputs_changed )
        get ( 'box_parameter_set' ).pack_start ( self.parameter_set_box, True, True, 0 )
        self.work_folder_chooser = FolderChooserButton ( self.main, 'folder', self.home )
        get ( 'box_work_folder' ).pack_start ( self.work_folder_chooser.btn, False, False, 0 )
        folder = os.environ.get ( 'PDYNAMO3_SCRATCH' )
        if folder and os.path.isdir ( folder ):
            self.work_folder_chooser.set_folder ( folder = folder )

        self.window.show_all ( )
        self.spinner.hide ( )
        self.window.connect ( 'destroy', self.close_window )
        self.Visible = True

    def close_window ( self, button = None, data = None ):
        if not self.Visible: return
        self.window.destroy ( )
        self.Visible = False

    def on_button_cancel_clicked ( self, widget ):
        if not self.running: self.close_window ( )

    #-------------------------------------------------------------------------
    #  F I L E   P I C K E R S
    #-------------------------------------------------------------------------
    def on_button_choose_key_clicked ( self, widget ):
        path = self.main.filechooser.open ( select_multiple = False )
        if path:
            self.entry_key.set_text ( path )
            self._on_inputs_changed ( )

    def on_button_choose_xyz_clicked ( self, widget ):
        path = self.main.filechooser.open ( select_multiple = False )
        if path:
            self.entry_xyz.set_text ( path )
            from ehbackend.opls import combine
            if not self.entry_residue_name.get_text ( ).strip ( ):
                self.entry_residue_name.set_text ( combine.default_residue_name ( path ) )
            self._on_inputs_changed ( )

    def _on_inputs_changed ( self, widget = None ):
        base = self.parameter_set_box.get_parameter_set ( )
        xyz  = self.entry_xyz.get_text ( ).strip ( )
        if base and xyz:
            from ehbackend.opls import combine
            self.entry_output_name.set_text ( combine.default_output_name ( base, xyz ) )

    #-------------------------------------------------------------------------
    #  A N A L Y Z E   /   B U I L D
    #-------------------------------------------------------------------------
    def _set_report_text ( self, text ):
        self.textview_report.get_buffer ( ).set_text ( text )

    def _inputs ( self ):
        base = self.parameter_set_box.get_parameter_set ( )
        key_path = self.entry_key.get_text ( ).strip ( )
        xyz_path = self.entry_xyz.get_text ( ).strip ( )
        residue_name = self.entry_residue_name.get_text ( ).strip ( )
        if not base:
            self.main.simple_dialog.info ( msg = 'Please choose a base parameter set.' ); return None
        if not key_path or not os.path.isfile ( key_path ):
            self.main.simple_dialog.info ( msg = 'Please choose a .key file.' ); return None
        if not xyz_path or not os.path.isfile ( xyz_path ):
            self.main.simple_dialog.info ( msg = 'Please choose a .xyz file.' ); return None
        if not residue_name:
            self.main.simple_dialog.info ( msg = 'Please give the new residue a name.' ); return None
        return base, key_path, xyz_path, residue_name

    def on_button_analyze_clicked ( self, widget = None ):
        from ehbackend.opls import combine
        inputs = self._inputs ( )
        if inputs is None: return
        base, key_path, xyz_path, residue_name = inputs
        try:
            report = combine.combine_parameters ( base, key_path, xyz_path, residue_name, None, dry_run = True )
        except Exception as error:
            traceback.print_exc ( )
            self.main.simple_dialog.error ( msg = 'Analysis failed:\n{}'.format ( error ) )
            return
        self._set_report_text ( combine.report_markdown ( report, title = "Combine OPLS Parameters -- preview (nothing written)" ) )
        self.label_status.set_text ( 'Analysis done (nothing written). Review the report, then press Build.' )

    def on_button_run_clicked ( self, widget = None ):
        if self.running: return
        inputs = self._inputs ( )
        if inputs is None: return
        base, key_path, xyz_path, residue_name = inputs
        folder = self.work_folder_chooser.get_folder ( )
        if not folder or not os.path.isdir ( folder ):
            self.main.simple_dialog.info ( msg = 'Please choose an output folder.' ); return
        name = self.entry_output_name.get_text ( ).strip ( )
        if not name:
            self.main.simple_dialog.info ( msg = 'Please give the new folder a name.' ); return
        safe = "".join ( c if c.isalnum ( ) or c in "_-." else "_" for c in name )
        output_dir = os.path.join ( folder, safe )
        if os.path.exists ( output_dir ):
            self.main.simple_dialog.info ( msg = 'This folder already exists:\n{}\nChoose a different name.'.format ( output_dir ) )
            return

        self.running = True
        self.button_run.set_sensitive ( False )
        self.button_analyze.set_sensitive ( False )
        self.spinner.show ( ); self.spinner.start ( )
        self.label_status.set_text ( 'Combining...' )

        def progress ( text ):
            GLib.idle_add ( self.label_status.set_text, text )

        def worker ( ):
            from ehbackend.opls import combine
            try:
                report = combine.combine_parameters ( base, key_path, xyz_path, residue_name, output_dir, progress = progress )
                error = None
            except Exception as exc:
                traceback.print_exc ( )
                report, error = None, exc
            GLib.idle_add ( self._finish, report, error, output_dir )

        threading.Thread ( target = worker, daemon = True ).start ( )

    def _finish ( self, report, error, output_dir ):
        from ehbackend.opls import combine
        self.running = False
        self.spinner.stop ( ); self.spinner.hide ( )
        self.button_run.set_sensitive ( True )
        self.button_analyze.set_sensitive ( True )
        if error is not None:
            self.label_status.set_text ( 'Failed.' )
            self.main.simple_dialog.error_details ( parent = self.window, msg = 'Combining the parameters failed:\n{}'.format ( error ),
                                                    details = traceback.format_exception_only ( type ( error ), error )[-1],
                                                    title = 'Combine OPLS Parameters' )
            return False
        text = combine.report_markdown ( report, title = "Combine OPLS Parameters" )
        self._set_report_text ( text )
        self.label_status.set_text ( 'Done: "{}" written.'.format ( output_dir ) )
        self.main.simple_dialog.info ( msg = 'Combined parameter folder written:\n{}\n\nUse "Import folder..." in Prepare OPLS '
                                             'System\'s Parameter set picker to select it.'.format ( output_dir ),
                                       title = 'Combine OPLS Parameters' )
        return False
