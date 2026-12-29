#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Combine CHARMM Parameters window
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
#      System > Force Field > Define Force Field > Combine CHARMM Parameters.
#      GUI over pdynamo/charmm/combine.py: merges a user-supplied CHARMM
#      .prm (parameters) + .psf (XPLOR-format structure) pair into a copy of
#      a native pDynamo CHARMM parameter set, writing a new folder usable
#      right away from the "Parameter set" picker (Import folder...) in
#      Prepare CHARMM System.
#

import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk, GLib

import os
import threading
import traceback

from gui.widgets.custom_widgets import FolderChooserButton
from gui.widgets.custom_widgets import ParameterSetComboBox


class CombineCHARMMParametersWindow:
    """ "Combine CHARMM Parameters" window. """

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
        self.builder.add_from_file ( os.path.join ( self.home, 'src/gui/windows/setup/combine_charmm_parameters_window.glade' ) )
        self.builder.connect_signals ( self )
        self.window = self.builder.get_object ( 'window' )

        get = self.builder.get_object
        self.treeview_prm     = get ( 'treeview_prm' )
        self.entry_psf        = get ( 'entry_psf' )
        self.entry_output_name = get ( 'entry_output_name' )
        self.textview_report  = get ( 'textview_report' )
        self.label_status     = get ( 'label_status' )
        self.spinner          = get ( 'spinner' )
        self.button_run       = get ( 'button_run' )
        self.button_analyze   = get ( 'button_analyze' )

        from ehbackend.charmm import prep
        self.parameter_set_box = ParameterSetComboBox ( self.window, prep.list_parameter_sets,
                                                         prep.validate_parameter_set_folder, default = prep.DEFAULT_PARAMETER_SET )
        self.parameter_set_box.combo.connect ( "changed", self._on_inputs_changed )
        get ( 'box_parameter_set' ).pack_start ( self.parameter_set_box, True, True, 0 )
        self.work_folder_chooser = FolderChooserButton ( self.main, 'folder', self.home )
        get ( 'box_work_folder' ).pack_start ( self.work_folder_chooser.btn, False, False, 0 )
        folder = os.environ.get ( 'PDYNAMO3_SCRATCH' )
        if folder and os.path.isdir ( folder ):
            self.work_folder_chooser.set_folder ( folder = folder )

        self._build_prm_list ( )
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
    #  P R M   F I L E   L I S T
    #-------------------------------------------------------------------------
    def _build_prm_list ( self ):
        self.prm_liststore = Gtk.ListStore ( str )
        self.treeview_prm.set_model ( self.prm_liststore )
        renderer = Gtk.CellRendererText ( )
        self.treeview_prm.append_column ( Gtk.TreeViewColumn ( "Parameter files", renderer, text = 0 ) )

    def _prm_paths ( self ):
        return [ row[0] for row in self.prm_liststore ]

    def on_button_add_prm_clicked ( self, widget ):
        # . FileChooser.open(select_multiple=True) raises on Cancel (pre-existing
        #   bug: it reads filenames[0] unconditionally) -- a self-contained
        #   dialog here avoids relying on that path.
        dialog = Gtk.FileChooserDialog ( title = "Choose .prm file(s)", parent = self.window,
                action = Gtk.FileChooserAction.OPEN )
        dialog.add_buttons ( Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK )
        dialog.set_select_multiple ( True )
        response = dialog.run ( )
        filenames = dialog.get_filenames ( ) if response == Gtk.ResponseType.OK else [ ]
        dialog.destroy ( )
        existing = set ( self._prm_paths ( ) )
        for path in filenames:
            if path not in existing:
                self.prm_liststore.append ( [ path ] )
                existing.add ( path )
        self._on_inputs_changed ( )

    def on_button_remove_prm_clicked ( self, widget ):
        selection = self.treeview_prm.get_selection ( )
        model, tree_iter = selection.get_selected ( )
        if tree_iter is not None:
            model.remove ( tree_iter )
        self._on_inputs_changed ( )

    def on_button_choose_psf_clicked ( self, widget ):
        path = self.main.filechooser.open ( select_multiple = False )
        if path:
            self.entry_psf.set_text ( path )
            self._on_inputs_changed ( )

    def _on_inputs_changed ( self, widget = None ):
        base = self.parameter_set_box.get_parameter_set ( )
        psf  = self.entry_psf.get_text ( ).strip ( )
        if base and psf:
            from ehbackend.charmm import combine
            self.entry_output_name.set_text ( combine.default_output_name ( base, psf ) )

    #-------------------------------------------------------------------------
    #  A N A L Y Z E   /   B U I L D
    #-------------------------------------------------------------------------
    def _set_report_text ( self, text ):
        self.textview_report.get_buffer ( ).set_text ( text )

    def _inputs ( self ):
        base = self.parameter_set_box.get_parameter_set ( )
        prm_paths = self._prm_paths ( )
        psf_path = self.entry_psf.get_text ( ).strip ( )
        if not base:
            self.main.simple_dialog.info ( msg = 'Please choose a base parameter set.' ); return None
        if not prm_paths:
            self.main.simple_dialog.info ( msg = 'Please add at least one .prm file.' ); return None
        if not psf_path or not os.path.isfile ( psf_path ):
            self.main.simple_dialog.info ( msg = 'Please choose a .psf file.' ); return None
        return base, prm_paths, psf_path

    def on_button_analyze_clicked ( self, widget = None ):
        from ehbackend.charmm import combine
        inputs = self._inputs ( )
        if inputs is None: return
        base, prm_paths, psf_path = inputs
        try:
            report = combine.combine_parameters ( base, prm_paths, psf_path, None, dry_run = True )
        except Exception as error:
            traceback.print_exc ( )
            self.main.simple_dialog.error ( msg = 'Analysis failed:\n{}'.format ( error ) )
            return
        self._set_report_text ( combine.report_markdown ( report, title = "Combine CHARMM Parameters -- preview (nothing written)" ) )
        self.label_status.set_text ( 'Analysis done (nothing written). Review the report, then press Build.' )

    def on_button_run_clicked ( self, widget = None ):
        if self.running: return
        inputs = self._inputs ( )
        if inputs is None: return
        base, prm_paths, psf_path = inputs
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
            from ehbackend.charmm import combine
            try:
                report = combine.combine_parameters ( base, prm_paths, psf_path, output_dir, progress = progress )
                error = None
            except Exception as exc:
                traceback.print_exc ( )
                report, error = None, exc
            GLib.idle_add ( self._finish, report, error, output_dir )

        threading.Thread ( target = worker, daemon = True ).start ( )

    def _finish ( self, report, error, output_dir ):
        from ehbackend.charmm import combine
        self.running = False
        self.spinner.stop ( ); self.spinner.hide ( )
        self.button_run.set_sensitive ( True )
        self.button_analyze.set_sensitive ( True )
        if error is not None:
            self.label_status.set_text ( 'Failed.' )
            self.main.simple_dialog.error_details ( parent = self.window, msg = 'Combining the parameters failed:\n{}'.format ( error ),
                                                    details = traceback.format_exception_only ( type ( error ), error )[-1],
                                                    title = 'Combine CHARMM Parameters' )
            return False
        text = combine.report_markdown ( report, title = "Combine CHARMM Parameters" )
        self._set_report_text ( text )
        self.label_status.set_text ( 'Done: "{}" written.'.format ( output_dir ) )
        self.main.simple_dialog.info ( msg = 'Combined parameter folder written:\n{}\n\nUse "Import folder..." in Prepare CHARMM '
                                             'System\'s Parameter set picker to select it.'.format ( output_dir ),
                                       title = 'Combine CHARMM Parameters' )
        return False
