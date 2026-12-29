#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Parameter-set picker for the "Prepare <FF> System" windows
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
#      ParameterSetComboBox: a GtkComboBoxText of the built-in pDynamo
#      parameter-set folders for one force field (see pdynamo.ff_parameter_
#      sets) plus "Import folder...", which opens a folder chooser and
#      validates the pick before accepting it -- so "Prepare OPLS/CHARMM
#      System" can target a set the user extended by hand (e.g. with an
#      externally parametrized ligand) instead of only the bundled one.
#      The combo's active id IS the value prep.prepare_*_system expects as
#      `parameter_set` (a name under forceFields/<ff>/ for a built-in entry,
#      an absolute path for an imported one -- parameter_set_path accepts
#      both already).
#

import gi
gi.require_version ( "Gtk", "3.0" )
from gi.repository import Gtk

import os

_IMPORT_ID = "__import__"


class ParameterSetComboBox ( Gtk.Box ):
    """ Class doc """

    def __init__ ( self, parent_window, list_sets, validate_folder, default = None ):
        super ( ParameterSetComboBox, self ).__init__ ( orientation = Gtk.Orientation.HORIZONTAL, spacing = 6 )
        self.parent_window   = parent_window
        self.list_sets       = list_sets
        self.validate_folder = validate_folder
        self.combo = Gtk.ComboBoxText ( )
        self.combo.set_tooltip_text ( "The pDynamo parameter-set folder used to type atoms and build the MM "
                                       "model. \"Import folder...\" picks any other pDynamo-format set, e.g. "
                                       "one extended by hand with an externally parametrized ligand." )
        self.pack_start ( self.combo, True, True, 0 )
        self._builtin = { }
        self._custom  = { }
        self._last_id = None
        self.reload ( default )
        self.combo.connect ( "changed", self._on_changed )

    #====================================================================================
    def reload ( self, selected = None ):
        """ Function doc """
        self.combo.remove_all ( )
        self._builtin = dict ( self.list_sets ( ) )
        self._custom  = { }
        for name, path in self._builtin.items ( ):
            self.combo.append ( path, "{} (built-in)".format ( name ) )
        self.combo.append ( _IMPORT_ID, "Import folder..." )
        target = selected if ( selected and os.path.isdir ( selected ) ) else next ( iter ( self._builtin.values ( ) ), None )
        if target is not None:
            self.set_parameter_set ( target )
        self._last_id = self.combo.get_active_id ( )

    #====================================================================================
    def _on_changed ( self, widget ):
        """ Function doc """
        active = self.combo.get_active_id ( )
        if active != _IMPORT_ID:
            self._last_id = active
            return
        path = self._choose_folder ( )
        if path is None:
            self.combo.set_active_id ( self._last_id )
            return
        ok, message = self.validate_folder ( path )
        if not ok:
            dialog = Gtk.MessageDialog ( transient_for = self.parent_window, modal = True,
                    message_type = Gtk.MessageType.ERROR, buttons = Gtk.ButtonsType.OK,
                    text = "Not a pDynamo parameter-set folder." )
            dialog.format_secondary_text ( message )
            dialog.run ( )
            dialog.destroy ( )
            self.combo.set_active_id ( self._last_id )
            return
        self.set_parameter_set ( path )

    #====================================================================================
    def _choose_folder ( self ):
        """ Function doc """
        dialog = Gtk.FileChooserDialog ( title = "Choose a parameter-set folder", parent = self.parent_window,
                action = Gtk.FileChooserAction.SELECT_FOLDER )
        dialog.add_buttons ( Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK )
        response = dialog.run ( )
        path = dialog.get_filename ( ) if response == Gtk.ResponseType.OK else None
        dialog.destroy ( )
        return path

    #====================================================================================
    def get_parameter_set ( self ):
        """ Function doc """
        return self.combo.get_active_id ( ) or None

    #====================================================================================
    def set_parameter_set ( self, path ):
        """ Function doc """
        if not path: return
        if path not in self._builtin.values ( ) and path not in self._custom:
            position = len ( self._builtin ) + len ( self._custom )
            label = os.path.basename ( path.rstrip ( "/" ) ) or path
            self.combo.insert ( position, path, "{} (imported)".format ( label ) )
            self._custom[path] = label
        self.combo.set_active_id ( path )
        self._last_id = path
