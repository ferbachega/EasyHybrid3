#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Adaptive Umbrella Sampling's own settings dialog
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
#      Opened by the "Setup..." button next to the "Adaptive Sampling"
#      checkbox on the Umbrella Sampling window -- moved out of that
#      window's own layout (it was getting too busy) into a small modal
#      dialog, same GtkDialog idiom as
#      gui/windows/setup/add_harmonic_restraint_dialog.glade's own
#      AddHarmonicRestraintDialog. The window itself keeps the current
#      settings as a plain dict (not GUI state): this dialog is given that
#      dict pre-filled, and on OK hands back a new one; on Cancel/close,
#      the caller's own dict is untouched.
#
import os

import gi
gi.require_version('Gtk', '3.0')
from gi.repository import Gtk


class AdaptiveSamplingSetupDialog:
    """ Modal dialog for Adaptive Umbrella Sampling's own settings
    (overlap tolerance, D tolerance, alpha, k factor cap, max iterations,
    max new windows, 2D insertion mode). Construction blocks (same as
    AddHarmonicRestraintDialog) until the user clicks OK/Cancel or closes
    the window; check self.ok afterwards, then read self.settings. """

    def __init__(self, main, settings):
        self.main = main
        self.home = main.home
        self.ok = False
        self.settings = dict(settings)

        self.builder = Gtk.Builder()
        self.builder.add_from_file(
            os.path.join(self.home, 'src/gui/windows/simulation/adaptive_sampling_setup_dialog.glade'))
        self.builder.connect_signals(self)
        dialog = self.builder.get_object('dialog')
        dialog.connect('destroy', self.on_cancel)

        self.builder.get_object('entry_overlap_tolerance').set_text(str(self.settings['overlap_tolerance']))
        self.builder.get_object('entry_d_tolerance').set_text(str(self.settings['d_tolerance']))
        self.builder.get_object('entry_alpha').set_text(str(self.settings['alpha']))
        self.builder.get_object('entry_k_max_factor').set_text(str(self.settings['k_max_factor']))
        self.builder.get_object('entry_max_adaptive_iterations').set_text(str(self.settings['max_iterations']))
        self.builder.get_object('entry_max_new_windows').set_text(str(self.settings['max_new_windows']))
        self.builder.get_object('combobox_insertion_mode').set_active_id(self.settings.get('insertion_mode', 'point'))

        self.builder.get_object('button_ok').connect('clicked', self.on_ok)
        self.builder.get_object('button_cancel').connect('clicked', self.on_cancel)

        dialog.run()

    def on_ok(self, widget):
        """ Function doc """
        self.settings = {
            'overlap_tolerance': float(self.builder.get_object('entry_overlap_tolerance').get_text()),
            'd_tolerance': float(self.builder.get_object('entry_d_tolerance').get_text()),
            'alpha': float(self.builder.get_object('entry_alpha').get_text()),
            'k_max_factor': float(self.builder.get_object('entry_k_max_factor').get_text()),
            'max_iterations': int(self.builder.get_object('entry_max_adaptive_iterations').get_text()),
            'max_new_windows': int(self.builder.get_object('entry_max_new_windows').get_text()),
            'insertion_mode': self.builder.get_object('combobox_insertion_mode').get_active_id() or 'point',
        }
        self.ok = True
        self.builder.get_object('dialog').destroy()

    def on_cancel(self, widget):
        """ Function doc """
        self.builder.get_object('dialog').destroy()
