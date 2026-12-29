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
import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk, GLib
import multiprocessing

import glob, math, os, os.path, sys, shutil
import pickle
import threading
from util.file_parser import read_MOL2  
from util.file_parser import read_SIMPLE_txt  
from util.file_parser import read_MOPAC_aux  

from datetime import date
import time

import numpy as np
import copy

import random
import string

from pprint import pprint

#VISMOL_HOME = os.environ.get('VISMOL_HOME')

#path fo the core python files on your machine
#sys.path.append(os.path.join(VISMOL_HOME,"easyhybrid/pDynamoMethods") )
#sys.path.append(os.path.join(VISMOL_HOME,"easyhybrid/gui"))

#from LogFile import LogFileReader

#from gEngine.vismol_object import EVismolObject

#from vismol.model.atom import Atom
from vismol.model.residue import Residue
from vismol.model.chain import Chain
from vismol.core.vismol_object import VismolObject
from vismol.model.atom import Atom
#print ('\n\n\n\n\n\nATOM',Atom,'\n\n\n\n\n\nATOM')
from logging import getLogger
logger = getLogger(__name__)

#---------------------------------------
from pBabel                    import*                                     
from pCore                     import*  
#---------------------------------------
from pMolecule                 import*                              
from pMolecule.MMModel         import*
from pMolecule.NBModel         import*                                     
from pMolecule.QCModel         import*
#---------------------------------------
from pScientific               import*                                     
from pScientific.Arrays        import*                                     
from pScientific.Geometry3     import*                                     
from pScientific.RandomNumbers import*                                     
from pScientific.Statistics    import*
from pScientific.Symmetry      import*
#---------------------------------------                              
from pSimulation               import*
#---------------------------------------


import numpy as np
#from vismol.model.molecular_properties import ATOM_TYPES
from vismol.libgl.representations import DashedLinesRepresentation

from util.colorpalette import CUSTOM_COLOR_PALETTE

from ehbackend.p_methods import GeometryOptimization
from ehbackend.p_methods import RelaxedSurfaceScan
from ehbackend.p_methods import AdvancedRelaxedSurfaceScan
from ehbackend.p_methods import MolecularDynamics
from ehbackend.p_methods import ChainOfStatesOptimizePath
from ehbackend.p_methods import NormalModes
from ehbackend.p_methods import EnergyCalculation
from ehbackend.p_methods import EnergyRefinement
from ehbackend.p_methods import UmbrellaSampling

from ehbackend.p_methods import WHAMAnalysis
from ehbackend.LogFileWriter import LogFileReader

from gui.windows.setup.windows_and_dialogs import call_message_dialog


class _StatusbarHoverLabel:
    """ [EN] User's own request: "quero colocar uma statusbar que 'on
    the fly' mostra os dados de x e y com a movimentacao do mouse" on
    the WHAM results windows (histograms/PMF for 1D, the PMF heatmap for
    2D). Both easyplot.ImagePlot (already had this -- see its own self.
    RC_label / on_motion()) and easyplot.XYPlot (extended alongside this
    change, same convention) already compute the live x/y[/z] value under
    the cursor on every motion event -- they just had nowhere real to
    show it (ImagePlot's own RC_label defaulted to None everywhere it was
    actually used, silently falling back to dprint(); XYPlot had no such
    hook at all until now). Both call `.set_text(str)` on whatever
    self.RC_label is set to. A real Gtk.Statusbar has no such method
    (it uses push()/pop() with a context id instead of a plain "replace
    the text" call) -- this tiny adapter is the one place that
    difference is bridged, so ImagePlot/XYPlot's own calling convention
    never needs to special-case "statusbar vs label". """

    def __init__ (self, statusbar):
        self.statusbar  = statusbar
        self.context_id = statusbar.get_context_id ( "plot_hover" )

    def set_text (self, text):
        self.statusbar.pop  ( self.context_id )
        self.statusbar.push ( self.context_id, text )


def _export_plot_or_warn (plot_widget, filepath, scale = 4):
    """ [EN] User's own request: "ao gerar o pmf, vamos automaticamente
    gerar duas figuras no disco, o plot do pmf e o plot das gaussianas."
    Thin wrapper around util.easyplot.export_utils.export_plot_to_png()
    (already existed, already used elsewhere for on-demand high-res
    export -- see that module's own docstring for why it re-runs on_draw()
    into a bigger offscreen surface rather than screenshotting the live
    widget) -- just adds a try/except so a failed PNG write (e.g. the
    widget wasn't actually allocated a real size yet) can't take down the
    "WHAM finished successfully" flow around it; the WHAM results windows
    themselves are still shown either way, this is a best-effort side
    file, not something the user is blocked on. """
    from util.easyplot.export_utils import export_plot_to_png
    try:
        export_plot_to_png ( plot_widget, filepath, scale = scale )
    except Exception as exc:
        dprint ( "WARNING: could not export plot to '{}': {}".format ( filepath, exc ) )
    return GLib.SOURCE_REMOVE   # [EN] run exactly once via GLib.idle_add -- see call sites below;
                                 # returning True (GLib.SOURCE_CONTINUE) here would make GLib keep
                                 # re-invoking this same export forever, on every idle tick.


def _pack_plot_with_statusbar (window, plot_widget):
    """ [EN] Shared by every WHAM results window below (histograms/PMF/
    heatmap): wraps `plot_widget` in a vertical GtkBox with a GtkStatusbar
    docked at the bottom, and returns a _StatusbarHoverLabel already
    wired as `plot_widget.RC_label` -- so a caller just does
    `_pack_plot_with_statusbar(window, self.plot)` instead of repeating
    this same box/statusbar/adapter boilerplate 3 times. """
    box = Gtk.Box ( orientation = Gtk.Orientation.VERTICAL )
    box.pack_start ( plot_widget, True, True, 0 )
    statusbar = Gtk.Statusbar ( )
    box.pack_start ( statusbar, False, False, 0 )
    window.add ( box )
    plot_widget.RC_label = _StatusbarHoverLabel ( statusbar )
    return plot_widget.RC_label


class pAnalysis:
    """ Class doc """

    def __init__ (self):
        """ Class initialiser """
        self.imgPlot = None

    def on_mouse_button_press (self, widget, event):
        dprint (widget, event )



    def _show_pmf_2d (self, pmf_path, title = None):
        """ WHAM 2D free energy map in its own window (2026-11-27):

        - crop: a rectangle dragged on the map (fills the RC limits) or the RC limits typed; the
          cropped map replaces the one in the window. The energy zero stays that of the full map.
        - colour scale: starts at the lowest/highest energy of the shown map; Scale min/max take
          values (relative to the zero, as the labels), Auto goes back to the shown map.
        - Full map: back to the whole PMF. Each crop is made on the map on screen.

        Cells without energy are drawn white and are not used in the limits.
        """
        from util.pmf_crop import read_pmf_2d, axis_labels, cells_in_range, crop_cells, finite_extent
        from util.easyplot import ImagePlot
        full = read_pmf_2d(pmf_path)
        zero = finite_extent(full[0])[0]

        plot = ImagePlot()
        plot.set_label_mode(mode = 1)
        plot.rect_select = lambda a0, a1, b0, b1: self._pmf_select_cells(state, a0, a1, b0, b1)
        self.imgPlot = plot
        state = {'view': full, 'plot': plot, 'zero': zero, 'full': full}

        window = Gtk.Window()
        window.set_default_size(900, 680)
        window.move(900, 300)
        window.set_title(title or pmf_path)
        window.set_tooltip_text(pmf_path)
        box = Gtk.Box(orientation = Gtk.Orientation.VERTICAL, spacing = 4, margin = 6)
        window.add(box)

        def entry (width = 9):
            e = Gtk.Entry(width_chars = width)
            return e

        row_region = Gtk.Box(spacing = 6)
        row_region.pack_start(Gtk.Label(label = 'RC2 (x):'), False, False, 0)
        state['x0'], state['x1'] = entry(), entry()
        row_region.pack_start(state['x0'], False, False, 0)
        row_region.pack_start(Gtk.Label(label = 'to'), False, False, 0)
        row_region.pack_start(state['x1'], False, False, 0)
        row_region.pack_start(Gtk.Label(label = '  RC1 (y):'), False, False, 0)
        state['y0'], state['y1'] = entry(), entry()
        row_region.pack_start(state['y0'], False, False, 0)
        row_region.pack_start(Gtk.Label(label = 'to'), False, False, 0)
        row_region.pack_start(state['y1'], False, False, 0)
        button_crop = Gtk.Button(label = 'Crop')
        button_crop.set_tooltip_text('Keep only the RC limits typed (or the rectangle dragged on the map).')
        button_full = Gtk.Button(label = 'Full map')
        row_region.pack_start(button_crop, False, False, 0)
        row_region.pack_start(button_full, False, False, 0)
        box.pack_start(row_region, False, False, 0)

        row_scale = Gtk.Box(spacing = 6)
        row_scale.pack_start(Gtk.Label(label = 'Colour scale, min:'), False, False, 0)
        state['smin'] = entry()
        row_scale.pack_start(state['smin'], False, False, 0)
        row_scale.pack_start(Gtk.Label(label = 'max:'), False, False, 0)
        state['smax'] = entry()
        row_scale.pack_start(state['smax'], False, False, 0)
        button_auto = Gtk.Button(label = 'Auto')
        button_auto.set_tooltip_text('Colour scale from the map on screen (enter values, then Enter)')
        row_scale.pack_start(button_auto, False, False, 0)
        box.pack_start(row_scale, False, False, 0)

        box.pack_start(plot, True, True, 0)
        statusbar = Gtk.Statusbar()
        box.pack_start(statusbar, False, False, 0)
        plot.RC_label = _StatusbarHoverLabel(statusbar)

        def fmt (value):
            return '{:.3f}'.format(value)

        def show (Z, R1, R2, scale_min = None, scale_max = None):
            """ Shows a map; the colour limits are absolute energies (None: from the map). """
            state['view'] = (Z, R1, R2)
            plot.set_display(Z, R1, R2, zero_ref = zero, value_min = scale_min, value_max = scale_max)
            xs, ys = axis_labels(R1, R2)
            state['x0'].set_text(fmt(xs.min())); state['x1'].set_text(fmt(xs.max()))
            state['y0'].set_text(fmt(ys.min())); state['y1'].set_text(fmt(ys.max()))
            state['smin'].set_text(fmt(plot.data_min)); state['smax'].set_text(fmt(plot.data_max))

        def on_crop (*_):
            try:
                Z, R1, R2 = state['view']
                xs, ys = axis_labels(R1, R2)
                x0, x1 = float(state['x0'].get_text()), float(state['x1'].get_text())
                y0, y1 = float(state['y0'].get_text()), float(state['y1'].get_text())
                a0, a1 = cells_in_range(xs, x0, x1)
                b0, b1 = cells_in_range(ys, y0, y1)
                show(*crop_cells(Z, R1, R2, a0, a1, b0, b1))
            except ValueError as error:
                self.main.simple_dialog.error(msg = 'Crop: {}'.format(error))
            except Exception:
                self.main.simple_dialog.error(msg = 'Type the RC limits as numbers (e.g. 1.25).')

        def on_full (*_):
            show(*state['full'])

        def on_scale (*_):
            try:
                low = float(state['smin'].get_text()); high = float(state['smax'].get_text())
                if not high > low:
                    raise ValueError
            except ValueError:
                self.main.simple_dialog.error(msg = 'Colour scale: min must be lower than max (numbers).')
                state['smin'].set_text(fmt(plot.data_min)); state['smax'].set_text(fmt(plot.data_max))
                return
            Z, R1, R2 = state['view']
            plot.value_min, plot.value_max = low + zero, high + zero
            plot.define_datanorm()
            plot.queue_draw()

        def on_auto (*_):
            Z, R1, R2 = state['view']
            show(Z, R1, R2)

        button_crop.connect('clicked', on_crop)
        button_full.connect('clicked', on_full)
        button_auto.connect('clicked', on_auto)
        state['smin'].connect('activate', on_scale)
        state['smax'].connect('activate', on_scale)
        state['smin'].connect('focus-out-event', lambda *_: on_scale() or False)
        state['smax'].connect('focus-out-event', lambda *_: on_scale() or False)
        state['show'] = show
        window.show_all()
        show(*full)
        return window

    def _pmf_select_cells (self, state, a0, a1, b0, b1):
        """ Rectangle dragged on the map: fills the RC limits with the region (Crop applies it). """
        from util.pmf_crop import axis_labels
        Z, R1, R2 = state['view']
        xs, ys = axis_labels(R1, R2)
        state['x0'].set_text('{:.3f}'.format(xs[a0])); state['x1'].set_text('{:.3f}'.format(xs[a1]))
        state['y0'].set_text('{:.3f}'.format(ys[b0])); state['y1'].set_text('{:.3f}'.format(ys[b1]))

    def run_analysis (self, parameters):
        """ Function doc """
        if parameters['analysis_type'] == 'wham':
            wham_analysis = WHAMAnalysis()
            TrueFalse, results = wham_analysis.run ( parameters )
            
            
            if TrueFalse:
                self.main.simple_dialog.info(msg = results['msg'] )
                
                if results['type'] == 0:
                    from util.easyplot import ImagePlot, XYPlot
                    import random
                    
                    '''                 Histograms                 '''
                    #self.plot = XYPlot(bg_color = [0,0,0])
                    self.plot = XYPlot( )
                    
                    # . 2026-12-29: densities on one grid shared by all windows (us_data.window_densities,
                    #   also used by the MBAR window and the Umbrella Sampling Browser). The *_histogram.dat
                    #   files have 360 bins over each window's own range (about 15 samples per bin): their
                    #   noise made the peaks taller and uneven, so the curves are drawn from the samples.
                    curves = None
                    try:
                        from ehbackend.us_data import read_ptres, window_densities
                        centres, densities = window_densities ( [ read_ptres ( f )[2] for f in parameters['file_names'] ] )
                        if len ( densities ) == len ( results['histograms'] ):
                            curves = [ ( list ( centres ), list ( d ) ) for d in densities ]
                    except Exception:
                        curves = None
                    for i , log in enumerate(results['histograms']):
                        
                        X = [] 
                        Y = [] 
                        
                        r = random.random()
                        g = random.random()
                        b = random.random()
                        rgb = [r,g,b,]
                        if curves is not None:
                            X, Y = curves[i]
                        else:
                            data = open(log, 'r')
                            for line in data:
                                line2 = line.split()
                                X.append(float(line2[0]) )
                                Y.append(float(line2[1]))
                            # . counts -> probability density (counts / N / bin width)
                            total = sum(Y)
                            if total > 0 and len(X) > 1:
                                width = abs(X[1] - X[0]) or 1.0
                                Y = [y / (total * width) for y in Y]
                        self.plot.add ( X = X, Y = Y,
                                        symbol = None, sym_color = [1,1,1], sym_fill = False,
                                        line = 'solid', line_color = rgb, energy_label = None,
                                        label = os.path.basename ( log ) )

                    #self.plot.Ymax_list= [100]
                    window =  Gtk.Window()
                    window.set_default_size(800, 300)
                    window.move(900, 300)
                    window.set_title('Histograms (probability density)')
                    _pack_plot_with_statusbar ( window, self.plot )

                    # [EN] User's own request -- "ao clicar no grafico
                    # (sobre uma das gaussianas) ele reconhece qual
                    # gaussiana/janela foi selecionada": curve index i ==
                    # results['histograms'][i], the SAME order they were
                    # add()'ed in just above, so the clicked curve's own
                    # 'label' (its source file's basename) already
                    # identifies the umbrella window directly -- no extra
                    # index-to-window bookkeeping needed. Shown in the
                    # WINDOW TITLE rather than the hover statusbar: the
                    # statusbar already gets overwritten by the very next
                    # mouse-motion event's own x/y readout, which would
                    # make a "you selected window N" message disappear
                    # again the instant the cursor moves off the line --
                    # the title bar persists until the next click instead.
                    def _on_histogram_curve_clicked ( index, label, window = window ):
                        if index is None:
                            window.set_title ( 'Histograms (probability density)' )
                        else:
                            window.set_title ( 'Histograms (probability density) -- selected: {}'.format ( label ) )
                    self.plot.on_curve_click_callback = _on_histogram_curve_clicked

                    window.show_all()

                    # [EN] User's own request -- auto-save a PNG of this
                    # plot to disk the moment WHAM finishes, no manual
                    # export click needed. Same folder + logfile-name
                    # prefix WHAMAnalysis.run() itself already uses for
                    # every other output file (results['pmf']/['histograms'],
                    # see wham.py's own PMF_file/output_file naming), so
                    # the PNGs sit right next to the data they were
                    # plotted from. Deferred one GLib idle tick past
                    # show_all() -- export_plot_to_png() needs the widget's
                    # OWN get_allocated_width/height() to already be real
                    # (not 0x0), which GTK only guarantees once the normal
                    # size-allocate cycle for this brand-new window has
                    # actually run, not necessarily synchronously inside
                    # show_all() itself.
                    histograms_png = os.path.join ( parameters['folder'], parameters['logfile'] + '_histograms.png' )
                    GLib.idle_add ( _export_plot_or_warn, self.plot, histograms_png )

                    X = []
                    Y = []
                    
                    '''                   PMF plot                  '''
                    #self.plot2 = XYPlot(bg_color = [0,0,0])
                    self.plot2 = XYPlot( )
                    dprint(results['pmf'])
                    data2 = open(results['pmf'], 'r')
                    for line in data2:
                        line2 = line.split()
                        if line2[1] == 'inf':
                            pass
                        else:
                            X.append(float(line2[0]) )
                            Y.append(float(line2[1]))

                    
                    
                    self.plot2.add ( X = X, Y = Y,
                                    symbol = 'dot', sym_color = [0,0,0], sym_fill = False, 
                                    line = 'solid', line_color = [0,0,0], energy_label = None)

                    # . 2026-10-23: 95% confidence interval from bootstrapping (pmf_errors file:
                    #   x, PMF, standard error, lower, upper)
                    if results.get ( 'pmf_errors' ):
                        lower, upper = ( [], [] ), ( [], [] )
                        for line in open ( results['pmf_errors'] ):
                            cols = line.split ( )
                            if len ( cols ) < 5 or 'inf' in cols or 'nan' in cols:
                                continue
                            lower[0].append ( float ( cols[0] ) ); lower[1].append ( float ( cols[3] ) )
                            upper[0].append ( float ( cols[0] ) ); upper[1].append ( float ( cols[4] ) )
                        for xs, ys in ( lower, upper ):
                            self.plot2.add ( X = xs, Y = ys, symbol = None, sym_color = [1,1,1], sym_fill = False,
                                             line = 'solid', line_color = [0.65, 0.65, 0.85], energy_label = None,
                                             label = '95% confidence limit' )
                    
                    window2 =  Gtk.Window()
                    window2.set_default_size(800, 300)
                    window2.move(100, 300)
                    # . 2026-10-26: was the full path of the PMF file as the title
                    window2.set_title('PMF: {}'.format(os.path.basename(results['pmf'])))
                    window2.set_tooltip_text(results['pmf'])
                    _pack_plot_with_statusbar ( window2, self.plot2 )
                    window2.show_all()

                    pmf_png = os.path.join ( parameters['folder'], parameters['logfile'] + '_pmf.png' )
                    GLib.idle_add ( _export_plot_or_warn, self.plot2, pmf_png )
                    
                if results['type'] == 1:
                    self._show_pmf_2d(results['pmf'], results['pmf'])

            else:
                self.main.simple_dialog.error(msg = results['msg'] )
                #dialog = Gtk.MessageDialog(
                #        parent=self.main.window,
                #        flags=Gtk.DialogFlags.MODAL,
                #        type=Gtk.MessageType.ERROR,
                #        buttons=Gtk.ButtonsType.OK,
                #        message_format=msg
                #    )
                #dialog.run()
                #dialog.destroy()

            
            #print (TrueFalse,msg )
            return TrueFalse
