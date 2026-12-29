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
from util.qc_engine_check import fix_qc_engine_paths, describe_qc_engine_report
import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk, GLib, Pango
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
from vismol.libgl.representations import SurfaceRepresentation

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
from gui.windows.setup.windows_and_dialogs import TextDialog


def _ensure_numpy_pickle_compat():
    """ A .easy file pickles VismolObject.frames (and a few other
        arrays) as REAL numpy.ndarray objects -- confirmed real: a
        session saved under numpy>=2.0 embeds a class reference to
        'numpy._core.multiarray._reconstruct' (numpy 2.0's renamed
        internal module), and unpickling that under an older numpy
        (<2.0, which has no 'numpy._core' at all) fails outright with
        "ModuleNotFoundError: No module named 'numpy._core'" -- this is
        exactly what several of this project's own working .easy files
        hit here (they were evidently saved under a newer numpy than
        the one this environment currently runs, e.g. from a different
        machine/OS setup), reported by the user as "não estou
        conseguindo abrir os arquivos .easy antigos".

        numpy>=2.0 itself keeps 'numpy.core' as a working (deprecated)
        alias precisely for this kind of backwards compatibility, so
        the reverse direction (old file, new numpy) already works with
        no help needed. There is no equivalent built forwards, so under
        an old numpy we register the alias ourselves -- purely so
        pickle's own class lookup can resolve the name; this never
        changes the numpy version or API used anywhere else in the app,
        and is a no-op (the `hasattr` check returns immediately) once
        numpy itself is upgraded past 2.0 here.
    """
    if hasattr(np, '_core'):
        return
    import sys
    import numpy.core
    import numpy.core.multiarray
    sys.modules.setdefault('numpy._core', numpy.core)
    sys.modules.setdefault('numpy._core.multiarray', numpy.core.multiarray)
    try:
        import numpy.core._multiarray_umath
        sys.modules.setdefault('numpy._core._multiarray_umath', numpy.core._multiarray_umath)
    except ImportError:
        pass


class LoadAndSaveData:
    """ Class doc """
    
    def __init__ (self):
        """ Class initialiser """
        pass

    def register_change_and_maybe_autosave (self):
        """ Ponto de entrada do criterio de autosave por CONTADOR DE EVENTOS
            (o criterio por TEMPO/timer periodico vive em main_window.py,
            MainWindow._on_autosave_timer_tick -- os dois disparam o mesmo
            _do_autosave() abaixo, o que vier primeiro).

            Chame este metodo (em vez de save_easyhybrid_session(tmp=True)
            direto) em qualquer acao que deva contar como "mudanca" para
            fins de autosave -- ver as chamadas ja existentes em
            treeview_menu.py/treeview_menu_new.py (_save_backup_file).

            Sempre marca self.changed = True (a mudanca aconteceu de
            qualquer forma, autosave ligado ou nao -- isso e' o que faz
            on_delete_event perguntar antes de fechar). O autosave de fato
            so' dispara se gl_parameters['autosave'] estiver ligado E o
            contador atingir gl_parameters['autosave_event_count'].
        """
        self.changed = True
        gl_parameters = self.vm_session.vm_config.gl_parameters
        if not gl_parameters.get('autosave', True):
            return
        self.autosave_change_counter += 1
        threshold = gl_parameters.get('autosave_event_count', 20)
        if self.autosave_change_counter >= threshold:
            self._do_autosave()

    def _do_autosave (self):
        """ Dispara o autosave de fato: grava <arquivo_da_sessao>~ (ou um
            arquivo temporario em vm_config.easyhybrid_tmp se a sessao ainda
            nao foi salva nenhuma vez -- ver save_easyhybrid_session(tmp=
            True) abaixo, que ja' cobria esse caso). Zera o contador de
            eventos. Chamado tanto pelo criterio de contador (acima) quanto
            pelo timer periodico (main_window.py). Nunca propaga excecao --
            uma falha de autosave nao deve interromper o uso normal do
            programa. """
        try:
            self.save_easyhybrid_session(filename=self.main.session_filename, tmp=True)
        except Exception as e:
            logger.warning('Autosave failed: %s', e)
        self.autosave_change_counter = 0

    def save_easyhybrid_session (self, filename = 'session.easy', tmp = False):
        """   
        When the interface makes some modification to the session, 
        a temporary file "filename.easy~" is saved. When the session 
        is saved by the user, the interface checks if there is a 
        temporary file and deletes it.
        """
        easyhybrid_session_data = {}
        backup = {}
        
        '''- - - - - - - - - - pDynamo systems - - - - - - - - - - - '''
        #easyhybrid_session_data['psystem'] = self.psystem
        '''- - - - - - - - - - - - - - - - - - - - - - - - - - - - - '''
        self.main.bottom_notebook.get_active_system_text_from_textbuffer()
        easyhybrid_session_data['systems'] = [ ]

        '''- - - - - - - - - - main window size - - - - - - - - - - '''
        # Saved separately from 'camera' below (window size is a plain
        # top-level GtkWindow property, not part of the 3D view's own
        # state) so that on load the window itself can be resized via
        # the normal, safe Gtk.Window.resize() -- restoring the window
        # to (close to) the size it was saved at means the GLArea child
        # naturally ends up at (close to) its own saved size too, from
        # ordinary layout, with no need to ever force a specific size
        # onto the GLArea widget directly (see the 'camera'/glarea_width
        # handling below, and its own BUG FIX note, for why that specific
        # approach silently broke the main treeview's rendering).
        window_width, window_height = self.main.window.get_size()
        easyhybrid_session_data['window'] = {
            'width' : int(window_width),
            'height': int(window_height),
        }

        '''- - - - - - - - - - camera/view orientation - - - - - - - - - - '''
        # Captures the state that fully determines how the scene is framed:
        # model_mat (world rotation/pan - every VismolObject inherits this
        # at creation time via set_model_matrix), the camera's view_matrix
        # (zoom/position), its near/far clipping planes (change with zoom
        # too), and zero_reference_point/dist_cam_zrp (used for pan, fog
        # and line width calculations). Restoring just these on load is
        # enough: objects loaded afterwards pick up vm_glcore.model_mat
        # automatically, they don't need their own per-object copy saved.
        glcamera = self.vm_session.vm_glcore.glcamera
        easyhybrid_session_data['camera'] = {
            'model_mat'           : np.copy(self.vm_session.vm_glcore.model_mat),
            'zero_reference_point': np.copy(self.vm_session.vm_glcore.zero_reference_point),
            'dist_cam_zrp'        : float(self.vm_session.vm_glcore.dist_cam_zrp),
            'view_matrix'         : np.copy(glcamera.view_matrix),
            'projection_matrix'   : np.copy(glcamera.projection_matrix),
            'z_near'              : float(glcamera.z_near),
            'z_far'               : float(glcamera.z_far),
            # [NEW - OPTIONAL property] Size of the GLArea (viewport) at
            # save time. Used on load to restore the same aspect
            # ratio and avoid camera distortion (the projection_matrix saved
            # above was computed for THIS aspect ratio; if the .easy is
            # reopened in a window of different size/proportion, without this
            # the image would be stretched/compressed). NEW key: files
            # .easy saved before this change simply will not have it --
            # load_easyhybrid_serialization_file uses .get() and only tries
            # to restore the size if the key exists, so old sessions
            # keep loading normally, just without this extra adjustment.
            'glarea_width'        : float(self.vm_session.vm_glcore.width),
            'glarea_height'       : float(self.vm_session.vm_glcore.height),
        }
        
        for e_id, system in self.psystem.items():
            
            if system == None:
                pass
            
            else:
                data   = {}
    
                #backup[e_id] = []
                #backup[e_id].append(system.e_treeview_iter)
                #backup[e_id].append(system.e_liststore_iter)
    
                #system.e_treeview_iter   = None
                #system.e_liststore_iter  = None
                
                data['system'] = system
                data['vobjects'] = []
                for key, vobject in self.vm_session.vm_objects_dic.items():
                    if system.e_id == vobject.e_id:
                        #data['frames'] = vobject.frames
                        #data['color_palette'] = vobject.color_palette
                        vobj_data = {}
                        vobj_data['frames']        = vobject.frames
                        vobj_data['color_palette'] = vobject.color_palette
                        vobj_data['name']          = vobject.name
                        vobj_data['active']        = vobject.active
                        vobj_data['key6']          = vobject.key6
                        vobj_data['cell_coordinates'] = vobject.cell_coordinates
                        
                        if key in system.e_logfile_data.keys():
                            vobj_data['logfile_data'] = system.e_logfile_data[key]
                        
                        if getattr (vobject, 'idx_2D_xy', False):
                            vobj_data['idx_2D_xy'] = vobject.idx_2D_xy
                        
                        if getattr (vobject, 'is_surface', False):
                            vobj_data['is_surface'] = vobject.is_surface
                            # [NOVO] Dados extras necessarios pra reconstruir a
                            # surface on load (see load_easyhybrid_serialization_
                            # file / _rebuild_surface_vobject_from_saved_data
                            # below). These are all NEW keys within vobj_data
                            # -- .easy sessions saved before this change only have
                            # 'is_surface' (without the keys below), so the loader
                            # keeps handling that case as before (surface
                            # skipped, rest of the session loads normally).
                            #
                            # surface_trajectory: the mesh (vertices/normals/faces
                            # per frame) already computed, the same thing the
                            # surface uses to draw in memory -- save it
                            # directly instead of trying to recompute on load (avoids
                            # depending on the QC system/.cube file/etc. still
                            # being available and identical).
                            vobj_data['surface_trajectory'] = getattr(vobject, 'surface_trajectory', None)
                            vobj_data['surface_type']       = getattr(vobject, 'surface_type', None)
                            vobj_data['parameters']         = getattr(vobject, 'parameters', None)
                            vobj_data['model_mat']          = np.copy(vobject.model_mat)
                            vobj_data['trans_mat']          = np.copy(vobject.trans_mat)
                            # MEP-specific setup (colormap + color
                            # limits), read/written by the "Surface Setup" window
                            # (see treeview_menu.py). Only exists for
                            # surface_type == "mep"; getattr with default None
                            # covers the other types without error.
                            vobj_data['mep_cmap_name'] = getattr(vobject, 'mep_cmap_name', None)
                            vobj_data['mep_vmin']      = getattr(vobject, 'mep_vmin', None)
                            vobj_data['mep_vmax']      = getattr(vobject, 'mep_vmax', None)
                            # One or two SurfaceRepresentation per surface
                            # object (e.g. "surface1"/"surface2" -- positive/
                            # negative lobe of an orbital, or just "surface1"
                            # for simple density/potential/MEP). Only needs
                            # to save 'surf_name' (the key used in
                            # vismol_object.surface_trajectory[frame][surf_name]
                            # to fetch vertices/colors/normals/indices -- see
                            # SurfaceRepresentation.draw_representation) and
                            # 'active'. The constructor's 'iso_color' parameter
                            # is NOT saved here because the class never actually
                            # uses it (accepted in __init__ but never becomes an attribute
                            # nor referenced in the rest of the class body --
                            # the real color is embedded per vertex within
                            # surface_trajectory itself, already saved above).
                            #
                            # 'render_mode' ("surface"/"lines" -- wireframe),
                            # 'alpha' (opacity) and 'smooth_shading' (flat vs.
                            # per-vertex normal) are the common controls of the
                            # "Surface Setup" window (treeview_menu.py) --
                            # saved here to restore exactly as the
                            # user left it, instead of always reverting to the
                            # default (opaque, filled, flat shading).
                            vobj_data['surface_representations'] = {}
                            for rep_name, rep in vobject.representations.items():
                                if isinstance(rep, SurfaceRepresentation):
                                    vobj_data['surface_representations'][rep_name] = {
                                        'surf_name'     : getattr(rep, 'surf_name', rep_name),
                                        'active'        : rep.active,
                                        'render_mode'   : getattr(rep, 'render_mode', 'surface'),
                                        'alpha'         : getattr(rep, 'alpha', 1.0),
                                        'smooth_shading': getattr(rep, 'smooth_shading', False),
                                    }
                        
                        data['vobjects'].append(vobj_data)
                            
                easyhybrid_session_data['systems'].append(data)
        
        #---------------------------------------------------------------
        """   
        When the interface makes some modification to the session, 
        a temporary file "filename.easy~" is saved. When the session 
        is saved by the user, the interface checks if there is a 
        temporary file and deletes it.
        """
        if tmp:
            
            #.Saves a temporary file with the same name as the original session + "~"
            if filename:
                tmpfile = filename+'~'
                with open(tmpfile,'wb') as outfile:
                    pickle.dump(easyhybrid_session_data, outfile)
            
            #.Saves a temporary file when there is no previous session name.
            else:
                tmpfile = os.path.join(self.vm_session.vm_config.easyhybrid_tmp, 
                                       self.random_code+'.easy')
                with open(tmpfile,'wb') as outfile:
                    pickle.dump(easyhybrid_session_data, outfile)
                


        else:
            with open(filename,'wb') as outfile:
                pickle.dump(easyhybrid_session_data, outfile)
                self.changed = False
            if os.path.exists(filename+'~'):
                os.remove(filename+'~')
            else:
                pass
        #---------------------------------------------------------------
            
        for e_id, data in backup.items():
            pass
            #self.psystem[e_id]
            #self.psystem[e_id].e_treeview_iter   = data[0]
            #self.psystem[e_id].e_liststore_iter  = data[1]
        
        self.main.session_filename = filename
        
        if tmp:
            pass
        else:
            self.main.bottom_notebook.status_teeview_add_new_item(message = ':  {}  saved'.format(filename),
                                                               system =  system )
            self.vm_session.vm_config.add_recent_file(filename, 'project')
        
        #'''- - - - - - - - - - - - vismol obejcts - - - - - - - - - - - '''
        #vobjects = {}
        #for key, vobject in self.vm_session.vm_objects_dic.items():
        #    parameters = {
        #                  'index'             : vobject.index            ,
        #                  'name'              : vobject.name             ,
        #                  'active'            : vobject.active           ,
        #                  'frames'            : vobject.frames           ,
        #                  'color_palette'     : vobject.color_palette    ,
        #                  'mass_center'       : vobject.mass_center      ,
        #                  'selected_atom_ids' : vobject.selected_atom_ids,
        #                  'index_bonds'       : vobject.index_bonds      ,
        #                                        
        #                  'colors'            : vobject.colors           ,
        #                  'color_indexes'     : vobject.color_indexes    ,
        #                 }
        #    vobjects[key] = parameters
        #easyhybrid_session_data['vobjects'] = vobjects
        #'''- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - '''

    def load_easyhybrid_serialization_file (self, filename = None, tmp = False):
        self.main.restart() 
        self.main.bottom_notebook.status_teeview_add_new_item(message = ':  {}  loaded'.format(filename), 
                                                               system =  None )
        if filename is None:
            return None
        _ensure_numpy_pickle_compat()
        with open(filename, "rb") as f:
            # Load the object from the file
            easyhybrid_session_data = pickle.load(f)
        #print(easyhybrid_session_data)

        '''- - - - - - - - - - main window size - - - - - - - - - - '''
        # Older .easy files won't have this key -- .get() returns None
        # and this is skipped, keeping whatever size the window already
        # has (same compatibility pattern as 'camera' below).
        # Gtk.Window.resize() only ever resizes the TOP-LEVEL window
        # itself -- unlike the GLArea-specific set_size_request() this
        # module used to also call (see the BUG FIX note below), there
        # is no shared-layout child widget whose geometry gets forced
        # here, so this does not carry that same risk.
        window_data = easyhybrid_session_data.get('window')
        if window_data is not None:
            self.main.window.resize(window_data['width'], window_data['height'])

        '''- - - - - - - - - - camera/view orientation - - - - - - - - - - '''
        # Older .easy files won't have this key - skip restoring and keep
        # whatever default view vm_glcore already has in that case.
        camera_data = easyhybrid_session_data.get('camera')
        if camera_data is not None:
            vm_glcore = self.vm_session.vm_glcore
            glcamera = vm_glcore.glcamera
            vm_glcore.model_mat            = np.copy(camera_data['model_mat'])
            vm_glcore.zero_reference_point = np.copy(camera_data['zero_reference_point'])
            vm_glcore.dist_cam_zrp         = camera_data['dist_cam_zrp']
            glcamera.set_view_matrix(np.copy(camera_data['view_matrix']))
            glcamera.set_projection_matrix(np.copy(camera_data['projection_matrix']))
            glcamera.z_near = camera_data['z_near']
            glcamera.z_far  = camera_data['z_far']
            glcamera.update_fog()
            
            # [OPTIONAL property] .easy files saved before this change do
            # not have 'glarea_width'/'glarea_height' -- .get() returns
            # None and the block below is skipped, without breaking
            # anything (same compatibility pattern as the 'camera' block
            # above).
            #
            # When present: recomputes the aspect ratio/projection_matrix
            # via resize_window() using that SAME saved size (with
            # z_near/z_far already restored above) -- the raw
            # projection_matrix restored just above was computed for the
            # aspect ratio AT SAVE TIME, which may not match the current
            # window's; resize_window ensures consistency. This is pure
            # matrix math, no widget geometry involved, so it is always
            # safe to do.
            #
            # [BUG FIX] This used to ALSO call
            # vm_widget.set_size_request(glarea_w, glarea_h) first, to
            # literally resize the GLArea to its saved pixel size. That
            # call is the confirmed root cause of the main object
            # treeview rendering completely blank after loading a .easy
            # file with a saved camera (i.e. any session actually saved
            # from a real, sized window) -- confirmed by a direct A/B
            # test: the SAME .easy file, in the SAME running process,
            # populates and renders the treeview correctly with this one
            # call skipped, and renders it blank with it present, despite
            # every introspectable treeview/widget property (model
            # contents, allocation, column widths, cell areas, colors,
            # realized/mapped/visible flags) being individually normal
            # either way -- i.e. a real GTK/GL widget-geometry side
            # effect, not a data or treeview-construction bug. Forcing a
            # GtkGLArea to a specific, likely-stale (saved at a different
            # window size) pixel size via set_size_request() during
            # startup is not needed for correctness anyway: resize_window()
            # alone already fixes the distortion this was meant to solve,
            # without touching any widget's actual allocated geometry.
            # [BUG FIX] The saved glarea_width/glarea_height reflect THIS
            # .easy's own window/paned proportions AT SAVE TIME, which can
            # differ from the CURRENT session's (e.g. a different
            # main_window_paned_v_ratio persisted in .config.json since
            # then -- see main_window.py's window_resize()/paned_V). Using
            # them instead of "whatever this session's viewport actually
            # is right now" is exactly what produced the reported bug:
            # camera distance/orientation restore correctly, but the image
            # looks slightly stretched, until the user manually resizes
            # any paned -- which forces vismol_gtkwidget.py's own reshape()
            # (the GLArea's native "resize" signal handler) to recompute
            # the projection matrix from the REAL current allocation,
            # "fixing" it. So: prefer the GLArea's own current real
            # allocation whenever it's already available (>0); glarea_w/h
            # is now only a fallback for the (early-startup) case where
            # the widget hasn't been allocated any real size at all yet.
            glarea_w = camera_data.get('glarea_width')
            glarea_h = camera_data.get('glarea_height')
            vm_widget = self.vm_session.vm_widget
            current_w = vm_widget.get_allocated_width()
            current_h = vm_widget.get_allocated_height()
            if current_w > 0 and current_h > 0:
                vm_glcore.resize_window(current_w, current_h)
            elif glarea_w and glarea_h:
                vm_glcore.resize_window(glarea_w, glarea_h)

            vm_glcore.queue_draw()

            # self.main.window.resize() above only QUEUES a resize -- GTK
            # applies it (and cascades into vm_widget's own reallocation,
            # and window_resize()'s own paned_V repositioning from the
            # persisted main_window_paned_v_ratio) on a LATER main-loop
            # iteration. The synchronous recompute just above can therefore
            # still see the OLD (pre-resize) allocation when the window
            # actually needs to change size on load; re-running the same
            # recompute once via GLib.idle_add (i.e. after the pending
            # resize/allocate/paned-reposition cascade has been processed,
            # which happens at a higher priority than idle callbacks)
            # closes that remaining race without guessing at timings.
            def _resync_projection_after_layout_settles():
                w = vm_widget.get_allocated_width()
                h = vm_widget.get_allocated_height()
                if w > 0 and h > 0:
                    vm_glcore.resize_window(w, h)
                    vm_glcore.queue_draw()
                return False
            GLib.idle_add(_resync_projection_after_layout_settles)

        # Collected across every system this load restores -- a system
        # pickled on one machine (or even just an older run on THIS
        # machine, before env vars/scratch paths changed) can easily have
        # a QC engine (XTB/ORCA/DFTB+) scratch folder, executable path or
        # (DFTB+) Slater-Koster folder that no longer exists; none of this
        # is checked anywhere else until an actual QC calculation is
        # attempted. See util/qc_engine_check.py -- fix_qc_engine_paths()
        # auto-redirects scratch/skfPath to a known-good folder on THIS
        # machine when possible (never the executable -- no safe way to
        # guess "the right" binary).
        qc_engine_entries = []

        for data  in easyhybrid_session_data['systems']:
            system = data['system']
            
            #.checking e_job_history attribute
            if hasattr(system, 'e_job_history'):
                pass
            else:
                system.e_job_history = {}
            
            name   = system.label
            tag    = system.e_tag
            #print('\n\n\n\n',system, name, tag, data['system'], data['vobjects'] )
            if len(data['vobjects']) == 0:
                pass
            else:
                self.add_new_system_to_psession (system = system, name  = name, tag = tag)
                self.main.main_treeview.add_new_system_to_treeview (system)
                ff  =  getattr(system.mmModel, 'forceField', "None")
                self.main.bottom_notebook.status_teeview_add_new_item(message = 'New System:  {} ({}) - Force Field:  {}'.format(system.label, system.e_tag, ff), system = system)

                qc_engine_entries.extend(self._get_qc_engine_report_entries(system))


                for vobj  in data['vobjects']:
                    frames = vobj['frames']
                    name   = vobj['name']
                    
                    #if 'key6' in vobj.keys():
                    
                    
                    if 'is_surface' in vobj.keys():
                        pass
                    else:
                        vobj['is_surface'] = False
                    
                    if vobj['is_surface']:
                        self._rebuild_surface_vobject_from_saved_data(system = system, vobj = vobj)
                    else:
                        vm_object = self._build_vobject_from_pdynamo_system ( system = system, name = name ) 
                        vm_object.frames = frames
                        vm_object.active = vobj['active']
                        
                        if 'key6' in vobj.keys():
                            vm_object.key6 = vobj['key6']
                         
                        
                        self.vm_session._add_vismol_object(vm_object, show_molecule = True,
                                                            autocenter = (camera_data is None))
                        
                        self.main.main_treeview.add_vismol_object_to_treeview(vm_object)
                        
                        self.main.add_vobject_to_vobject_liststore_dict(vm_object)
                        
                        self._apply_fixed_representation_to_vobject(vismol_object =vm_object)
                        self._apply_QC_representation_to_vobject(vismol_object =vm_object)
                        
                        self.main.refresh_widgets()
                        
                        if 'logfile_data' in vobj.keys():
                            system.e_logfile_data[vm_object.index] = vobj['logfile_data']
                        if 'idx_2D_xy' in vobj.keys():
                            vm_object.idx_2D_xy  = vobj['idx_2D_xy']
                            
                        if 'cell_coordinates' in vobj.keys():
                            vm_object.cell_coordinates  = vobj['cell_coordinates']
        if tmp:
            filename = filename.replace('~', '')
            self.main.session_filename = filename
        else:
            self.main.session_filename = filename
        self.main.process_manager_window.build_liststore_from_job_history (clear = True)

        # . Verification pass: confirms every system/object this load
        #   just added to the session actually has a row in the main
        #   treeview, rather than trusting that silently -- see
        #   verify_tree_matches_session()'s own docstring for the exact
        #   silent-failure case this is meant to catch.
        problems = self.main.main_treeview.verify_tree_matches_session()
        if problems:
            dprint('Treeview verification found {} problem(s) after loading "{}":'.format(len(problems), filename))
            for problem in problems:
                dprint('  -', problem)
            self.main.simple_dialog.info(
                msg='The session "{}" was loaded, but the treeview does not fully reflect it:\n\n{}'.format(
                    filename, '\n'.join(problems)))

        # . QC engine (XTB/ORCA/DFTB+) scratch-folder/executable/skfPath
        #   check, collected above while restoring each system -- see
        #   util/qc_engine_check.py and _get_qc_engine_report_entries()/
        #   _show_qc_engine_report_dialog() below (shared with
        #   load_a_new_pDynamo_system_from_dict() in session.py, for the
        #   direct-system-file, non-.easy load path).
        if qc_engine_entries:
            dprint('QC engine check found {} item(s) after loading "{}":'.format(
                len(qc_engine_entries), filename))
            self._show_qc_engine_report_dialog(
                qc_engine_entries, title='QC Engine Path Check -- "{}"'.format(os.path.basename(filename)))

    def _get_qc_engine_report_entries (self, system):
        """Runs fix_qc_engine_paths() on `system` (auto-redirects scratch/
        skfPath to a working folder on this machine when possible) and
        returns the resulting report entries (see describe_qc_engine_report)
        -- empty if the system has no QC model, or is already fully ok with
        nothing to redirect."""
        qc_report, qc_fixes = fix_qc_engine_paths(system)
        if qc_report is None or (not qc_fixes and qc_report['ok']):
            return []
        return describe_qc_engine_report(system.label, qc_report, qc_fixes)

    def _show_qc_engine_report_dialog (self, entries, title):
        """Shows `entries` (see _get_qc_engine_report_entries/
        describe_qc_engine_report) as a warning DIALOG (OK button, modal)
        whose content is a scrollable TextView -- not a plain
        Gtk.MessageDialog -- since a session with many systems can produce
        a long report; each auto-redirected path is highlighted so it
        stands out from the surrounding text. No-ops if `entries` is empty."""
        if not entries:
            return

        for entry in entries:
            dprint('  -', entry['text'])

        combined_text = '\n\n'.join(entry['text'] for entry in entries)
        qc_report_dialog = TextDialog(text=combined_text, title=title, parent=self.main.window)
        # TextDialog defaults to no wrapping (fine for the fixed-width
        # pDynamo logs TextWindow/TextDialog are normally used for) --
        # these messages are free-form and path-heavy, so wrap them
        # instead of relying on horizontal scrolling to read a
        # redirected path.
        qc_report_dialog.textview.set_wrap_mode(Gtk.WrapMode.WORD_CHAR)

        buffer = qc_report_dialog.textbuffer
        highlight_tag = buffer.get_tag_table().lookup('qc_redirect_new_path')
        if highlight_tag is None:
            highlight_tag = buffer.create_tag(
                'qc_redirect_new_path', foreground='#1E8449', weight=Pango.Weight.BOLD)

        start, end = buffer.get_bounds()
        full_text = buffer.get_text(start, end, True)
        for entry in entries:
            highlight = entry.get('highlight')
            if not highlight:
                continue
            search_from = 0
            while True:
                idx = full_text.find(highlight, search_from)
                if idx == -1:
                    break
                tag_start = buffer.get_iter_at_offset(idx)
                tag_end   = buffer.get_iter_at_offset(idx + len(highlight))
                buffer.apply_tag(highlight_tag, tag_start, tag_end)
                search_from = idx + len(highlight)

        qc_report_dialog.show()

    def _rebuild_surface_vobject_from_saved_data (self, system, vobj):
        """ Reconstroi um VismolObject de superficie (orbital/densidade/
            potencial/MEP/cubo externo -- ver surface_analysis_window.py)
            a partir dos dados salvos em save_easyhybrid_session.

            [PROPRIEDADE OPCIONAL / COMPATIVEL] Sessoes .easy salvas antes
            desta mudanca tem 'is_surface' mas nao tem 'surface_trajectory'
            -- nesse caso, a superficie e' simplesmente pulada (mesmo
            comportamento de sempre), sem quebrar o carregamento do resto
            da sessao.

            Nao recalcula a malha (nao chama de volta o gerador de
            orbital/densidade/MEP/etc.) -- so' restaura a malha ja'
            computada e salva (vertices/cores/normais/indices por frame,
            em vobj['surface_trajectory']), o que evita depender do
            sistema QC, do arquivo .cube original ou de qualquer estado
            de calculo ainda estarem disponiveis/identicos no momento do
            load.
        """
        name = vobj.get('name', 'surface')
        if vobj.get('surface_trajectory') is None:
            dprint('Surface object "%s" has no saved geometry (older .easy '
                   'file, or was created before this feature) -- skipping.' % name)
            return
        
        vobject_tmp = VismolObject(name = name, index = -1,
                                   vismol_session        = self.vm_session,
                                   trajectory            = [],
                                   bonds_pair_of_indexes = [0, 1])
        
        vobject_tmp.model_mat = vobj.get('model_mat', np.identity(4, dtype=np.float32))
        vobject_tmp.trans_mat = vobj.get('trans_mat', np.identity(4, dtype=np.float32))
        vobject_tmp.surface_trajectory = vobj['surface_trajectory']
        vobject_tmp.parameters         = vobj.get('parameters')
        vobject_tmp.surface_type       = vobj.get('surface_type')
        vobject_tmp.frames             = vobj['frames']
        vobject_tmp.active             = vobj.get('active', True)
        vobject_tmp.is_surface         = True
        vobject_tmp.e_id               = system.e_id
        
        # Setup especifico de MEP (colormap + limites de cor). getattr/get
        # com default None: para outros surface_type, essas chaves existem
        # in vobj (saved as None) and simply do nothing here.
        if vobj.get('mep_cmap_name') is not None:
            vobject_tmp.mep_cmap_name = vobj['mep_cmap_name']
        if vobj.get('mep_vmin') is not None:
            vobject_tmp.mep_vmin = vobj['mep_vmin']
        if vobj.get('mep_vmax') is not None:
            vobject_tmp.mep_vmax = vobj['mep_vmax']
        
        # Recreates one SurfaceRepresentation per saved entry (normally
        # "surface1" and, for orbital/MEP, also "surface2" -- see
        # save_easyhybrid_session). Each one fetches its own mesh from
        # vobject_tmp.surface_trajectory[frame][surf_name] at draw
        # time, so we only need to recreate the object with the same
        # saved surf_name/active -- there is no mesh to pass here.
        surface_reps = vobj.get('surface_representations') or {}
        for rep_name, rep_data in surface_reps.items():
            rep = SurfaceRepresentation(
                vismol_object = vobject_tmp,
                vismol_glcore = self.vm_session.vm_glcore,
                name          = 'surface',
                active        = rep_data.get('active', True),
                indexes       = [],
                is_dynamic    = False,
                surface_name  = rep_data.get('surf_name', rep_name),
            )
            # Restores wireframe/opacity/shading exactly as the user
            # left it ("Surface Setup" window, treeview_menu.py) -- without this,
            # every reloaded surface would revert to the default (opaque,
            # filled, flat shading), losing any adjustment made.
            if hasattr(rep, 'set_render_mode'):
                rep.set_render_mode(rep_data.get('render_mode', 'surface'))
            if hasattr(rep, 'set_alpha'):
                rep.set_alpha(rep_data.get('alpha', 1.0))
            if hasattr(rep, 'set_shading_mode'):
                rep.set_shading_mode('smooth' if rep_data.get('smooth_shading', False) else 'flat')
            vobject_tmp.representations[rep_name] = rep
        
        self.vm_session._add_vismol_object(vobject_tmp, show_molecule = False, autocenter = False)
        # [KNOWN LIMITATION] When generating a surface for the first time
        # (surface_analysis_window.py), it is nested in the treeview under the
        # vobject that originated it (vobj_parent = <original vobject>.
        # e_treeview_iter). Here we only have 'system' (the pDynamo system) at
        # hand, not the specific parent vobject -- e_treeview_iter lives in the
        # VOBJECT, not the system (see main_treeview.py). Passing the wrong
        # iter would risk an AttributeError/incorrect behavior, so
        # for now the reconstructed surface enters as a TOP-level item in the
        # treeview (still functional/visible, just not visually nested
        # under the original molecule as the first time).
        self.main.main_treeview.add_vismol_object_to_treeview(vobject_tmp)
        self.main.add_vobject_to_vobject_liststore_dict(vobject_tmp)
        self.main.refresh_widgets()
        
    def save_special_PDB (vObject):
        """ Function doc """
