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
#from GTKGUI.gtkWidgets.filechooser import FileChooser
#from easyhybrid.pDynamoMethods.pDynamo2Vismol import *
import gc
import os
import threading
import time
import numpy as np

from gui.widgets.custom_widgets import SystemComboBox
from gui.widgets.custom_widgets import CoordinatesComboBox


VISMOL_HOME = os.environ.get('VISMOL_HOME')
HOME        = os.environ.get('HOME')


from util.window_parent import attach_to_main


class NormalModesAnalysisWindow(Gtk.Window):
    """ Class doc """
    def __init__(self, main = None, system_liststore = None ):
        """ Class initialiser """
        self.main          = main#self.main.system_liststore
        self.home                  = main.home
        self.visible               = False        
        self.p_session             = main.p_session
        self.vm_session            = main.vm_session
        
        self.modes = None
        self.ir_window = None
        self.running = False
        self.stop_thread = True
        
        self.lower = 0
        self.upper = 0
        
        self.selection_liststore       = Gtk.ListStore(str, int)
        self.selection_liststore_dict  =   {
                                           # system_e_id : Gtk.ListStore(str, int)
                                           }
    
    def open_window (self):
        """  """
        if self.visible  ==  False:
            self.builder = Gtk.Builder()
            self.builder.add_from_file(os.path.join(self.home,'src/gui/windows/analysis/normal_modes_analysis_window.glade')) #/home/fernando/programs/EasyHybrid3/gui/windows/normal_mode_analysis.glade
            self.builder.connect_signals(self)
            
            self.window = self.builder.get_object('window')
            self.window.set_default_size(390, 600)
            self.window.set_title('Normal Modes')  
            attach_to_main(self.window, self.main)
            
            
            
            
            # - - - - - - - systems combobox - - - - - - -
            '''--------------------------------------------------------------------------------------------'''
            self.box1 = self.builder.get_object('box_system')
            self.system_names_combo = SystemComboBox (self.main)
            #self.system_names_combo =self.builder.get_object('systems_combobox')
            #self.system_names_combo.set_model(self.main.system_liststore)

            self.system_names_combo.connect("changed", self.on_system_names_combobox_changed)
            #renderer_text = Gtk.CellRendererText()
            #self.system_names_combo.pack_start(renderer_text, True)
            #self.system_names_combo.add_attribute(renderer_text, "text", 0)
            '''--------------------------------------------------------------------------------------------'''
            self.box1.pack_start(self.system_names_combo, False, False, 0)


            self.coordinates_liststore = Gtk.ListStore(str, int, int) 
            self.coordinates_liststore.append(['New Visual Object', -1 , -1])
            # - - - - - - - coordinates combobox - - - - - - -
            '''--------------------------------------------------------------------------------------------'''
            self.coordinates_combobox =self.builder.get_object('coordinates_combobox')
            renderer_text2 = Gtk.CellRendererText()
            self.coordinates_combobox.pack_start(renderer_text2, True)
            self.coordinates_combobox.add_attribute(renderer_text2, "text", 0)
            self.coordinates_combobox.connect("changed", self.on_coordinates_combobox_changed)
            '''--------------------------------------------------------------------------------------------'''
            
            
            system  = self.main.p_session.get_system()
            for row in self.main.vobject_liststore_dict[self.main.p_session.active_id]:
                
                a = list (row)
                self.coordinates_liststore.append([a[0], a[1], a[2]])

            
            self.coordinates_combobox.set_model(self.coordinates_liststore)
            # . 2026-10-24: start on the active system and on 'New Visual Object' (both were empty)
            if self.main.p_session.active_id in self.main.p_session.psystem:
                self.system_names_combo.set_active_system(e_id = self.main.p_session.active_id)
            self.coordinates_combobox.set_active(0)
            




            self.liststore = Gtk.ListStore(bool , #0 system_e_id
                                           str  , #1 vobject
                                           str  , #2 name
                                           str  , #3 symmetry (irreducible representation)
                                           str  , #4 IR intensity (km/mol), '?' if not computed
                                           )
            
            #for i in range(0,10):
            #    self.liststore.append([False, str(i), str(i**3)])
        
            
            self.treeview = self.builder.get_object('selection_treeview')



            # column
            renderer_radio = Gtk.CellRendererToggle()
            renderer_radio.set_radio(True)
            renderer_radio.connect("toggled", self.on_cell_active_radio_toggled)
            column_radio = Gtk.TreeViewColumn("A", renderer_radio, active=0)
            self.treeview.append_column(column_radio)

            # column
            renderer_text = Gtk.CellRendererText()
            column_text = Gtk.TreeViewColumn("Mode", renderer_text, text=1)
            column_text.set_sizing(Gtk.TreeViewColumnSizing.AUTOSIZE)
            column_text.set_resizable(True)
            self.treeview.append_column(column_text)        



            # column
            renderer_text = Gtk.CellRendererText()
            column_text = Gtk.TreeViewColumn("Frequency (cm⁻¹)", renderer_text, text=2)
            column_text.set_sizing(Gtk.TreeViewColumnSizing.AUTOSIZE)
            column_text.set_resizable(True)
            self.treeview.append_column(column_text)

            # column
            renderer_text = Gtk.CellRendererText()
            column_text = Gtk.TreeViewColumn("Symmetry", renderer_text, text=3)
            column_text.set_sizing(Gtk.TreeViewColumnSizing.AUTOSIZE)
            column_text.set_resizable(True)
            self.treeview.append_column(column_text)

            # column
            renderer_text = Gtk.CellRendererText()
            column_text = Gtk.TreeViewColumn("IR Intensity", renderer_text, text=4)
            column_text.set_sizing(Gtk.TreeViewColumnSizing.AUTOSIZE)
            column_text.set_resizable(True)
            self.treeview.append_column(column_text)

            self.treeview.set_model(self.liststore)
                    
            #self.connect('row-activated', self.on_select)
            #self.connect('button-release-event', self.on_treeview_mouse_button_release_event )






            self.spin_button =self.builder.get_object('spin_button')
            # . 2026-10-24: amplitude of the animation. The trajectories carry the thermal
            #   amplitude of each mode (0.02-0.1 A for most modes: nothing visible; several A for
            #   very soft modes); each mode is rescaled to this largest atomic displacement.
            amp_box = self.spin_button.get_parent()
            self.spin_amplitude = Gtk.SpinButton.new_with_range(0.05, 3.0, 0.05)
            self.spin_amplitude.set_digits(2)
            self.spin_amplitude.set_value(0.5)
            self.spin_amplitude.set_tooltip_text('Largest atomic displacement of the animated mode (A). '
                                                 'The modes are computed with their thermal amplitude, '
                                                 'too small to see for most modes.')
            self.spin_amplitude.connect('value-changed', lambda *_: self.apply_amplitude())
            amp_box.pack_start(Gtk.Label(label='Amplitude (A)'), False, False, 4)
            amp_box.pack_start(self.spin_amplitude, False, False, 0)






            # - - - - - - - Selection Treeview - - - - - - -
            '''--------------------------------------------------------------------------------------------'''
            '''
            self.treeview = self.builder.get_object('selection_treeview')
            for i, column_title in enumerate(['Selection',"Number of Atoms"]):
                renderer = Gtk.CellRendererText()
                column = Gtk.TreeViewColumn(column_title, renderer, text=i)
                self.treeview.append_column(column)
            self.treeview.set_model(self.selection_liststore)

            self.treeview.connect('row_activated', self.on_treeview_Objects_row_activated )
            self.treeview.connect('button-release-event', self.on_treeview_Objects_button_release_event )
            '''
            '''--------------------------------------------------------------------------------------------'''


            # . Thermochemistry (RRHO) from the imported frequencies
            ir_button = self.builder.get_object('button_plot_ir_spectrum')
            self.button_thermochemistry = Gtk.Button(label='Thermochemistry (RRHO)...')
            self.button_thermochemistry.set_tooltip_text('Zero-point energy, enthalpy, entropy and free energy '
                                                         '(ideal gas, rigid rotor, harmonic oscillator) from the '
                                                         'imported frequencies, at any temperature and pressure.')
            self.button_thermochemistry.connect('clicked', self.on_button_thermochemistry)
            ir_button.get_parent().pack_start(self.button_thermochemistry, False, True, 0)
            ir_button.get_parent().reorder_child(self.button_thermochemistry, 2)

            #self.refresh_system_liststore()
            self.treeview_menu         = TreeViewMenu(self)
            self.window.show_all()                                               
            #self.system_names_combo.set_active(0)
            self.visible    =  True
            '''--------------------------------------------------------------------------------------------'''

    def close_window (self, button, data  = None):
        """ Function doc """

        self.stop(None)
        #self.running = False  


        self.window.destroy()
        self.visible    =  False
        #print('self.visible',self.visible)
    
    def on_cell_active_radio_toggled (self, widget, path):
        """ Function doc """
        selected_path = Gtk.TreePath(path)
        for row in self.liststore:
            ##print(row.path, selected_path)
            row[0] = row.path == selected_path
            
            if row.path == selected_path:
                #print (row[0],  row[1],  row[2], self.modes[int(row[1])][1])
                
                self.lower = int(self.modes[int(row[1])][1][0])
                self.upper = int(self.modes[int(row[1])][1][1])
                self.value = int(self.lower) 
                if getattr(self, 'ir_window', None) is not None and widget is not None:
                    self.ir_window.select_mode(int(row[1]))
            else:
                pass    
    
    def on_button_import (self, button):
        """ Function doc """
        dialog = Gtk.FileChooserDialog("Normal Modes: choose the job folder (or its mode folders)", self.window,
                                       Gtk.FileChooserAction.SELECT_FOLDER,
                                       (Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL,
                                        Gtk.STOCK_OPEN, Gtk.ResponseType.OK))
        dialog.set_select_multiple(True)
        
        parameters = {}
        
        response = dialog.run()
        if response == Gtk.ResponseType.OK:
            # Get the list of selected folder paths
            folder_paths = dialog.get_filenames()
            #print(folder_paths)
            
            #-----------------------------------------------------------------
            tree_iter = self.system_names_combo.get_active_iter()
            if tree_iter != None:
                model = self.system_names_combo.get_model()
                parameters['system_id'] = model[tree_iter][1]
            
            else:
                parameters['system_id'] = 0
            #-----------------------------------------------------------------
            
            
            
            #-----------------------------------------------------------------
            tree_iter = self.coordinates_combobox.get_active_iter()
            if tree_iter != None:
                model = self.coordinates_combobox.get_model()
                parameters['vobject_id'] = model[tree_iter][1]
            
            else:
                parameters['vobject_id'] = -1
            #-----------------------------------------------------------------
            
            
            
            parameters['new_vobj_name'] = 'normal modes'
            parameters['data_type']     = 'normal_modes'

            parameters['trajectories'] = folder_paths
            parameters['logfile'] = False
            try:
                self.modes = self.p_session.import_data (parameters)
            except Exception as error:
                dialog.destroy()
                self.main.simple_dialog.info(msg=str(error), title='Normal Modes')
                return
            
            
            self.liststore.clear()# = Gtk.ListStore(bool , #0 system_e_id           
                                  #         str  , #1 vobject 
                                  #         str  , #2 name 
                                  #
                                  #         )
            
            for i, data in self.modes.items():
                symmetry  = data[2] if len(data) >= 3 else '?'
                intensity = data[3] if len(data) >= 4 else '?'
                try:    intensity = '{:.4f}'.format(float(intensity))
                except (TypeError, ValueError): intensity = '?'
                self.liststore.append([False, str(i), '{:.3f}'.format(float(data[0])), symmetry, intensity])
            self.stop(None)
            self.lower = self.upper = 0
            self._refresh_coordinates_after_import(parameters['system_id'])
            self.apply_amplitude()
        dialog.destroy()

    def _refresh_coordinates_after_import (self, system_id):
        """ 2026-10-24: lists the new object of the modes in Coordinates and selects it
            (without reloading the list of modes). """
        try:
            self.coordinates_liststore.clear()
            self.coordinates_liststore.append(['New Visual Object', -1, -1])
            active = 0
            for k, row in enumerate(self.main.vobject_liststore_dict[system_id]):
                self.coordinates_liststore.append([row[0], row[1], row[2]])
                v = self.vm_session.vm_objects_dic.get(row[1])
                if v is not None and getattr(v, 'normal_modes_dict', None) is self.modes:
                    active = k + 1
            self.coordinates_combobox.handler_block_by_func(self.on_coordinates_combobox_changed)
            self.coordinates_combobox.set_active(active)
            self.coordinates_combobox.handler_unblock_by_func(self.on_coordinates_combobox_changed)
        except Exception as error:
            dprint('normal modes: could not refresh the coordinates list', error)

    def on_button_plot_ir_spectrum (self, button):
        """ IR spectrum of the listed modes with an intensity (ir_spectrum_window.py). Only
            modes from a Normal Modes job run with "Compute IR intensities" have one ('?'
            otherwise). """
        modes = []
        for row in self.liststore:
            try:
                modes.append((int(row[1]), float(row[2]), float(row[4])))
            except (TypeError, ValueError):
                continue
        if not modes:
            self.main.simple_dialog.info(
                msg="No modes with a computed IR intensity to plot.\n\n"
                    "Re-run Simulate -> Normal Modes with \"Compute IR "
                    "intensities\" enabled, then import those modes here.",
                title="Normal Modes")
            return
        from gui.windows.analysis.ir_spectrum_window import IRSpectrumWindow
        system = self.p_session.psystem.get(self.system_names_combo.get_system_id()) \
            if hasattr(self.system_names_combo, 'get_system_id') else None
        self.ir_window = IRSpectrumWindow(self.main, modes, title=getattr(system, 'label', '') or '',
                                          parent=self.window, on_mode_clicked=self.select_mode)
        self.ir_window.window.connect('destroy', lambda *_: setattr(self, 'ir_window', None))

    def select_mode (self, mode):
        """ Picks a mode (as its radio button does); used by the IR spectrum window. """
        for row in self.liststore:
            if row[1] == str(mode):
                path = row.path
                self.on_cell_active_radio_toggled(None, str(path))
                self.treeview.scroll_to_cell(path, None, True, 0.5, 0)
                return

    def on_button_thermochemistry (self, button):
        """ RRHO thermochemistry of the imported modes (see thermochemistry_window.py). """
        frequencies = []
        for row in self.liststore:
            try:
                frequencies.append(float(row[2]))
            except (TypeError, ValueError):
                pass
        if not frequencies:
            self.main.simple_dialog.info(msg="Import the normal modes of a system first.")
            return
        system_id = self.system_names_combo.get_system_id() if hasattr(self.system_names_combo, 'get_system_id') else None
        if system_id is None:
            system_id = self.p_session.active_id
        system = self.p_session.psystem.get(system_id)
        if system is None:
            self.main.simple_dialog.info(msg="Choose the system of these normal modes.")
            return
        from gui.windows.analysis.thermochemistry_window import ThermochemistryWindow
        self.thermochemistry_window = ThermochemistryWindow(self.main, system, frequencies, system.label)

    def _coordinates_model_update (self, e_id):
        """ Function doc """
        #------------------------------------------------------------------------------------
        '''The combobox accesses, according to the id of the active system, 
        listostore of the dictionary object_list state_dict'''
        if self.Visible:
            #e_id = self.main.p_session.active_id 
            self.combobox_starting_coordinates.set_model(e_id)
            #------------------------------------------------------------------------------------
            size = len(self.main.vobject_liststore_dict[e_id])
            self.combobox_starting_coordinates.set_active(size-1)
            #------------------------------------------------------------------------------------
        else:
            pass
    
    
    def update_window (self, system_names = True, coordinates = False,  selections = True):
        """ Function doc """
        if self.visible:
            
            _id = self.system_names_combo.get_active()
            if _id == -1:
                '''_id = -1 means no item inside the combobox'''
                #self.selection_liststore.clear()
                #self.coordinates_liststore.clear()
                return None
            else:    
                _, system_id = self.main.system_liststore[_id]
            
            
            #if system_names:
            #    self.refresh_system_liststore ()
            #    self.system_names_combo.set_active(_id)
            #
            #if coordinates:
            #    self.refresh_coordinates_liststore ()
            #
            #
            if selections:
                _, system_id = self.main.system_liststore[_id]
                self.refresh_selection_liststore(system_id)
        else:
            pass
    
    
    def update (self, system_names = True, coordinates = False,  selections = True ):
        """ Function doc """
        pass
    
    def refresh_system_liststore (self):
        """ Function doc """
        self.main.refresh_system_liststore()
    
    def refresh_selection_liststore (self, system_id = None ):
        """ Function doc """
        self.selection_liststore.clear()
        
        
        ''' QC atoms'''
        if self.p_session.psystem[system_id].qcModel:
            self.p_session.psystem[system_id].e_selections["QC atoms"] = list(self.p_session.psystem[system_id].qcState.pureQCAtoms)


        '''Fixed atoms'''
        if self.p_session.psystem[system_id].freeAtoms is None:
            pass
        
        else:
            self.p_session.psystem[system_id].e_selections["fixed atoms"] = self.p_session.get_fixed_atoms_from_system(self.p_session.psystem[system_id])
  
        
        for selection , indexes in self.p_session.psystem[system_id].e_selections.items():
            self.selection_liststore.append([selection, len(indexes)])
    
    
    def refresh_coordinates_liststore(self, system_id = None):
        """ Function doc """
        cb_id = self.coordinates_combobox.get_active()
        
        if system_id:
            pass
        else:
            _id = self.system_names_combo.get_active()
            if _id == -1:
                return False
            else:
                #print('_id', _id)
                _, system_id = self.main.system_liststore[_id]
        
        self.coordinates_liststore.clear()
        for key , vobject in self.vm_session.vm_objects_dic.items():
            if vobject.e_id == system_id:
                self.coordinates_liststore.append([vobject.name, key])
        
        self.coordinates_combobox.set_active(len(self.coordinates_liststore)-1)
        
    
    def on_system_names_combobox_changed (self, widget):
        """ Function doc """
        index = self.system_names_combo.get_system_id()
       
        #if index == -1:
        #    '''_id = -1 means no item inside the combobox'''
        #    return None
        #
        #else:    
        #    _, system_id = self.main.system_liststore[index]
        
    
    def on_coordinates_combobox_changed(self, widget):
        """ Function doc """
        index = self.coordinates_combobox.get_active()
       
        if index == -1:
            '''_id = -1 means no item inside the combobox'''
            return None
        
        else:    
            name, vobject_id, system_id = self.coordinates_liststore[index]
            
            #print(name, vobject_id, system_id)
            
            try:
                vobject = self.vm_session.vm_objects_dic[vobject_id]
                self.liststore.clear()
                # . 2026-10-24: the radio buttons read self.modes (was None for an object
                #   chosen here instead of imported in this session)
                self.modes = vobject.normal_modes_dict
                self.lower = self.upper = 0
                self.apply_amplitude(vobject)
                for i, data in vobject.normal_modes_dict.items():
                    symmetry  = data[2] if len(data) >= 3 else '?'
                    intensity = data[3] if len(data) >= 4 else '?'
                    try:    intensity = '{:.4f}'.format(float(intensity))
                    except (TypeError, ValueError): intensity = '?'
                    self.liststore.append([False, str(i), data[0], symmetry, intensity])
            except:
                dprint('vobject has no Normal Modes data')
                pass
            
            #self.coordinates_liststore = Gtk.ListStore(str, int, int) 
            #self.coordinates_liststore.append(['New Visual Object', -1 , -1])
            #
            ##system  = self.main.p_session.get_system()
            #for row in self.main.vobject_liststore_dict[system_id]:
            #    
            #    a = list (row)
            #    self.coordinates_liststore.append([a[0], a[1], a[2]])
            #
            #self.coordinates_combobox.set_model(self.coordinates_liststore)
            #print (_, system_id)
            #
            ##self.refresh_selection_liststore (system_id)
            #
            ##size  =  len(list(self.main.vobject_liststore_dict[system_id]))
            #self.coordinates_combobox.set_active(0)

        
    def on_treeview_Objects_row_activated(self, tree, event, data):
        
        _id = self.system_names_combo.get_active()
        _, system_id = self.main.system_liststore[_id]
        
        selection     = self.treeview.get_selection()
        (model, iter) = selection.get_selected()
        
        '''
        "key" is the acesses key to the dictionary containg the selection lists
        there is no two selection lists with the same name.
        indexes =  A list of atoms for selection
        '''
        key     = model.get_value(iter, 0)
        indexes = self.p_session.psystem[system_id].e_selections[key] 
    
        
        '''
        first we have to get the indexes from the comboboxes. These indexes are 
        not the same access keys as systema or vobject, they are just the 
        positions in the respective liststores
        '''
        sys_names_cb_index = self.system_names_combo.get_active()
        coords_cb_index    = self.coordinates_combobox.get_active()
        
        
        _, e_id          = self.main.system_liststore[sys_names_cb_index]
        _, vobj_id, e_id = self.main.vobject_liststore_dict[e_id][coords_cb_index]
        

        '''----------------------------- Applying the selection ------------------------------------'''
        vobject = self.vm_session.vm_objects_dic[vobj_id]
        self.vm_session.selections[self.vm_session.current_selection].selecting_by_indexes (vismol_object = vobject, indexes = indexes, clear = True)
        self.vm_session.selections[self.vm_session.current_selection].active = True
        '''-----------------------------------------------------------------------------------------'''
                
        self.vm_session.vm_glcore.queue_draw()
        
    
    def on_treeview_Objects_button_release_event(self, tree, event):
        '''
         str  ,   #                                   # 0
         bool ,   # toggle active=1                   # 1
         bool ,   # toggle visible = 3                # 2 
                                                      
         bool ,   # radio  active  = 2                # 3 
         bool ,   # radio  visible = 4                # 4 
                                                      
         bool  ,  # traj radio  active = 5            # 5 
         bool  ,  # is trajectory radio visible?      # 6 
                                                      
         int,     #                                   # 7
         int,     # pdynamo system index              # 8
         int,)    # frames  # 9
        '''
        
        
        _id = self.system_names_combo.get_active()
        if _id == -1:
            '''_id = -1 means no item inside the combobox'''
            return None
        else:    
            _, system_id = self.main.system_liststore[_id]
            
            
            
        if event.button == 3:
            selection     = self.treeview.get_selection()
            (model, iter) = selection.get_selected()
            for item in model:
                pass
                #print (item[0], model[iter][0])
            if iter != None:
                self.treeview_menu.open_menu(iter, system_id)

        if event.button == 1:
            dprint ('event.button == 1')


    def _modes_object (self):
        for v in self.vm_session.vm_objects_dic.values():
            if self.modes is not None and getattr(v, 'normal_modes_dict', None) is self.modes:
                return v
        return None

    def apply_amplitude (self, vobject = None):
        """ Rescales the frames of every mode of the object (from a copy of the imported
            frames) so that its largest atomic displacement is the Amplitude. The center of
            each mode is the mean of its frames (a whole number of cycles). """
        vobject = vobject or self._modes_object()
        modes   = getattr(vobject, 'normal_modes_dict', None) if vobject is not None else None
        if not modes or not hasattr(self, 'spin_amplitude'):
            return
        frames = np.asarray(vobject.frames)
        original = getattr(vobject, 'normal_modes_original_frames', None)
        if original is None or original.shape != frames.shape:
            original = frames.copy()
            vobject.normal_modes_original_frames = original
        amplitude = float(self.spin_amplitude.get_value())
        new = original.copy()
        for data in modes.values():
            lo, hi = data[1][0], data[1][1]
            if lo is None or hi is None or hi - lo < 2:
                continue
            block  = original[lo:hi]
            center = block.mean(axis = 0)
            disp   = block - center
            dmax   = float(np.linalg.norm(disp, axis = 2).max())
            if dmax > 1.0e-6:
                new[lo:hi] = center + disp * (amplitude / dmax)
        vobject.frames = new.astype(frames.dtype)
        frame = self.vm_session.get_frame()
        self.vm_session.set_frame(int(frame or 0))
        self.vm_session.vm_glcore.queue_draw()

    # . 2026-10-24: the animation runs on a GLib timer in the GTK thread. It used a Python
    #   thread that called set_frame() (OpenGL/GTK) from outside the main loop, and switching
    #   modes while playing walked through the frames of the other modes.
    def play (self, button):
        if self.running:
            return
        if self.upper <= self.lower:
            self.main.simple_dialog.info(msg="Choose a mode first (the button in the first column).",
                                         title="Normal Modes")
            return
        self.running = True
        self.stop_thread = False
        self.value = self.lower
        self._schedule_next_frame(0)

    def _schedule_next_frame (self, delay_ms = None):
        if delay_ms is None:
            fps = max(1.0, float(self.spin_button.get_value()))
            delay_ms = int(1000.0 / fps)
        GLib.timeout_add(delay_ms, self._animation_tick)

    def _animation_tick (self):
        if not self.running or not self.visible:
            self.running = False
            return False
        if self.value < self.lower or self.value >= self.upper:
            self.value = self.lower
        self.vm_session.set_frame(int(self.value))
        self.value += 1
        self._schedule_next_frame()     # . the FPS can change while playing
        return False

    def stop (self, button):
        """ Function doc """
        self.stop_thread = True
        self.running = False

    def forward (self, button):
        """ Function doc """
        value =  int(self.scale.get_value())
        value = value+1
        self.scale.set_value(int(value))
        self.vm_session.set_frame(int(value))
        #print(value)
        return value
        
        


class TreeViewMenu:
    """ Class doc """
    
    def __init__ (self, sele_window):
        """ Class initialiser """
        pass
        self.treeview = sele_window.treeview
        self.p_session = sele_window.p_session
        self.sele_window = sele_window 
        functions = {
                    'Rename'                : self.print_test ,
                    'Delete'                : self.delete_system ,
                    }
        self.build_tree_view_menu(functions)
        self.rename_window_visible = False

    def print_test (self, menu_item = None ):
        """  
        menu_item = Gtk.MenuItem object at 0x7fbdcc035700 (GtkMenuItem at 0x37cf6c0)
        
        """
        if self.rename_window_visible:
            pass
        else:
            #
            self.e_id     = self.sele_window.system_names_combo.get_active()
            selection     = self.treeview.get_selection()
            (model, iter) = selection.get_selected()
            self.key      = model.get_value(iter, 0)
            sys           = model.get_value(iter, 1)
            
            dprint('key: ', self.key, 'e_id: ',self.e_id)
            self.window = Gtk.Window()
            self.window.connect('destroy', self.destroy)
            attach_to_main(self.window, self.main)
            self.entry  = Gtk.Entry()
            
            self.entry.connect('activate', self.rename)
            self.window.add(self.entry)
            self.rename_window_visible = True
            self.window.show_all()
            #print(menu_item)

    def rename (self, menu_item):
        """ Function doc """
        dprint('New name: ', self.entry.get_text())
        new_name = self.entry.get_text()
        pass
        
        
        self.p_session.psystem[self.e_id].e_selections[new_name] = self.p_session.psystem[self.e_id].e_selections[self.key]
        self.p_session.psystem[self.e_id].e_selections.pop(self.key)
        self.sele_window.update_window()
        self.window.destroy()
        self.rename_window_visible = False
        
    def destroy (self, widget):
        """ Function doc """
        self.rename_window_visible = False

    def delete_system (self, menu_item = None ):
        """ Function doc """
        selection = self.treeview.get_selection()
        (model, iter) = selection.get_selected()
        #print(model[iter][0])


        sele = self.p_session.psystem[self.system_id].e_selections.pop(model[iter][0])
        #print ('deleting',sele)
        #print ('selections', self.p_session.systems[self.system_id]['selections'])
        self.sele_window.update_window (system_names = False, coordinates = False,  selections = True )


    def build_tree_view_menu (self, menu_items = None):
        """ Function doc """
        self.tree_view_menu = Gtk.Menu()
        for label in menu_items:
            mitem = Gtk.MenuItem(label)
            mitem.connect('activate', menu_items[label])
            self.tree_view_menu.append(mitem)
            #mitem = Gtk.SeparatorMenuItem()
            #self.tree_view_menu.append(mitem)

        self.tree_view_menu.show_all()

    
    def open_menu (self, vobject = None, system_id = None):
        """ Function doc """
        self.system_id = system_id
        #print (vobject)
        self.tree_view_menu.popup(None, None, None, None, 0, 0)


