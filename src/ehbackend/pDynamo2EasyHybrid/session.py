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
from util.pdb_tools import dedupe_pdb_atom_names
from util.chain_ids import system_chain_id_map
import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk, GLib
import multiprocessing

import glob, math, os, os.path, sys, shutil
import pickle
import threading
import traceback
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
# . pySCF is an addOn, not part of pMolecule.QCModel's own star import --
#   safe to import even when the pyscf package itself is not installed
#   (only instantiating QCModelPySCF.WithOptions() then raises
#   NotInstalledError, same as every other optional QC engine here).
from addOns.pySCF              import QCModelPySCF, NBModelPySCF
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

# --- imports entre modulos adicionados na refatoracao ---
from ehbackend.pDynamo2EasyHybrid.simulations_mixin import pSimulations
from ehbackend.pDynamo2EasyHybrid.remote_mixin import pRemote
from ehbackend.pDynamo2EasyHybrid.analysis_mixin import pAnalysis
from ehbackend.pDynamo2EasyHybrid.representation import ModifyRepInVismol
from ehbackend.pDynamo2EasyHybrid.io_data import LoadAndSaveData
from ehbackend.pDynamo2EasyHybrid.import_trajectory import EasyHybridImportTrajectory
from ehbackend.pDynamo2EasyHybrid.restraints import Restraints
from ehbackend.pDynamo2EasyHybrid.helpers import Atom, generate_random_code, export_special_PDB

# ─────────────────────────────────────────────────────────────────────────────
#  C R Y S T A L   S Y S T E M S
#
#  Used by the "Edit Cell" window (gui/windows/setup/edit_cell.py) to build the
#  crystal-system combobox and to know which of the six cell parameters
#  (a, b, c, alpha, beta, gamma) are actually independent/editable for a given
#  crystal system -- the others are derived automatically by pDynamo.
#
#  The classes referenced here (CrystalSystemCubic, CrystalSystemTetragonal,
#  ...) come from the "from pScientific.Symmetry import*" star-import above.
#  Different pDynamo3 versions/installations may not expose every single one
#  of these classes (e.g. some older/alternative builds name them
#  "CrystalClassXxx" instead of "CrystalSystemXxx", or simply don't ship a
#  given crystal system) -- so this is built defensively: any crystal system
#  whose class can't be found is silently skipped instead of crashing the
#  whole import (and therefore the whole application).
# ─────────────────────────────────────────────────────────────────────────────
def _find_crystal_system_class (*candidate_names):
    """ Returns the first of "candidate_names" that exists in this module's
    namespace (i.e. was made available by the pScientific.Symmetry star
    import above), or None if none of them is available. """
    for name in candidate_names:
        crystal_system_class = globals().get(name, None)
        if crystal_system_class is not None:
            return crystal_system_class
    return None


_CRYSTAL_SYSTEM_CANDIDATES = [
    ( 'Cubic',        ( 'CrystalSystemCubic',        'CrystalClassCubic'        ), [ 'a' ] ),
    ( 'Tetragonal',   ( 'CrystalSystemTetragonal',   'CrystalClassTetragonal'   ), [ 'a', 'c' ] ),
    ( 'Orthorhombic', ( 'CrystalSystemOrthorhombic', 'CrystalClassOrthorhombic' ), [ 'a', 'b', 'c' ] ),
    ( 'Monoclinic',   ( 'CrystalSystemMonoclinic',   'CrystalClassMonoclinic'   ), [ 'a', 'b', 'c', 'beta' ] ),
    ( 'Triclinic',    ( 'CrystalSystemTriclinic',    'CrystalClassTriclinic'    ), [ 'a', 'b', 'c', 'alpha', 'beta', 'gamma' ] ),
    ( 'Hexagonal',    ( 'CrystalSystemHexagonal',    'CrystalClassHexagonal'    ), [ 'a', 'c' ] ),
    ( 'Rhombohedral', ( 'CrystalSystemRhombohedral', 'CrystalClassRhombohedral' ), [ 'a', 'alpha' ] ),
]

CRYSTAL_SYSTEMS = { }
for _name, _candidate_names, _free_parameters in _CRYSTAL_SYSTEM_CANDIDATES:
    _crystal_system_class = _find_crystal_system_class( *_candidate_names )
    if _crystal_system_class is not None:
        CRYSTAL_SYSTEMS[ _name ] = { 'class' : _crystal_system_class, 'free_parameters' : _free_parameters }
    else:
        dprint( 'EditCellWindow: crystal system "{}" is not available in this pDynamo3 '
               'installation (tried: {}) -- it will not be offered in the "Edit Cell" '
               'window.'.format( _name, ', '.join( _candidate_names ) ) )


def _apply_connectivity_bond_orders ( vm_object, system ):
    """ [EN] 2026-10-18: after VisMol found the bonds by distance, take the bond
    orders from the pDynamo connectivity for the residues whose orders pDynamo
    knows (any Double/Triple bond in the residue -- e.g. a ligand perceived by
    Add Hydrogens). VisMol's valence heuristic does not know formal charges and
    drew the amidinium of a protonated ligand without its C=N+. """
    connectivity = getattr ( system, "connectivity", None )
    if connectivity is None or vm_object.index_bonds is None or vm_object.bond_order_list is None:
        return
    order_of = { "Single": 1, "Double": 2, "Triple": 3 }
    known = { id ( b.node1.parent ) for b in connectivity.bonds
              if getattr ( b.type, "name", "" ) in ( "Double", "Triple" ) }
    if not known:
        return
    orders = { }
    for b in connectivity.bonds:
        name = getattr ( b.type, "name", "Undefined" )
        if name in order_of and id ( b.node1.parent ) in known and id ( b.node2.parent ) in known:
            i, j = b.node1.index, b.node2.index
            orders[( min ( i, j ), max ( i, j ) )] = order_of[name]
    changed = False
    for k in range ( len ( vm_object.index_bonds ) // 2 ):
        i, j = int ( vm_object.index_bonds[2 * k] ), int ( vm_object.index_bonds[2 * k + 1] )
        key = ( min ( i, j ), max ( i, j ) )
        order = orders.get ( key )
        if order is None or order == int ( vm_object.bond_order_list[k] ):
            continue
        vm_object.bond_order_list[k] = order
        bond = vm_object.bonds.get ( key ) if vm_object.bonds else None
        if bond is not None:
            bond.bond_order = order
        changed = True
    if changed:
        vm_object._build_bond_order_per_atom ( )


def _bond_orders_from_connectivity ( system, index_bonds ):
    """ [EN] 2026-10-15: bond orders of `index_bonds` (flat pairs, e.g. the Harmonic
    Bond term's Get12Indices) from the pDynamo connectivity, in VisMol's external
    order convention (one order per pair that is not an H-H pair). Before this the
    orders were left to VisMol's valence heuristic, which does not know formal
    charges: a charged C=N+ (Arg guanidinium of a prepared system) was drawn as
    three single bonds. Returns None -- keep VisMol's perception -- when the
    connectivity has no multiple bond or an undefined one. """
    connectivity = getattr ( system, "connectivity", None )
    if connectivity is None or not index_bonds:
        return None
    order_of = { "Single": 1, "Double": 2, "Triple": 3 }
    orders = { }
    for bond in connectivity.bonds:
        name = getattr ( bond.type, "name", "Undefined" )
        if name not in order_of:                          # . aromatic bonds carry their Kekule type
            return None
        i, j = bond.node1.index, bond.node2.index
        orders[( min ( i, j ), max ( i, j ) )] = order_of[name]
    if not any ( o > 1 for o in orders.values ( ) ):
        return None
    z = [ a.atomicNumber for a in system.atoms ]
    out = [ ]
    for k in range ( 0, len ( index_bonds ) - 1, 2 ):
        i, j = int ( index_bonds[k] ), int ( index_bonds[k + 1] )
        if z[i] == 1 and z[j] == 1: continue                  # . excluded by VisMol (H-H)
        out.append ( orders.get ( ( min ( i, j ), max ( i, j ) ), 1 ) )
    return out


# . [EN] 2026-11: _apply_dyff_guanidinium_correction moved to
#   pdynamo.dyff_edits.apply_guanidinium_correction -- it was pure
#   pdynamo.connectivity logic with no GUI dependency at all, now part of
#   dyff-1.0eh instead of this GUI-only module. Kept as an alias (the
#   call site below, and anything importing the old name, keep working).
from pdynamo.dyff_edits import apply_guanidinium_correction as _apply_dyff_guanidinium_correction


def _apply_builder_partial_charges ( vm_session, system ):
    """ [EN] 2026-10-04: copies atom.mm_charge (set in the Builder's DYFF
    Parameters window) of the vismol object linked to `system` into its MM
    charges, when every atom has one and the counts match. Returns the number
    of charges applied (0 = none). """
    vobject = None
    for candidate in vm_session.vm_objects_dic.values ( ):
        if getattr ( candidate, "e_id", None ) == getattr ( system, "e_id", None ):
            vobject = candidate
    if vobject is None or len ( vobject.atoms ) != len ( system.atoms ):
        return 0
    charges = [ getattr ( vobject.atoms.get ( i ), "mm_charge", None ) for i in range ( len ( system.atoms ) ) ]
    if any ( q is None for q in charges ):
        return 0
    for i, q in enumerate ( charges ):
        system.mmState.charges[i] = float ( q )
    return len ( charges )

def _apply_manual_atom_type_overrides ( system, overrides ):
    """ [EN] Routes USER-set per-atom DYFF type corrections (gui/windows/
    builder/atom_types.py's "Atom Types" window -- user's own explicit
    request: pick a selection of atoms in the Builder, see what DYFF type
    each one perceived as, and fix it by hand if wrong) into the exact
    SAME `system.atomType_FromMol2` override hook _apply_dyff_
    guanidinium_correction() above already reuses -- not a second,
    separate mechanism.

    That hook is Tripos-string-keyed (MMModelDYFFEdited.BuildModel(), pdynamo.dyff_edits, only
    substitutes atomTypes[i] when target.atomType_FromMol2[i] is a KEY
    in pdynamo.mol2_dyff_types.TriposMOL2AtomTypes, mapping to a
    DYFF label as the dict VALUE) -- it was never meant to carry an
    ARBITRARY DYFF label directly. Rather than reimplementing that call
    sequence just to intercept atomTypes[i] directly (the more "faithful"
    channel, but duplicates dyff-1.0-eh code), this instead temporarily registers ONE
    throwaway, uniquely-named synthetic Tripos key per overridden atom
    ("__eh3_override_<atom_id>__") into that SAME shared dict, mapping
    to whatever DYFF label the user actually typed -- so the EXISTING,
    unmodified vendored mechanism does the substitution for us. The
    caller (define_MMModel()) MUST pop every key this function returns
    back out of the shared dict once system.DefineMMModel() returns
    (success OR failure) -- see its own try/finally -- so these
    throwaway entries never leak into a LATER, unrelated DYFF assignment
    on some other system.

    Applied AFTER _apply_dyff_guanidinium_correction() (define_MMModel()
    calls this one second) so a user's own manual correction always wins
    over that automatic structural heuristic, atom-by-atom -- neither
    function touches any atom_id the OTHER one doesn't.

    Returns the list of synthetic keys added (empty if `overrides` was
    empty/None), for the caller to clean up afterward. """
    if not overrides:
        return [ ]

    from pdynamo import mol2_dyff_types as MOL2AtomTypesToDYFF
    tripos_table = MOL2AtomTypesToDYFF.TriposMOL2AtomTypes

    n_atoms = len ( system.connectivity.nodes )
    atom_type_from_mol2 = list ( getattr ( system, "atomType_FromMol2", None ) or ( [ "" ] * n_atoms ) )
    if len ( atom_type_from_mol2 ) != n_atoms:
        atom_type_from_mol2 = [ "" ] * n_atoms

    added_keys = [ ]
    for atom_id, desired_type in overrides.items ( ):
        if atom_id < 0 or atom_id >= n_atoms or not desired_type:
            continue
        fake_key = "__eh3_override_{}__".format ( atom_id )
        tripos_table[fake_key] = desired_type
        added_keys.append ( fake_key )
        atom_type_from_mol2[atom_id] = fake_key

    system.atomType_FromMol2 = atom_type_from_mol2
    return added_keys


class PSystemDict ( dict ):
    """ [EN] 2026-10-17: p_session.psystem. A Builder object's pDynamo system
    may be rebuilt in a worker thread (gui/windows/builder/empty_object.py,
    sync_pdynamo_system()); until it is installed, reading that entry --
    psystem[e_id], .get(e_id), .values(), .items() -- first waits for the
    build and installs it (set_pending() registers how), so no caller ever
    sees a system older than the object. peek() reads without waiting (the
    hover status line). Pickled/copied as a plain dict. """

    def __init__ ( self, *args, **kwargs ):
        super ( ).__init__ ( *args, **kwargs )
        self._pending = { }

    def set_pending ( self, key, flush ):
        self._pending[key] = flush

    def clear_pending ( self, key ):
        self._pending.pop ( key, None )

    def _flush ( self, key ):
        flush = self._pending.pop ( key, None ) if self._pending else None
        if flush is not None:
            flush ( )

    def _flush_all ( self ):
        for key in list ( self._pending ):
            self._flush ( key )

    def __getitem__ ( self, key ):
        self._flush ( key )
        return super ( ).__getitem__ ( key )

    def get ( self, key, default = None ):
        self._flush ( key )
        return super ( ).get ( key, default )

    def peek ( self, key, default = None ):
        return super ( ).get ( key, default )

    def values ( self ):
        self._flush_all ( )
        return super ( ).values ( )

    def items ( self ):
        self._flush_all ( )
        return super ( ).items ( )

    def pop ( self, key, *default ):
        self._pending.pop ( key, None )
        return super ( ).pop ( key, *default )

    def __delitem__ ( self, key ):
        self._pending.pop ( key, None )
        super ( ).__delitem__ ( key )

    def __reduce__ ( self ):
        return ( dict, ( dict ( super ( ).items ( ) ), ) )


def _pdb_title(path):
    """ The TITLE record of a PDB file (columns 11-80, continuation lines joined), title case
        as pDynamo does; None when there is none. """
    parts = []
    try:
        with open(path, errors='replace') as handle:
            for line in handle:
                if line.startswith('TITLE'):
                    text = line[10:80].strip()
                    if text:
                        parts.append(text)
                elif line.startswith(('ATOM', 'HETATM', 'MODEL')):
                    break
    except OSError:
        return None
    title = ''
    for text in parts:
        title += ('' if not title or title.endswith('-') else ' ') + text
    return title.title() if title else None


class pDynamoSession (pSimulations, pRemote, pAnalysis, ModifyRepInVismol, LoadAndSaveData, EasyHybridImportTrajectory, Restraints):
    """ Class doc """

    # . every assignment (session reset, pSimulations.__init__) becomes a PSystemDict
    @property
    def psystem ( self ):
        return self.__dict__.get ( "_psystem" )

    @psystem.setter
    def psystem ( self, value ):
        self.__dict__["_psystem"] = value if isinstance ( value, PSystemDict ) else PSystemDict ( value or { } )
    
    def __init__ (self, vm_session = None):
        """ Class initialiser """
        self.vm_session  = vm_session
        self.main        = self.vm_session.main
        self.name        = 'p_session'
        
        self.nbModel_default         = NBModelCutOff.WithDefaults ( )
        self.fixed_color             = [0.5, 0.5, 0.5]
        self.pdynamo_distance_safety = 0.5
        
        '''self.active_id is the attribute that tells which 
        system is active for calculations in pdynamo 
        (always an integer value)'''
        self.active_id       = 0
        
        
        '''Now we can open more than one pdynamo system. 
        Each new system loaded into memory is stored in 
        the form of a dictionary, which has an int as 
        an access key.'''
        self.psystem =  {
                         0:None
                        }
        self.psystem_name_list    = []
        self.psystem_name_counter = 1
        
        self.counter      = 0
        self.color_palette_counter = 0
        
        '''This attribute is checked by the session before 
        closing it. If it is set to False, the session is 
        closed without question. If it is set to True, the 
        GUI asks the user if they want to save the session.
        "'''
        self.random_code = generate_random_code(10)
        self.changed = False
        # Contador de mudancas desde o ultimo autosave (criterio "a cada N
        # eventos" -- ver register_change_and_maybe_autosave em io_data.py e
        # gl_parameters['autosave_event_count']). Zerado a cada autosave
        # (seja disparado pelo contador ou pelo timer periodico).
        self.autosave_change_counter = 0
        
        '''
        There is now a self.process_pool attribute (a dictionary),
        which should store all generated processes, identified by the e_id
        of each system. This allows multiple systems to run processes
        simultaneously and be canceled if necessary.
        
        self.process_pool = {e_id_1 :  process_object_1, 
                             e_id_2 :  process_object_2,}
        
        #'''
        self.process_pool = {}
        self.GLib_monitor =None
        
    
    def set_active(self, system_e_id = None):
        """ Function doc """
        if system_e_id != None:
            self.active_id = system_e_id

        
    def get_system (self, index = None):
        """ Function doc """
        if index != None:
            return self.psystem[index]
        else:
            return self.psystem[self.active_id]
        
    
    def _check_name (self, name):
        """ Function doc """
        
        stop = False
        original_name = name
        counter = 0
        
        if name:
            
            while stop == False:
                if name in self.psystem_name_list:
                    name = original_name+' '+str(counter)
                    #print('_check_name', name)
                else:
                    stop = True
                
        else:
            name = 'new system'
        
        return name
        
    
    def restart (self):
        """ Function doc """
        #-------------------------------------------
        self.active_id = 0
        self.psystem   =  {
                        0:None
                        }
        self.psystem_name_list    = []
        self.psystem_name_counter = 1
        
        self.counter      = 0
        self.color_palette_counter = 0
        #-------------------------------------------
    
    
    def get_hamiltonian_type (self, e_id = None):
        """ Function doc """
        psystem = self.psystem[e_id]
        
        qc = False
        mm = False
        
        if psystem.qcModel:
            qc = 'QC'
            #hamiltonian   = getattr(psystem.qcModel, 'hamiltonian', False)
            #if hamiltonian:
            #    pass
            #else:
            #    try:
            #        itens = psystem.qcModel.SummaryItems()
            #        #print(itens)
            #        hamiltonian = itens[0][0]
            #    except:
            #        hamiltonian = 'external'    
            
        if psystem.mmModel:
            mm = 'MM'
            #forceField = psystem.mmModel.forceField
            #string += 'force field: {}    '.format(forceField)
            #
            #if psystem.nbModel:
            #    nbmodel = psystem.mmModel.forceField
            #    string += 'nbModel: True    '
            #    
            #    summary_items = psystem.nbModel.SummaryItems()
            #    
            #
            #else:
            #    string += 'nbModel: False    '
        if qc and mm:
            return 'QC/MM'
        elif qc:
            return 'QC'
        elif mm:
            return 'MM'
        else:
            pass
            
    
    def load_a_new_pDynamo_system_from_dict (self, input_files = {}, system_type = 0, name = None, tag = None, color = None, working_folder = None):
        """ Function doc """
        
        system = None 
        if system_type == 0:
            system              = ImportSystem       ( input_files['amber_prmtop'] )
            self.main.bottom_notebook.status_teeview_add_new_item(message = 'loading file:  {} '.format( input_files['amber_prmtop']), system = None)
            system.coordinates3 = ImportCoordinates3 ( input_files['coordinates'] )
            self.main.bottom_notebook.status_teeview_add_new_item(message = 'loading file:  {} '.format( input_files['coordinates']), system = None)

            if not self.define_NBModel(_type = 1, system = system):
                raise RuntimeError('Failed to bind the non-bonding model (NBModel) to the imported AMBER system.')

        elif system_type == 1:
            parameters          = CHARMMParameterFileReader.PathsToParameters (input_files['charmm_par'])
            self.main.bottom_notebook.status_teeview_add_new_item(message = 'loading file:  {} '.format( input_files['charmm_par']), system = None)
            
            system              = ImportSystem       ( input_files['charmm_psf'] , isXPLOR = True, parameters = parameters )
            self.main.bottom_notebook.status_teeview_add_new_item(message = 'loading file:  {} '.format( input_files['charmm_psf']), system = None)
            
            system.coordinates3 = ImportCoordinates3 ( input_files['coordinates'] )
            self.main.bottom_notebook.status_teeview_add_new_item(message = 'loading file:  {} '.format( input_files['coordinates']), system = None)

            if not self.define_NBModel(_type = 1, system = system):
                raise RuntimeError('Failed to bind the non-bonding model (NBModel) to the imported CHARMM system.')

        elif system_type == 2:
            mmModel        = MMModelOPLS.WithParameterSet ( input_files['prm_folder'] )       
            self.main.bottom_notebook.status_teeview_add_new_item(message = 'loading MMModel:  {} '.format( input_files['prm_folder']), system = None)
            
            system         = ImportSystem ( input_files['coordinates'])
            self.main.bottom_notebook.status_teeview_add_new_item(message = 'loading file:  {} '.format(input_files['coordinates']), system = None)
            
            system.DefineMMModel ( mmModel )
            if not self.define_NBModel(_type = 1, system = system):
                raise RuntimeError('Failed to bind the non-bonding model (NBModel) to the imported OPLS system.')

        elif system_type == 5:
            mmModel        = MMModelDYFF.WithParameterSet ( input_files['prm_folder'] )       
            self.main.bottom_notebook.status_teeview_add_new_item(message = 'loading MMModel:  {} '.format( input_files['prm_folder']), system = None)
            
            system         = ImportSystem ( input_files['coordinates'])
            self.main.bottom_notebook.status_teeview_add_new_item(message = 'loading file:  {} '.format(input_files['coordinates']), system = None)
            #system.BondsFromCoordinates3 ( )
            system.DefineMMModel ( mmModel )

            if not self.define_NBModel(_type = 1, system = system):
                raise RuntimeError('Failed to bind the non-bonding model (NBModel) to the imported DYFF system.')
            if input_files['charges']:
                dprint('\nGetting atomic charges from mol2 file!\n')
                self.main.bottom_notebook.status_teeview_add_new_item(message = 'Getting atomic charges from mol2 file!', system = None)
                for index, chg in enumerate(input_files['charges']):
                    system.mmState.charges[index] = chg
                
            #for i, atom in enumerate(system.atoms):
            #    print(i, atom.atomicNumber, atom.label)
            
        elif system_type == 3 or system_type == 4 :
            coordinates_path = input_files['coordinates']
            temp_dedupe_path = None
            if coordinates_path.lower().endswith('.pdb'):
                # . pDynamo3's own PDB reader silently DROPS every atom
                #   past the first one sharing a name within a residue
                #   ("Duplicate ATOM/HETATM record", only visible with
                #   EASYHYBRID_DEBUG=1) -- confirmed against a real
                #   OpenBabel-generated small-molecule PDB (atoms
                #   plainly named "C"/"C"/"C"/"O"/"Cl" with no
                #   disambiguating numbers): only 4 of its 10 atoms
                #   survived import, with no error shown anywhere. A
                #   residue with no name collision is untouched here
                #   (dedupe_pdb_atom_names() is a no-op for one -- no
                #   file is even written in that case), so this is safe
                #   to run on every plain-PDB import, not just
                #   docking-related ones. Copied into a TEMP file first
                #   so the fix (when it does need to rewrite something)
                #   never touches the user's own original PDB on disk.
                import tempfile
                fd, temp_dedupe_path = tempfile.mkstemp(suffix='.pdb', prefix='easyhybrid_dedupe_')
                os.close(fd)
                shutil.copy(coordinates_path, temp_dedupe_path)
                dedupe_pdb_atom_names(temp_dedupe_path)
                coordinates_path = temp_dedupe_path
            try:
                try:
                    system = ImportSystem (coordinates_path)
                except Exception as error:
                    # [EN] 2026-10-04: pDynamo's MOL2 reader rejects some charged
                    # aromatics (thiazolium, pyridinium...): build the system from
                    # the file's own bonds instead (pdynamo/mol2_import.py).
                    if not ( coordinates_path.lower().endswith('.mol2') and 'connectivity' in str(error).lower() ):
                        raise
                    from pdynamo.mol2_import import system_from_mol2
                    system = system_from_mol2 ( coordinates_path, label = name )
                    self.main.bottom_notebook.status_teeview_add_new_item(message = 'pDynamo could not read the bond orders of {}: '
                        'loaded with the EasyHybrid mol2 reader (charged rings perceived from valences).'.format(os.path.basename(coordinates_path)), system = None)
            finally:
                if temp_dedupe_path is not None:
                    os.remove(temp_dedupe_path)
            self.main.bottom_notebook.status_teeview_add_new_item(message = 'loading file:  {} '.format(input_files['coordinates']), system = None)
        else:
            pass
        # . 2026-10-24: pDynamo reads TITLE columns 11-70 only (the record goes to 80), so long
        #   titles lost words ("... ZINC FINGER DNA-" + "BINDING DOMAIN" became "FingerBinding")
        coordinates = ( input_files or {} ).get('coordinates') or ''
        if isinstance(coordinates, str) and coordinates.lower().endswith(('.pdb', '.ent')):
            title = _pdb_title(coordinates)
            if title:
                system.label = title
        system.Summary()
        
        
        
        
        
        if working_folder:
            system.e_working_folder = working_folder
        else:
            pass
            
        ''''
        If the name is too long we have problems with the "system 
        comboboxes", they get huge and the use of the interface is impaired.
        '''
        if name == None:
            name = getattr (system, 'label', None)
            tag  = getattr (system,'e_tag', None)
        # . A minimal/headerless PDB (e.g. a small-molecule pose with no
        #   TITLE/HEADER record -- confirmed via a docked ligand pose
        #   extracted by AutoDock Vina/OpenBabel) leaves system.label
        #   itself None too, which used to crash the len() check below
        #   with "object of type 'NoneType' has no len()", surfacing to
        #   the user only as a generic "Failed to load system file"
        #   dialog with no indication of the real cause.
        if name is None:
            name = 'System'
        if len(name) > 70:
            # . the start of a title says what the system is: keep it (the end was kept before)
            name = name[:67].rstrip() + '...'
        
        
        self.remove_PES_data (system = system )
        
        '''Storing the system source files'''
        system.e_input_files = input_files
        system = self.add_new_system_to_psession (system = system,  name = name, tag = tag, color = color, changed = True )

        '''-----------------------------------------------------------------'''

        # Add the system to the main treeview
        self.main.main_treeview.add_new_system_to_treeview (system)

        # Determine the force field used
        # sys_type = {0: 'AMBER', 1: 'CHARMM'}        
        ff  =  getattr(system.mmModel, 'forceField', "None")
        
        
        # Add information about the new system to the status treeview
        self.main.bottom_notebook.status_teeview_add_new_item(message = 'New System:  {} ({}) - Force Field:  {}'.format(system.label, system.e_tag, ff), system =system)
        
        # Add the system as a vismol object to the easyhybrid session
        new_vobject = self._add_vismol_object_to_easyhybrid_session (system, True)

        # . 2026-10-24: frame the new molecule (the view used to stay 10 A from its center
        #   with a 6 A slab: a protein appeared as a few bonds on a black screen)
        try:
            self.vm_session.fit_view_to_vobject(new_vobject)
        except Exception as error:
            dprint('fit_view_to_vobject:', error)

        # A system loaded directly from a .pkl/.pdb/etc (as opposed to
        # inside a .easy project -- see load_easyhybrid_serialization_file
        # in io_data.py, which already does this per system it restores)
        # can just as easily already carry an XTB/ORCA/DFTB+ QC model
        # whose scratch/executable/skfPath no longer exist on THIS
        # machine (e.g. a .pkl someone else pickled, or one of this
        # machine's own older runs). Same check+auto-redirect+dialog as
        # the .easy path -- see util/qc_engine_check.py and
        # io_data.py's _get_qc_engine_report_entries()/
        # _show_qc_engine_report_dialog() (shared via the pDynamoSession
        # mixin, both methods live on LoadAndSaveData in io_data.py).
        self._show_qc_engine_report_dialog(
            self._get_qc_engine_report_entries(system),
            title='QC Engine Path Check -- "{}"'.format(system.label))

        #self.main.refresh_active_system_liststore()
        #self.main.refresh_system_liststore ()
        ''' '''
   
    
    def add_prepared_pdynamo_system ( self, system, name = None, tag = None, working_folder = None, input_files = None ):
        """ [EN] 2026-10-04: registers an ALREADY BUILT pDynamo System (e.g.
        from Extras > OPLS > Prepare OPLS System) exactly like
        load_a_new_pDynamo_system_from_dict() does after reading files:
        session data, treeview, status line and a vismol object. """
        if working_folder:
            system.e_working_folder = working_folder
        if name is None:
            name = getattr ( system, 'label', None ) or 'System'
        if len ( name ) > 70:
            name = name[-70:]
        self.remove_PES_data ( system = system )
        system.e_input_files = input_files or { }
        system = self.add_new_system_to_psession ( system = system, name = name, tag = tag, changed = True,
                                                   working_folder = working_folder )
        self.main.main_treeview.add_new_system_to_treeview ( system )
        ff = getattr ( system.mmModel, 'forceField', "None" )
        self.main.bottom_notebook.status_teeview_add_new_item (
                message = 'New System:  {} ({}) - Force Field:  {}'.format ( system.label, system.e_tag, ff ), system = system )
        self._add_vismol_object_to_easyhybrid_session ( system, True )
        return system

    def _add_vismol_object_to_easyhybrid_session (self, system, show_molecule=True, name = 'coords', key6 = None):
        """ Function doc """
        # Create a VisMol object from the given pDynamo system
        vm_object = self._build_vobject_from_pdynamo_system ( system = system, name = name ) 
        
        if key6:
            vm_object.key6 = key6
        
        # Add the VisMol object to the VisMol session
        self.vm_session._add_vismol_object(vm_object, show_molecule=True)
        
        # Add the VisMol object to the main treeview
        self.main.main_treeview.add_vismol_object_to_treeview(vm_object)
        
        # Add the VisMol object to the vobject liststore dictionary
        self.main.add_vobject_to_vobject_liststore_dict(vm_object)
        
        # Apply fixed representation to the VisMol object
        self._apply_fixed_representation_to_vobject(vismol_object =vm_object)
        
        # Apply QC representation to the VisMol object
        self._apply_QC_representation_to_vobject(vismol_object =vm_object)
        
        # Refresh the widgets in the main window
        self.main.refresh_widgets()
        
        # Return the VisMol object
        return vm_object

    
    def add_new_system_to_psession (self, 
                                          system         = None            ,
                                          name           = 'pDynamo system',
                                          tag            = None            ,
                                          working_folder = None            ,
                                          color          = None            ,
                                          changed        = False ):
        """ Function doc """  
        # . 2026-10-24: DFT/HF systems read from pickle (.pkl, .easy) lose qcState.fitBases
        #   (see util/qc_state_repair.py); their QC model is defined again.
        try:
            from util.qc_state_repair import repair_qc_state
            if repair_qc_state(system):
                print('QC model of {} redefined (DFT state read from a file).'.format(system.label))
        except Exception as error:
            print('Could not check the QC state of the system:', error)
        
        # - - - - - - - Name and Tag - - - - - - - -
        if name:
            system.label = name
        else:
            pass
        
        if tag:
            system.e_tag = tag
        else:
            system.e_tag ='MolSys'
        # - - - - - - - - - - - - - - - - - - - - - -
        
        
        

        # - - - - - - - - - - - - - Working Folder - - - - - - - - - - - - - 
        # . When no name is provided.
        if working_folder is None:
            # . Checks whether the pkl file (hence system object) contains an associated workbook
            is_wf_already_set = getattr ( system, "e_working_folder", False )            
            
            if is_wf_already_set is False:
                # . If not, the pdynamo scratch folder will be used
                try:  
                    if os.path.isdir(self.vm_session.gl_parameters["tmp_path"]):
                        system.e_working_folder = self.vm_session.gl_parameters["tmp_path"]
                    else:
                        system.e_working_folder = os.environ.get('PDYNAMO3_SCRATCH')
                except:
                    system.e_working_folder =  os.environ.get('HOME')
            
            else:
                # . If there is a path to the working folder, verify that the folder exists.
                isExist = os.path.exists(is_wf_already_set)
                if isExist:
                    pass
                else:
                    system.e_working_folder = os.environ.get('PDYNAMO3_SCRATCH')
        else:
            # . When a working folder is provided by easyhybrid.
            system.e_working_folder = working_folder
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        
        

        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        #                            CHARGES
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        try:
            system.e_charges_backup           = list(system.AtomicCharges()).copy()
        except:
            system.e_charges_backup           = []
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        

        
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        system.e_active                   = False
        system.e_date                     = date.today()               # Time     
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        
        

        
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        #                                  COLORS
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        if color is not None:
            system.e_color_palette            = self.vm_session.periodic_table.get_color_palette(custom = {"C":color}) #COLOR_PALETTE[0].copy() 
            #system.e_color_palette['C']       = color
        #'''
        else:
            e_color_palette = getattr(system, 'e_color_palette', None)
            if type(e_color_palette) == dict:
                pass
            else:
                #system.e_color_palette            = COLOR_PALETTE[self.color_palette_counter].copy() 
                custom = CUSTOM_COLOR_PALETTE[self.color_palette_counter].copy() 
                system.e_color_palette            = self.vm_session.periodic_table.get_color_palette(custom = custom) 
                #When the number of available colors runs out, we have to reset the counter 
                self.color_palette_counter        += 1
                if self.color_palette_counter > len(CUSTOM_COLOR_PALETTE.keys())-1:
                    self.color_palette_counter = 0
                else:
                    pass
        #'''
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        
        
        
        
        
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        system.e_active                   = False          
        system.e_bonds                    = None           
        system.e_sequence                 = None           

        #system.e_QCMM                     = False
        system.e_qc_table                 = []           
        system.e_qc_residue_table         = {}             #yes, it's a dict           
        system.e_fixed_table              = []             
        
        system.e_color_segments           = {}   # {1: [[idx1, idx2, idx3, ... ], [red, green, blue]]}
        
        
        if getattr ( system, "e_selections", False ):
            pass
            #system.e_selections               = {}             
        else:
            system.e_selections               = {}             
        
        
        if getattr ( system, "e_custom_colors", False ):
            pass
            #system.e_selections               = []             
        else:
            system.e_custom_colors             = [] 
        
        
        system.e_selections_counter       = 0             
        system.e_vm_objects               = {}                  
        
        
        if getattr ( system, "e_job_history", False ):
            pass
        else:
            system.e_job_history              = {}
        
        
        if getattr ( system, "e_logfile_data", False ):
            pass
        else:
            system.e_logfile_data             = {}             # <--- vobject_id : [data0, data1, data2], ...]  obs: each "data" is a dictionary 
        
        
        
        
        if getattr ( system, "e_step_counter", False ):
            pass
        else:
            system.e_step_counter             = 0              
        
        
        
        if getattr ( system, "e_restraints_dict", False ):
            pass
        else:
            system.e_restraint_counter        = 0
            system.e_restraints_dict          = {
                                                  #[True, 
                                                  # rest_name ,
                                                  # 'distance', 
                                                  # [parameters['atom1'],parameters['atom2']], 
                                                  # parameters['distance'],  
                                                  # parameters['force_constant']] 
                                                
                                                }
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        
        if getattr ( system, "e_annotations", False ):
            pass
        else:
            system.e_annotations = ''

        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        
        
        
        '''
        Now each pdynamo system object and vismol object has a 
        "treeview_iter" attribute, which is a reference to access 
        the treeview elements
        
        the method "add_new_system_to_treeview" 
        
        '''
        system.e_treeview_iter    = None  #the method "add_new_system_to_treeview" modify this attribute 
        system.e_liststore_iter   = None  #the method "add_new_system_to_treeview" modify this attribute
        
        system.e_id               =  self.counter
        self.psystem[system.e_id] =  system 
        self.changed              = changed  
        self.active_id            = self.counter  
        self.counter    += 1
        return system


    def _get_sequence_from_pdynamo_system (self, system = None):
        """ Function doc """
        
        if system:
            sequence = getattr ( system, "sequence", None )
            
            if sequence is None: 
                '''If there is no sequence, easyhybrid will look for 
                the sequence_from_mol2 attribute that comes from the 
                modified MOL2FileReader.'''
                is_from_mol2 = getattr(system, 'sequence_from_mol2', False)
                if is_from_mol2:
                    sequence = system.sequence_from_mol2
                else:
                    sequence = Sequence.FromAtoms (system.atoms, componentLabel = "UNK.1" )
            else:
                #print('if sequence is None: - else')
                pass
        else:
            sequence = None
        
        return sequence


    def _get_atom_info_from_pdynamo_atom_obj (self, sequence = None, atom = None, is_from_mol2 = False, chain_map = None):
        """
        To extract information from atom objects, 
        belonging to pdynamo, and to  organize it as a list
        that will be delivered later to build the 
        vismolObj
        
        Now chemical symbols are defined based on atomic numbers 
        (pdynamo's task of providing atomic numbers).
        
        """


        
        if is_from_mol2:
            #':DFX.1:C1'
            resdata = sequence[atom.index].split(':')
            resdata = resdata[1].split('.')
            
            resName = resdata[0]
            resSeq  = resdata[1]
            chainID = 'X'
        else:
            
            entityLabel = atom.parent.parent.label
            #entityLabel = atom.label
            useSegmentEntityLabels = False
            if useSegmentEntityLabels:
                chainID = ""
                segID   = entityLabel[0:4]
            else:
                # [EN] 2026-09-29: chain_map (util/chain_ids.py) -- the full
                # entity label; plain entityLabel[0:1] merged e.g. CHARMM
                # segments AAAA/AABA into one chain (and same-numbered
                # residues of both proteins into one residue).
                chainID = chain_map.get(entityLabel, entityLabel[0:1]) if chain_map else entityLabel[0:1]
                segID   = ""            


            if sequence:
                resName, resSeq, iCode = sequence.ParseLabel ( atom.parent.label, fields = 3 )
            else:
                sequence = None
        
        #print(atom.index, atom.label,resName, resSeq)#, iCode,chainID, segID,  atom.atomicNumber, atom.connections)#, xyz[0], xyz[1], xyz[2] )
        
        index        = atom.index+1
        at_name      = atom.label
        at_resi      = int(resSeq)
        at_resn      = resName
        at_ch        = chainID
        
        
        '''
        Now chemical symbols are defined based on atomic numbers 
        (pdynamo's task of providing atomic numbers).
        '''
        try:
            at_symbol    = self.vm_session.periodic_table.check_symbol (symbol =None, number = atom.atomicNumber)
        except:
            at_symbol = "X"
        
        at_occup     = 0.0
        at_bfactor   = 0.0
        at_charge    = 0.0
        atom         = {
              'index'      : index      , 
              'name'       : at_name    , 
              'resi'       : at_resi    , 
              'resn'       : at_resn    , 
              'chain'      : at_ch      , 
              'symbol'     : at_symbol  , 
              'occupancy'  : at_occup   , 
              'bfactor'    : at_bfactor , 
              'charge'     : at_charge   
              }
        #print(at_symbol)
        return atom


    def _get_qc_table_from_pDynamo_system(self, system):
        system.e_qc_table = list(system.qcState.pureQCAtoms)

    
    def interpolate_frames_of_a_vobject (self,system, vobject):
        """ Function doc """
        #for 
        #p_coords = ImportCoordinates3 ( parameters['data_path'] )
        #v_coords = self._convert_pdynamo_coords_to_vismol(p_coords)
        #print (parameters['vobject'].frames)
        #coords = np.vstack((coords, f))
        
        
        atom_qtty = len(system.atoms.items)
        size = len(vobject.frames)
        coords    = np.empty([(size*2)-1, atom_qtty, 3], dtype=np.float32)
        i = 0
        for index in range(0, len(vobject.frames)-1,2):
            frame1 = self.get_coordinates_from_vobject ( vobject, index)
            frame2 = self.get_coordinates_from_vobject ( vobject, index+1)
            newframe = self._interpolate_frames (frame1, frame2)
        
            j = 0
            for xyz in frame1:
                x = np.float32(xyz[0])
                y = np.float32(xyz[1])
                z = np.float32(xyz[2])
                coords[i,j,:] = x, y, z
                j += 1
            
            i += 1
            
            j = 0
            for xyz in newframe:
                x = np.float32(xyz[0])
                y = np.float32(xyz[1])
                z = np.float32(xyz[2])
                coords[i,j,:] = x, y, z
                j += 1
            
            i += 1
            
            j = 0
            for xyz in frame2:
                x = np.float32(xyz[0])
                y = np.float32(xyz[1])
                z = np.float32(xyz[2])
                coords[i,j,:] = x, y, z
                j += 1
            i += 1
        
        vobject.frames = coords
        
        return vobject
        
        #vobject.frames = np.vstack((parameters['vobject'].frames, v_coords))
    
    def _interpolate_frames (self, frame1, frame2):
        """ Function doc """
        newframe = []
        
        for index in range(len(frame1)):
            xyz1 = frame1[index]
            xyz2 = frame2[index]
            
            x = xyz2[0] - xyz1[0]
            y = xyz2[1] - xyz1[1]
            z = xyz2[2] - xyz1[2]
            newframe.append([x,y,z])
        return newframe
            

    def get_coordinates_from_vobject (self, vobject = None, frame = -1):
        """ Function doc """
        coords = []
        for i, atom in vobject.atoms.items():
            #print(i, atom)
            xyz = atom.coords(frame = frame)
            coords.append(xyz)
        return coords


    def set_psystem_coordinates_from_vobject (self, vobject = None, system_id =  None, frame = -1):
        """ Function doc """
        if system_id != None:
            pass
        else:
            system_id = self.active_id
        
        ##print('Loading coordinates from', vobject.name, 'frame', frame)
        ##print(vobject.atoms)
        for i, atom in vobject.atoms.items():
            #print(i, atom)
            xyz = atom.coords(frame = frame)
            self.psystem[system_id].coordinates3[i][0] = xyz[0]
            self.psystem[system_id].coordinates3[i][1] = xyz[1]
            self.psystem[system_id].coordinates3[i][2] = xyz[2]
        
        #self.psystem[system_id].Summary()
        #print(vobject.cell_coordinates)
        #print(vobject.cell_coordinates)
        # . 2026-10-21: objects without a cell of their own (created before the
        #   cell was defined, or trajectories imported without box data) keep
        #   the system's current cell instead of crashing; a frame beyond the
        #   stored cell frames uses the last one.
        cells = getattr(vobject, 'cell_coordinates', None)
        if self.psystem[system_id].symmetry and cells is not None and len(cells) > 0:
            n_cells = len(cells)
            f = frame if -n_cells <= frame < n_cells else n_cells - 1
            a = cells[f][7][0]
            b = cells[f][7][1]
            c = cells[f][7][2]

            params = vobject.cell_parameters or {}
            current = self.psystem[system_id].symmetryParameters
            alpha = params.get('alpha', current.alpha)
            beta  = params.get('beta',  current.beta)
            gamma = params.get('gamma', current.gamma)

            dprint('setting cell parameters vobj to psys:')
            dprint('a = ', a)
            dprint('b = ', b)
            dprint('c = ', c)
            dprint('alpha = ', alpha)
            dprint('beta  = ', beta )
            dprint('gamma = ', gamma)
            
            self.psystem[system_id].symmetryParameters.SetCrystalParameters(a,b,c, alpha ,beta, gamma)
            
        
    def get_fixed_atoms_from_system (self, system):
        """
        Get a list of fixed atoms from the given system object.

        Args:
            system (YourSystemClass): The system object containing atoms and freeAtoms attribute.

        Returns:
            list: A list of fixed atoms (atoms not present in freeAtoms).
        """
        if system.freeAtoms is None:
            pass
        
        else:
            freeAtoms = system.freeAtoms
            freeAtoms = Selection.FromIterable (freeAtoms)
            selection_fixed = freeAtoms.Complement( upperBound = len (system.atoms ) )
            return list(selection_fixed)
    
    
    def get_fixed_table_from_pdynamo_system (self, system_id = None):
        """ Function doc """
        if system_id != None:
            pass
        else:
            system_id = self.active_id



        if self.psystem[system_id].freeAtoms is None:
            pass
        else:
            if self.psystem[system_id].e_fixed_table == []:
                freeAtoms = self.psystem[system_id].freeAtoms
                freeAtoms                              = Selection.FromIterable (freeAtoms)
                selection_fixed                        = freeAtoms.Complement( upperBound = len (self.psystem[system_id].atoms ) )
                self.psystem[system_id].e_fixed_table  = list(selection_fixed)
        
        return self.psystem[system_id].e_fixed_table
    
    
    def get_output_filename_from_system (self, stype = None):
        """ Function doc """
        psystem = self.psystem[self.active_id]
            
        name    = psystem.label
        size    = len(psystem.atoms)
        string = 'system: {}    atoms: {}    '.format(name, size)
        
        
        qc_string = ''
        
        if psystem.qcModel:
            hamiltonian   = getattr(psystem.qcModel, 'hamiltonian', False)
            if hamiltonian:
                pass
            else:
                try:
                    itens = psystem.qcModel.SummaryItems()
                    #print(itens)
                    hamiltonian = itens[0][0]
                except:
                    hamiltonian = 'external'
                
                
                
            
            n_QC_atoms    = len(list(psystem.qcState.pureQCAtoms))
           
            summary_items = psystem.electronicState.SummaryItems()
            
            qc_string += '{}_QC{}_'.format(  hamiltonian, n_QC_atoms)
        else:
            pass
            
            #string += 'hamiltonian: {}    QC atoms: {}    QC charge: {}    spin multiplicity {}    '.format(  hamiltonian, 
            #                                                                                                  n_QC_atoms,
            #                                                                                                  summary_items[1][1],
            #                                                                                                  summary_items[2][1],
            #                                                                                                 )
        
        
        mm_string = ''    
        n_fixed_atoms = len(psystem.e_fixed_table)
        string += 'fixed atoms: {}    '.format(n_fixed_atoms)
        
        if psystem.mmModel:
            forceField = psystem.mmModel.forceField
            string += 'force field: {}    '.format(forceField)
        
            if psystem.nbModel:
                nbmodel = psystem.mmModel.forceField
                string += 'nbModel: True    '
                
                summary_items = psystem.nbModel.SummaryItems()
                
            
            else:
                string += 'nbModel: False    '
            
            
            if psystem.symmetry:
                #nbmodel = psystem.mmModel.forceField
                string += 'PBC: True    symmetry: {}    '.format( psystem.symmetry.crystalSystem.label)
                #print(psystem.symmetry)
                #print(psystem.symmetryParameters)
                #summary_items = psystem.nbModel.SummaryItems()
                
            
            else:
                string += 'PBC: False    '
        
            #mm_string += '{}_F{}'.format(forceField, n_fixed_atoms)
            mm_string += '{}_'.format(forceField)
        
        else:
            pass
            
        
        
        filename = str(psystem.e_step_counter)+'-'+psystem.e_tag +'_'+mm_string + qc_string.upper() + stype
        #filename = '{}-{}_{}_{}_{}'str(psystem.e_step_counter)+'-'+system.e_tag +'_'+mm_string+ '_'+qc_string+' '+ stype
        return filename
    
    
    def get_color_palette (self, system_id = None):
        """ Function doc """
        if system_id:
            system = self.psystem[system_id]
            return system.e_color_palette
        else:
            system = self.psystem[self.active_id]
            return  system.e_color_palette 
    
    
    def _build_vobject_from_pdynamo_system(
            self,
            system=None,
            name='a_new_vismol_obj',
            e_id=None,
            is_vobject_active=True,
            autocenter=True,
            # refresh_qc_and_fixed=True,
            # add_vobject_to_vm_session=True,
            frames=None):
        """
        Build a VismolObject from a pDynamo System object.

        This function translates a molecular system represented internally
        in pDynamo into a VismolObject, which can be visualized, manipulated,
        and integrated with the EasyHybrid / Vismol session.

        Parameters
        ----------
        system : pDynamo System
            The pDynamo System instance to be converted into a visualizable
            VismolObject.

        name : str
            The name assigned to the new VismolObject.

        e_id : int, optional
            External identifier for linking this object with higher-level
            EasyHybrid structures.

        is_vobject_active : bool
            Whether the new VismolObject should be set as active.

        autocenter : bool
            If True, the object will be centered when first created.

        frames : np.ndarray, optional
            Pre-existing coordinates (frames) to assign. If None, the
            coordinates are extracted from the pDynamo system.

        Returns
        -------
        VismolObject
            The newly built VismolObject containing atoms, residues, chains,
            bonds, coordinates, and other metadata derived from the
            pDynamo System.
        """

        # -------------------------------------------------------------------------
        # 1. Extract sequence information from the pDynamo system
        # -------------------------------------------------------------------------
        sequence = self._get_sequence_from_pdynamo_system(system)
        # entity label -> vismol chain ID (see util/chain_ids.py)
        chain_map = system_chain_id_map(system)

        # -------------------------------------------------------------------------
        # 2. Prepare atom list and coordinates array
        # -------------------------------------------------------------------------
        atoms = []
        atom_qtty = len(system.atoms.items)

        # Allocate a single frame of coordinates [1 x N_atoms x 3]
        coords = np.empty([1, atom_qtty, 3], dtype=np.float32)

        # Fill coordinates and atom metadata
        j = 0
        for atom in system.atoms.items:
            # Extract XYZ coordinates from the pDynamo system
            xyz = system.coordinates3[atom.index]
            x, y, z = np.float32(xyz[0]), np.float32(xyz[1]), np.float32(xyz[2])
            coords[0, j, :] = x, y, z

            # Check whether system was read from MOL2 file (affects labels)
            is_from_mol2 = getattr(system, 'sequence_from_mol2', False)

            # Build atom metadata dictionary from the pDynamo atom object
            atoms.append(
                self._get_atom_info_from_pdynamo_atom_obj(
                    sequence=sequence,
                    atom=atom,
                    is_from_mol2=is_from_mol2,
                    chain_map=chain_map
                )
            )
            j += 1

        # -------------------------------------------------------------------------
        # 3. Create the VismolObject to represent the system visually
        # -------------------------------------------------------------------------
        vm_object = VismolObject(
            self.vm_session,
            len(self.vm_session.vm_objects_dic),  # assign unique index
            name=name,
            color_palette=system.e_color_palette
        )

        # Set model transformation matrix (used for rendering in OpenGL)
        vm_object.set_model_matrix(self.vm_session.vm_glcore.model_mat)

        # -------------------------------------------------------------------------
        # 4. Build hierarchy: Chains → Residues → Atoms
        # -------------------------------------------------------------------------
        initial = time.time()
        atom_id = 0

        for _atom in atoms:
            # Ensure chain exists in the VismolObject
            if _atom["chain"] not in vm_object.chains.keys():
                vm_object.chains[_atom["chain"]] = Chain(vm_object, name=_atom["chain"])
            _chain = vm_object.chains[_atom["chain"]]

            # Ensure residue exists inside the chain
            if _atom["resi"] not in _chain.residues.keys():
                _r = Residue(
                    vm_object,
                    name=_atom["resn"],
                    index=_atom["resi"],
                    chain=_chain
                )
                _chain.residues[_atom["resi"]] = _r

            _residue = _chain.residues[_atom["resi"]]

            # Create the Atom object inside the VismolObject
            atom = Atom(
                vismol_object=vm_object,
                name=_atom["name"],
                index=_atom["index"],
                symbol=_atom["symbol"],
                residue=_residue,
                chain=_chain,
                atom_id=atom_id,
                occupancy=_atom["occupancy"],
                bfactor=_atom["bfactor"],
                charge=_atom["charge"]
            )

            # Assign unique identifiers and update dictionaries
            atom.unique_id = self.vm_session.atom_id_counter
            atom._generate_atom_unique_color_id()

            _residue.atoms[atom_id] = atom
            vm_object.atoms[atom_id] = atom

            atom_id += 1
            self.vm_session.atom_id_counter += 1

        logger.debug(
            "Time used to build the tree: {:>8.5f} secs".format(time.time() - initial)
        )

        # -------------------------------------------------------------------------
        # 5. Assign coordinates and mass center
        # -------------------------------------------------------------------------
        vm_object.frames = coords
        vm_object.mass_center = np.mean(vm_object.frames[0], axis=0)

        # -------------------------------------------------------------------------
        # 6. Extract chemical bonds
        # -------------------------------------------------------------------------
        is_mmState = getattr(system, 'mmState', None)
        index_bonds = None
        bond_orders = None
        if is_mmState:
            # If system contains MM terms, extract harmonic bond terms
            #'''
            for term in system.mmState.mmTerms:
                if term.label == 'Harmonic Bond':
                    dprint('Bonds defined from pDynamo system topology.')
                    index_bonds = term.Get12Indices()
            #'''
            '''
            for term in system.mmState.mmTerms:
                if term.label == 'Harmonic Bond':
                    index_bonds = []
                    bond_orders = []
                    for k, i_j_bond_indexes in enumerate(system.connectivity.bondIndices):
                        #print(k, i_j_bond_indexes, i_j_bond_indexes[0], i_j_bond_indexes[1])
                        
                        #index_bonds.append(i_j_bond_indexes[0])
                        #index_bonds.append(i_j_bond_indexes[1])
                        pbonds= system.connectivity.bonds
                        #print(pbonds)
                        pbond = pbonds[k]
                        
                        i = pbond.node1.index
                        j = pbond.node2.index
                        index_bonds.append(i)
                        index_bonds.append(j)
                        #print(pbond.type.value[0])
                        bond_orders.append(pbond.type.value[0])
                    dprint(len(bond_orders), len(index_bonds))
            #'''
                
            if index_bonds:
                if bond_orders is None:
                    bond_orders = _bond_orders_from_connectivity(system, index_bonds)
                vm_object.define_bonds_from_external(index_bonds=index_bonds, bond_orders = bond_orders)
            else:
                vm_object.find_bonded_and_nonbonded_atoms()
                dprint('Bonds defined from distance.')
        else:
            # No topology: fallback to distance-based bond assignment
            vm_object.find_bonded_and_nonbonded_atoms()
            dprint('Bonds defined from distance.')

        # -------------------------------------------------------------------------
        # 7. Final metadata and flags
        # -------------------------------------------------------------------------
        vm_object.e_id = system.e_id
        vm_object._generate_color_vectors(self.vm_session.atom_id_counter)
        vm_object.active = True

        # TreeView / ListStore integration (used in GTK interface)
        vm_object.e_treeview_iter = None
        vm_object.liststore_iter = None

        # -------------------------------------------------------------------------
        # 8. Unit Cell (if periodic system)
        # -------------------------------------------------------------------------
        if system.symmetry:
            a = system.symmetryParameters.a
            b = system.symmetryParameters.b
            c = system.symmetryParameters.c
            alpha = system.symmetryParameters.alpha
            beta = system.symmetryParameters.beta
            gamma = system.symmetryParameters.gamma

            vm_object.set_cell(a, b, c, alpha, beta, gamma, color=[0.7, 0.7, 0.2])

        # -------------------------------------------------------------------------
        # Return the fully constructed VismolObject
        # -------------------------------------------------------------------------
        return vm_object

    def _refresh_vobject_from_pdynamo_system(self, vm_object=None, system=None):
        """ Rebuilds `vm_object`'s chains/residues/atoms/frames/bonds
            FROM `system`, IN PLACE -- same identity (.index/.name/
            .e_treeview_iter/.liststore_iter/.model_matrix/.active all
            preserved), instead of constructing a brand-new VismolObject
            the way _build_vobject_from_pdynamo_system() above always
            does.

            Written for the "Add Missing Hydrogens" tool
            (util/hydrogen_builder.py): adding atoms to a pDynamo System
            requires a full System rebuild (System.atoms/coordinates3
            have no in-place resize -- confirmed directly against
            pDynamo3's own Cython array types), but the DISPLAYED
            VismolObject the user already has selected/positioned/
            represented on screen should stay the SAME object, not be
            discarded and replaced -- there was no existing precedent
            for this in the codebase (every other caller of the sibling
            _build_vobject_from_pdynamo_system() either registers a
            brand-new object, or -- the Builder's own
            empty_object.sync_pdynamo_system() -- goes the OPPOSITE
            direction, replacing the pDynamo System but never touching
            an existing VismolObject's own atoms).

            Caller is responsible for `p_session.psystem[vm_object.e_id]
            = system` (system.e_id must already equal vm_object.e_id --
            not set here, since assigning into psystem is bookkeeping
            for the SESSION, not the VismolObject itself).

            Clears the CURRENT selection across the whole session first
            -- the old Atom objects this call discards may be referenced
            by vm_session.selections[...].selected_atoms, and there is
            no cheap way to know in advance which OTHER objects' own
            selections (if any) would need to survive untouched, so
            selection is reset globally rather than left dangling on
            stale objects. A known, acceptable v1 limitation (documented
            here rather than silently done).
        """
        active_selection = self.vm_session.selections[self.vm_session.current_selection]
        old_selected_atoms = set(active_selection.selected_atoms)
        if old_selected_atoms:
            active_selection.selection_function_viewing_set(None)
            for a in old_selected_atoms:
                a.selected = False

        # . Deregister the OLD atoms' unique ids from the session-wide
        # picking dictionary before they're discarded -- avoids leaving
        # stale entries pointing at Atom objects with no corresponding
        # frame data left in vm_object.frames.
        for old_atom in vm_object.atoms.values():
            self.vm_session.atom_dic_id.pop(getattr(old_atom, 'unique_id', None), None)

        # . `system.atoms.Reindex()` -- confirmed necessary, not just
        # defensive: hydrogen_builder.rebuild_system_with_added_hydrogens()
        # REUSES the same Atom objects for everything that already
        # existed (so the OLD system's own Bond objects, which reference
        # those same objects, stay valid with no translation needed --
        # see that module's own docstring). But Atom.index is a single
        # mutable attribute on that SHARED object -- building the NEW
        # system overwrites it to the new system's own layout, so if the
        # caller later goes back to using this OLDER `system` again (the
        # "Undo" path), its atoms' own .index values not longer match
        # their row position in THIS system's own coordinates3, even
        # though system.atoms' own container order never changed.
        # Reindex() restores index = position-in-this-container,
        # matching how Sequence.FromAtomPaths/System.FromSequence
        # themselves always leave a FRESHLY-built system (confirmed:
        # this exact mismatch reproduced live as `TypeError: 'float'
        # object is not subscriptable` from
        # system.coordinates3[atom.index] landing on the wrong row type
        # once index values had drifted out of range/meaning for this
        # container).
        system.atoms.Reindex()

        sequence = self._get_sequence_from_pdynamo_system(system)
        chain_map = system_chain_id_map(system)   # see util/chain_ids.py

        atoms = []
        atom_qtty = len(system.atoms.items)
        coords = np.empty([1, atom_qtty, 3], dtype=np.float32)
        for j, atom in enumerate(system.atoms.items):
            xyz = system.coordinates3[atom.index]
            coords[0, j, :] = np.float32(xyz[0]), np.float32(xyz[1]), np.float32(xyz[2])
            is_from_mol2 = getattr(system, 'sequence_from_mol2', False)
            atoms.append(self._get_atom_info_from_pdynamo_atom_obj(
                sequence=sequence, atom=atom, is_from_mol2=is_from_mol2, chain_map=chain_map))

        vm_object.chains = {}
        vm_object.atoms = {}
        atom_id = 0
        for _atom in atoms:
            if _atom["chain"] not in vm_object.chains.keys():
                vm_object.chains[_atom["chain"]] = Chain(vm_object, name=_atom["chain"])
            _chain = vm_object.chains[_atom["chain"]]
            if _atom["resi"] not in _chain.residues.keys():
                _r = Residue(vm_object, name=_atom["resn"], index=_atom["resi"], chain=_chain)
                _chain.residues[_atom["resi"]] = _r
            _residue = _chain.residues[_atom["resi"]]
            atom = Atom(
                vismol_object=vm_object, name=_atom["name"], index=_atom["index"],
                symbol=_atom["symbol"], residue=_residue, chain=_chain, atom_id=atom_id,
                occupancy=_atom["occupancy"], bfactor=_atom["bfactor"], charge=_atom["charge"])
            atom.unique_id = self.vm_session.atom_id_counter
            atom._generate_atom_unique_color_id()
            self.vm_session.atom_dic_id[atom.unique_id] = atom
            _residue.atoms[atom_id] = atom
            vm_object.atoms[atom_id] = atom
            atom_id += 1
            self.vm_session.atom_id_counter += 1

        vm_object.frames = coords
        vm_object.mass_center = np.mean(vm_object.frames[0], axis=0)

        # . These are all sized/cached against the OLD atom count from
        # this object's first build (or a previous refresh) --
        # find_bonded_and_nonbonded_atoms() only rebuilds
        # cov_radii_array/electronegativity_array "if None", and treats
        # a non-None index_bonds as "already computed, don't touch" (a
        # CRITICAL log warning, not a hard stop) -- confirmed live: left
        # alone, this caused an IndexError inside the Cython grid code
        # (stale arrays sized to the OLD atom count fed alongside
        # NEW-atom-count indexes/positions). Same reset the Builder's
        # own add_atom() already performs after ITS OWN mutations
        # (src/gui/windows/builder/atom_ops.py:214-218).
        vm_object.cov_radii_array = None
        vm_object.electronegativity_array = None
        vm_object.index_bonds = None
        vm_object.bonds = None
        vm_object.non_bonded_atoms = None

        is_mmState = getattr(system, 'mmState', None)
        index_bonds = None
        if is_mmState:
            for term in system.mmState.mmTerms:
                if term.label == 'Harmonic Bond':
                    index_bonds = term.Get12Indices()
            if index_bonds:
                vm_object.define_bonds_from_external(index_bonds=index_bonds,
                                                     bond_orders=_bond_orders_from_connectivity(system, index_bonds))
            else:
                vm_object.find_bonded_and_nonbonded_atoms()
                _apply_connectivity_bond_orders(vm_object, system)
        else:
            vm_object.find_bonded_and_nonbonded_atoms()
            _apply_connectivity_bond_orders(vm_object, system)

        vm_object._generate_color_vectors(self.vm_session.atom_id_counter)

        # . Refresh representations for the new atom count -- same
        # mechanism the Builder's own add_atom() already uses after a
        # mutation (src/gui/windows/builder/atom_ops.py:221-240).
        vm_object.create_representation(rep_type="lines")
        vm_object.create_representation(rep_type="nonbonded")
        vm_object.core_representations["picking_dots"] = None
        vm_object.core_representations["picking_text"] = None
        if getattr(self.vm_session, "vm_glcore", None) is not None:
            self.vm_session.vm_glcore.queue_draw()

        return vm_object


    def delete_system (self, system_e_id = None):
        """ Function doc """
        if system_e_id != None:
            
            if self.psystem[system_e_id].label in self.psystem_name_list:
                index = self.psystem_name_list.index(self.psystem[system_e_id].label)
                self.psystem_name_list.pop(index)
            self.psystem[system_e_id] = None
            self.psystem.pop(system_e_id)
            return True
        else:
            return False


    def define_free_or_fixed_atoms_from_iterable (self, fixedlist = None):
        """ Function doc """
        if fixedlist == []:
            self.psystem[self.active_id].e_fixed_table = []
            self.psystem[self.active_id].freeAtoms = None
            selection_fixed = []
            #self.refresh_qc_and_fixed_representations()

        else:
            selection_fixed                             = Selection.FromIterable (fixedlist)
            ##print( list(selection_fixed))
            self.psystem[self.active_id].e_fixed_table  = list(selection_fixed)
            selection_free                              = selection_fixed.Complement( upperBound = len (self.psystem[self.active_id].atoms ) )
        
            self.psystem[self.active_id].freeAtoms = selection_free
            #self.refresh_qc_and_fixed_representations()
            #self.psystem[self.active_id]['selections']["fixed atoms"] = list(selection_fixed)
            
            
        self.psystem[self.active_id].Summary()
        self.add_a_new_item_to_selection_list (system_id = self.active_id, 
                                                indexes = list(selection_fixed), 
                                                name    = 'fixed atoms')
        
        self.main.refresh_widgets()
        #self.refresh_qc_and_fixed_representations(QC_atoms = False)
        return True


    def get_symmetry_parameters (self, system_e_id = None):
        """ Function doc """
        if system_e_id != None:
            
            if self.psystem[system_e_id].symmetry:

                a = self.psystem[system_e_id].symmetryParameters.a
                b = self.psystem[system_e_id].symmetryParameters.b
                c = self.psystem[system_e_id].symmetryParameters.c
                
                alpha = self.psystem[system_e_id].symmetryParameters.alpha 
                beta  = self.psystem[system_e_id].symmetryParameters.beta  
                gamma = self.psystem[system_e_id].symmetryParameters.gamma
                
                cell  = [a,b,c, alpha, beta, gamma]
                return cell 
                
            else:
                
                return False
            
            
        else:
            return False
    
    
    def set_symmetry_parameters (self, system_e_id = None, 
                                       a     = 0.0,
                                       b     = 0.0,
                                       c     = 0.0,
                                       alpha = 0.0,
                                       beta  = 0.0,
                                       gamma = 0.0
                                       ):
        """ Function doc """
        if system_e_id != None:
            if self.psystem[system_e_id].symmetry:
                self.psystem[system_e_id].symmetryParameters.SetCrystalParameters(a,b,c, alpha,beta,gamma)
            else:
                return False
        else:
            return False


    #-------------------------------------------------------------------------
    #  E D I T   C E L L   /   C R Y S T A L   S Y S T E M
    #-------------------------------------------------------------------------
    def get_crystal_system_names (self):
        """ Returns the list of crystal system names that can be shown/selected
        in the "Edit Cell" window combobox (see gui/windows/setup/edit_cell.py)."""
        return list ( CRYSTAL_SYSTEMS.keys ( ) )


    def get_crystal_system_free_parameters (self, crystal_system_name):
        """ Returns which of [a, b, c, alpha, beta, gamma] are independently
        editable for the given crystal system name; the others are derived
        automatically by pDynamo (e.g. b = c = a and all angles = 90 for Cubic)."""
        info = CRYSTAL_SYSTEMS.get ( crystal_system_name, None )
        if info is None:
            return [ 'a', 'b', 'c', 'alpha', 'beta', 'gamma' ]
        return info[ 'free_parameters' ]


    def get_cell_and_symmetry (self, system_e_id = None):
        """
        Returns the current crystal system name and cell parameters of a
        pDynamo system, so that the "Edit Cell" window can be pre-filled
        with the data the system already has.

        Returns:
            ( has_symmetry, crystal_system_name, [a, b, c, alpha, beta, gamma] )
            has_symmetry is False (and the rest is None) if the system has no
            periodic boundary conditions defined yet.
        """
        if system_e_id is None or system_e_id not in self.psystem:
            return False, None, None

        system = self.psystem[ system_e_id ]

        if not system.symmetry:
            return False, None, None

        crystal_system_name = system.symmetry.crystalSystem.label

        a     = system.symmetryParameters.a
        b     = system.symmetryParameters.b
        c     = system.symmetryParameters.c
        alpha = system.symmetryParameters.alpha
        beta  = system.symmetryParameters.beta
        gamma = system.symmetryParameters.gamma

        return True, crystal_system_name, [ a, b, c, alpha, beta, gamma ]


    def set_cell_and_symmetry (self, system_e_id         = None,
                                      crystal_system_name = 'Cubic',
                                      a                    = 1.0,
                                      b                    = 1.0,
                                      c                    = 1.0,
                                      alpha                = 90.0,
                                      beta                 = 90.0,
                                      gamma                = 90.0 ):
        """
        Creates or updates the crystal system/symmetry and cell parameters of
        a pDynamo system. Used by the "Edit Cell" window
        (gui/windows/setup/edit_cell.py), which lets the user pick, per
        object/system, a crystal system and its a, b, c, alpha, beta, gamma
        parameters (important since NPT simulations change the cell volume,
        so different objects/frames can have different cell parameters).

        If the system does not have a symmetry yet, or the crystal system is
        being changed to a different one, a new symmetry/symmetryParameters
        pair is (re)built from scratch, since pDynamo's SymmetryParameters
        object dimensionality depends on the crystal system (e.g. Cubic only
        stores "a", Triclinic stores all six parameters).
        """
        if system_e_id is None or system_e_id not in self.psystem:
            return False

        system = self.psystem[ system_e_id ]

        info = CRYSTAL_SYSTEMS.get ( crystal_system_name, None )
        if info is None:
            return False

        crystal_system_class = info[ 'class' ]

        current_crystal_system_name = None
        if system.symmetry:
            current_crystal_system_name = system.symmetry.crystalSystem.label

        if ( not system.symmetry ) or ( current_crystal_system_name != crystal_system_name ):
            # . (Re)build the symmetry object from scratch: the new crystal
            #   system may need a different SymmetryParameters dimensionality
            #   than the one currently in place (or there may be none yet).
            crystal_system_instance = crystal_system_class ( )
            temporary_parameters    = SymmetryParameters ( )
            temporary_parameters.SetCrystalParameters ( a, b, c, alpha, beta, gamma )

            unique_parameters          = crystal_system_instance.GetUniqueSymmetryParameters ( temporary_parameters )
            system.symmetry            = PeriodicBoundaryConditions.WithCrystalSystem ( crystal_system_instance )
            system.symmetryParameters  = system.symmetry.MakeSymmetryParameters ( **unique_parameters )
        else:
            # . Same crystal system already in place -- just update the values.
            system.symmetryParameters.SetCrystalParameters ( a, b, c, alpha, beta, gamma )

        return True


    def make_solvent_box (self, parameters):
        """ Function doc """
        # . Parameters.
        _Density = parameters['_Density']# 1000.0 # . Density of water (kg m^-3).
        _Refine  = parameters['_Refine']# True
        _Steps   = parameters['_Steps']#10000

        # . Box sizes.
        _XBox = parameters['_XBox'] #28.0
        _YBox = parameters['_YBox'] #28.0
        _ZBox = parameters['_ZBox'] #28.0
        
        molecule = parameters['molecule']
        
        # . Define the solvent MM and NB models.
        #mmModel = MMModelOPLS.WithParameterSet ( "bookSmallExamples" )
        #nbModel = NBModelCutOff.WithDefaults ( )
        #
        ## . Define the solvent molecule.
        #molecule = ImportSystem ( os.path.join ( dataPath, "water.mol" ) )
        #molecule.Summary ( )

        # . Create a symmetry parameters instance with the correct dimensions.
        symmetryParameters = SymmetryParameters ( )
        symmetryParameters.SetCrystalParameters ( _XBox, _YBox, _ZBox, 90.0, 90.0, 90.0 )

        # . Create the basic solvent box.
        solvent = BuildSolventBox ( CrystalSystemCubic ( ), symmetryParameters, molecule, _Density )
        solvent.label = "Solvent Box"
        solvent.DefineMMModel ( molecule.mmModel )
        solvent.DefineNBModel ( molecule.nbModel )
        if _Refine:
            ConjugateGradientMinimize_SystemGeometry(solvent                    ,                
                                                     logFrequency           = 10,
                                                     maximumIterations      = parameters['_Steps'],
                                                     rmsGradientTolerance   = 0.01)


        new_system = self.add_new_system_to_psession (system = solvent)
        self.main.main_treeview.add_new_system_to_treeview (new_system)
        ff  =  getattr(new_system.mmModel, 'forceField', "None")

        self.main.bottom_notebook.status_teeview_add_new_item(message = 'New System:  {} ({}) - Force Field:  {}'.format(new_system.label, new_system.e_tag, ff), system = new_system)
        self._add_vismol_object_to_easyhybrid_session (new_system, True) #, name = 'olha o  coco')
        return solvent


    def solvate_system (self, e_id = None, parameters = None):
        """
        Adds counter-ions and/or a pre-built solvent box around a solute
        system.

        parameters (dict):
            XBox, YBox, ZBox : dimensions (Å) of the box used to place the
                               counter-ions (usually matches the solvent
                               box, but can be set independently, e.g. when
                               adding ions with no solvent box at all).
            NPositive/NNegative, cation/anion : counter-ion settings (paths
                               to pickled ion systems); ions are skipped
                               when the corresponding count is 0.
            reorient         : whether to reorient the solute along its
                               principal axes before placing ions/solvent.
            add_solvent      : if True (default), superimposes "solvent"
                               (a pre-built, periodic solvent-box system)
                               around the solute/ion system. If False, only
                               the counter-ion step is performed and the
                               resulting (non-periodic) system with ions is
                               used directly -- useful when the user only
                               wants to neutralize/add ions to a system
                               without solvating it.
            solvent          : the pDynamo solvent-box system (required
                               when add_solvent is True).

        Returns the newly created system on success. Raises ValueError with
        a user-facing message on invalid/incomplete input, so that the
        calling window can catch it and show a dialog instead of crashing.
        """
        if e_id is None or e_id not in self.psystem:
            raise ValueError ( 'Please select a valid solute system.' )

        add_solvent = parameters.get ( 'add_solvent', True )

        # . Retrieve the ion-placement box.
        _XBox      =  parameters['XBox']
        _YBox      =  parameters['YBox']
        _ZBox      =  parameters['ZBox']


        #----------------------------------------------------------------------
        _NPositive =  parameters['NPositive']
        if _NPositive > 0:
            if not parameters.get ( 'cation' ) or not os.path.isfile ( parameters['cation'] ):
                raise ValueError ( 'Please choose a valid cation file (a pickled ion system).' )
            cation     =  Unpickle ( parameters['cation'])
        else:
            cation     = None
        #----------------------------------------------------------------------


        #----------------------------------------------------------------------
        _NNegative =  parameters['NNegative']
        if _NNegative > 0:
            if not parameters.get ( 'anion' ) or not os.path.isfile ( parameters['anion'] ):
                raise ValueError ( 'Please choose a valid anion file (a pickled ion system).' )
            anion      =  Unpickle ( parameters['anion'])
        else:
            anion      =  None
        #----------------------------------------------------------------------


        if add_solvent:
            solvent = parameters.get ( 'solvent', None )
            if solvent is None:
                raise ValueError ( 'Please select a pre-built solvent-box system, '
                                    'or uncheck "Add Solvent Box" to only add ions.' )
            if not solvent.symmetry:
                raise ValueError ( 'The selected solvent-box system has no cell parameters '
                                    '(it does not look like a valid periodic solvent box).' )
        else:
            solvent = None

        system     =  self.psystem[e_id]
        system.Summary ( )

        if parameters['reorient']: masses = Array.FromIterable ( [ atom.mass for atom in system.atoms ] )

        # . Reorient the system if necessary (see the results of GetSolvationInformation.py).
        if parameters['reorient']: system.coordinates3.ToPrincipalAxes ( weights = masses )

        # . Work around a pDynamo3 bug: AddCounterIons/SolvateSystemBySuperposition
        #   merge the solute with systems that normally have no RestraintModel
        #   (ion systems, solvent boxes). If the solute itself has restraints
        #   defined (e.g. from a QC/MM reaction-coordinate setup) but the
        #   system it's being merged with does not, pDynamo3's
        #   RestraintModel.Merge() ends up trying to set an attribute on
        #   None and crashes with "AttributeError: 'NoneType' object has no
        #   attribute '_target'". As a workaround, temporarily detach any
        #   restraints from the solute before merging, and restore them on
        #   the ORIGINAL (pre-solvation) system afterwards -- they do not
        #   carry over automatically anyway, since atom indices change once
        #   ions/solvent are added.
        original_restraint_model = getattr ( system, 'restraintModel', None )
        had_restraints           = bool ( original_restraint_model )
        if had_restraints:
            system.DefineRestraintModel ( None )

        try:
            # . Add the counterions.
            if anion is None and cation is None:
                solute = system
            else:
                solute = AddCounterIons ( system,
                                          _NNegative, anion,
                                          _NPositive, cation,
                                          ( _XBox, _YBox, _ZBox )
                                          )
            solute.Summary ( )

            #--------------------------------------------------------------------------------------------
            if add_solvent:
                # . Create the solvated system.
                try:
                    solution = SolvateSystemBySuperposition ( solute, solvent, reorientSolute = False )
                except AttributeError as error:
                    if '_target' in str ( error ):
                        raise ValueError ( 'pDynamo3 could not merge the solute with the solvent box. '
                                            'This is a known pDynamo3 limitation when the solute still has '
                                            'restraints/RestraintModel data attached that could not be fully '
                                            'cleared beforehand. Please remove any restraints from the solute '
                                            'and try again.' )
                    raise
                solution.label = "Solvated {:s}".format ( system.label )
            else:
                # . Ions only -- no solvent box requested.
                solution       = solute
                solution.label = "{:s} + ions".format ( system.label )
        finally:
            # . Restore the restraints on the original, pre-solvation system
            #   regardless of whether solvation succeeded or failed.
            if had_restraints:
                system.DefineRestraintModel ( original_restraint_model )

        if had_restraints:
            self.main.bottom_notebook.status_teeview_add_new_item(
                message = 'Note: restraints defined on "{}" were not carried over to the new '
                          'solvated system (atom numbering changes after solvation) -- please '
                          're-define them there if needed.'.format ( system.label ) )

        self.define_NBModel (_type = 1 , parameters =  None, system = solution)
        #--------------------------------------------------------------------------------------------

        #--------------------------------------------------------------------------------------------
        new_system = self.add_new_system_to_psession (system = solution)
        self.main.main_treeview.add_new_system_to_treeview (new_system)
        ff  =  getattr(new_system.mmModel, 'forceField', "None")

        self.main.bottom_notebook.status_teeview_add_new_item(message = 'New System:  {} ({}) - Force Field:  {}'.format(new_system.label, new_system.e_tag, ff), system = new_system)
        self._add_vismol_object_to_easyhybrid_session (new_system, True) #, name = 'olha o  coco')
        #--------------------------------------------------------------------------------------------
        return new_system


    def clone_system (self, e_id = None, vobject = None, name = 'Unknow', tag = 'UNK', color = [0,1,1]):
        
        if e_id != None:
            system = self.psystem[e_id]
        else:
            system = self.psystem[self.active_id]
        #print(system.label)
        #backup = []
        #backup.append(system.e_treeview_iter)
        #backup.append(system.e_liststore_iter)
        
        #system.e_treeview_iter   = None
        #system.e_liststore_iter  = None

        new_system = copy.deepcopy(system)
        new_system.e_step_counter = 0
        #system.e_treeview_iter   = backup[0]
        #system.e_liststore_iter  = backup[1]
        
        #print('menuitem_clone')

        new_system = self.add_new_system_to_psession (system = new_system,
                                                            name   = name  , 
                                                            tag    = tag   , 
                                                            color  = color )

        self.main.main_treeview.add_new_system_to_treeview (new_system)
        ff  =  getattr(new_system.mmModel, 'forceField', "None")

        self.main.bottom_notebook.status_teeview_add_new_item(message = 'New System:  {} ({}) - Force Field:  {}'.format(new_system.label, new_system.e_tag, ff), system = new_system)
        self._add_vismol_object_to_easyhybrid_session (new_system, True) #, name = 'olha o  coco')
   

    def merge_system (self,  e_id1   = None , 
                             e_id2   = None , 
                             vob_id1 = None ,
                             vob_id2 = None ,
                             name    = 'NoName', 
                             tag     = 'NoTag', 
                             color   = [0,1,1]):
        """ Function doc """
        
        #print (e_id1,e_id2,vob_id1,vob_id2,name,tag,color)
        
        system1 = self.psystem[e_id1]
        vob1 = self.vm_session.vm_objects_dic[vob_id1]
        self.set_psystem_coordinates_from_vobject(vobject   = vob1, 
                                                            system_id = e_id1)
        
        system2 = self.psystem[e_id2]        
        vob2    = self.vm_session.vm_objects_dic[vob_id2]        
        self.set_psystem_coordinates_from_vobject(vobject   = vob2, 
                                                            system_id = e_id2)
        
        system2.Energy()
        system1.Energy()
        
        system = MergeByAtom( system1, system2 )
        self.define_NBModel ( system = system  )
        system.Summary ( )
        system = self.add_new_system_to_psession (system = system,  
                                                        name   = name  , 
                                                        tag    = tag   , 
                                                        color  = color )

        self.main.main_treeview.add_new_system_to_treeview (system)
        ff  =  getattr(system.mmModel, 'forceField', "None")
        self.main.bottom_notebook.status_teeview_add_new_item(message = 'New System:  {} ({}) - Force Field:  {}'.format(system.label, system.e_tag, ff), system =system)
        self._add_vismol_object_to_easyhybrid_session (system, True) #, name = 'olha o  coco')


    def prune_system (self, selection = None, name = 'Pruned System', summary = True, tag = "molsys", color = None):
        """ Function doc """
        from util import system_remap

        old_system    = self.psystem[self.active_id]
        # . `kept[i]` is the old atom index that becomes index `i` of the
        #   pruned system: pMolecule.Atom's AtomContainer.Prune() appends the
        #   new atoms in the exact iteration order of the selection it is
        #   given, and pCore's Selection sorts + deduplicates its indices on
        #   construction (Integer_SortUnique), so sorting `selection` here
        #   ourselves reproduces that same, final order.
        kept          = sorted ( set ( selection ) )
        p_selection   = Selection.FromIterable ( kept )
        system        = PruneByAtom ( old_system, p_selection )

        self.define_NBModel(_type = 1, system = system)

        # . pDynamo's own System.Prune() only carries over attributes that
        #   are themselves pDynamo objects with a Prune() method -- it has
        #   no notion of EasyHybrid's own e_* bookkeeping (QC region, fixed
        #   atoms, named selections, restraints, custom colors), so those
        #   would otherwise be silently lost on every prune. Carry over
        #   whatever of them still has atoms in the pruned system (the QC
        #   region is very often kept as a named selection too).
        mapping      = { old_index: new_index for new_index, old_index in enumerate ( kept ) }
        remap_report = system_remap.remap_session_data ( old_system, system, mapping )
        qc_table, qc_residue_table, fixed_table = system.e_qc_table, system.e_qc_residue_table, system.e_fixed_table

        system.label  = name
        if summary:
            system.Summary ( )

        #print('color', color)
        #print('color', color)
        system = self.add_new_system_to_psession (
                                                        system = system,  name = name, tag = tag, color = color )

        # . add_new_system_to_psession() always resets the QC/fixed tables
        #   (it is written for a brand-new, unrelated system) -- restore
        #   what was just carried over, now that the system has its e_id and
        #   the rest of its e_* defaults. e_selections/e_restraints_dict/
        #   e_custom_colors are already preserved by that same method (it
        #   only resets them when they are not already set).
        if qc_table:
            system.e_qc_table         = qc_table
            system.e_qc_residue_table = qc_residue_table
        if fixed_table:
            system.e_fixed_table      = fixed_table

        lines = system_remap.remap_summary ( remap_report )
        if lines:
            self.main.bottom_notebook.status_teeview_add_new_item (
                    message = 'Pruned system "{}": {}'.format ( system.label, ' '.join ( lines ) ), system = system )

        '''-----------------------------------------------------------------'''
        #system
        self.main.main_treeview.add_new_system_to_treeview (system)

        self._add_vismol_object_to_easyhybrid_session (system, True)
        #self.main.refresh_active_system_liststore()

    def add_a_new_item_to_selection_list (self, system_id = None, indexes = [], name  = None):
        """ Function doc """

        
        if name != None:
            pass
        
        else:
            name_default = 'sel_'
            
            loop = True
            while loop:
                name = name_default + str(self.psystem[system_id].e_selections_counter)
                
                if name in self.psystem[system_id].e_selections.keys():
                    
                    name = name_default+ str(self.psystem[system_id].e_selections_counter)
                    
                    self.psystem[system_id].e_selections_counter += 1
                else:
                    loop = False


        self.psystem[system_id].e_selections[name] = indexes    
        #print(self.psystem[system_id].e_selections)    
        if self.main.selection_list_window.visible:
            self.main.selection_list_window.update_window()


    def define_a_new_QCModel (self, system = None, parameters = None, vismol_object = None):
        """ Wraps _define_a_new_QCModel_impl in a try/except so that any
            error raised while building/assigning the QC model (missing
            executable, invalid parameter, pDynamo core error, etc.) shows
            an error dialog instead of just a traceback on the terminal
            with no feedback in the interface. The MMModelError case has
            its own more specific dialog already, raised from inside the
            impl (see below); this generic handler is the catch-all for
            everything else.

            [EN] Also confirms SUCCESS with a dialog now (previously only
            failure showed any feedback at all -- a successful QC region
            definition happened silently, with nothing but the 3D view's
            own QC representation to notice it by).
        """
        try:
            result = self._define_a_new_QCModel_impl(system = system, parameters = parameters, vismol_object = vismol_object)
        except Exception as error:
            traceback.print_exc()
            call_message_dialog(
                text1 = 'Error defining the QC Model',
                text2 = '{}: {}'.format(type(error).__name__, error),
                transient_for = self.main.window,
            )
            return False

        if result:
            # Resolves the same target system _define_a_new_QCModel_impl
            # itself just used (same fallback chain), to report how many
            # atoms ended up in the QC region and with which engine.
            target_system = system if system else (
                self.psystem[vismol_object.e_id] if vismol_object else self.psystem[self.active_id])
            n_qc_atoms = len(getattr(target_system, 'e_qc_table', None) or [])
            call_message_dialog(
                text1 = 'QC Model defined successfully',
                text2 = '{} atom(s) set as the QC region, using the {} engine.'.format(
                    n_qc_atoms, parameters.get('qcengine', '?') if parameters else '?'),
                transient_for = self.main.window,
            )
        return result

    def _define_a_new_QCModel_impl (self, system = None, parameters = None, vismol_object = None):
        """ Function doc """

        '''Here we have to reload the mmModel original charges.
        This is postulated because multiple associations of QC 
        regions can distort the charge distribution of some residues. 
        (because charge rescale)'''
        
        self.clean_QC_representation_to_vobject()
        
        if vismol_object is None:
            system =  self.psystem[self.active_id]
        
        
        if system:
            pass
        else:
            #system = self.psystem[self.active_id]
            system = self.psystem[vismol_object.e_id]
            
        electronicState = ElectronicState.WithOptions ( charge = parameters['charge'], 
                                                  multiplicity = parameters['multiplicity'], 
                                              isSpinRestricted =  parameters['isSpinRestricted'])
                                              
        system.electronicState = electronicState
        
        
        
        
        
        if parameters['qcengine'] == 'ORCA':
            #print(parameters)
            qcModel = QCModelORCA.WithOptions ( keywords       = [parameters['orca_options']], 
                                                deleteJobFiles = False,
                                                scratch        = parameters['orca_scratch'  ],
                                                 )
            qcModel.randomScratch = parameters['random_scratch']
        
        elif parameters['qcengine'] == 'xTB':
            #print(parameters)
            qcModel = QCModelXTB.WithOptions ( #gfn = 2, keywords = None, vfukui = True,  randomJob = False, parallel = 10)
                                              gfn        = parameters['gfn'       ] ,
                                              parallel   = parameters['parallel'  ] ,
                                              acc        = parameters['acc'       ] ,
                                              fermi_temp = parameters['fermi_temp'] ,
                                              iterations = parameters['iterations'] ,
                                              keywords   = parameters['keywords'  ] ,
                                              scratch    = parameters['scratch'],
                                              pointCharges = parameters.get('pointCharges', 'embedding'),
                                              #lmo      = parameters['lmo'     ] ,
                                              #json     = parameters['json'    ] ,
                                              #vfukui   = parameters['vfukui'  ] ,
                                              )
            # . Which job files (if any) should be kept whenever xTB is used
            #   to calculate the energy -- see the "Backup Files" option in
            #   the xTB setup window, and ehbackend.p_methods._common.backup_xtb_files.
            system.e_xtb_backup_files = parameters.get ( 'xtb_backup_files', [ 'log' ] )
        
        elif parameters['qcengine'] == 'MOPAC':
            #print(parameters)
            qcModel = QCModelMOPAC.WithOptions ( 
                                              method   = parameters['hamiltonian'],
                                              keywords =  parameters['keywords'  ],
                                              scratch  = parameters['scratch'    ],
                                              )
        
        elif parameters['qcengine'] == 'DFTB+':
            #print(parameters)
            qcModel = QCModelDFTB.WithOptions ( deleteJobFiles =       parameters["deleteJobFiles"      ],
                                                extendedInput =        parameters["extendedInput"       ],
                                                fermiTemperature =     parameters["fermiTemperature"    ],
                                                gaussianBlurWidth =    parameters["gaussianBlurWidth"   ],
                                                #hamiltonian =          parameters["hamiltonian"         ],
                                                maximumSCCIterations = parameters["maximumSCCIterations"],
                                                randomScratch =        parameters["randomScratch"       ],
                                                sccTolerance =         parameters["sccTolerance"        ],
                                                scratch =              parameters["scratch"             ],
                                                skfPath =              parameters["skfPath"             ],
                                                useSCC =               parameters["useSCC"              ],
                                                 )
                                                 
            '''
            qcModel = QCModelDFTB.WithOptions ( deleteJobFiles = parameters['delete_job_files'],
                                                randomScratch  = parameters['random_scratch']  ,
                                                scratch        = parameters['dftb+_scratch']   ,
                                                skfPath        = parameters['skf_path']        ,
                                                useSCC         = parameters['use_scc']         ,
                                                
                                                ThirdOrderFull       = parameters['ThirdOrderFull'      ],
                                                zeta                 = parameters['zeta'                ],
                                                HubbardDerivs        = parameters['HubbardDerivs'       ],
                                                fermiTemperature     = parameters['fermiTemperature'    ],
                                                gaussianBlurWidth    = parameters['gaussianBlurWidth'   ],
                                                maximumSCCIterations = parameters['maximumSCCIterations'],
                                                sccTolerance         = parameters['sccTolerance'        ],
                                                )
            '''

        elif parameters['qcengine'] == 'PySCF':
            # . QCModelPySCF's own scratch/parallelism are NOT WithOptions
            #   kwargs -- _CheckOptions() reads PYSCF_TMPDIR (falling back
            #   to PDYNAMO3_SCRATCH) and PySCF's own OMP_NUM_THREADS from
            #   the environment every time, overwriting anything passed
            #   in. Set them here, right before building the model.
            if parameters.get('scratch'):
                os.environ['PYSCF_TMPDIR'] = parameters['scratch']
            if parameters.get('pyscf_ncpu'):
                os.environ['OMP_NUM_THREADS'] = str ( parameters['pyscf_ncpu'] )
            # . Effective core potential (heavy elements): CreateMole() does
            #   mole.__dict__.update(self.mole_kwargs), so {'ecp': name} is
            #   exactly how Mole.ecp gets set -- same as in a plain PySCF
            #   script (mol.ecp = 'def2-TZVP'); confirmed on a real UHF/
            #   def2-SVP+ECP iodine-atom calculation while adding this.
            mole_kwargs = { 'ecp': parameters['ecp'] } if parameters.get('ecp') else { }
            qcModel = QCModelPySCF.WithOptions ( method         = parameters['method'       ],
                                                 functional     = parameters['functional'   ],
                                                 orbitalBasis   = parameters['orbitalBasis'  ],
                                                 deleteJobFiles = parameters['deleteJobFiles'],
                                                 mole_kwargs    = mole_kwargs                 ,
                                                 )

        else:
            converger = DIISSCFConverger.WithOptions( energyTolerance   = parameters['energyTolerance'] ,
                                                      densityTolerance  = parameters['densityTolerance'] ,
                                                      maximumIterations = parameters['maximumIterations'] )
            qcModel         = QCModelMNDO.WithOptions ( hamiltonian = parameters['method'], converger=converger )
        
        
        
        
        
        #if len(system.e_qc_table) > 0:
        if len(system.e_qc_table) > 0 and len(system.e_qc_table) != len(system.atoms):
            '''This function rescales the remaining charges in the MM part. The 
            sum of the charges in the MM region must be an integer value!'''
            self.check_charge_fragmentation(vismol_object = vismol_object)
            '''----------------------------------------------------------------'''
            try:
                system.DefineQCModel (qcModel, qcSelection = Selection.FromIterable ( system.e_qc_table) )          
            except MMModelError:
                dprint('\n\n\n MMModelError. Total active MM charge is neither integral nor zero', MMModelError)
                call_message_dialog(text1 = 'MMModelError', text2 = 'Total active MM charge is neither integral nor zero', transient_for = self.main.window)
                return False
            if system.mmModel:
                if parameters['qcengine'] == 'ORCA':
                    system.DefineNBModel (NBModelORCA.WithDefaults ( ))
                
                elif parameters['qcengine'] == 'xTB':
                    system.DefineNBModel (NBModelORCA.WithDefaults ( )) # this is correct, it's the same
                
                elif parameters['qcengine'] == 'MOPAC':
                    system.DefineNBModel (NBModelMOPAC.WithDefaults ( )) # this is temporary
                
                elif parameters['qcengine'] == 'DFTB+':
                    system.DefineNBModel (NBModelDFTB.WithDefaults ( ))

                elif parameters['qcengine'] == 'PySCF':
                    # . QCModelPySCF's own module docstring: "For QCMM
                    #   gradients, use NBModel.NBModelPySCF" -- the generic
                    #   NBModelCutOff below has no QC/MM electrostatic
                    #   embedding PySCF understands.
                    system.DefineNBModel (NBModelPySCF.WithDefaults ( ))
                else:
                    system.DefineNBModel ( NBModelCutOff.WithDefaults ( ) )
            else:
                pass

        else:
            system.DefineQCModel (qcModel)

        system.Summary()
        self.main.refresh_widgets()
        for vismol_object in self.vm_session.vm_objects_dic.values():
            if vismol_object.e_id == system.e_id:
                self._apply_QC_representation_to_vobject (system_id = None, 
                                                          vismol_object = vismol_object)
            else:
                pass
        self.main.refresh_widgets()

        if self.main.selection_list_window.visible:
            self.main.selection_list_window.update_window()

        return True


    def check_charge_fragmentation(self, system = None, vismol_object = None,  correction = True):
        """ Function doc """
        #self.psystem[self.active_id]['system_original_charges']
        if system:
            pass
        else:
            system = self.psystem[self.active_id]
        
        mm_residue_table = {}
        qc_residue_table = self.psystem[self.active_id].e_qc_residue_table 
        
        ##print('\n\n\Sum of total charges(MM)', sum(system.mmState.charges))
        '''----------------------------------------------------------------'''
        '''Restoring the original charges before rescheduling a new region.'''
        original_charges = self.psystem[self.active_id].e_charges_backup.copy()
        
        for index, charge in enumerate(original_charges):
            system.mmState.charges[index]   = original_charges[index]
        '''----------------------------------------------------------------'''
        ##print('\n\n\Sum of total charges(MM)', sum(system.mmState.charges))

        qc_charge        = 0.0
        
        if system.mmModel is None:
            return None 
        
        '''Here we are going to arrange the atoms that are not in the QC part, 
        but are in the same residues as those atoms within the QC part.'''  

        #self._check_ref_vobject_in_pdynamo_system()
        for chain in vismol_object.chains:
            for resi, residue in vismol_object.chains[chain].residues.items():
                if resi in qc_residue_table.keys():
                    mm_residue_table[resi] = []
                    
                    for index, atom in residue.atoms.items():
                        index_v = atom.index-1
                        charge  = system.mmState.charges[index_v]
                        resn    = residue.name 
                        atom.charge = system.mmState.charges[index_v]
                        
                        if index_v in qc_residue_table[resi]:
                            qc_charge += atom.charge
                            pass
                        else:
                            mm_residue_table[resi].append(index_v)
        else:
            pass
                
                
                ##print(atom.index, atom.atomicNumber, system.mmState.charges[idx],self.psystem[self.active_id]['vobject'].atoms[idx].resn )
            
        ##print('mm_residue_table',mm_residue_table)
        '''Here we are going to do the charge rescaling of atoms within the MM part 
        but that the residues do not add up to an entire charge.''' 
        
        #print(mm_residue_table)
        #print(qc_residue_table)
        
        for resi in mm_residue_table.keys():
            
            total = 0.0
            for index in mm_residue_table[resi]:
                pcharge = system.mmState.charges[index]
                total += pcharge
            
            rounded  = float(round(total))
            diff     = rounded - total
            size     = len(mm_residue_table[resi])
            
            if size > 0:
                fraction = diff/size
                ##print('residue: ', resi, 'mm_size:', size, 'difference', diff, 'charge fraction = ',fraction)
            
                for index in mm_residue_table[resi]:
                    system.mmState.charges[index] += fraction
                    #total += pcharge
                
                #print('residue: ', resi, '  mm_size:', size, '  difference', diff, '  Correction factor = ',fraction, )
            else:
                pass


    def get_system_name (self, system_id = None):
        """ Function doc """
        if system_id:
            return self.psystem[system_id]['name']
        else:
            return self.psystem[self.active_id]['name']


    def p_selections(self, system_id=None, _centerAtom=None, _radius=None, _method=None):
        """
        Select atoms from a pDynamo system based on a center atom and a radius.

        Parameters
        ----------
        system_id : int or None
            The identifier of the system stored in self.psystem.
            If None, the function will use the currently active system (self.active_id).

        _centerAtom : str or int
            Atom pattern or atom index used as the reference ("center atom")
            for the spatial selection.

        _radius : float
            Cutoff distance (in Angstroms). All atoms within this distance
            from the center atom will be included in the initial selection.

        _method : int
            Defines how the selection will be processed:
            
            - 0 : Select all atoms within the radius, then expand the selection
                  to include the entire molecular component(s) (e.g., whole residues
                  or molecules). Returns the list of atom indices.

            - 1 : Same as method 0, but then invert the selection.
                  Returns all atoms *not* belonging to the selected component(s).

            - 2 : Select only the atoms strictly within the radius.
                  Does not expand to the whole molecular component(s).

        Returns
        -------
        list of int
            The indices of the selected atoms, depending on the chosen method.
        """

        # -------------------------------------------------------------------------
        # 1. Determine which system to use
        # -------------------------------------------------------------------------
        if system_id is not None:
            pass  # If the user provides a system_id, use it directly.
        else:
            system_id = self.active_id  # Otherwise, fall back to the active system.

        # -------------------------------------------------------------------------
        # 2. Get the reference atom from the given pattern/index
        #    This identifies the "center" of the spherical selection.
        # -------------------------------------------------------------------------
        atomref = AtomSelection.FromAtomPattern(self.psystem[system_id], _centerAtom)

        # -------------------------------------------------------------------------
        # 3. Select all atoms within the radius around the reference atom.
        # -------------------------------------------------------------------------
        core = AtomSelection.Within(self.psystem[system_id], atomref, _radius)

        # -------------------------------------------------------------------------
        # 4. Process the selection depending on the method chosen
        # -------------------------------------------------------------------------

        if _method == 0:
            # Expand the selection to include the entire molecular component(s)
            # (e.g., if an atom belongs to a residue, the whole residue is included).
            core = AtomSelection.ByComponent(self.psystem[system_id], core)
            core = list(core)  # Convert to a Python list of indices.

        if _method == 1:
            # Same expansion as in method 0
            core = AtomSelection.ByComponent(self.psystem[system_id], core)
            core = list(core)

            # Now invert the selection: select all atoms NOT in 'core'.
            inverted = []
            for i in range(len(self.psystem[system_id].atoms)):
                if i not in core:
                    inverted.append(i)

            core = inverted  # Replace the selection with the inverted one.

        if _method == 2:
            # Do not expand to components; just use the atoms strictly within the radius.
            core = list(core)

        # -------------------------------------------------------------------------
        # 5. Return the final list of atom indices
        # -------------------------------------------------------------------------
        return core
    
    
    def remove_NBModel (self, system = None ):
        """ Function doc """
        if system:
            system.nbModel = None
            #system.Summary ( )
        else:
            self.psystem[self.active_id].nbModel = None
            #self.psystem[self.active_id].Summary ( )
        return True
    
    
    def remove_MMModel ( self, system = None ):
        """ [EN] 2026-10-21, System > Force Field > Remove Force Field. pDynamo drops
        the MM state and the NB model with the MM model (DefineMMModel ( None )). The
        DYFF edits, library options and metal type overrides kept on the system's
        objects are cleared too, so a later DYFF starts clean. Returns ( ok, message ). """
        if system is None:
            system = self.psystem[self.active_id]
        if getattr ( system, "mmModel", None ) is None:
            return False, "'{}' has no force field.".format ( system.label )
        if getattr ( system, "qcModel", None ) is not None:
            return False, "'{}' has a QC region: remove the QC atoms first (System > Remove > QC Atoms).".format ( system.label )
        name = type ( system.mmModel ).__name__.replace ( "MMModel", "" )
        system.DefineMMModel ( None )
        system.nbModel = None
        for vobject in self.vm_session.vm_objects_dic.values ( ):
            if getattr ( vobject, "e_id", None ) == getattr ( system, "e_id", None ):
                for attribute in ( "dyff_parameter_edits", "dyff_library_options", "dyff_type_overrides" ):
                    if getattr ( vobject, attribute, None ) is not None:
                        setattr ( vobject, attribute, None )
        return True, "Force field ({}) removed from '{}'.".format ( name, system.label )


    def remove_PES_data (self, system = False ):
        """ Function doc """
        if system:
            system.e_logfile_data             = {}
        else:
            self.psystem[self.active_id].e_logfile_data             = {}        
        
        msg = 'Log data has been removed.'
        return msg


    def define_NBModel (self, _type = 1 , parameters =  None, system = None):
        """ Function doc """
        
        if _type == 0:
            self.nbModel = NBModelFull.WithDefaults ( )
        
        elif _type == 1:
            self.nbModel = NBModelCutOff.WithDefaults ( )
        
        elif _type == 2:
            self.nbModel = NBModelORCA.WithDefaults ( )
        
        elif _type == 3:
            self.nbModel = NBModelDFTB.WithDefaults ( )
        
        
        try:
            if system:
                system.DefineNBModel ( self.nbModel )
                system.Summary ( )
            else:
                self.psystem[self.active_id].DefineNBModel ( self.nbModel )
                self.psystem[self.active_id].Summary ( )
            return True

        except Exception:
            # Used to be a bare "except: return False" -- silently
            # swallowed with no dprint/traceback at all. Callers that
            # ignore the True/False return (most of them) had no way to
            # find out the NBModel was never actually bound.
            dprint('Failed to bind NBModel:\n', traceback.format_exc())
            return False


    def define_MMModel (self, force_field = 'DYFF', parameter_set = None, system = None, lj_model = "native"):
        """ Builds and attaches an MM model to `system` -- defaults to
        the currently ACTIVE system (self.psystem[self.active_id]), same
        "operate on the active system unless told otherwise" convention
        as define_NBModel()/remove_NBModel() above. Menu entry point:
        main_window.py's on_main_menu_activate(), "System > Add > Force
        Field > DYFF".

        force_field: which pDynamo3 MM force field to build -- only
        'DYFF' is wired up so far. DYFF is a generic, pattern-typed
        universal force field shipped with pDynamo3 itself: it perceives
        every atom's TYPE automatically (via pMolecule.MMModel.
        MMAtomTyper, a SMARTS-like pattern matcher) purely from each
        atom's element plus the SYSTEM'S OWN bond orders (BondType.
        Single/Double/Triple -- BondType.Undefined matches no pattern)
        and aromaticity -- no externally-supplied atom-type string is
        needed or used. The only real prerequisite is that `system`'s
        connectivity actually carries correct bond orders/aromaticity;
        a system built or structurally edited through the Builder
        already does (gui/windows/builder/empty_object.py's
        _build_pdynamo_system_from_vismol_object() sets a real BondType
        + isAromatic per bond, sourced from the Builder's own manual_
        bond_orders/manual_aromatic_bonds), but a system loaded from a
        source with no real bond-order information (e.g. a bare PDB with
        only CONECT-style connectivity) may type poorly or not at all --
        "Edit in Builder" on it first (see empty_object.
        begin_editing_existing_system()) is the fix, not something this
        method can compensate for on its own.
        AMBER/CHARMM/OPLS assignment for an ALREADY-loaded system is
        explicitly out of scope for now -- today those only ever get
        their MM model at IMPORT time, straight from a prmtop/psf file
        (see load_a_new_pDynamo_system_from_dict()).

        parameter_set: which parameter-set subfolder under
        $PDYNAMO3_PARAMETERS/forceFields/<force_field.lower()>/ to use.
        If None (default), auto-discovers it -- there must be EXACTLY
        ONE subfolder there (today's install only ships "dyff-1.0") or
        this fails with a clear message rather than guessing which one
        the user meant.

        Also ensures a default NBModel exists (define_NBModel(_type=1),
        cut-off) if `system` doesn't already have one -- an MM model
        with no NB model can't evaluate a real energy anyway, matching
        how load_a_new_pDynamo_system_from_dict()'s own DYFF-from-mol2
        import path already pairs the two.

        lj_model: "native" (default) -- DYFF-1.0-EH's own UFF-derived per-element
        LJ, polar hydrogens softened (dyff_edits.soften_polar_hydrogens) -- or
        "g2lj" -- every covered atom's LJ comes instead from DYFF-G2LJ
        (pdynamo.dyff_g2lj.apply_dyff_g2lj): sigma from its own GFN2-xTB
        alpha(0), epsilon from its own C6, no UFF value anywhere. DYFF-G2LJ is
        a DIFFERENT, independently versioned entity built on top of a DYFF
        system (see dyff_g2lj.py's own module docstring) -- never a version or
        a part of DYFF-1.0-EH itself. EXPERIMENTAL: validated on gas-phase
        interaction energies and protein-ligand binding, but liquid water
        over-binds ~2.4x with it (unresolved) -- water oxygens keep the TIP3P
        LJ either way (dyff_edits.water_lj). Has no effect without partial
        charges already on the object, same as "native"'s polar-H softening.

        Returns (True, message) on success, (False, message) on failure
        -- e.g. pDynamo3's own MMAtomTyper.CheckUntypedAtoms() raising
        because some atom's element/bond-order environment matched no
        DYFF pattern (surfaced as this method's own clear message, not a
        raw traceback popping up in the GUI) -- callers show `message`
        either way (status bar on success, an error dialog on failure). """
        if system is None:
            system = self.psystem[self.active_id]

        # [EN] 2026-10-04: OPLS goes through pdynamo/opls (per-system
        # parameter set, see _define_opls_mm_model()) -- before the
        # auto-pick below, which would find two OPLS sets (protein,
        # bookSmallExamples) and give up.
        if force_field.upper ( ) == 'OPLS':
            if parameter_set is None:
                # . a system from Prepare OPLS System keeps its own set (ligand types included)
                own = ( getattr ( system, 'e_input_files', None ) or { } ).get ( 'opls_parameters' )
                parameter_set = own if own and os.path.isdir ( own ) else 'protein'
            return self._define_opls_mm_model ( system, parameter_set )

        if parameter_set is None:
            # [EN] BUG FIX (found by live user testing): the pDynamo3
            # install's own forceFields/dyff/ folder isn't JUST parameter
            # sets -- it also ships a sibling "rawData" directory (source
            # material the shipped .yaml files were generated from, no
            # atomTypes.yaml/patterns.yaml of its own) alongside the real
            # "dyff-1.0" parameter set. The original "exactly one
            # subdirectory" auto-pick counted BOTH, always failing with
            # "found: ['dyff-1.0', 'rawData']" even on a correct install.
            # Fixed by only counting a subdirectory as a real parameter
            # SET if it actually contains atomTypes.yaml and
            # patterns.yaml -- the two files MMAtomTyper.FromPath()
            # (pMolecule/MMModel/MMAtomTyper.py) always needs -- which
            # "rawData" (just a readme) doesn't have.
            base_dir = os.path.join ( os.environ["PDYNAMO3_PARAMETERS"], "forceFields", force_field.lower ( ) )
            def _is_parameter_set_dir ( name ):
                candidate_path = os.path.join ( base_dir, name )
                return ( os.path.isdir ( candidate_path )
                         and os.path.isfile ( os.path.join ( candidate_path, "atomTypes.yaml" ) )
                         and os.path.isfile ( os.path.join ( candidate_path, "patterns.yaml" ) ) )
            try:
                candidates = sorted ( name for name in os.listdir ( base_dir ) if _is_parameter_set_dir ( name ) )
            except OSError:
                candidates = [ ]
            if len ( candidates ) != 1:
                msg = "Cannot auto-pick a {} parameter set under {} (found: {}).".format (
                        force_field, base_dir, candidates or "none" )
                dprint ( msg )
                return False, msg
            parameter_set = candidates[0]

        if force_field.upper ( ) != 'DYFF':
            msg = "define_MMModel: force field '{}' isn't wired up yet (only DYFF so far).".format ( force_field )
            dprint ( msg )
            return False, msg

        # [EN] User's own explicit request -- "Atom Types" window (gui/
        # windows/builder/atom_types.py): a manual per-atom DYFF type
        # override set there, on the vismol_object linked to THIS
        # system's e_id, must take effect the next time DYFF is really
        # assigned, not just in that window's own live preview. Found by
        # matching e_id the same way begin_editing_existing_system() /
        # finish_editing_existing_system() already do elsewhere in this
        # module.
        manual_overrides = None
        for candidate in self.vm_session.vm_objects_dic.values ( ):
            if getattr ( candidate, "e_id", None ) == getattr ( system, "e_id", None ):
                manual_overrides = getattr ( candidate, "manual_atom_type_overrides", None )
                break

        added_override_keys = [ ]
        try:
            n_guanidinium = _apply_dyff_guanidinium_correction ( system ) if force_field.upper ( ) == 'DYFF' else 0
            added_override_keys = _apply_manual_atom_type_overrides ( system, manual_overrides )

            # [EN] 2026-10-04: parameters edited in the Builder's DYFF Parameters window
            from pdynamo.dyff_edits import dyff_model
            from pdynamo.dyff_edits import applicable_edits
            edits, edit_owner, type_overrides = None, None, None
            high_spin_atoms = set ( )
            for candidate in self.vm_session.vm_objects_dic.values ( ):
                if getattr ( candidate, "e_id", None ) == getattr ( system, "e_id", None ):
                    if getattr ( candidate, "dyff_parameter_edits", None ):
                        edits, edit_owner = candidate.dyff_parameter_edits, candidate
                    # . 2026-10-08: DYFF types for atoms the pattern typer leaves untyped
                    #   (metals: pdynamo/dyff_prep.type_overrides, set by Prepare DYFF System)
                    type_overrides = getattr ( candidate, "dyff_type_overrides", None ) or type_overrides
                    # . 2026-10-13: high-spin Mn/Fe/Co sites (multiplicity >= 4, chosen at Prepare DYFF
                    #   System) get the high-spin M-L bond offsets (dyff_edits.HIGH_SPIN_BOND_OFFSETS;
                    #   DYFF_validation, MetalPDB validation)
                    multiplicities = ( getattr ( candidate, "dyff_library_options", None ) or { } ).get ( "multiplicities" ) or { }
                    if multiplicities:
                        for i, atom in enumerate ( system.atoms ):
                            if atom.atomicNumber in ( 25, 26, 27 ) and int ( multiplicities.get ( atom.path, 1 ) ) >= 4:
                                high_spin_atoms.add ( i )
            stale_term_edits = False
            if edits and edit_owner is not None:
                # . per-term (Hessian / per-bond) edits are tied to atom indices
                # . Builder objects carry their own bond list; a system read from a file
                #   (e.g. a protein with the residue library) is checked against its connectivity
                owner_bonds = getattr ( edit_owner, "manual_bonds", None ) or list ( system.connectivity.bondIndices )
                edits, stale_term_edits = applicable_edits ( edits, len ( system.atoms ), owner_bonds )
            if type_overrides and len ( system.atoms ) <= max ( int ( k ) for k in type_overrides ):
                type_overrides = None                      # stale: the molecule changed
            mmModel = dyff_model ( parameter_set, edits, type_overrides, high_spin_atoms = high_spin_atoms )
            system.DefineMMModel ( mmModel )

            # [EN] 2026-10-04: partial charges set in the Builder's DYFF Parameters
            # window (atom.mm_charge; DYFF itself has none -- every charge is 0)
            n_charges = _apply_builder_partial_charges ( self.vm_session, system )
            # . with charges, polar H get a small LJ type (dyff_edits.soften_polar_hydrogens)
            # . or, with lj_model="g2lj" (2026-11-25), every covered atom gets the DYFF-G2LJ
            #   LJ instead (pdynamo.dyff_g2lj.apply_dyff_g2lj) -- water oxygens keep the TIP3P
            #   LJ (water_lj) either way, see this method's docstring
            n_polar_h = 0
            n_water = 0
            n_g2lj = 0
            g2lj_label = None
            if n_charges:
                from pdynamo.dyff_edits import water_lj
                if lj_model == "g2lj":
                    from ehbackend.dyff_g2lj import apply_dyff_g2lj, dyff_g2lj_label
                    n_g2lj = apply_dyff_g2lj ( system )
                    g2lj_label = dyff_g2lj_label ( )
                else:
                    from pdynamo.dyff_edits import soften_polar_hydrogens
                    n_polar_h = soften_polar_hydrogens ( system )
                n_water = water_lj ( system )

            if getattr ( system, "nbModel", None ) is None:
                self.define_NBModel ( _type = 1, system = system )

            system.Summary ( )
            msg = "MM model 'DYFF ({})' assigned to '{}'.".format ( parameter_set, system.label )
            if n_guanidinium:
                msg += " ({} guanidinium group(s) corrected -- see define_MMModel()'s own docstring.)".format ( n_guanidinium )
            if added_override_keys:
                msg += " ({} manual atom type override(s) applied.)".format ( len ( added_override_keys ) )
            if n_charges:
                msg += " ({} partial charges from the object: Builder or residue library".format ( n_charges )
                msg += "; {} polar hydrogens with a small Lennard-Jones radius".format ( n_polar_h ) if n_polar_h else ""
                msg += "; {} atoms with {} Lennard-Jones (experimental)".format ( n_g2lj, g2lj_label ) if n_g2lj else ""
                msg += "; {} water oxygens with the TIP3P Lennard-Jones.)".format ( n_water ) if n_water else ".)"
            if stale_term_edits:
                msg += " (Per-atom bond/angle/torsion edits were NOT applied: the molecule changed after they were made.)"
            return True, msg

        except Exception as exc:
            dprint ( 'Failed to bind MMModel:\n', traceback.format_exc ( ) )
            return False, "Could not assign DYFF to '{}': {}".format ( system.label, exc )

        finally:
            # [EN] These synthetic Tripos keys (see _apply_manual_atom_
            # type_overrides()'s own docstring) are THROWAWAY, scoped to
            # this one call only -- pdynamo.mol2_dyff_types.
            # TriposMOL2AtomTypes is a SHARED module-level dict, so
            # leaving them in would silently leak into (and could even
            # collide with) a later, unrelated DYFF assignment on some
            # OTHER system.
            if added_override_keys:
                from pdynamo import mol2_dyff_types as MOL2AtomTypesToDYFF
                for key in added_override_keys:
                    MOL2AtomTypesToDYFF.TriposMOL2AtomTypes.pop ( key, None )


    def _define_opls_mm_model ( self, system, parameter_set = 'protein' ):
        """ OPLS for a system ALREADY loaded with full chemistry (bond
        orders, formal charges, hydrogens) -- e.g. one made by "Prepare
        OPLS System" and edited since, or built in the Builder. Types the
        atoms with the OPLS patterns, writes the system's own parameter set
        (pdynamo/opls/parameters.materialize_parameter_set) into its
        working folder and defines the MM model. A raw PDB (no bond
        orders) does not type: the message points to Prepare OPLS System.
        Returns ( ok, message ). """
        from ehbackend.opls import prep, parameters
        # . [EN] 2026-10-17: why the last call failed for lack of parameters
        #   (untyped atoms / missing terms) -- gui/windows/setup/opls_assign.py
        #   then offers the Extras > OPLS parametrization; None otherwise
        self.last_opls_missing = None
        try:
            types, charges, untyped = prep.type_atoms ( system, parameter_set )
        except Exception as exc:
            dprint ( 'OPLS typing failed:\n', traceback.format_exc ( ) )
            return False, "OPLS typing failed for '{}': {}".format ( system.label, exc )
        if untyped:
            residues = [ ]
            for atom in untyped:
                path = atom.parent.path if atom.parent is not None else '?'
                if path not in residues: residues.append ( path )
            self.last_opls_missing = { "atoms": len ( untyped ), "residues": residues }
            return False, ( "{} atom(s) of '{}' match no OPLS atom type (residues: {}{}).\n\n"
                            "OPLS needs bond orders, formal charges and hydrogens. Use System > Force Field > Define Force Field > "
                            "Prepare OPLS System... to build them from a PDB structure.".format (
                            len ( untyped ), system.label, ", ".join ( residues[:8] ), ", ..." if len ( residues ) > 8 else "" ) )
        folder = getattr ( system, 'e_working_folder', None ) or os.environ.get ( 'PDYNAMO3_SCRATCH' ) or os.getcwd ( )
        name   = "".join ( c if c.isalnum ( ) else "_" for c in ( system.label or 'system' ) )
        out    = os.path.join ( folder, name + "_opls_parameters" )
        try:
            report = parameters.materialize_parameter_set ( system, types, out, base = parameter_set )
            missing = { t: v for t, v in report["missing"].items ( ) if v }
            if missing:
                lines = [ "{}: {}".format ( t, ", ".join ( "-".join ( k ) for k in v[:6] ) ) for t, v in missing.items ( ) ]
                self.last_opls_missing = { "terms": sum ( len ( v ) for v in missing.values ( ) ), "residues": [ ] }
                return False, "Missing OPLS parameters for '{}':\n{}".format ( system.label, "\n".join ( lines ) )
            # . DefineMMModel() drops the NB model: keep the user's one
            nb_model = getattr ( system, "nbModel", None )
            system.DefineMMModel ( MMModelOPLS.WithParameterSet ( os.path.abspath ( out ) ) )
            if nb_model is not None:
                system.DefineNBModel ( nb_model )
            else:
                self.define_NBModel ( _type = 1, system = system )
            system.Summary ( )
            return True, "MM model 'OPLS ({})' assigned to '{}' (parameters: {}).".format ( parameter_set, system.label, out )
        except Exception as exc:
            dprint ( 'Failed to bind the OPLS MM model:\n', traceback.format_exc ( ) )
            return False, "Could not assign OPLS to '{}': {}".format ( system.label, exc )

    def export_pdynamo_system_coordinates (self, folder, filename, system):
        """
            Export to a file the coordinates that are associated with a 
        pDynamo system
        """
        
        Pickle( os.path.join ( folder, filename), system.coordinates3 )
    
    
    def export_system (self,  parameters = {}, coords_from_vobject = True): 
                              
        """  
        Export system model, as pDynamo serization files or Cartesian coordinates.
            0 : 'pkl - pDynamo system'         ,
            1 : 'pkl - pDynamo coordinates'    ,
            2 : 'pdb - Protein Data Bank'      ,
            3 : 'xyz - cartesian coordinates'  ,
            4 : 'mol'                          ,
            5 : 'mol2'                         ,
        
        """
        # . DYFF parameters still being computed: the system is not exported until they are complete
        e_id = parameters.get('system_id', self.active_id)
        if getattr(self.main, 'dyff_preparing', None) and self.main.dyff_preparing(e_id):
            self.main.dyff_block(e_id, 'export')
            return False

        if 'export_QC_atoms_only' in parameters.keys():
            pass
        else:
            parameters['export_QC_atoms_only'] = False
        
        reverse_idx_2D_xy = {}
        
        if coords_from_vobject:
            vobject  = self.vm_session.vm_objects_dic[parameters['vobject_id']]
            
            
            #. This block refers to a vobject containing a 2D trajectory.
            if getattr ( vobject, 'idx_2D_xy', False):
                max_x = 0
                max_y = 0
                
                #. Checking the dimensions of each coordinate
                for key in vobject.idx_2D_xy.keys():
                    index = vobject.idx_2D_xy[key]
                    if key[0] > max_x:
                        max_x = key[0]
                    if key[1] > max_y:
                        max_y = key[1]
                    reverse_idx_2D_xy[index] = key


                
                #print (max_x, max_y)
                #print (reverse_idx_2D_xy)
                
                #max_x += 1 
                #max_y += 1
                if parameters['last'] == -1:
                    parameters['last'] = max_x
                if parameters['last2'] == -1:
                    parameters['last2'] = max_y

            #. This block refers to a vobject containing a 1D trajectory.
            else:
                if parameters['last'] == -1:
                    parameters['last'] = len(vobject.frames)-1  #.pDynamo is zero base
                else:
                    pass
                    #parameters['last'] =None
        else:
            vobject = None
            
        folder   = parameters['folder'] 
        filename = parameters['filename'] 
        
        

        
        active_id = self.active_id 
        self.active_id = parameters['system_id']
        
        '''
            When 0 or 1, we will export the pDynamo system, and in this 
        case, only the last coordinates are considered. If the coordinate 
        reference is a vobject with two dimensions, this needs to be 
        taken into account when exporting the coordinates.
        '''
        if parameters['format'] == 0 or parameters['format'] == 1:
            
            if coords_from_vobject:
                
                #.Checking is vobject has 2 dimenstions 
                if getattr ( vobject, 'idx_2D_xy', False):
                    frame =  vobject.idx_2D_xy[(parameters['last'],parameters['last2'])]
                else:
                    frame = parameters['last']   
                self.set_psystem_coordinates_from_vobject(vobject       = vobject, 
                                                                    system_id     = parameters['system_id'], 
                                                                    frame         = frame)
            else:
                pass
                
            system = self.psystem[parameters['system_id']]
            
            '''
            The pkl format is not capable of exporting GTK or openGL 
            elements (objects).
            '''
            #backup = []
            #backup.append(system.e_treeview_iter)
            #backup.append(system.e_liststore_iter)
            #backup.append(system.e_logfile_data)
            
            #system.e_treeview_iter   = None
            #system.e_liststore_iter  = None
            
            if parameters['export_QC_atoms_only']:
                system2 = system.PruneToQCRegion()
                if parameters['format'] == 0:
                    ExportSystem ( os.path.join ( folder, filename+'.pkl'), system2 )
                else:
                    YAMLPickle (os.path.join ( folder, filename+'.yaml'),   system2 )
            else:
                if parameters['format'] == 0:
                    ExportSystem ( os.path.join ( folder, filename+'.pkl'), system )
                else:
                    YAMLPickle (os.path.join ( folder, filename+'.yaml'), system )
            
            #system.e_treeview_iter   = backup[0]
            #system.e_liststore_iter  = backup[1]
            #system.e_logfile_data    = backup[2]
        
        
        
        elif parameters['format'] == 8:
            # . 2026-10-21: NAMD (CHARMM-format PSF/PRM/PDB/CRD + a minimization
            #   configuration) through util/dyff_eh_to_namd.py, for DYFF and OPLS
            #   systems; AMBER and CHARMM systems are read by NAMD from their own files
            if coords_from_vobject:
                if getattr ( vobject, 'idx_2D_xy', False):
                    frame =  vobject.idx_2D_xy[(parameters['last'],parameters['last2'])]
                else:
                    frame = parameters['last']
                self.set_psystem_coordinates_from_vobject(vobject = vobject, system_id = parameters['system_id'], frame = frame)
            system = self.psystem[parameters['system_id']]
            model  = type ( getattr ( system, 'mmModel', None ) ).__name__
            if getattr ( system, 'mmModel', None ) is None:
                self.active_id = active_id
                raise ValueError ( "'{}' has no force field: NAMD export needs a DYFF or OPLS MM model.".format ( system.label ) )
            if not ( model.startswith ( 'MMModelDYFF' ) or model == 'MMModelOPLS' ):
                self.active_id = active_id
                raise ValueError ( "NAMD export writes DYFF and OPLS systems. {} systems are read by NAMD from their "
                                   "original topology files (prmtop / psf + parameters).".format ( model.replace ( 'MMModel', '' ) ) )
            if getattr ( system, 'qcModel', None ) is not None:
                self.active_id = active_id
                raise ValueError ( "NAMD export writes the MM model only: remove the QC region first." )
            from util import dyff_eh_to_namd
            dyff_eh_to_namd.convert ( system, os.path.join ( folder, filename ) )

        elif parameters['format'] == 2:
            
            #'''   When is Single File     '''
            if parameters['is_single_file']:
                if getattr ( vobject, 'idx_2D_xy', False):
                    frame =  vobject.idx_2D_xy[(parameters['last'] ,parameters['last2'] )]
                else:
                    frame = parameters['last'] 
                
                self.set_psystem_coordinates_from_vobject(vobject   = vobject, 
                                                                    system_id = parameters['system_id'], 
                                                                    frame     = frame)
                
                system   = self.psystem[parameters['system_id']]
                if parameters['export_QC_atoms_only']:
                    system = system.PruneToQCRegion()
                
                
                Pickle( os.path.join ( folder, filename+'.pkl'), 
                        system.coordinates3 )
            
            
            
            #'''   When are Multiple Files   '''
            else:
                #folder   = parameters['folder'] 
                #filename = parameters['filename']
                #os.chdir(folder)
                if os.path.isdir( os.path.join ( folder,filename+".ptGeo")):
                    pass
                else:
                    os.mkdir(os.path.join ( folder,filename+".ptGeo"))
                
                folder = os.path.join ( folder,filename+".ptGeo")
                
                #.Means that this is a 2D trajectory
                if getattr ( vobject, 'idx_2D_xy', False):
                    i = 0
                    for frame_i in range(parameters['first'], parameters['last']+1, parameters['stride']):
                        j = 0
                        for frame_j in range(parameters['first2'], parameters['last2']+1, parameters['stride2']):
                    
                            frame = vobject.idx_2D_xy[(frame_i, frame_j)]
                            self.set_psystem_coordinates_from_vobject(vobject   = vobject, 
                                                                                system_id = parameters['system_id'], 
                                                                                frame     = frame)                
                            system   = self.psystem[parameters['system_id']]
                            
                            if parameters['export_QC_atoms_only']:
                                system = system.PruneToQCRegion()
                            
                            Pickle( os.path.join ( folder, "frame{}_{}.pkl".format(i, j)), 
                                    system.coordinates3 )
                            
                            j+=1
                        
                        i+=1
                
                
                #.Means that is not a 2D trajectory
                else:
                    i = 0
                    for frame in range(parameters['first'], parameters['last']+1, parameters['stride']):
                        
                        self.set_psystem_coordinates_from_vobject(vobject = vobject, 
                                                                                  system_id     = parameters['system_id'], 
                                                                                  frame         = frame)
                        
                        system   = self.psystem[parameters['system_id']]
                        
                        Pickle( os.path.join ( folder, "frame{}.pkl".format(i) ), 
                                system.coordinates3 )
                        
                        i += 1
        
        
        

        else:
            
            #'''   When is Single File     '''
            if parameters['is_single_file']:
                
                self.set_psystem_coordinates_from_vobject(vobject   = vobject, 
                                                                    system_id = parameters['system_id'], 
                                                                    frame     = parameters['last'])
                
                system = self.psystem[parameters['system_id']]
                
                if parameters['format'] == 3:
                    #ExportSystem ( os.path.join ( folder, filename+'.pdb'), system )
                    export_special_PDB(vobject, parameters['last'], os.path.join ( folder, filename+'.pdb'))
                
                if parameters['format'] == 4:
                    ExportSystem ( os.path.join ( folder, filename+'.xyz'), system )
                
                if parameters['format'] == 5:
                    ExportSystem ( os.path.join ( folder, filename+'.mol'), system )
                
                if parameters['format'] == 6:
                    ExportSystem ( os.path.join ( folder, filename+'.mol2'), system )
                
                if parameters['format'] == 7:
                    ExportSystem ( os.path.join ( folder, filename+'.crd'), system )
                    

            
            
            #'''   When are Multiple Files   '''
            else:
                #folder   = parameters['folder'] 
                #filename = parameters['filename']
                #os.chdir(folder)
                if os.path.isdir( os.path.join ( folder,filename+".ptGeo")):
                    pass
                else:
                    os.mkdir(os.path.join ( folder,filename+".ptGeo"))
                
                folder = os.path.join ( folder,filename+".ptGeo")
                
                
                
                #.Means that this is a 2D trajectory
                if getattr ( vobject, 'idx_2D_xy', False):
                    i = 0
                    for frame_i in range(parameters['first'], parameters['last']+1, parameters['stride']):
                        j = 0
                        for frame_j in range(parameters['first2'], parameters['last2']+1, parameters['stride2']):
                    
                            frame = vobject.idx_2D_xy[(frame_i, frame_j)]
                            self.set_psystem_coordinates_from_vobject(vobject   = vobject, 
                                                                                system_id = parameters['system_id'], 
                                                                                frame     = frame)                
                            system   = self.psystem[parameters['system_id']]
                            
                            
                            if parameters['export_QC_atoms_only']:
                               system = system.PruneToQCRegion()
                            
                            #Pickle( os.path.join ( folder, "frame{}_{}.pkl".format(i, j)), 
                            #        system.coordinates3 )
                            if parameters['format'] == 3:
                                #ExportSystem ( os.path.join ( folder, "frame{}_{}.pdb".format(i, j) ), system )
                                export_special_PDB(vobject, frame, os.path.join ( folder, "frame{}_{}.pdb".format(i, j) ))
                            
                            if parameters['format'] == 4:
                                ExportSystem ( os.path.join ( folder, "frame{}_{}.xyz".format(i, j) ), system )
                            
                            if parameters['format'] == 5:
                                ExportSystem ( os.path.join ( folder, "frame{}_{}.mol".format(i, j) ), system )
                            
                            if parameters['format'] == 6:
                                ExportSystem ( os.path.join ( folder, "frame{}_{}.mol2".format(i, j) ), system )

                            j+=1
                        i+=1
                else:
                    i = 0
                    for frame in range(parameters['first'], parameters['last']+1, parameters['stride']):
                        
                        self.set_psystem_coordinates_from_vobject(vobject   = vobject, 
                                                                            system_id = parameters['system_id'], 
                                                                            frame     = frame)

                        system   = self.psystem[parameters['system_id']]
                        
                        if parameters['export_QC_atoms_only']:
                           system = system.PruneToQCRegion()


                        if parameters['format'] == 3:
                            #ExportSystem ( os.path.join ( folder, 'frame{}.pdb'.format( i) ), system )
                            export_special_PDB(vobject, frame, os.path.join ( folder, 'frame{}.pdb'.format( i) ))
                        
                        if parameters['format'] == 4:
                            ExportSystem ( os.path.join ( folder, 'frame{}.xyz'.format( i)), system )
                        
                        if parameters['format'] == 5:
                            ExportSystem ( os.path.join ( folder, 'frame{}.mol'.format( i)), system )
                        
                        if parameters['format'] == 6:
                            ExportSystem ( os.path.join ( folder, 'frame{}.mol2'.format( i)), system )
                        
                        
                        #Pickle( os.path.join ( folder, "frame{}.pkl".format(i) ), 
                        #        system.coordinates3 )
                        
                        i += 1
        


        
        self.active_id  = active_id

    
    def _convert_pdynamo_coords_to_vismol(self, p_coords):
        '''
        This function converts pDynamo coordinates ( which is a 
        list containg all the coords) into a vObject coordinates 
        (which has a different numpy structure). PS: Carlos is 
        the responsible for this mess :D
        '''
        
        frame     = list(p_coords)
        atom_qtty = len(frame)/3
        #print(atom_qtty)
        coords  = np.empty([1, int(atom_qtty), 3], dtype=np.float32)        
        #print (coords)
        atom_id = 0
        
        for i in range(0, len(frame), 3):
            x = np.float32(frame[i  ])
            y = np.float32(frame[i+1])
            z = np.float32(frame[i+2])
            coords[0,atom_id,:] = x, y, z
            atom_id += 1
        #print (coords)
        return coords
        
        
    def get_summary_log (self, system):
        """ Function doc """
        summary_items = system.SummaryItems()
        
        text = ''
        text += '--------------------------------------------------------------------------------\n'
        text += '                           Summary of System {}                          \n'.format(system.label)
        text += '--------------------------------------------------------------------------------\n'
        
        
        text += '------------------------------------- Atoms ------------------------------------\n'
        items = molecule.atoms.SummaryItems()
        new_items = []
        
        for i  in range(len(items)):
            if item[1] == True:
                pass
            else:
                new_items.append(list(item))
        
        #if len()
                
        
        
        text += '{:28}={10:}  {:28}={:10}\n'
 
        
        text += 'Hydrogens                   =        12                                         \n'
        
        
        text += '--------------------------------- Connectivity ---------------------------------\n'
        text += 'Angles                      =        38  Atoms                       =        24\n'
        text += 'Bonds                       =        23  Dihedrals                   =        57\n'
        text += 'Isolates                    =         1  Ring Sets                   =         0\n'
        
        
        text += '----------------------------------- Sequence -----------------------------------\n'
        text += 'Atoms                       =        24  Components                  =         1\n'
        text += 'Entities                    =         1  Linear Polymers             =         0\n'
        text += 'Links                       =         0  Variants                    =         0\n'
        
        
        text += '-------------------------------- AMBER MM Model --------------------------------\n'
        text += '1-4 Interactions            =        57  1-4 Lennard-Jones Form      =     Amber\n'
        text += '1-4 Lennard-Jones Types     =         6  Electrostatic 1-4 Scaling   =     0.833\n'
        text += 'Exclusions                  =       118  Fourier Dihedral Parameters =         3\n'
        text += 'Fourier Dihedral Terms      =        57  Fourier Improper Parameters =         1\n'
        text += 'Fourier Improper Terms      =         1  Harmonic Angle Parameters   =        12\n'
        text += 'Harmonic Angle Terms        =        38  Harmonic Bond Parameters    =         7\n'
        text += 'Harmonic Bond Terms         =        23  LJ Parameters Form          =     Amber\n'
        text += 'LJ Parameters Types         =         6  Number of MM Atom Types     =         7\n'
        text += 'Number of MM Atoms          =        24  Total MM Charge             =     -0.00\n'
        text += '-------------------------------- CutOff NB Model -------------------------------\n'
        text += 'Cell Size                   =     6.750  CutOff Cell Size Factor     =     0.500\n'
        text += 'Damping Cut-Off             =     0.500  Dielectric                  =     1.000\n'
        text += 'Grid Cell/Cell Method       =      True  Inner Cut-Off               =     8.000\n'
        text += 'List CutOff                 =    13.500  Minimum Cell Extent         =         2\n'
        text += 'Minimum Cell Size           =     3.000  Minimum Extent Factor       =     1.500\n'
        text += 'Minimum Points              =       500  Outer Cut-Off               =    12.000\n'
        text += 'Sort Indices                =     False  Use Centering               =      True\n'
        text += '--------------------------------------------------------------------------------\n'


    def check_for_fragmented_charges (self, system_id = None):
        """ Charge Block Inspector: makes the MM charge of every residue an integer, spreading
            the difference evenly over its atoms. 2026-10-24: works on a copy and applies it at
            the end (a failure used to leave the charges half changed); refused with a QC region
            (its MM charges are already redistributed); the backup used when a QC region is
            defined is taken from the MM charges (AtomicCharges() raised before any QC energy). """
        try:
            system = self.psystem[self.active_id if system_id is None else system_id]
            if system.mmModel is None or system.mmState is None:
                return False, 'The system has no MM charges (no force field).'
            if system.qcModel is not None:
                return False, ('The system has a QC region. Remove it first (System > Remove > QC Atoms): '
                               'the inspection works on the MM charges of whole residues.')
            charges = list(system.mmState.charges)
            itotal  = sum(charges)
            vobj_tmp = self._build_vobject_from_pdynamo_system (system = system)
            n_residues, n_changed = 0, 0
            for chain in vobj_tmp.chains:
                for resi, residue in vobj_tmp.chains[chain].residues.items():
                    indices = list(residue.atoms.keys())
                    if not indices:
                        continue
                    n_residues += 1
                    res_charge = sum(charges[i] for i in indices)
                    difference = res_charge - float(round(res_charge))
                    if abs(difference) > 1e-6:
                        n_changed += 1
                    for i in indices:
                        charges[i] -= difference / len(indices)
            for i, q in enumerate(charges):
                system.mmState.charges[i] = q
            system.e_charges_backup = list(charges)
            ftotal = sum(charges)
            return True, ('Inspection of partial charges performed successfully.\n\n'
                          'Residues: {}  (changed: {})\nInitial sum of charges: {:.6f}\n'
                          'Final sum of charges: {:.6f}').format(n_residues, n_changed, itotal, ftotal)
        except Exception as error:
            import traceback
            traceback.print_exc()
            return False, 'Inspection of partial charges failed: {}'.format(error)
        
        
    def generate_new_empty_vismol_object (self, system_id = None, name = 'new_coordinates' ):
        """  
        This method creates a new vismol object (without coordinates). 
        It is called whenever a new object needs to be given a trajectory.
        
        system_id =  system's index 
        name      =  new vobject's name
        
        returns a vismol_object
        """
        #- - - - - - - - - - - - - - -  Creating a new easyhybrid/vismol object  - - - - - - - - - - - - - - -
        #-----------------------------------------------------------------------------------------------------------------------------
        vismol_object = self._add_vismol_object_to_easyhybrid_session(system = self.psystem[system_id], 
                                                                        name = name)        
         
        self._apply_fixed_representation_to_vobject(system_id = None, vismol_object = vismol_object)
        self._apply_QC_representation_to_vobject   (system_id = None, vismol_object = vismol_object)            
        #-----------------------------------------------------------------------------------------------------------------------------

        #- - - - - - - - - - - - - - -  Cleaning up the residual coordinates  - - - - - - - - - - - - - - -
        #-----------------------------------------------------------------------------------------------------------------------------
        vismol_object.frames  = np.empty([0, len(self.psystem[system_id].atoms), 3], 
                                          dtype=np.float32)
        #-----------------------------------------------------------------------------------------------------------------------------
        return vismol_object
