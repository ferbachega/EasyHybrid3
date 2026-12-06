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


#from LogFile import LogFileWriter
# pDynamo
from util.debug import dprint
from pBabel                    import *                                     
from pCore                     import *                                     
from pMolecule                 import *                  
from pScientific               import *                                     
from pScientific.Arrays        import *                                     
from pScientific.Geometry3     import *                 
from pSimulation               import *
#*********************************************************************************
import multiprocessing
import copy

from pScientific.RandomNumbers import NormalDeviateGenerator                       , \
                                      RandomNumberGenerator
import json
from pprint import pprint
import os, time, sys

# --- imports entre modulos adicionados na refatoracao ---
from ehbackend.p_methods._common import backup_qc_files, backup_orca_files
from ehbackend.p_methods.baker_saddle import BakerSaddleOptimizeEH_SystemGeometry

class GeometryOptimization:
    """ Class doc """
    
    def __init__ (self):
        """ Class initialiser """
        pass
        self.trajectory = None
        self.logFile2   = None
        
    def run (self, parameters):
        """ Function doc """
        
        # - - - - - - - - - - - - - Checking trajectory - - - - - - - - - - - - - -
        '''If a trajectory is provided, it holds for all optimization functions'''
        if parameters['trajectory_name']:
            full_path_trajectory = os.path.join(parameters['folder'], parameters['trajectory_name'])
            self.trajectory = ExportTrajectory(full_path_trajectory, parameters['system'], log=None )
            
            self.logFile2 = TextLogFileWriter.WithOptions ( path = os.path.join(full_path_trajectory, 'output.log') )
            # [EN] BUG FIXED (reported by the user: the Process Manager's
            # "open log" only worked for Geometry Optimization jobs run
            # WITHOUT saving a trajectory -- see the else branch below,
            # which already just trusts parameters['logfile'] as-is).
            # simulations_mixin._configure_logfile() only ever GUESSES a
            # log path (always under PDYNAMO3_SCRATCH) before this class
            # even runs -- correct here, same pattern molecular_dynamics.
            # py/chain_of_states.py already use, so _target_process()'s
            # results dict (which reads parameters['logfile'] right after
            # this method returns) picks up the REAL path, not the
            # scratch-based guess.
            parameters['logfile'] = os.path.join(full_path_trajectory, 'output.log')
            parameters['system'].Summary(log = self.logFile2)
            self.logFile2.Header ( )
        else:
            pass
            self.logFile2 = TextLogFileWriter.WithOptions ( path = parameters['logfile'] )
            parameters['system'].Summary(log = self.logFile2)
            self.logFile2.Header ( )
            
            parameters['trajectory_name'] = None
            parameters['folder'] = None
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        
        
        if parameters['optimizer'] == 'ConjugatedGradient':
            self._run_conjugated_gradient(parameters)
        
        elif parameters['optimizer'] == 'SteepestDescent':
            self._run_steepest_descent(parameters)
        
        elif parameters['optimizer'] == 'LFBGS':
            self._run_LBFGS(parameters)
        
        elif parameters['optimizer'] == 'QuasiNewton':
            self._run_quasi_newton(parameters)
        
        elif parameters['optimizer'] == 'FIRE':
            self._run_FIRE(parameters)

        elif parameters['optimizer'] == 'BakerSaddle':
            self._run_baker_saddle(parameters)

        elif parameters['optimizer'] == 'ReactionPath':
            self._run_reaction_path(parameters)

        else:
            dprint('Geometry Optimization method not found!' )
        
        
        '''ORCA backup files'''
        backup_qc_files(system = parameters['system'], output_folder = parameters['folder'], output_name = parameters['trajectory_name'])
        
        
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        if parameters['trajectory_name']:
            self.logFile2.Footer ( )
            self.logFile2.Close()
            self.logFile2 = None
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    
    def _run_conjugated_gradient(self, parameters):
        """ Function doc """
        
        
        
        if parameters['trajectory_name'] == None:
            ConjugateGradientMinimize_SystemGeometry(parameters['system']                                ,                
                                                     logFrequency           = parameters['logFrequency'],
                                                     maximumIterations      = parameters['maximumIterations'],
                                                     rmsGradientTolerance   = parameters['rmsGradientTolerance'],
                                                     log                    = self.logFile2 )
        else:            
            
            ConjugateGradientMinimize_SystemGeometry(parameters['system']                                                ,                
                                                     logFrequency           = parameters['logFrequency']                ,
                                                     trajectories           = [(self.trajectory, parameters['save_frequency'])],
                                                     maximumIterations      = parameters['maximumIterations']                ,
                                                     rmsGradientTolerance   = parameters['rmsGradientTolerance']                  ,
                                                     log                    = self.logFile2                                   )

    def _run_steepest_descent(self, parameters):

        if parameters['trajectory_name'] == None:
            SteepestDescentMinimize_SystemGeometry(parameters['system']                               ,               
                                                logFrequency            = parameters['logFrequency'] ,
                                                maximumIterations       = parameters['maximumIterations'] ,
                                                rmsGradientTolerance    = parameters['rmsGradientTolerance'],
                                                log                    = self.logFile2   )
        else:
            SteepestDescentMinimize_SystemGeometry(parameters['system']                                               ,               
                                                logFrequency            = parameters['logFrequency']                 ,
                                                trajectories            = [(self.trajectory, parameters['save_frequency'])],
                                                maximumIterations       = parameters['maximumIterations']                 ,
                                                rmsGradientTolerance    = parameters['rmsGradientTolerance']                   ,
                                                log                     = self.logFile2                                   )

    def _run_LBFGS(self, parameters):
        
        if parameters['trajectory_name'] == None:
            LBFGSMinimize_SystemGeometry(parameters['system']                               ,                
                                         logFrequency         = parameters['logFrequency'] ,
                                         maximumIterations    = parameters['maximumIterations'] ,
                                         rmsGradientTolerance = parameters['rmsGradientTolerance'],
                                         log                  = self.logFile2)
        else:

            LBFGSMinimize_SystemGeometry(parameters['system']                                                ,                
                                         logFrequency         = parameters['logFrequency']                  ,
                                         trajectories         = [(self.trajectory, parameters['save_frequency'])] ,
                                         maximumIterations    = parameters['maximumIterations']                  ,
                                         rmsGradientTolerance = parameters['rmsGradientTolerance']                    ,
                                         log                  = self.logFile2                                   )  

    def _run_quasi_newton(self, parameters):
        '''
        Class method to apply the Quaisi-Newton minimizer
        '''        
        if parameters['trajectory_name'] == None:
            QuasiNewtonMinimize_SystemGeometry( parameters['system']                               ,               
                                                logFrequency         = parameters['logFrequency'] ,
                                                maximumIterations    = parameters['maximumIterations'] ,
                                                rmsGradientTolerance = parameters['rmsGradientTolerance'],
                                                log                  = self.logFile2   )
        else:
            QuasiNewtonMinimize_SystemGeometry( parameters['system']                                                ,
                                                logFrequency         = parameters['logFrequency']                  ,
                                                trajectories         = [(self.trajectory, parameters['save_frequency'])] ,
                                                maximumIterations    = parameters['maximumIterations']                  ,
                                                rmsGradientTolerance = parameters['rmsGradientTolerance']                    ,
                                                log                  = self.logFile2                                   )
    
    def _run_FIRE(self, parameters):
        '''
        '''
        if parameters['trajectory_name'] == None:
            FIREMinimize_SystemGeometry( parameters['system']                               ,          
                                         logFrequency         = parameters['logFrequency'] ,
                                         maximumIterations    = parameters['maximumIterations'] ,
                                         rmsGradientTolerance = parameters['rmsGradientTolerance'],
                                         log                  = self.logFile2   )
        else:

            FIREMinimize_SystemGeometry( parameters['system']                                                ,
                                         logFrequency         = parameters['logFrequency']                  ,
                                         trajectories         = [(self.trajectory, parameters['save_frequency'])] ,
                                         maximumIterations    = parameters['maximumIterations']                  ,
                                         rmsGradientTolerance = parameters['rmsGradientTolerance']                    ,
                                         log                  = self.logFile2                                   )

    def _run_baker_saddle(self, parameters):
        """ Baker eigenvector-following transition-state search (Baker,
            J. Comput. Chem. 7, 385-395, 1986) -- BakerSaddleOptimize_
            SystemGeometry() itself already fixes numberOfNegativeModes=1
            and defaults hessianUpdatingOption to "BOFILL" whenever
            findMinimum is not requested (see pSimulation/
            GeometryOptimization.py), so this window's job is only ever
            "search for a saddle point", never Baker's own alternative
            minimum-finding mode -- findMinimum is deliberately not a
            parameter this class exposes at all.
        """
        common = {
            "logFrequency"         : parameters['logFrequency'],
            "maximumIterations"    : parameters['maximumIterations'],
            "rmsGradientTolerance" : parameters['rmsGradientTolerance'],
            "followMode"           : parameters['followMode'],
            "analyticFrequency"    : parameters['analyticFrequency'],
            "hessianUpdatingOption": parameters['hessianUpdatingOption'],
            "log"                  : self.logFile2,
        }
        if parameters['trajectory_name'] is not None:
            common["trajectories"] = [(self.trajectory, parameters['save_frequency'])]
        # . baker_saddle.py fixes followMode > 0 and analyticFrequency > 0. The
        #   optimizer traps its own errors in the report instead of raising, so
        #   check the report here.
        report = BakerSaddleOptimizeEH_SystemGeometry(parameters['system'], **common)
        if report.get('Error') is not None:
            raise ValueError("Transition state search failed: {}".format(report['Error']))
        if not report.get('Converged', False):
            parameters['warning'] = (
                "The search did NOT converge: {} iterations, RMS gradient {:.4g} (tolerance {:g}).\n"
                "The final structure is not a transition state. Restart from it with more "
                "iterations or start from a better guess.".format(
                    report.get('Iterations', '?'), report.get('RMS Gradient', float('nan')),
                    parameters['rmsGradientTolerance']))
            if self.logFile2 is not None: self.logFile2.Paragraph(parameters['warning'])

    def _run_reaction_path(self, parameters):
        """ Intrinsic-reaction-coordinate-like path (pSimulation.
            SteepestDescentReactionPath.SteepestDescentPath_SystemGeometry)
            starting from a first-order saddle point -- e.g. the structure
            produced by a converged BakerSaddle search above. With
            fromSaddle=True (the default this window always uses), the
            backend computes the system's own Hessian at the starting
            structure, requires exactly one negative eigenvalue, and
            follows that eigenvector downhill in BOTH directions
            (reactant-side and product-side branches, one after the
            other) into the SAME trajectory -- see SteepestDescentPath
            FinderState/Continue() in pScientific.ObjectiveFunctionIterators
            for exactly how the branch switch happens.

            [EN] Unlike every other branch in this class,
            SteepestDescentPath_SystemGeometry takes a single
            trajectory=/saveFrequency= pair rather than the
            trajectories=[(traj, freq)] list every other optimizer here
            uses -- so this method cannot reuse the "common" dict pattern
            as-is for that one key.
        """
        common = {
            "fromSaddle"       : parameters['fromSaddle'],
            "functionStep"     : parameters['functionStep'],
            "pathStep"         : parameters['pathStep'],
            "useMassWeighting" : parameters['useMassWeighting'],
            "logFrequency"     : parameters['logFrequency'],
            "maximumIterations": parameters['maximumIterations'],
            "log"              : self.logFile2,
        }
        if parameters['trajectory_name'] is not None:
            common["trajectory"]    = self.trajectory
            common["saveFrequency"] = parameters['save_frequency']

        # [EN] BUG FIX (reported by the user: changing pathStep/
        # functionStep/maximumIterations/mass-weighting kept producing
        # "the same result" no matter what). SteepestDescentPathFinder
        # traps its own internal errors (e.g. "The starting point is not
        # a first-order saddle point" when the Hessian at the starting
        # structure doesn't have exactly one negative eigenvalue --
        # verified with a standalone 2D test harness against the exact
        # same pDynamo3 classes) into its returned report dict's "Error"
        # key WITHOUT ever raising a Python exception -- the loop simply
        # exits after doing almost nothing, before any of the
        # user-chosen parameters above ever get used. Silently ignoring
        # the return value (as this method used to) means the job
        # "succeeds" with an unchanged/near-unchanged structure every
        # time, regardless of what the user sets those parameters to.
        # Raising here instead routes the real reason through the
        # existing Geometry_Optimization error path (_run() -> Job
        # exception -> _simulation_target_process()'s except block ->
        # _MSG_ERROR), so it reaches the Process Manager like any other
        # failed job instead of masquerading as a no-op success.
        report = SteepestDescentPath_SystemGeometry(parameters['system'], **common)
        if report.get('Error') is not None:
            raise ValueError(
                "Reaction path failed: {} (the starting structure must be a "
                "converged first-order saddle point -- e.g. the direct output "
                "of a Search Transition State (Baker) run -- with a Hessian "
                "that has EXACTLY one negative eigenvalue).".format(report['Error'])
            )
