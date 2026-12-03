#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Case 1 (ALAD in vacuo): independent cross-check of 01_feneb_run.py's
barrier via 2D Adaptive Umbrella Sampling.

The paper's own cross-check for cases 1-2 is a brute-force 2D umbrella
integration (5184 windows, every 5 degrees in both phi and psi) -- a
faithful but very expensive literal reproduction. Here, the same role is
played by EasyHybrid's own 2D Adaptive Umbrella Sampling (built this
project): start from a sparse grid at the two FENEB extremes and let it
insert windows only where neighbour overlap is actually insufficient,
giving an independent 2D free energy surface for the same (phi, psi) plane
at a fraction of the cost -- this is both a cheaper stand-in for the
paper's own US comparison and a real-world exercise of that tool.

IMPORTANT: steps_eq is intentionally NOT 0 here -- see
project memory/feedback on the adaptive algorithm's own validation: a
window with equilibrationSteps=0 never properly relaxes to a new
target/force constant, which shows up as the force constant being raised
forever without the deviation actually improving.

After this finishes, read the free energy barrier along the same (phi,
psi) path FENEB converged to (e.g. via the Umbrella Sampling Browser's PMF
tools, pointed at this folder) and compare against 01_feneb_run.py's own
result and the paper's 7.9-8.6 kcal/mol.

Run from this folder:
    PDYNAMO3_HOME=~/programs/pDynamo3 python3 02_adaptive_us_2d_crosscheck.py
"""
import os
import shutil
import sys

_HERE      = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(_HERE))))
_PDYNAMO   = os.environ.get('PDYNAMO3_HOME', os.path.expanduser('~/programs/pDynamo3'))
for _p in (os.path.join(_REPO_ROOT, 'src'), _PDYNAMO):
    if _p not in sys.path:
        sys.path.insert(0, _p)
os.environ.setdefault('PDYNAMO3_PARAMETERS', os.path.join(_PDYNAMO, 'parameters'))
os.environ.setdefault('PDYNAMO3_SCRATCH', os.path.join(_PDYNAMO, 'scratch'))

from pBabel      import ImportSystem
from pCore       import Clone, Pickle
from pMolecule   import RestraintModel
from pSimulation import ConjugateGradientMinimize_SystemGeometry

from pdynamo.p_methods.adaptive_umbrella_sampling import AdaptiveUmbrellaSampling, _build_restraint

system = ImportSystem(os.path.join(_REPO_ROOT, 'examples', 'pkl', 'bALA_eq_OPLS.pkl'))

phiAtoms = [4, 6, 8, 14]
psiAtoms = [6, 8, 14, 16]
RC1 = {'ATOMS': phiAtoms, 'ATOM_NAMES': ['C4', 'N6', 'CA8', 'C14'], 'rc_type': 'dihedral'}
RC2 = {'ATOMS': psiAtoms, 'ATOM_NAMES': ['N6', 'CA8', 'C14', 'N16'], 'rc_type': 'dihedral'}

folder       = os.path.join(_HERE, '..', '..', '..', 'scratch')
sourceFolder = os.path.join(folder, '_feneb_validation_case1_us_frames')
shutil.rmtree(sourceFolder, ignore_errors=True)
os.makedirs(sourceFolder)

# . Same two basins 00_locate_extremes_scan.py measured for this system's
# . own OPLS surface (C7eq, C7ax), as the sparse 2x2 grid's corners.
phiStarts = [-90.0, 90.0]
psiStarts = [70.0, -70.0]
startingCoordinates3 = Clone(system.coordinates3)
for i, phi0 in enumerate(phiStarts):
    for j, psi0 in enumerate(psiStarts):
        system.coordinates3 = Clone(startingCoordinates3)
        restraints = RestraintModel()
        system.DefineRestraintModel(restraints)
        restraints['RC1'] = _build_restraint(RC1, phi0, 1000.0)
        restraints['RC2'] = _build_restraint(RC2, psi0, 1000.0)
        ConjugateGradientMinimize_SystemGeometry(system, logFrequency=0, maximumIterations=300, rmsGradientTolerance=0.2)
        system.DefineRestraintModel(None)
        Pickle(os.path.join(sourceFolder, 'frame{:d}_{:d}.pkl'.format(i, j)), system.coordinates3)
system.coordinates3 = startingCoordinates3

RC1['force_constant'] = 0.2   # . kJ/mol/deg^2 -- tighter than the 1D/2D example scripts'
RC2['force_constant'] = 0.2   # . deliberately-weak 0.1, since this run should converge cleanly

parameters = {
    'system': system, 'folder': folder, 'traj_folder_name': 'feneb_validation_case1_us2d',
    'input_type': 1, 'source_folder': sourceFolder, 'NmaxThreads': 4, 'OPT_parm': None,
    'RC1': RC1, 'RC2': RC2,
    'MD_parm': {
        'simulation_type': 'Umbrella_Sampling', 'integrator': 'Langevin', 'logFrequency': 50,
        'seed': 44561, 'normal_deviate_generator': None,
        'steps_eq': 2000, 'steps_dc': 10000, 'timeStep': 0.001,   # . 10 ps production, matches the FENEB run
        'trajectory_frequency': 100, 'trajectory_frequency_dc_ptRes': 1,
        'trajectory_frequency_dc_ptGeo': 100, 'temperatureScaleFrequency': 10,
        'temperatureStart': 300.0, 'temperature': 300.0, 'temperatureControl': True,
        'temperatureCoupling': 0.1, 'collisionFrequency': 25.0,
        'pressure': None, 'pressureControl': False, 'pressureCoupling': None,
    },
    'adaptive': {
        'overlap_tolerance': 0.03, 'd_tolerance': 0.5, 'alpha': 0.5, 'k_max_factor': 1.5,
        'max_iterations': 6, 'max_new_windows': 40, 'insertion_mode': 'point',
    },
}

simObj = AdaptiveUmbrellaSampling()
simObj.run(parameters)

runFolder = os.path.join(parameters['folder'], parameters['traj_folder_name'])
print('\nDone --', runFolder)
print('Compare its WHAM PMF barrier (wham/ subfolder, or the Umbrella Sampling Browser)')
print('against 01_feneb_run.py\'s own barrier and the paper\'s 7.9-8.6 kcal/mol.')
