#!/usr/bin/env python3
"""Relaxed potential-energy map E(phi, psi) of alanine dipeptide, for the
background of the path figures (a potential energy map, not a free energy
surface). Every grid point is a minimization with harmonic restraints on phi
and psi, started from the nearest finished point.

    PYTHONPATH=<EasyHybrid>/src/pdynamo3-eh python3 scripts/scan_phi_psi.py amber|opls [step]
Writes results/phi_psi_scan_<ff>.npz (phi, psi, E in kJ/mol relative to the minimum).
"""
import sys

import numpy

from _tutorial_common import TUTORIAL, LoadCoordinates, LoadSystem

from pCore       import Clone
from pMolecule   import RestraintDihedral, RestraintEnergyModel, RestraintModel
from pSimulation import ConjugateGradientMinimize_SystemGeometry

PHI, PSI = (4, 6, 8, 14), (6, 8, 14, 16)
ff   = sys.argv[1]
step = float(sys.argv[2]) if len(sys.argv) > 2 else 15.0
if ff == "amber":
    system, start = LoadSystem("alanine_dipeptide_amber/ALAD_AMBER_vacuum.pkl"), LoadCoordinates("alanine_dipeptide_amber/C7eq_start.pkl")
else:
    system, start = LoadSystem("alanine_dipeptide_opls/ALAD_OPLS_vacuum.pkl"), LoadCoordinates("alanine_dipeptide_opls/C7eq.pkl")

grid = numpy.arange(-180.0, 180.0, step)
E    = numpy.full((len(grid), len(grid)), numpy.nan)
done = {}
rm = RestraintModel(); system.DefineRestraintModel(rm)
for i, phi in enumerate(grid):
    for j, psi in enumerate(grid):
        neighbours = [ done[k] for k in ((i, j - 1), (i - 1, j)) if k in done ]
        system.coordinates3 = Clone(neighbours[0] if neighbours else start)
        rm["phi"] = RestraintDihedral.WithOptions(point1=PHI[0], point2=PHI[1], point3=PHI[2], point4=PHI[3],
                                                  energyModel=RestraintEnergyModel.Harmonic(phi, 1.0, period=360.0))
        rm["psi"] = RestraintDihedral.WithOptions(point1=PSI[0], point2=PSI[1], point3=PSI[2], point4=PSI[3],
                                                  energyModel=RestraintEnergyModel.Harmonic(psi, 1.0, period=360.0))
        ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=500, logFrequency=0,
                                                  rmsGradientTolerance=0.1, log=None)
        done[(i, j)] = Clone(system.coordinates3)
        rm["phi"].energyModel.highForceConstant = rm["phi"].energyModel.lowForceConstant = 0.0
        rm["psi"].energyModel.highForceConstant = rm["psi"].energyModel.lowForceConstant = 0.0
        E[i, j] = system.Energy(log=None)
E -= numpy.nanmin(E)
numpy.savez(str(TUTORIAL / "results" / "phi_psi_scan_{}.npz".format(ff)), phi=grid, psi=grid, E=E)
print(ff, "done; min at", numpy.unravel_index(numpy.nanargmin(E), E.shape))
