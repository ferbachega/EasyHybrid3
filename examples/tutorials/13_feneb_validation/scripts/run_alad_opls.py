#!/usr/bin/env python3
"""FENEB, system 3: alanine dipeptide C7eq -> C7ax in vacuo (OPLS) with a
collective-variable RCS: the Ramachandran dihedrals (phi, psi) themselves.

  * RC1 = phi (4 6 8 14), RC2 = psi (6 8 14 16), k = 1.0 kJ mol-1 deg-2 each.
  * Initial band: 25 images from pDynamo's growing-string interpolation between
    the two OPLS minima (the FENEB window's "Reactant / Product" default).
  * MD: Langevin 25 ps-1, 300 K, 1 fs; 2 ps equilibration + 10 ps sampled per
    iteration.
  * FIRE optimizer (automatic step), images re-spaced to equal arc length,
    improved tangent; converged when the NEB force averaged over 10 iterations
    is below 0.05 kJ mol-1 deg-1, or no image moved more than 0.5 deg in 10.

    PYTHONPATH=<EasyHybrid>/src/pdynamo3-eh python3 scripts/run_alad_opls.py [--seed 1]
"""
import argparse

import numpy

from _tutorial_common import KCAL, LoadCoordinates, LoadFrames, LoadSystem, OutputFolder, WriteHistory

from pCore          import Clone, TextLogFileWriter
from pSimulation    import GrowingStringInitialPath
from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize

PHI, PSI = (4, 6, 8, 14), (6, 8, 14, 16)

parser = argparse.ArgumentParser()
parser.add_argument("--seed", type=int, default=1)
parser.add_argument("--iterations", type=int, default=150)
parser.add_argument("--images", type=int, default=25)
args = parser.parse_args()

out    = OutputFolder("alad_opls_dihedrals_seed{}".format(args.seed))
system = LoadSystem("alanine_dipeptide_opls/ALAD_OPLS_vacuum.pkl")
c7eq   = LoadCoordinates("alanine_dipeptide_opls/C7eq.pkl")
c7ax   = LoadCoordinates("alanine_dipeptide_opls/C7ax.pkl")

bandPath = out / "initial_band.ptGeo"
system.coordinates3 = Clone(c7eq)
GrowingStringInitialPath(system, args.images, c7eq, c7ax, str(bandPath), log=None)
from pBabel import ImportTrajectory
trajectory = ImportTrajectory(str(bandPath), system, log=None)
band = []
for i in range(len(trajectory)):
    frame = trajectory.ReadFrame(frame=i)
    band.append(Clone(frame[0] if isinstance(frame, tuple) else frame))

phi = FENEBCoordinate.Dihedral("phi", *PHI, 1.0)
psi = FENEBCoordinate.Dihedral("psi", *PSI, 1.0)
images = [ [ c.Dihedral(*PHI), c.Dihedral(*PSI) ] for c in band ]

system.coordinates3 = Clone(c7eq)
log = TextLogFileWriter.WithOptions(path=str(out / "output.log"))
log.Header()
report = FENEB_Optimize(system, [phi, psi], images, initialCoordinates=band,
                         maxIterations=args.iterations, equilibrationSteps=2000, productionSteps=10000,
                         timeStep=0.001, temperature=300.0, collisionFrequency=25.0,
                         optimizer="fire", bandScheme="redistribute", tangent="improved",
                         forceTolerance=0.05, convergenceWindow=10, displacementTolerance=0.5,
                         profileAveragingIterations=20, seed=args.seed,
                         restartFile=str(out / "feneb.restart"), trajectoryDirectory=str(out),
                         numberOfProcesses=len(images), log=log)
log.Footer(); log.Close()

WriteHistory(out / "history.json", report, extra={ "initialImages": images, "finalImages": report["band"].images,
             "system": "alad_opls", "seed": args.seed })
A = numpy.array(report["profile"]["A"]) / KCAL
print("converged {} ({}), {} iterations; barrier {:.2f} kcal/mol; C7ax {:.2f} kcal/mol; output {}".format(
      report["converged"], report.get("convergedBy"), len(report["history"]), A.max(), A[-1], out))
