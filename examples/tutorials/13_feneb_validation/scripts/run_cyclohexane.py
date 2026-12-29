#!/usr/bin/env python3
"""FENEB, system 1: cyclohexane chair -> twist-boat (DYFF, vacuum, 300 K).

The script version of section 2 of the tutorial (the same settings as the
FENEB window). RCS: Cartesian x,y,z of the six ring carbons (18 dimensions),
tether k = 1000 kJ mol-1 A-2; FIRE optimizer with automatic step settings,
images re-spaced to equal arc length; 15 images from inputs/cyclohexane/
initial_band.ptGeo.

    PYTHONPATH=<EasyHybrid>/src/pdynamo3-eh python3 scripts/run_cyclohexane.py [--seed 1]
"""
import argparse

from _tutorial_common import KCAL, LoadCoordinates, LoadFrames, LoadSystem, OutputFolder, WriteHistory

from pCore          import TextLogFileWriter
from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize

RING = [0, 3, 6, 9, 12, 15]

parser = argparse.ArgumentParser()
parser.add_argument("--seed", type=int, default=1)
parser.add_argument("--iterations", type=int, default=300)
args = parser.parse_args()

out    = OutputFolder("cyclohexane_seed{}".format(args.seed))
system = LoadSystem("cyclohexane/cyclohexane_DYFF.pkl")
chair  = LoadCoordinates("cyclohexane/chair.pkl")
band   = LoadFrames("cyclohexane/initial_band.ptGeo", system)

tether = FENEBCoordinate.MultipleTether("RC1", RING, 1000.0, chair)
images = [ tether.ValueFromCoordinates(c) for c in band ]

log = TextLogFileWriter.WithOptions(path=str(out / "output.log"))
log.Header()
report = FENEB_Optimize(system, [tether], images, initialCoordinates=band,
                         maxIterations=args.iterations, equilibrationSteps=1000, productionSteps=10000,
                         timeStep=0.001, temperature=300.0, collisionFrequency=25.0,
                         optimizer="fire", bandScheme="redistribute", tangent="improved",
                         forceTolerance=1.5, convergenceWindow=10, displacementTolerance=0.002,
                         profileAveragingIterations=20, seed=args.seed,
                         restartFile=str(out / "feneb.restart"), trajectoryDirectory=str(out),
                         numberOfProcesses=len(images), log=log)
log.Footer(); log.Close()

ring = [ [ s.coordinates3.Dihedral(RING[i], RING[(i+1)%6], RING[(i+2)%6], RING[(i+3)%6]) for i in range(6) ]
         for s in report["imageSystems"] ]
WriteHistory(out / "history.json", report, extra={ "ringTorsions": ring, "system": "cyclohexane", "seed": args.seed })
A = report["profile"]["A"]
print("converged {} ({}), {} iterations; barrier {:.1f} kJ/mol; twist-boat {:.1f} kJ/mol; output {}".format(
      report["converged"], report.get("convergedBy"), len(report["history"]), max(A), A[-1], out))
