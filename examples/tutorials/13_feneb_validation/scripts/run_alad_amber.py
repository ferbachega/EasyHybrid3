#!/usr/bin/env python3
"""FENEB, system 2: alanine dipeptide C7eq -> C7ax in vacuo with the inputs
and the protocol of Semelak et al., JCTC 2023 (case 1), as in the authors'
FENEB tutorial (github.com/MALBECC/feneb).

  * RCS: x,y,z of the five Ramachandran atoms C, N, CA, C, N (0-based 4 6 8 14 16).
  * Bias: the paper's 1/2 kref dx^2 -> pDynamo k = kref/2; kref = 100 kcal/(mol A^2)
    for the extremes, 500 for the band.
  * MD: Langevin 5 ps-1, 300 K, 1 fs; 5 ps discarded + 5 ps sampled per iteration
    (extremes: 5 + 200 ps).
  * Extremes free-energy minimized first; band of 15 images linear in the RCS,
    the other atoms copied from the reactant; 100 iterations of the paper's
    steepest-descent ("paper") optimizer.

--variant executable: per-atom tangent/projection/springs and the smartstep
                      thresholds of the authors' Fortran, central tangent.
--variant text:       the same quantities in the full RCS space with the
                      thresholds written in the paper, central tangent.
--align / --no-align: superimpose every image on the reactant image after
                      every band update (default: align).

    PYTHONPATH=<EasyHybrid>/src/pdynamo3-eh python3 scripts/run_alad_amber.py --variant executable --seed 1
"""
import argparse
import multiprocessing

import numpy

from _tutorial_common import KCAL, LoadCoordinates, LoadSystem, OutputFolder, WriteHistory

from pCore          import Clone, TextLogFileWriter
from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize, FENEB_OptimizeEndpoint, MalbeccStepRule, PaperStepRule

RCS = [4, 6, 8, 14, 16]
PHI, PSI = (4, 6, 8, 14), (6, 8, 14, 16)

parser = argparse.ArgumentParser()
parser.add_argument("--variant", choices=("executable", "text"), default="executable")
parser.add_argument("--align", dest="align", action="store_true", default=True)
parser.add_argument("--no-align", dest="align", action="store_false")
parser.add_argument("--seed", type=int, default=1)
parser.add_argument("--iterations", type=int, default=100)
parser.add_argument("--images", type=int, default=15)
parser.add_argument("--endpoint-ps", type=float, default=200.0)
args = parser.parse_args()

name    = "alad_amber_{}{}_seed{}".format(args.variant, "_aligned" if args.align else "", args.seed)
out     = OutputFolder(name)
rule    = MalbeccStepRule if args.variant == "executable" else PaperStepRule
MD      = dict(equilibrationSteps=5000, timeStep=0.001, temperature=300.0, collisionFrequency=5.0)

def Tether(kref, reference):
    return FENEBCoordinate.MultipleTether("RCS", RCS, 0.5 * kref * KCAL, reference)

def Endpoint(job):
    label, start, index = job
    system = LoadSystem("alanine_dipeptide_amber/ALAD_AMBER_vacuum.pkl")
    system.coordinates3 = Clone(start)
    tether = Tether(100.0, start)
    log = TextLogFileWriter.WithOptions(path=str(out / "endpoint_{}.log".format(label)))
    log.Header()
    result = FENEB_OptimizeEndpoint(system, [tether], tether.ValueFromCoordinates(start), startCoordinates=start,
                                     maxIterations=60, productionSteps=int(1000 * args.endpoint_ps),
                                     forceTolerance=2.5 * KCAL, forceMetric="atom_max", stepRule=rule,
                                     seed=args.seed, endpointIndex=index, log=log, **MD)
    log.Footer(); log.Close()
    return label, result

if __name__ == "__main__":
    starts = [ ("C7eq", LoadCoordinates("alanine_dipeptide_amber/C7eq_start.pkl"), 0),
               ("C7ax", LoadCoordinates("alanine_dipeptide_amber/C7ax_start.pkl"), 1) ]
    with multiprocessing.Pool(2) as pool:
        ends = dict(pool.map(Endpoint, starts))

    # . Initial band (the authors' bandbuilder): RCS linear, other atoms from the reactant.
    zR, zP = numpy.array(ends["C7eq"]["reference"]), numpy.array(ends["C7ax"]["reference"])
    images, structures = [], []
    for i in range(args.images):
        z = zR + (i / (args.images - 1.0)) * (zP - zR)
        c3 = Clone(ends["C7eq"]["coordinates3"])
        for j, atom in enumerate(RCS):
            for k in range(3):
                c3[atom, k] = float(z[3 * j + k])
        images.append(z.tolist()); structures.append(c3)

    system = LoadSystem("alanine_dipeptide_amber/ALAD_AMBER_vacuum.pkl")
    system.coordinates3 = Clone(ends["C7eq"]["coordinates3"])
    tether = Tether(500.0, system.coordinates3)
    perAtom = args.variant == "executable"
    log = TextLogFileWriter.WithOptions(path=str(out / "output.log"))
    log.Header()
    report = FENEB_Optimize(system, [tether], images, initialCoordinates=structures,
                             maxIterations=args.iterations, productionSteps=5000, optimizer="paper",
                             tangent="central", projection="per_atom" if perAtom else "full", stepRule=rule,
                             forceMetric="atom_max", alignImages=args.align, forceTolerance=-1.0,
                             convergenceWindow=1, profileAveragingIterations=20, seed=args.seed,
                             spacingTolerance=0.001 if perAtom else 0.0001,
                             spacingIterations=50000 if perAtom else 1000,
                             restartFile=str(out / "feneb.restart"), trajectoryDirectory=str(out),
                             numberOfProcesses=args.images, log=log, **MD)
    log.Footer(); log.Close()

    dihedrals = [ (s.coordinates3.Dihedral(*PHI), s.coordinates3.Dihedral(*PSI)) for s in report["imageSystems"] ]
    endpoints = { k: { "converged": v["converged"], "history": v["history"],
                       "phiPsi": (v["coordinates3"].Dihedral(*PHI), v["coordinates3"].Dihedral(*PSI)) }
                  for k, v in ends.items() }
    WriteHistory(out / "history.json", report, extra={ "phiPsi": dihedrals, "endpoints": endpoints,
                 "system": "alad_amber", "variant": args.variant, "align": args.align, "seed": args.seed })
    last = numpy.array(report["history"][-1]["freeEnergies"]) / KCAL
    mean = numpy.array(report["profile"]["A"]) / KCAL
    print("{}: barrier {:.2f} kcal/mol (last iteration), {:.2f} (mean of last 20); output {}".format(
          name, last.max(), mean.max(), out))
