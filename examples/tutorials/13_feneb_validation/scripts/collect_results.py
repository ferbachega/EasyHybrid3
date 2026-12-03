#!/usr/bin/env python3
"""Copies the per-iteration histories of the tutorial runs into results/
(without the per-image force vectors and means, to keep them small), reads
the harmonic reference of the cyclohexane case, and prints the summary tables
of the tutorial.

    python3 scripts/collect_results.py [runs folder] [cyclohexane reference.log]

runs folder: where the run_*.py scripts wrote (default
<EasyHybrid>/examples/scratch/feneb_validation_tutorial); reference.log: the
output of src/pdynamo3-eh/examples/addOns/pyFENEB/FENEBCyclohexaneHarmonic.py.
"""
import json
import re
import sys
from pathlib import Path

import numpy

TUTORIAL = Path(__file__).resolve().parents[1]
RESULTS  = TUTORIAL / "results"
RUNS     = Path(sys.argv[1]) if len(sys.argv) > 1 else TUTORIAL.parents[1] / "scratch" / "feneb_validation_tutorial"
REFLOG   = Path(sys.argv[2]) if len(sys.argv) > 2 else None
KCAL     = 4.184
RESULTS.mkdir(exist_ok=True)

NAMES = { "cyclohexane": "cyclohexane_seed1",
          "alad_amber_executable_aligned_s1": "alad_amber_executable_aligned_seed1",
          "alad_amber_executable_aligned_s2": "alad_amber_executable_aligned_seed2",
          "alad_amber_executable_s1": "alad_amber_executable_seed1",
          "alad_amber_text_aligned_s1": "alad_amber_text_aligned_seed1",
          "alad_opls_s1": "alad_opls_dihedrals_seed1" }

for short, folder in NAMES.items():
    source = RUNS / folder / "history.json"
    if not source.exists():
        print("missing:", source); continue
    data = json.load(open(source))
    for h in data["history"]:
        h.pop("imageForces", None); h.pop("means", None)
    json.dump(data, open(RESULTS / (short + ".json"), "w"))

if REFLOG is not None:
    text = REFLOG.read_text()
    neb = [ float(v) for v in re.search(r"NEB energies \(kJ/mol, rel\. chair\): ([-\d. ]+)", text).group(1).split() ]
    rows = { m.group(1): (float(m.group(2)), float(m.group(3)), float(m.group(4)))
             for m in re.finditer(r"SUMMARY (\S+)\s+dE =\s*([-\d.]+)\s+A_tether =\s*([-\d.]+)\s+A_basin =\s*([-\d.]+)", text) }
    json.dump({ "nebEnergies": neb,
                "potential": { "TS": rows["TS"][0], "twistboat": rows["twist-boat"][0] },
                "harmonic":  { "TS": rows["TS"][1], "twistboat": rows["twist-boat"][1] },
                "basin":     { "TS": rows["TS"][2], "twistboat": rows["twist-boat"][2] } },
              open(RESULTS / "cyclohexane_reference.json", "w"), indent=1)

def show(short, unit, scale):
    path = RESULTS / (short + ".json")
    if not path.exists(): return
    d = json.load(open(path)); h = d["history"]
    A, sd = numpy.array(d["profile"]["A"]) / scale, numpy.array(d["profile"]["AStd"]) / scale
    last = numpy.array(h[-1]["freeEnergies"]) / scale
    forces = numpy.array([ x["rmsForce"] for x in h ]) / scale
    i = int(numpy.argmax(A))
    print("{:36s} iterations {:4d}  converged {!s:5s}  barrier last {:6.2f}  mean {:6.2f} +- {:4.2f} (image {:2d})  end {:6.2f} +- {:4.2f} {}"
          "  force last10 {:.2f} +- {:.2f}  band {:.2f}".format(short, len(h), d["converged"], last.max(), A[i], sd[i], i,
          A[-1], sd[-1], unit, forces[-10:].mean(), forces[-10:].std(), h[-1]["bandLength"]))

for short in NAMES:
    show(short, "kJ/mol" if short == "cyclohexane" else "kcal/mol", 1.0 if short == "cyclohexane" else KCAL)
