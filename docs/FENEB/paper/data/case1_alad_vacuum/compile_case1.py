"""Compile case 1 (ALAD in vacuo, AMBER): EasyHybrid default settings versus the
settings closest to the original formulation (Semelak et al. 2023).

Sources (read only):
  * paper-closest:   examples/scratch/feneb_alad_vacuum_paper_exe_aligned_s{1,2}/
                     (04_feneb_paper_protocol.py --projection per_atom --step-rule code
                      --tangent central --align-images; endpoints optimized)
  * EasyHybrid default: examples/scratch/feneb_alad_vacuum_easyhybrid_default_s{1,2}/
                     (05_easyhybrid_default_protocol.py; FIRE, improved tangent, full
                      projection, component RMS, aligned, no endpoint optimization)

Common definitions (identical to the rest of the FENEB data):
  * barrier: mean over the last 20 profiles of each profile's maximum, +- SE
    (FENEBAnalysis.ProfileStatistics, 1000 bootstrap repeats);
  * last-iteration barrier: maximum of the profile of the final iteration;
  * force plateau: mean of the component-RMS perpendicular force (max over
    images) over the last 10 iterations, kcal mol-1 A-1. The formula is the same
    for both protocols, but the perpendicular force is NOT the same quantity:
    the paper protocol projects per atom (authors' program), the EasyHybrid
    default projects over the whole RCS. Compare plateaus only with this caveat.
  * wall time: from the Start/Stop lines of output.log. The paper protocol also
    optimizes both endpoints and uses iterative spacing, so its time is larger.
Units: kcal/mol unless stated; forces in kcal/(mol A).
"""
import csv
import os
import pickle
import re
import sys
from datetime import datetime

import numpy

HERE = os.path.dirname(os.path.abspath(__file__))
SCRATCH = "/home/fernando/programs/EasyHybrid3_dev/examples/scratch"
KCAL = 4.184

sys.path.insert(0, "/home/fernando/programs/pDynamo3")
import pBabel, pMolecule  # noqa: F401,E402  (import order required by pyFENEB)
from addOns.pyFENEB import FENEBAnalysis as FA  # noqa: E402

RUNS = [
    ("paper_closest", "s1", "feneb_alad_vacuum_paper_exe_aligned_s1", "paper"),
    ("paper_closest", "s2", "feneb_alad_vacuum_paper_exe_aligned_s2", "paper"),
    ("easyhybrid_default", "s1", "feneb_alad_vacuum_easyhybrid_default_s1", "default"),
    ("easyhybrid_default", "s2", "feneb_alad_vacuum_easyhybrid_default_s2", "default"),
]


def wall_time(folder):
    text = open(os.path.join(folder, "output.log"), errors="replace").read()
    start = re.search(r"Start Time: (.+)", text)
    stop = re.search(r"Stop Time: (.+)", text)
    if not (start and stop):
        return float("nan")
    fmt = "%a %b %d %H:%M:%S %Y"
    t0 = datetime.strptime(start.group(1).strip(), fmt)
    t1 = datetime.strptime(stop.group(1).strip(), fmt)
    return (t1 - t0).total_seconds() / 60.0


def paper_series(folder):
    d = pickle.load(open(os.path.join(folder, "summary.pkl"), "rb"))
    last = numpy.array(d["profileLast"])                        # kcal, last iteration
    plateau = numpy.array(d["metrics"]["component_rms"])        # kcal/(mol A), per iteration
    return last, plateau, None, None


def default_series(folder):
    records = [json_line for json_line in map(_json, open(os.path.join(folder, "feneb_history.jsonl")))]
    header = records[0]
    its = [r for r in records if r.get("type") != "header"]
    last = numpy.array(its[-1]["freeEnergies"]) / KCAL          # kJ -> kcal
    plateau = numpy.array([r["rmsForce"] for r in its]) / KCAL  # kJ/(mol A) -> kcal/(mol A)
    converged = its[-1].get("convergedBy") is not None
    return last, plateau, len(its), (converged, header.get("forceTolerance"))


def _json(line):
    import json
    return json.loads(line)


rows, profiles = [], {}
for protocol, seed, name, kind in RUNS:
    folder = os.path.join(SCRATCH, name)
    run = FA.LoadRun(folder)
    first, lastIt = FA.DefaultWindow(run)
    stats = FA.ProfileStatistics(run, first, lastIt)
    barrier, se = stats["barrier"]["mean"] / KCAL, stats["barrier"]["se"] / KCAL
    if kind == "paper":
        last, plateau, iterations, conv = paper_series(folder)
        niter = len(plateau)
        converged = "not applicable (fixed 100 iterations)"
    else:
        last, plateau, iterations, conv = default_series(folder)
        niter = iterations
        converged = "yes" if conv[0] else "no"
    rows.append(dict(
        protocol=protocol, seed=seed, folder=name, iterations=niter, converged=converged,
        barrier_mean_last20_kcal=round(barrier, 2), barrier_se_kcal=round(se, 2),
        barrier_last_iteration_kcal=round(float(numpy.max(last)), 2),
        plateau_componentRMS_own_projection_last10_kcal_molA=round(float(numpy.mean(plateau[-10:])), 2),
        plateau_componentRMS_own_projection_sd_kcal_molA=round(float(numpy.std(plateau[-10:])), 2),
        wall_time_min=round(wall_time(folder), 1)))

out_csv = os.path.join(HERE, "summary_case1.csv")
with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

for r in rows:
    print(r)
print("written", out_csv)
