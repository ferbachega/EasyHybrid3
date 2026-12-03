import sys, os, io, csv, json, contextlib, datetime
sys.path.insert(0, "/home/fernando/programs/pDynamo3")
import pBabel, pMolecule
import numpy
from addOns.pyFENEB import FENEBAnalysis as FA

OUT = "/home/fernando/programs/EasyHybrid3_dev/docs/FENEB/paper/data"
RUNS = {
    "linb_sn2_local_30img": "/home/fernando/programs/EasyHybrid3_dev/examples/tutorials/08_linb_sn2/4-MolSys_AMBER_AM1_QC13_feneb",
    "linb_sn2_hpc_60img":   "/home/fernando/programs/EasyHybrid3_dev/examples/tutorials/08_linb_sn2/4-MolSys_AMBER_AM1_QC13_feneb_HPC",
    "pgmase_60img":         "/home/fernando/PROJECTS/phosphoglucomutase/10-PGMase_AMBER_AM1DPHOT_QC64_feneb",
}
KCAL = FA.KCAL
summary = []
for name, path in RUNS.items():
    d = os.path.join(OUT, name); os.makedirs(d, exist_ok=True)
    run = FA.LoadRun(path)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        FA.Report(run)
    open(os.path.join(d, "report.txt"), "w").write(buf.getvalue())
    stats = FA.ProfileStatistics(run, *FA.DefaultWindow(run))
    FA.WriteProfileCSV(os.path.join(d, "profile_kcal.csv"), stats)
    # per-iteration series
    it, S, All = run.ProfileMatrix()
    barrier = (All - All[:, :1]).max(axis=1) / KCAL
    with open(os.path.join(d, "iterations.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["iteration", "rmsForce", "averagedForce", "displacement", "noise", "bandLength", "barrier_kcal"])
        bmap = dict(zip(list(it), barrier))
        for k, r in enumerate(run.records):
            w.writerow([r["iteration"], run.rmsForce[k], run.averagedForce[k], run.displacement[k],
                        run.noise[k], run.bandLength[k], bmap.get(r["iteration"], "")])
    h = run.header
    mt = lambda p: datetime.datetime.fromtimestamp(os.path.getmtime(p)).strftime("%Y-%m-%d %H:%M")
    logp = os.path.join(path, "output.log")
    b, r = stats["barrier"], stats["reaction"]
    summary.append({
        "run": name, "folder": path, "images": h.get("numberOfImages"), "dimension": h.get("dimension"),
        "iterations": len(run), "optimizer": h.get("optimizer"), "tangent": h.get("tangent"),
        "bandScheme": h.get("bandScheme"), "forceMetric": h.get("forceMetric"), "projection": h.get("projection"),
        "seed": h.get("seed"), "temperature_K": h.get("temperature"), "k_kJ_mol_A2": h.get("forceConstants", [None])[0],
        "forceTolerance": h.get("forceTolerance"), "converged": h.get("converged") if h.get("converged") is not None else "not reached (max iterations)",
        "last_rmsForce": float(run.rmsForce[-1]), "last_noise": float(run.noise[-1]),
        "barrier_kcal": round(b["mean"] / FA.KCAL, 2), "barrier_SE": round(b["se"] / FA.KCAL, 2),
        "barrier_95": [round(b["low"] / FA.KCAL, 2), round(b["high"] / FA.KCAL, 2)],
        "barrier_image": int(stats["barrierImage"]),
        "endpoint_diff_kcal": round(r["mean"] / FA.KCAL, 2), "endpoint_SE_kcal": round(r["se"] / FA.KCAL, 2),
        "tau": round(float(stats["tau"]), 2), "effective_samples": round(float(stats["effectiveSamples"]), 1), "profile_iterations": f"{stats['iterations'][0]}-{stats['iterations'][-1]}",
        "log_start": (open(logp).readline().split(": ", 1)[-1].strip() if os.path.exists(logp) else ""),
        "last_write": mt(logp) if os.path.exists(logp) else "",
    })
json.dump(summary, open(os.path.join(OUT, "summary.json"), "w"), indent=1, default=str)
print(json.dumps(summary, indent=1, default=str)[:3000])
