"""Compile what can be verified from the FENEB validation tutorials 2 (SN2) and 3 (Diels-Alder).
Sources: output.log (force history) and feneb.restart (final band). Per-iteration profiles were not stored
in these runs (they predate feneb_history.jsonl), so the barriers quoted in their READMEs cannot be recomputed here."""
import csv, os, re, sys, pickle
import numpy
sys.path.insert(0, "/home/fernando/programs/pDynamo3")
import pBabel, pMolecule  # noqa: F401  (pDynamo import order)
ROOT = "/home/fernando/programs/EasyHybrid3_dev/examples/validation/feneb_tutorials"
OUT = os.path.dirname(os.path.abspath(__file__))
RUNS = {
    "tutorial_02_sn2": dict(label="SN2, PM6 gas phase", rc="multiple distance (1D)", k="200 kJ/mol/A^2",
                            scan_ref=37.0, readme_fenneb=20.8, readme_band=37.0),
    "tutorial_03_diels_alder": dict(label="Diels-Alder, PM6 (2D)", rc="two distances (2D)", k="200 kJ/mol/A^2",
                                    scan_ref=96.0, readme_fenneb=40.3, readme_band=104.0),
}
# Comentários (em português): os runs não convergiram (critério 0.010 nunca atingido);
# a força do SN2 fica parada nas iterações 0-3 e a força do Diels-Alder cresce;
# a banda final do Diels-Alder é uma reta, possivelmente a interpolação inicial.
# As barreiras dos READMEs não são recalculadas aqui (sem histórico por iteração).
summary = []
for name, meta in RUNS.items():
    d = os.path.join(ROOT, name, "feneb_run")
    text = open(os.path.join(d, "output.log")).read()
    its = [(int(i), float(f)) for i, f in re.findall(r"FENEB iteration (\d+): max RMS perpendicular force = ([0-9.]+)", text)]
    tol = float(re.search(r"force tolerance ([0-9.]+?)\.?(?:\s|$)", text).group(1))
    with open(os.path.join(OUT, name + "_force_history.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["iteration", "max_rms_perp_force"]); w.writerows(its)
    with open(os.path.join(d, "feneb.restart"), "rb") as f:
        restart = pickle.load(f)
    band = numpy.array(restart["images"])
    with open(os.path.join(OUT, name + "_final_band.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["image"] + ["RC%d" % (k + 1) for k in range(band.shape[1])])
        for i, row in enumerate(band): w.writerow([i] + ["%.5f" % v for v in row])
    summary.append(dict(run=name, label=meta["label"], rc=meta["rc"], force_constant=meta["k"],
                        iterations=len(its), force_tolerance_setting=tol,
                        first_force=its[0][1], last_force=its[-1][1], min_force=min(v for _, v in its),
                        max_force=max(v for _, v in its), converged=("did not converge" not in text),
                        final_band_RC_min=float(band.min()), final_band_RC_max=float(band.max()),
                        scan_barrier_kJ=meta["scan_ref"], readme_fenneb_barrier_kJ=meta["readme_fenneb"],
                        readme_initial_band_barrier_kJ=meta["readme_band"]))
with open(os.path.join(OUT, "summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0].keys())); w.writeheader(); w.writerows(summary)
for s in summary: print(s)
