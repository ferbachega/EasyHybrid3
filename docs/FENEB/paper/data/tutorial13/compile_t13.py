import json, csv, os, numpy
R = "/home/fernando/programs/EasyHybrid3_dev/examples/tutorials/13_feneb_validation/results"
OUT = "/home/fernando/programs/EasyHybrid3_dev/docs/FENEB/paper/data/tutorial13"
KCAL = 4.184
RUNS = [  # file, system, variant, unit scale of the stored values (kJ -> kcal), tolerance as set in the script
    ("cyclohexane.json", "Cyclohexane (DYFF)", "FIRE, Cartesian 6 C (18 D)", "forceTolerance 1.5 kJ/mol/A (0.36 kcal)"),
    ("alad_amber_executable_s1.json", "Alanine dipeptide (AMBER)", "per atom, not aligned, seed 1", "band: run all (forceTolerance -1)"),
    ("alad_amber_executable_aligned_s1.json", "Alanine dipeptide (AMBER)", "per atom, aligned, seed 1", "band: run all (forceTolerance -1)"),
    ("alad_amber_executable_aligned_s2.json", "Alanine dipeptide (AMBER)", "per atom, aligned, seed 2", "band: run all (forceTolerance -1)"),
    ("alad_amber_text_aligned_s1.json", "Alanine dipeptide (AMBER)", "full space (paper equations), aligned, seed 1", "band: run all (forceTolerance -1)"),
    ("alad_opls_s1.json", "Alanine dipeptide (OPLS, phi/psi)", "FIRE, dihedral RCS, seed 1", "forceTolerance 0.05 (kJ/mol/deg)"),
]
summary = []
for fname, system, variant, tol in RUNS:
    d = json.load(open(os.path.join(R, fname))); h = d["history"]
    name = fname[:-5]; od = os.path.join(OUT, name); os.makedirs(od, exist_ok=True)
    scale = 1.0 if fname.startswith("cyclohexane") else KCAL      # stored values are kJ mol-1 (and kJ mol-1 A-1)
    unit = "kJ" if scale == 1.0 else "kcal"
    # profile (kcal, or kJ for the cyclohexane run converted below)
    A = numpy.array(d["profile"]["A"]) / KCAL; sd = numpy.array(d["profile"]["AStd"]) / KCAL
    s = numpy.array(d["profile"]["s"])
    with open(os.path.join(od, "profile_kcal.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["image", "s", "A_kcal_per_mol", "SD_kcal_per_mol"])
        for i in range(len(A)): w.writerow([i, round(float(s[i]), 6), round(float(A[i]), 5), round(float(sd[i]), 5)])
    bar, rms, avg, noise = [], [], [], []
    with open(os.path.join(od, "iterations.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["iteration", "rmsForce_kcal_per_A", "averagedForce_kcal_per_A", "noise_kcal_per_A", "band_length_A", "barrier_kcal"])
        for x in h:
            fe = numpy.array(x["freeEnergies"]) / KCAL
            b = float((fe - fe[0]).max())
            bar.append(b)
            r = x["rmsForce"] / KCAL; a = x.get("averagedForce"); a = None if a is None else a / KCAL
            rms.append(r); noise.append(x["noise"] / KCAL)
            w.writerow([x["iteration"], round(r, 5), "" if a is None else round(a, 5), round(x["noise"] / KCAL, 5), round(x["bandLength"], 5), round(b, 5)])
    bar = numpy.array(bar)
    last20 = bar[-20:]
    i = int(numpy.argmax(A))
    summary.append({
        "file": fname, "system": system, "variant": variant, "seed": d.get("seed"),
        "iterations": len(h), "converged": d.get("converged"), "convergedBy": d.get("convergedBy"),
        "tolerance_setting": tol,
        "barrier_profile_kcal": round(float(A[i]), 2), "barrier_image": i, "barrier_profile_SD": round(float(sd[i]), 2),
        "barrier_last20_mean_kcal": round(float(last20.mean()), 2), "barrier_last20_SD_kcal": round(float(last20.std(ddof=1)), 2),
        "end_point_kcal": round(float(A[-1]), 2),
        "rms_force_last10_mean_kcal_per_A": round(float(numpy.mean(rms[-10:])), 3),
        "rms_force_last10_SD_kcal_per_A": round(float(numpy.std(rms[-10:], ddof=1)), 3),
        "band_length_A": round(float(h[-1]["bandLength"]), 3),
    })
with open(os.path.join(OUT, "summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0].keys())); w.writeheader(); w.writerows(summary)
for r in summary:
    print(r["file"], r["iterations"], r["converged"], r["barrier_profile_kcal"], r["barrier_last20_mean_kcal"], r["barrier_last20_SD_kcal"], r["rms_force_last10_mean_kcal_per_A"], r["band_length_A"])
