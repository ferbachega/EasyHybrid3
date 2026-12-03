# Data for the FENEB implementation paper

Compilation scripts: `compile_linb_pgmase.py` (this folder) for the LinB and PGMase runs, and `tutorial13/compile_t13.py` for the tutorial runs.
Figure scripts: `figures/paper/scripts/`.

Compiled 2026-11-30 from the runs listed below. Free energies in kcal mol⁻¹ unless stated;
the FENEB and the scan references use different units in their own sources (noted per table).
All FENEB numbers use the default averaging window (iterations 30–49, the last 20 profiles),
`ProfileStatistics` with 1000 bootstrap repeats (the `report.txt` files use 500, so the last digit of the CI can differ).

## 1. Files in this folder

**Units.** Forces in `summary.json`, `iterations.csv` and the reports are in **kJ mol⁻¹ Å⁻¹** (the internal unit of
pDynamo and of FENEB; divide by 4.184 for kcal mol⁻¹ Å⁻¹). Free energies in the profiles are kcal mol⁻¹.
The tolerance 2.0 is therefore 2.0 kJ mol⁻¹ Å⁻¹ = 0.48 kcal mol⁻¹ Å⁻¹. An earlier version of this file labelled these forces as kcal; corrected here.

| Path | Content |
|---|---|
| `summary.json` | one record per run: settings, barrier, end-point difference, last force, noise, autocorrelation time, dates |
| `<run>/report.txt` | the text report of the analysis window (`FENEBAnalysis.Report`) |
| `<run>/profile_kcal.csv` | averaged free-energy profile: image, arc length s, A, SE, 95 % interval, SD |
| `<run>/iterations.csv` | per-iteration history: RMS force, averaged force, displacement, noise, band length, barrier |

Runs (original folders, not copied here because of their size):

| Run key | Folder |
|---|---|
| `linb_sn2_local_30img` | `EasyHybrid3_dev/examples/tutorials/08_linb_sn2/4-MolSys_AMBER_AM1_QC13_feneb` |
| `linb_sn2_hpc_60img` | `EasyHybrid3_dev/examples/tutorials/08_linb_sn2/4-MolSys_AMBER_AM1_QC13_feneb_HPC` (cluster, `/scratch/jfbchega/easyhybrid/jobs/20261128-044949-b254`) |
| `pgmase_60img` | `/home/fernando/PROJECTS/phosphoglucomutase/10-PGMase_AMBER_AM1DPHOT_QC64_feneb` (cluster, `/scratch/jfbchega/easyhybrid/jobs/20261128-122028-7op2`) |

## 2. Common settings (all three runs)

FIRE optimizer, improved tangent, redistribute band scheme, component-RMS force metric, full projection,
linear interpolation in RCS, 300 K, `collisionFrequency` 25.0 (as in the log), time step 0.001 ps,
equilibration 2000 steps and production 5000 steps per image and iteration, harmonic constant k = 1046 kJ mol⁻¹ Å⁻² (500 kcal mol⁻¹ Å⁻²), 50 iterations, convergence window 10,
profile averaging over 20 iterations, images aligned (`alignImages = True`), 32 threads.
Force tolerance 2.0 (**kJ mol⁻¹ Å⁻¹**, the default of `FENEB_Optimize` and of the FENEB window; see §4).
**None of the three runs reached this tolerance in 50 iterations** (see §4).

## 3. Summary

| Run | Images | RCS dim. | Iter. | Barrier (kcal mol⁻¹) | SE | 95 % | Barrier image | A(last) − A(first) (kcal mol⁻¹) | Last RMS force (kcal mol⁻¹ Å⁻¹) | Noise (kcal mol⁻¹ Å⁻¹) | τ | N_eff |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| LinB, local, AM1/AMBER | 30 | 39 | 50 | 15.91 | 0.19 | [15.84, 16.63] | 13 | −6.25 ± 0.12 | 3.97 | 0.48 | 1.0 | 20 |
| LinB, cluster, AM1/AMBER | 60 | 39 | 50 | 16.81 | 0.10 | [16.63, 17.02] | 25 | −6.28 ± 0.08 | 4.58 | 0.50 | 1.2 | 17 |
| PGMase, cluster, AM1-dPhoT/AMBER | 60 | 192 | 50 | 4.84 | 0.95 | [3.37, 7.08] | 30 | −1.14 ± 0.83 | 1.27 | 0.37 | 1.0 | 20 |

Barrier = mean over the averaging window of the highest point of each profile minus A(0), as in the analysis window.
The image index is the position of the highest point of the averaged profile.

**Reaction coordinate space.** The LinB and PGMase runs use one RCS coordinate type, `cartesian_tether`
(the Cartesian coordinates of a set of atoms, tethered to the band, with k = 1046 kJ mol⁻¹ Å⁻²):
LinB 13 atoms (`CB, HB2, HB3, CG, OD1, OD2, CL1, C2, H3, H4, C5, H6, H7`; 39 dimensions);
PGMase 64 atoms (192 dimensions). This is **not** the multiple-distance coordinate used by the umbrella sampling
of tutorial 08 (see §5).

## 4. Convergence (what the analysis window reports)

Units: kJ mol⁻¹ Å⁻¹ in the window and in the files; kcal mol⁻¹ Å⁻¹ in parentheses here. Tolerance = 2.0 kJ mol⁻¹ Å⁻¹ (0.48 kcal mol⁻¹ Å⁻¹).

* **LinB local (30 images):** averaged perpendicular force 8.69 (2.08 kcal) against 2.0 (0.48). The instantaneous force,
  14.5 (3.5 kcal), is 7.3 times the sampling noise (2.0, 0.48 kcal): the band is still moving. The barrier does not
  drift between the two halves of the last 20 iterations (+0.11 ± 0.15 kcal mol⁻¹). Neighbouring windows overlap
  (largest spacing 2.8 thermal widths).
* **LinB cluster (60 images):** averaged force 5.44 (1.30 kcal) against 2.0; still decreasing (−9.8 kJ per 20 iterations,
  −2.3 kcal); no drift in the barrier (−0.16 ± 0.10 kcal mol⁻¹); largest spacing 1.7 thermal widths.
* **PGMase (60 images):** averaged force 3.36 (0.80 kcal) against 2.0 (0.48): 1.7 times the tolerance. Instantaneous
  force 5.6 (1.3 kcal), 3.6 times the noise (1.56, 0.37 kcal). No force trend in the last 20 iterations; no drift
  in the barrier (−1.49 ± 1.42 kcal mol⁻¹). Windows 58–59 are 4.8 thermal widths apart: no histogram overlap there,
  so a WHAM/MBAR cross-check would not be valid in that region.

So: the barriers are stable over the averaging window, but by the 2.0 kJ mol⁻¹ Å⁻¹ criterion **no run is converged**.
The tolerance has not been justified yet (see §7, item 1), so this statement is provisional.

## 5. Comparison values for the case studies

**LinB (tutorial 08, `docs/site/linb_sn2_tutorial.md`):** umbrella sampling with WHAM along the multiple-distance
RC = σ₁·d(CL1–C2) − σ₃·d(C2–OD1), 30 windows, k = 2000 kJ mol⁻¹ Å⁻², 5 ps per window:

| Run | Windows | k (kJ mol⁻¹ Å⁻²) | Lowest overlap | Barrier (kJ mol⁻¹) | Barrier (kcal mol⁻¹) |
|---|---|---|---|---|---|
| `LinB_US_k4000` | 15 | 4000 | 0.000 | 85 | 20.3 |
| `LinB_US_k500` | 15 | 500 | 0.000 | 62 | 14.8 (TS not sampled) |
| `LinB_US_fine_k2000` | 30 | 2000 | 0.04 | 82 | 19.6 (usable) |

The FENEB barriers (15.9–16.8 kcal mol⁻¹ = 66.6–70.3 kJ mol⁻¹) are 2.8–3.7 kcal mol⁻¹ below the best umbrella
result (19.6 kcal mol⁻¹, from 82 kJ mol⁻¹; the tutorial rounds it to 19.7). The two methods use different coordinates and, for FENEB, a band that is not converged. The tutorial
also reports that the two halves of its WHAM data differ by up to 8.6 kJ mol⁻¹.

**PGMase (case study 5, `docs/site/pgmase_case_study.md`):** relaxed 2D scan (RC1, RC2 distances) on
AM1/d-PhoT/AMBER, 300 points, 18 min on 10 cores. Reactant at 0 kJ mol⁻¹; highest point of the lowest-barrier path
**22.5 kJ mol⁻¹ (5.4 kcal mol⁻¹)**; product −36.9 kJ mol⁻¹ (−8.8 kcal mol⁻¹).

FENEB gives a barrier of 4.84 ± 0.95 kcal mol⁻¹ (close to the scan's 5.4) but an end-point difference of only
−1.14 ± 0.83 kcal mol⁻¹ against −8.8 kcal mol⁻¹ for the product in the scan. The averaged FENEB profile reaches its
lowest value (−3.6 kcal mol⁻¹) at image 46 and rises again to −1.1 kcal mol⁻¹ at the last image, so the band has not reached the product state.
The two paths are therefore **not** the same reaction path, and the agreement of the barrier is not a test yet.

**Semelak et al. (2023) cases reproduced in tutorial 13** (`docs/FENEB/paper/tutorial_package/`):

| System | RCS | Reference | pDynamo FENEB | Note |
|---|---|---|---|---|
| Cyclohexane (DYFF) | 6 C atoms (18 D) | harmonic, same restraint: 57.4 / 30.0 kJ mol⁻¹ | 57.2 / 29.8 kJ mol⁻¹ | 0.2 kJ mol⁻¹ |
| Alanine dipeptide (AMBER), paper protocol | 5 atoms (15 D) | paper: 8.0 kcal mol⁻¹ | 8.1 / 8.0 kcal mol⁻¹ (2 seeds) | 0.1 kcal mol⁻¹ |
| Alanine dipeptide (OPLS) | φ, ψ (2 D) | none (different FF and RCS) | 7.95 kcal mol⁻¹ | |

Variants for alanine dipeptide (AMBER, aligned, 20-iteration means of the barrier, kcal mol⁻¹):

| Variant | Barrier | |∇⊥A|max (kcal mol⁻¹ Å⁻¹) | Band length (Å) |
|---|---|---|---|
| "Authors' program", aligned, seed 1 | 8.12 ± 0.34 | 4.95 ± 0.90 | 0.90 |
| "Authors' program", aligned, seed 2 | 7.97 ± 0.24 | 5.07 ± 1.33 | 0.92 |
| "Authors' program", not aligned, seed 1 | 9.58 ± 1.10 | 14.3 ± 6.8 | 1.77 |
| Paper's equations, aligned, seed 1 | 7.83 ± 0.43 | 6.13 ± 1.50 | 1.41 |
| Paper (10 ps per iteration) | 8.0 | 5 ± 2 | |

**Caution on "Authors' program":** the `executable` variant of `run_alad_amber.py` is a reproduction inside pDynamo
(`MalbeccStepRule`, per-atom tangent, projection and springs), not the authors' binary. Use "authors' algorithm
(reimplemented)" in the paper text.

## 6. Cost

| Run | Cores | Start (from `output.log`) | Last write | Notes |
|---|---|---|---|---|
| LinB local | 32 threads | 2026-11-27 02:05 | 2026-11-27 04:09 | ~2 h for 50 iterations |
| LinB cluster | not recorded | 2026-11-28 05:42 | 2026-11-28 11:55 | ~6 h 13 min for 50 iterations |
| PGMase cluster | not recorded | 2026-11-28 09:20 | 2026-11-30 13:01 | ~52 h wall time, includes any queue waits; **confirm before publishing** |

The 2D scan of the PGMase case study (300 points, 10 cores) took 18 min. The PGMase FENEB cost is not comparable to it
without the number of cores and the queue times.

## 7. Open points before submission

1. **Convergence criterion.** The tolerance 2.0 kJ mol⁻¹ Å⁻¹ is the code default (`FENEB_Optimize`, and the FENEB window),
   not a value derived from the paper. Its unit is kJ mol⁻¹ Å⁻¹, so it equals 0.48 kcal mol⁻¹ Å⁻¹, which is about the
   single-iteration sampling noise of these runs. The paper's own plateau for alanine dipeptide is about 5 kcal mol⁻¹ Å⁻¹
   (about 21 kJ mol⁻¹ Å⁻¹). A criterion must be set and justified (from the noise, or from a plateau test) before the
   paper states whether a run is converged.
2. **PGMase end point.** The FENEB profile does not reach the product (see §5). Check the last images and the
   product geometry before comparing with the scan.
3. **Core count and queue time** for the cluster runs (§6).
4. **License.** The alanine dipeptide AMBER inputs of tutorial 13 come from `github.com/MALBECC/feneb`, which has no
   license file. Check before redistributing those inputs with the paper.
5. **Terminology.** Use "authors' algorithm, reimplemented" for the `executable` variant (§5).
6. **Second opinion on the LinB barrier sign and magnitude.** Literature (not checked here) for CH₃Cl + Br⁻ and the LinB
   mechanism should be compared with the AM1/AMBER numbers before the paper claims agreement.
