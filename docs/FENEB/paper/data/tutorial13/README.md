# Data from the validation tutorial (tutorial 13)

Source: `examples/tutorials/13_feneb_validation/results/*.json` (the runs of the tutorial's scripts), compiled 2026-11-30 by
`compile_t13.py` in this folder.

Units: all free energies and forces in **kcal mol⁻¹** and **kcal mol⁻¹ Å⁻¹** (the stored values are kJ mol⁻¹ and kJ mol⁻¹ Å⁻¹;
divided by 4.184). The cyclohexane tolerance 1.5 is 0.36 kcal mol⁻¹ Å⁻¹.

Files: `summary.csv` (one row per run), and for each run a folder with `profile_kcal.csv` (image, s, A, SD) and
`iterations.csv` (RMS force, averaged force, noise, band length, barrier of each iteration).

## Tolerances actually used (`scripts/`)

| Run | Setting | Note |
|---|---|---|
| Cyclohexane | `forceTolerance = 1.5` (kJ mol⁻¹ Å⁻¹) | converged in 17 iterations |
| Alanine, AMBER, paper protocol | band `forceTolerance = -1` (run all 100 iterations); extremes `2.5 kcal` | the band has no stopping rule |
| Alanine, OPLS (φ, ψ) | `forceTolerance = 0.05` (dihedral units) | converged in 101 iterations |

## Caveats for the paper

* The OPLS band length (`band_length_A` in `summary.csv`) is in dihedral units and is not comparable with the Cartesian values;
  it is not used in the paper.
* The "last 20" barrier is the mean of the per-iteration barrier; the tutorial text quotes the barrier of the averaged profile.
  The two differ by at most 0.04 kcal mol⁻¹ for the AMBER runs.
* The per-atom "executable" variant is a reproduction of the authors' algorithm inside pDynamo, not their binary (see the manuscript).
