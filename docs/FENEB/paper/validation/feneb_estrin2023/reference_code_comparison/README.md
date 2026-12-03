# Comparison with the reference FENEB codes (2026-11-25)

Codes read: MALBECC/feneb at f1ff54f08117393aa6ce0db33874c34214173f3d (the authors' Fortran),
ochsenfeld-lab/adaptive_sampling at 80e805684ffcb97c6ed81432febea005103168ba (`sampling_tools/feneb.py`).

`malbecc_driver.f90` calls the authors' `gettang`, `getnebforce`, `steep` and
`getdistrightminusleft` on a 3-image, 2-atom curved band. Build (sources not included here):

    gfortran -o driver opt.f90 statistics.f90 neb.f90 profiles.f90 malbecc_driver.f90

| Point | Paper text | MALBECC code | adaptive_sampling | pyFENEB (paper mode) |
|---|---|---|---|---|
| Tangent | central, eq. 6, full 3S space | **per atom**; default tangoption=0 (central) until Dec 2022, 1 (bisector) since | full space; bisector, or improved with energies | full space; central / bisector / improved |
| Perpendicular force, spring | full space (eqs. 5, 7) | **per atom** (each atom projected on its own tangent; own gaps) | full space | full space |
| Step lambda | 0.005 / 0.002 / 0.0001 for >5 / 2.5-5 / <2.5 kcal/(mol A) | 0.005 / 0.002 / 0.001 / 0.0001 for >=11.5 / 2.3-11.5 / 0.23-2.3 / <0.23 (stable since 2021) | 0.005 / 0.002 / 0.0001 for >5 / >3 / else (in its internal units) | paper text |
| Step normalization | max per-atom norm | band max per-atom norm of fperp | per image | band max per-atom norm |
| Convergence metric | "max RMS of atomic gradients" | max over images and atoms of the atomic norm (= `atom_max`) | max atomic norm | selectable (`atom_max` = Fortran) |
| Spacing | spring relaxation until gaps < 1e-4 A | per-atom springs, up to 50000 steps of 0.001 A; check uses only the last atom (bug) | full-space springs until max per-atom spring force < 0.1 | full-space chords until gap differences < 1e-4 |
| Alignment | none (Fig. S1 tests aligning) | none | none | optional `alignImages` |
| Seeds | random | tutorial `ig=2022` in every run | external MD | SeedSequence per image/iteration |
| Velocities | — | tutorial `ntx=1`: redrawn every segment | external | carried over between iterations |

## Effect on case 1 (ALAD in vacuo, AMBER tutorial inputs, seeds 1 and 2, 100 x 10 ps)

| Variant (`04_feneb_paper_protocol.py`) | Barrier, last iteration | Mean of last 20 | Plateau, atom_max | Band |
|---|---|---|---|---|
| `--projection per_atom --step-rule code --tangent central` (the executable) | 11.16 / 10.01 | 8.54 +- 1.12 / 8.65 +- 0.84 | 7.8 / 8.0 | 1.8 A |
| same + `--align-images` | 8.16 / 8.59 | 8.31 +- 0.32 / 8.25 +- 0.34 | **4.9 / 5.3** | 0.9 A |
| `--projection full --step-rule text --tangent central --align-images` (the text) | 7.70 / 8.06 | 8.31 +- 0.56 / 7.57 +- 0.29 | 6.4 / 6.8 | 1.4 A |
| `--projection full --step-rule text --tangent bisector --align-images` | 8.40 / 7.69 | 8.45 +- 0.36 / 7.91 +- 0.54 | 6.8 / 7.0 | 1.4 A |
| Paper (10 ps) | 8.0 | -- | 5 +- 2 | -- |

kcal/mol and kcal/(mol A). All variants give the barrier; only the per-atom
(executable) variant with alignment also gives the Fig. 4 plateau. Without
alignment every variant drifts and its barrier from a single iteration is
biased high.
