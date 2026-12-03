# FENEB validation: cyclohexane chair → twist-boat

This is a small and cheap test of `addOns.pyFENEB` that has a **quantitative reference**. The system is cyclohexane with the OPLS force field (`bookSmallExamples`; the DYFF numbers below are from the earlier model and no longer apply) in vacuum at 300 K. The reaction coordinate space is the raw Cartesian coordinates of the six ring carbons (`FENEBCoordinate.MultipleTether`, 18 dimensions). This is the literal formalism of Semelak et al. (2023). The structures come from `examples/tutorials/05_neb_cyclohexane`.

| Script | What it does | Time |
|---|---|---|
| `01_feneb_run.py` | FENEB, 15 images, 10 ps of production per image and iteration | ~2 min on 15 cores |
| `FENEBCyclohexaneHarmonic.py` | energy NEB, Baker saddle refinement, harmonic free energies on the same surface | ~5 s |
| `_common.py` | system, endpoints and initial band shared by both scripts (deterministic) | — |

```bash
export PYTHONPATH=<repo>/src/pdynamo3-eh
export PDYNAMO3_SCRATCH=/some/scratch     # outputs go to $PDYNAMO3_SCRATCH/feneb_cyclohexane/ (default ./output/)
python3 FENEBCyclohexaneHarmonic.py
python3 01_feneb_run.py
```

## Results (2026-11-25)

All values are in kJ/mol, relative to the chair.

| | ΔA‡ (half-chair) | ΔA (twist-boat) |
|---|---|---|
| **FENEB**, default `bandScheme="redistribute"` (converges in 17 iterations) | **56.8 ± 1.2** | **29.5 ± 1.6** |
| FENEB, `bandScheme="coupled"`, spring 300 (33 iterations) | 56.0 ± 0.9 | 30.0 ± 1.6 |
| Harmonic with tether, E + (kT/2) ln det(H + 2k·I_C) | 57.4 | 30.0 |
| Potential energy, ΔE (NEB + Baker saddle) | 59.4 | 30.7 |
| Classical basin free energy (RRHO type) | 54.6 | 28.4 |

The FENEB transition-state image (image 8) has ring torsions (−10, 51, −73, 51, −11, −11). The Baker saddle has (−9, 50, −72, 50, −9, −12).

**How to read the comparison.** FENEB estimates the free energy of a **point** in the carbon coordinate space: the carbons are held by the tether and the hydrogens fluctuate freely. The directly comparable reference is the "harmonic with tether" row, computed in the same ensemble (300 K, k = 1000).
- ΔA(twist-boat) agrees within 0.4 kJ/mol.
- The barrier comes out about 1 kJ/mol lower (both schemes). This is expected: with 15 images, the highest image of the band does not land exactly on the saddle, and anharmonicity also contributes.

The basin free energy is a different quantity. Keep that in mind when comparing with experiment or with a PMF along another coordinate.

## Settings that matter (each was learned from a failed run)

- **Tether k = 1000 kJ mol⁻¹ Å⁻² (pDynamo uses E = k r²).** With k = 200 the half-chair window is bimodal: the ring jumps between chair and twist-boat. The mean force then mixes two basins and the barrier comes out about 44 kJ/mol instead of 56.
- **Improved tangent (the default, `tangent="improved"`); with `bandScheme="coupled"` also spring = 300.** With the bisector tangent, even small kinks let the parallel force (~150 kJ mol⁻¹ Å⁻¹) leak through. The images then drain out of the barrier region and the band loops through twist-boat/boat pseudorotation (length 4 Å instead of 1 Å).
- **FIRE settings are chosen automatically (`AutomaticFIREOptions`).** The curvature of A(z) is at most 2k. If dt exceeds 2/√λ_max, the stiff tether modes oscillate at the amplitude of `maximumStep` and produce a spurious force of about 2k·maximumStep. With the old dt = 1.0 that was the 8–17 force plateau.
- **Convergence: `convergenceWindow=10`, `forceTolerance=1.5`, `displacementTolerance=0.002`.** The noise of a single iteration is about 1.1 (it is logged). Without the window average, the instantaneous force (2–4) never drops below 2.
- **FIRE time-step floor (`minimumTimeStep`, automatic).** With noisy forces FIRE resets often and, without a floor, dt fell from 0.016 to 0.002 in 20 iterations. The step (~dt²) then vanished and the displacement criterion reported a false "stagnation" convergence while the force was still 3× the noise. The FIRE dt min/max is now logged every iteration.
- **Twist-boat built from the chair.** `cyclohexane_twistboat.xyz` labels the axial and equatorial H differently from the chair. Interpolating between the two files drags hydrogens through each other, which made the initial band zig-zag in the old runs.

## History

The first runs of this case (`pDynamo3/scratch/feneb_tut05_cyclohexane_v1…v9`, 2026-11-24) diverged slowly. The causes were bugs in `addOns.pyFENEB`, all fixed on 2026-11-25:
- the sign of the mean force, which sent the band uphill;
- the sign of the spring force;
- the `MultipleTether` reference indexed by list position instead of atom index, which tethered atom 3 to atom 9's target;
- a missing factor of 2 in the tether dE/dx (2k dx);
- the scalar-coordinate `Dedv` computed against the template reference instead of the image's own target.

Regression tests for each one are in `tests/test_feneb_band.py`.
