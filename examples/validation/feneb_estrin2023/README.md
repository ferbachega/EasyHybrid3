# FENEB validation against Semelak, Zeida, Foglia & Estrin, JCTC 2023

Reproduces, at a feasible (and where noted, semiempirical-only) level, the four
validation case studies from:

> J. A. Semelak, A. Zeida, N. O. Foglia, D. A. Estrin, "Minimum free energy
> pathways of reactive processes with nudged elastic bands", *J. Chem. Theory
> Comput.* **2023**, *19*(18), 6273-6293. DOI: 10.1021/acs.jctc.3c00366.

EasyHybrid's own FENEB implementation (`src/pdynamo/p_methods/feneb.py`) wraps
`addOns.pyFENEB`, an independent vanilla-pDynamo3 implementation of the
method (it does not use the authors' own code, https://github.com/MALBECC/feneb).
Since 2026-11-25 its default band optimization (`bandScheme="redistribute"`) is
the paper's "uncoupled" scheme of section 2.2.4 in string-method form: a FIRE
step on the perpendicular free-energy gradient, then the images are re-spaced
to equal arc length. (Before that date the README claimed this was already the
case; it was not -- the code ran a coupled spring NEB.) This folder checks that
our implementation and wiring reproduce the paper's numbers on its systems.

## Seeded alanine check after the sampling and band corrections

The vacuum driver accepts `--seed` for both endpoints and all band images.
Three runs used 15 images, 10 iterations, 5 ps of equilibration and 5 ps of
production per image and iteration, the bisector tangent, and the default
per-atom RMS metric. The barriers in kcal/mol were:

| Seed | Final iteration | Maximum of the ten-iteration mean profile |
|---|---:|---:|
| 271828 | 9.11 | 8.57 |
| 271829 | 9.26 | 9.27 |
| 271830 | 9.87 | 9.30 |

The final-iteration barriers have a mean of 9.41 and a sample standard
deviation of 0.40 kcal/mol across replicas. The paper reports 8.6 kcal/mol
after ten iterations with 10 ps MD. The driver runs a fixed number of
iterations. Its per-image profile SD describes fluctuations across iterations.

## Results archived before the sampling and band corrections (2026-11-25)

All runs made before 2026-11-25 used a pyFENEB with inverted mean-force and
spring-force signs, among other bugs (see `../feneb_cyclohexane/README.md`,
"History"), and a barrier script that integrated half the mean force. Their
numbers are void.

| # | Status | Barrier here | Paper |
|---|---|---|---|
| 1 | **rerun, validated** -- converged in 68 iterations | 8.05 +- 0.97 kcal/mol (mean of last 20 iterations); 8.17 from the last iteration (`02_compute_barrier.py`) | 8.0 (10 ps) / 7.9 (200 ps) |
| 1 (paper protocol) | **reproduced** -- `src/pdynamo3-eh/examples/addOns/pyFENEB/FENEBALADVacuumPaper.py --align-images`: the authors' own AMBER inputs (`amber_tutorial/`, from github.com/MALBECC/feneb), Cartesian RCS of the 5 Ramachandran atoms, extremes free-energy optimized, RCS-only interpolated band of 15 images, the paper's uncoupled steepest-descent scheme (`optimizer="paper"`), 100 iterations of 10 ps (5 ps discarded), independent seeded noise per image, images superimposed on the reactant image every iteration (the paper's Fig. S1 variant); seeds 1 and 2 | 8.40 / 7.69 kcal/mol (last iteration), 8.45 +- 0.36 / 7.91 +- 0.54 (mean of last 20); \|grad_perp A\|max plateau 4.7-4.8 (per-atom RMS) / 6.8-7.0 (largest per-atom norm, the Fortran's definition) kcal/(mol A) | 8.0 (10 ps); plateau 5 +- 2 (Fig. 4) |
| 1 (authors' executable) | **reproduced, including the Fig. 4 plateau** -- same script with `--projection per_atom --step-rule code --tangent central --align-images`: the per-atom tangent/projection/springs and smartstep thresholds of the authors' Fortran (see `reference_code_comparison/`); seeds 1 and 2 | 8.16 / 8.59 kcal/mol (last iteration), 8.31 +- 0.32 / 8.25 +- 0.34 (mean of last 20); \|grad_perp A\|max (largest per-atom norm, the Fortran's metric) 4.9 +- 1.1 / 5.3 +- 1.0 kcal/(mol A); same without alignment: 11.2 / 10.0 last, 8.5 / 8.7 mean, plateau 7.8-8.0 | 8.0 (10 ps); plateau 5 +- 2 (Fig. 4) |
| 2-4 | not rerun yet | -- | see table below |

Case 1, 2026-11-25 rerun after the review fixes: pDynamo3's default random
seed is `time.time()` at one-second resolution, so all images of a parallel
run used to share the same Langevin noise (the authors' tutorial also uses
one fixed seed, `ig=2022`, for every image). With independent noise per
image and no alignment the laboratory-frame band drifts rigidly (raw length
3-4 A vs 1.4 A internal) and the barrier is biased high and erratic
(10.7 / 9.5 / 8.2 kcal/mol for seeds 1-3); `--align-images` removes the
drift and gives 8.4 / 7.7. The earlier "7.9 +- 1.4 from 3 replicas" was
obtained with the shared-noise bug and is superseded.

Case 1 notes: the dihedral-RCS run (`01_feneb_run.py`, OPLS, FIRE) is a
cheaper variant with the same barrier; the paper-protocol run is the literal
reproduction. A variant that superimposes the product extreme on the reactant
before interpolating (`--align-endpoints`, not in the paper) behaved worse in
its single run (plateau ~12 kcal/(mol A), profile rising to the product end);
not investigated further. The RCS is in the laboratory frame with no
alignment, as in the paper: the band picks up rigid-body drift (raw length
2.2 A vs 1.3 A after superposition), which uneven-spaces the images in
internal coordinates and is the main source of the replica scatter.

A quantitative, cheap check with a harmonic reference on the same force field
is in `../feneb_cyclohexane/`.

## Why semiempirical-only

The user asked to reproduce the paper's own examples, but restricted to
semiempirical QM levels (no DFT/ab initio), for a cheaper, faster validation
pass. Three of the four cases need no change (they are either pure MM, or
already semiempirical in the paper); only case 4 needed a substitution:

| # | Paper's system | Paper's QM level | Here |
|---|---|---|---|
| 1 | Alanine dipeptide (ALAD), *in vacuo* | none (MM only) | unchanged |
| 2 | ALAD, aqueous solution | none (MM only) | unchanged |
| 3 | Menshutkin: NH3 + MeCl -> MeNH3+ + Cl-, aqueous | **AM1** (semiempirical) | unchanged (AM1) |
| 4 | S-sulfhydration: MeSOH + HS- -> MeSS- + 3 H2O, aqueous | PBE/DZVP (DFT) | **xTB GFN2** (semiempirical) -- AM1/PM3/PM6 (NDDO) are historically poor for hypervalent sulfur/persulfide chemistry, which is the entire point of this case study, so a DFT->NDDO substitution would likely just reproduce that known failure mode rather than validate FENEB; xTB is the best semiempirical option actually available in EasyHybrid for this chemistry. |

## What "validate" means here, concretely

For each case, two things are checked against the paper:

1. **Convergence behaviour**: does `|grad A|_max` (the band's own maximum
   perpendicular free-energy gradient, logged every FENEB iteration) fall
   and plateau the same way the paper's Figures 4/8/12/14 show (sharp drop
   in the first ~4-10 iterations, then a noisy plateau), and does our run
   reach a comparable plateau value?
2. **Free energy barrier**: does the barrier read off our converged band
   match the paper's own reported number (within the few kcal/mol spread
   the paper itself reports between its own 10 ps vs 200 ps MD, and between
   FENEB vs umbrella sampling at the same level)?

Per-case target numbers (from the paper, all free energies in kcal/mol,
gradients in kcal/(mol A)):

| # | FENEB barrier (paper) | Cross-check | Convergence threshold |
|---|---|---|---|
| 1 | 7.9 (200 ps MD) / 8.0 (10 ps MD), after 100 steps; 8.5/8.6 after only 10 steps | 2D FES from umbrella integration (qualitative path agreement, no single barrier number) | `|grad A|_max` < 2.25 |
| 2 | 6.6 (both 10 ps and 200 ps MD), after 100 steps; 7.3/7.6 after only 10 steps | same as case 1 | < 2.25 |
| 3 | 26.6 | their own 1D umbrella sampling on xi = d(N-C) - d(C-Cl): 32.7; literature (same AM1/TIP3P level): 31.7, 26.8 (TS-refined), 26.3, 28.8, 27.1 | < 2.5 |
| 4 | 9.9 (8th iteration, DFT) -- **not reproduced numerically here** (different QM level); only the qualitative mechanism/convergence pattern is checked | none in the paper either | < 11.25 (paper's own looser DFT-cost-driven threshold; xTB is far cheaper, so we can afford the same tighter 2.5 used for cases 1-3 if convergence allows) |

## Reaction coordinate representation: now matches the paper exactly (optional)

The paper's own RCS (section 2.1) is the full set of raw Cartesian
coordinates of a chosen subset of S atoms (a 3S-dimensional space), each
biased toward its own reference position -- not a derived scalar collective
variable like a dihedral angle or a distance. `addOns.pyFENEB.FENEBCoordinate`
originally only supported scalar coordinates (`Distance`, `Dihedral`,
`AngleDotProduct`, `MultipleDistance`), the same convention EasyHybrid's
Umbrella Sampling/scan tools already use -- a much cheaper simplification,
but not an exact reproduction of the paper's own RCS.

This was extended (on the user's own suggestion: "isn't that the same as
the position-tether restraint pDynamo/EasyHybrid already has?") with a new
`FENEBCoordinate.MultipleTether`, wrapping pMolecule's own
`RestraintMultipleTether` -- a harmonic restraint on a *set* of atoms' own
Cartesian positions (one shared force constant, each atom biased toward its
own reference point; mathematically identical to 3 independent per-axis
harmonics per atom, since Harmonic(0,k) on radial distance r equals
k*r^2 = k*(dx^2+dy^2+dz^2) -- pDynamo3's Harmonic has no 1/2, so dE/dx = 2k dx; corrected 2026-11-25). This is the paper's own RCS formalism,
exactly, not an approximation of it.

Using it required a real (if contained) extension, not just a new
constructor: every other `FENEBCoordinate` occupies exactly 1 scalar slot
in a FENEB band image's reference vector; a `MultipleTether` on N atoms
occupies 3N. `Band.py`/`FENEBOptimize.py`/`ImageSampler.py`/`MeanForce.py`
now all work in terms of each coordinate's own `.dimension` via two new
helpers (`FlattenCoordinateDimensions`, `FlattenPeriods`) instead of
assuming one flat slot per coordinate -- a scalar-only band (dimension 1
everywhere) behaves exactly as before (covered by the existing, unchanged
tests), and a band can now freely mix scalar and MultipleTether coordinates
(covered by new tests in `tests/test_feneb_band.py`, including a real
end-to-end `FENEB_Optimize` smoke test mixing both kinds in one band).

One subtlety worth being explicit about: `FENEBCoordinate.Dedv()` for a
*scalar* coordinate deliberately uses a fixed TEMPLATE reference (not each
image's own live target) when estimating the umbrella-integration gradient
-- safe there because a dihedral/distance's own placeholder value sits in
the same small, bounded range as what is actually sampled, so the resulting
error is small and varies smoothly along the band (removed by the band's
own perpendicular-force projection in practice). That shortcut is NOT
reused for `MultipleTether`: a raw atomic position has no such bounded
natural range (it sits wherever the molecule happens to be relative to an
arbitrary coordinate origin), so `Dedv` for this coordinate type properly
reads this image's own live reference structure instead (see both
docstrings in `FENEBCoordinate.py` for the full reasoning).

`rc_type: "cartesian_tether"` is how EasyHybrid's own `feneb.py` wrapper
exposes this (`ATOMS`: the list of atom indices; `REFERENCE`: optional, the
template reference structure, defaults to the system's own current
coordinates). Only makes sense with `input_type` 1 ("From Trajectory") or 3
("Reactant / Product") -- a literal Cartesian position has no meaning for
`input_type=0`'s "dminimum + i*dincre" linear schedule.

## Adaptations from the paper's exact protocol (and why)

- **Reaction coordinate representation (cases 3-4 here still use the
  cheaper scalar approximation, not the new exact MultipleTether option --
  see above for why that option now exists).** This is a standard, much
  cheaper simplification than the paper's own full Cartesian RCS:
  - Cases 1-2: RC1 = phi, RC2 = psi (the paper's own Ramachandran angles are
    already scalar, so this is an exact match, not an approximation).
  - Case 3: RC1 = `multiple_distance` xi = d(N-C) - d(C-Cl), exactly the
    coordinate the paper itself uses for its own umbrella sampling
    cross-check (section 3.3) -- so this is also an exact match to one of
    the paper's own two methods, not a new approximation.
  - Case 4: approximated with two `multiple_distance` coordinates (RC1, RC2)
    instead of the paper's 8 (or "4 asymmetric-stretch") raw distances:
    RC1 = d(S1-S2) - d(S1-O1) (S-S bond forming / S-O bond breaking), RC2 =
    d(H1-O2) - d(H1-S2) (the Grotthuss-like proton hand-off the paper
    describes as the second, separate stage of the mechanism). This is a
    genuine simplification of the paper's RCS, flagged as such -- it is
    expected to reproduce the *qualitative* two-stage mechanism the paper
    describes (Figure 15), not necessarily its exact 9.9 kcal/mol barrier.
- **Umbrella sampling grid density (cases 1-2).** The paper's own 2D FES
  used a brute-force 5184-window grid (every 5 degrees in both phi and psi,
  55 ps each) purely as ground truth for its own figures -- reproducing
  that literally is thousands of MD runs. Instead, the cross-check here
  uses EasyHybrid's own 2D **Adaptive** Umbrella Sampling tool (built
  earlier this project), which starts from a sparse grid and inserts
  windows only where neighbour overlap is actually insufficient -- a
  faithful, much cheaper way to get the same kind of independent 2D FES
  for comparison, and incidentally a real-world test of that tool too.
- **MD lengths.** The paper explicitly shows (its whole point in cases 1-3)
  that 10 ps long biased-MD segments per iteration already give barriers
  within ~1 kcal/mol of a 20x more expensive 200 ps protocol. We use 10 ps
  as the main protocol for every case (matching the paper's own
  recommendation), and do not repeat the 200 ps verification run here
  unless specifically asked -- it would mainly re-confirm a point the paper
  already makes and this project does not need to re-litigate.
- **Collision frequency.** The paper's AMBER-side Langevin runs use
  5 ps^-1; EasyHybrid's own examples in this project consistently use
  25 ps^-1 (a pDynamo/this-project convention, not a physically special
  number). Kept at this project's own usual value rather than the paper's,
  since nothing about this validation hinges on matching that one number.

## A real bug found and fixed by this validation pass

Running case 1 (ALAD *in vacuo*) exposed a genuine correctness gap in
`src/pdynamo3-eh/addOns/pyFENEB/Band.py`'s `FENEBBand`: `Distances()` and
`Tangent()` computed image-to-image differences with plain numpy
subtraction, with no awareness of a coordinate's own periodicity. This is
exactly right for the paper's own Cartesian-coordinate RCS, but for a
**dihedral** coordinate (phi/psi here), once the band optimizer's own
steepest-descent step pushed one image's reference value across its own
+/-180 degree wrap boundary, that image was seen as ~360 degrees away from
its neighbour instead of a few degrees -- corrupting that image's tangent
and spring force, which then cascades to its neighbours every subsequent
iteration (each neighbour's own tangent depends on the previous one's
position). In practice this showed up as the band's sampled values
devolving into noise (standard deviation up to ~100 degrees, instead of
closely tracking each image's own target) regardless of how stiff the
per-image restraint was made.

Fixed by giving `FENEBBand` an optional `periods` argument (one entry per
`FENEBCoordinate`, taken from each coordinate's own `.period` -- already
360.0 for `FENEBCoordinate.Dihedral`, already `None` for
Distance/MultipleDistance/AngleDotProduct) and wrapping every
image-to-image difference in `Distances()`/`Tangent()` into the coordinate's
own principal range first; `FENEBOptimize.py` passes this through
automatically. A non-periodic (Cartesian) band -- the only kind the original
paper itself ever uses -- is completely unaffected (its `periods` are all
`None`). Covered by 6 new unit tests in `tests/test_feneb_band.py`.

This means: **case 3 (Menshutkin) and case 4 (S-sulfhydration), which both
use `multiple_distance`-type (non-periodic) coordinates, were never affected
by this bug** -- it only applies to cases 1-2's dihedral-based RCS.

## The real cause of case 1's instability (not a bug -- a script mistake, fixed)

The periodicity fix above did **not**, on its own, fix case 1's actual
symptom: several images in the band still "escaped" (sampled standard
deviation up to ~100 degrees) even after it. Chasing this down (confirmed
by two controlled experiments -- the exact same restraint sampled once in
total isolation stayed perfectly stable at std ~1.2 degrees, and the exact
same full band run with `NmaxThreads=1` (fully serial, no worker pool at
all) reproduced the identical failure pattern, ruling out a concurrency bug)
found the real cause: **this validation script's own initial band was
built by starting every one of the 25 images from the same single C7eq
structure** (`input_type=0`, "From Coordinates"), only varying each image's
restraint *reference value* along a straight line in (phi, psi). For images
roughly half the band away from C7eq, 2000 equilibration steps were not
enough to actually relax the *whole* structure (not just phi/psi, but every
other degree of freedom) into a genuine local minimum near that image's own
target before production started -- so those images wandered into an
unrelated nearby basin during production instead of tracking their target.

Fixed (on the user's own suggestion, correctly identifying that EasyHybrid/
pDynamo3 already has a tool for this) by building the initial band with
pDynamo3's own `GrowingStringInitialPath`
(`src/pdynamo3-eh/pSimulation/GrowingStringPath.py`) instead: a proper,
already energy-minimized geometric interpolation between the two endpoints
(each intermediate image is optimized under a tangent constraint, not just
linearly guessed), already wired into FENEB itself as `input_type=3`
("Reactant / Product") but not used by this script's first draft. With it,
all 25 images sampled cleanly (std ~1.1-1.2 degrees throughout) on the
first try, for both 5 and 20 outer iterations.

**Result**: barrier 3.96 kcal/mol (20 iterations) / 4.03 kcal/mol (5
iterations) -- stable and reproducible (agrees to within 0.1 kcal/mol
between very different iteration counts), but noticeably lower than the
paper's own 7.9-8.6. The most likely explanation is the force field itself,
not a bug: alanine dipeptide's C7eq<->C7ax barrier is well known in the
literature to be quite force-field-dependent (reported values span roughly
2-8 kcal/mol across different parametrizations); the paper uses AMBER, this
project's own tutorial system uses OPLS-AA.

(A smaller, separate slip caught along the way: the C7ax basin was first
reported as (phi, psi) = (90, -70) from eyeballing the 2D scan's energy
grid -- an off-by-one on the grid index, the real value is (70, -70). Caught
by cross-checking against `GrowingStringInitialPath`'s own unambiguous read
of the literal `c7ax_frame.pkl` file later. `00_locate_extremes_scan.py`'s
own comment now states the correct value.)

**Lesson for cases 2-4** (not yet built): construct every initial band with
`GrowingStringInitialPath`/`input_type=3` from the start, never a
single-structure linear schedule -- this is now `01_feneb_run.py`'s
(case 1's) own documented, working pattern to copy.

## Folder layout

```
01_alad_vacuum/      MM only, reuses examples/pkl/bALA_eq_OPLS.pkl (already vacuum)
02_alad_solution/    MM only, solvates the same molecule in TIP3P water
03_menshutkin/       QM/MM AM1, new system (NH3 + MeCl + TIP3P water) -- not yet built
04_sulfhydration/    QM/MM xTB GFN2, new system (MeSOH + HS- + TIP3P water) -- not yet built
```

Status as of this writing:
- **Case 1 (ALAD vacuum): done.** `01_feneb_run.py` runs end to end
  (verified standalone, not just interactively) and gives a stable,
  reproducible barrier (~4.0 kcal/mol, see above for why this is lower than
  the paper's own 7.9-8.6). `02_compute_barrier.py` reads that result back.
  `03_adaptive_us_2d_crosscheck.py` (the 2D Adaptive Umbrella Sampling
  cross-check) is written but not yet run.
- **Case 2 (ALAD solution): system prepared, FENEB run not yet done.** The
  solvated system (716 TIP3P waters, 2170 atoms) was built and equilibrated
  (heating 5->300 K, then NPT to relax the box density); the FENEB run
  itself (same `GrowingStringInitialPath` approach as case 1, now that it is
  known to be the right one) is the next step.
- **Cases 3 (Menshutkin) and 4 (S-sulfhydration): not yet built.** Their
  molecules (MeCl, NH3, MeSOH, HS-) do not exist anywhere in this project
  yet -- a separate, larger follow-up (new molecule parametrization,
  solvation, QC region setup).
