# Tutorial 3: Diels-Alder (butadiene + ethylene -> cyclohexene), PM6, 2D

Reference: `examples/tutorials/03_diels_alder/diels_alder_tutorial.pdf`
(2D relaxed scan, PM6, 16 atoms, charge 0). Scan barrier: 96.0 kJ/mol
(23 kcal/mol) at RC=(2.11, 2.21) Angstrom.

## What was done

- Reactant: the tutorial's own "2.8/2.8 A restrained complex" is **not** a
  genuine unrestrained PM6 minimum -- releasing the restraints after
  optimizing lets the two molecules relax back out to ~3.7 A apart (matches
  the tutorial's own note that the starting `.mol2` already has them
  "3.6-3.8 A apart"). Used that (3.71, 3.77 A) as the true reactant.
- Product: pushed to 1.5/1.5 A with restraints, released, re-optimized ->
  stays at 1.54/1.54 A (a genuine covalent C-C minimum, cyclohexene).
- RC1 = d(C8,C12) [atoms 7,11], RC2 = d(C5,C11) [atoms 4,10], both
  `simple_distance`, same atoms as the tutorial's own scan.

## A real limitation found: GrowingStringInitialPath can clump for a 2D path

Case 1/2's own lesson (ALAD) was "always use GrowingStringInitialPath, never
a naive per-coordinate linear schedule" -- that advice does **not**
generalize cleanly here. Checked directly (reading off each image's own PM6
energy from the raw growing-string band, before any FENEB iteration): the
path spent most of its images in the easy, low-energy approach region
(reactant down to only ~2.6 A), then collapsed the *entire* remaining
transition (2.6 A all the way to 1.5 A, where the actual bond-forming
chemistry happens) into just the last 2-3 images, which ended up nearly
coincident with each other. Running more FENEB iterations (15, instead of
5) did not fix this: the band's own spring-force correction relies on a
well-defined local tangent direction at each image, and that tangent
becomes numerically unstable when 3+ consecutive images are nearly
coincident (a near-zero-norm vector being normalized) -- consistent with
`Band.py`'s own documented choice of the simpler "plain/classic" tangent
over the (more robust, but needs a free-energy value per image to drive
it) Henkelman-Jonsson improved tangent.

**Fixed** by not using `GrowingStringInitialPath`/`input_type=3` for this
system at all: built the initial band directly as a uniformly-spaced
linear interpolation of (RC1, RC2) between the two endpoints (step ~0.15 A
each), each image's own starting structure obtained by a short restrained
optimization chained from the previous image -- exactly the same mechanism
the tutorial's own successful 2D *scan* already uses. Checking this band's
own raw PM6 energies before any FENEB iteration gave a smooth, sensible
curve (barrier ~104 kJ/mol, close to the tutorial's scan value of 96),
confirming the band itself was sound this time. Loaded via `input_type=1`
("From Trajectory").

**Lesson**: `GrowingStringInitialPath` is the right default (case 1/2), but
when a genuinely 2D path has most of its real chemistry concentrated late/
sharply along the path (unlike alanine dipeptide's smoothly-varying
dihedral change), a simple, evenly-spaced per-coordinate linear schedule
(the same thing a relaxed scan already does) can be the more robust choice
-- check the raw, pre-FENEB band's own energies/spacing either way before
trusting the result.

## Result

Force constant 200 kJ/mol/Angstrom^2 (both RCs, unweighted -- same lesson
as tutorial 2 about not under-scaling distance-based force constants),
10 outer iterations, 500 eq + 1500 production steps/image/iteration.

Barrier: **40.3 kJ/mol (9.6 kcal/mol)**, smooth monotonic profile peaking
at image 10 (RC ~ 2.2, 2.2 A, close to the scan's own saddle region of
2.11/2.21). Lower than the scan's potential-energy barrier (96 kJ/mol) --
expected direction (FENEB gives the 300 K free energy, not a 0 K
potential-energy number), though the last few images (11-14, past the
transition state) show some mean-vs-target mismatch (the system relaxing
toward product faster than the k=200 restraint fully holds it at each
intended point) -- a secondary, smaller caveat on the exact barrier value,
not on its qualitative shape.
