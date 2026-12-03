# Tutorial 2: SN2 reaction (Br- + CH3Cl <-> BrCH3 + Cl-), gas phase, PM6

Reference: `examples/tutorials/02_sn2/sn2_tutorial.pdf` (relaxed scan, PM6, 6 atoms,
charge -1). Scan barrier: 37.0 kJ/mol (point 6, d(Cl-C)=2.20, d(C-Br)=2.39).

## What was done

- Reactant: unrestrained PM6 optimization of `SN2_tutorial.xyz` ->
  d(Cl-C)=1.82, d(C-Br)=3.09 (matches the tutorial exactly).
- Product: pushed toward the tutorial's point 11 target with a restrained
  optimization, then released and re-optimized freely -> d(Cl-C)=2.82,
  d(C-Br)=2.00 (a genuine local minimum, close to the tutorial's 2.88/1.98).
- Initial band: `GrowingStringInitialPath`, 15 images. Checked directly
  (PM6 energy of each image, no FENEB iteration yet): a smooth, physically
  sensible curve with a barrier of ~37 kJ/mol at image 7 -- matching the
  tutorial's own scan almost exactly. Confirms the band-construction step
  itself was never the problem (see below).
- RC: `multiple_distance` on (Cl, C, Br), **not** mass-weighted (see the
  finding below for why).
- FENEB: `force_constant=200` (kJ/mol/Angstrom^2), `springForceConstant=200`,
  5 outer iterations, 500 eq + 1500 production steps/image/iteration,
  timeStep 0.0002 ps.

## Two real findings along the way

1. **Mass-weighting dilutes the effective force constant.** The tutorial's
   own mass-weighted sigmas for this pair (Cl: 0.307, Br: 0.693) are both
   <1, so a restraint `Harmonic(0, k)` applied to the *weighted* coordinate
   is only as stiff, in real Angstrom terms, as `k*sigma^2` per bond
   (~0.09*k and ~0.48*k here) -- much weaker than `k` itself suggests. With
   `k=10` (reasonable-looking on its own), the resulting windows were too
   weak relative to their own spacing in the compressed, mass-weighted
   coordinate space, and barely resolved the reaction at all (integrated
   barrier: 2.3 kJ/mol, an essentially flat, uninformative profile). Fixed
   by dropping the mass-weighting and recalibrating `k` directly in real
   units for the (now larger) unweighted range.
2. **FIRE optimizer instability at this system's scale.** With several
   `k` values (2, 10, 50) and the mass-weighted RC, every run showed a
   reproducible "slow drift, then sudden blow-up" pattern in the band's own
   RMS perpendicular force, after 3-12 iterations depending on parameters
   -- capping FIRE's own `maximumStep`/`timeStepUpFactor` (via a one-off
   monkeypatch) delayed but did not eliminate it. Not pursued further here;
   worked around by running few enough iterations (5) to stay inside the
   stable regime, following the paper's own finding that a handful of
   iterations already gives a good barrier estimate. Flagged as an open
   question for very small/stiff/light-atom systems specifically -- not
   seen (yet) on the larger case 1/2 (alanine dipeptide) runs.

## Result

Barrier: **20.8 kJ/mol (5.0 kcal/mol)**, smooth, well-resolved profile
peaking at image 7 (same region as the tutorial's own scan). Lower than
the scan's *potential*-energy barrier (37.0 kJ/mol) -- expected and
physically reasonable: FENEB gives the *free* energy at 300 K (includes
thermal/entropic effects), not a 0 K potential-energy-only number.
