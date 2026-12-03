# FENEB validated against this project's own tutorials/case studies

Different from `../feneb_estrin2023/` (which reproduces the Semelak et al.
2023 paper's own validation examples): this folder checks FENEB against the
reference numbers already published in this project's own
`examples/tutorials/` PDFs (relaxed scans, NEB, umbrella sampling) --
systems and numbers the user already trusts, giving independent targets to
compare FENEB's own free-energy barrier against.

Order (cheapest to most expensive, per the user's own request):
tutorial 2 (SN2) -> tutorial 3 (Diels-Alder) -> tutorial 5 (cyclohexane NEB)
-> tutorial 8 (LinB enzyme) -> case study 2 (chorismate mutase). Case study
3 (beta-phosphoglucomutase) skipped: its own `.pkl` is not in this project's
repository.

| # | System | Reference (scan/NEB) | FENEB barrier | Status |
|---|---|---|---|---|
| Tutorial 2 | SN2 gas phase, Br-+CH3Cl, PM6 | 37.0 kJ/mol (scan) | **20.8 kJ/mol** | done |
| Tutorial 3 | Diels-Alder, PM6, 2D | 96.0 kJ/mol (scan) | **40.3 kJ/mol** | done |
| Tutorial 5 | Cyclohexane chair<->twist-boat, DYFF | 59.1 kJ/mol (NEB) | - | next |
| Tutorial 8 | LinB enzyme SN2 step, AM1/AMBER | ~70-85 kJ/mol (scan/US) | - | pending |
| Case study 2 | Chorismate mutase, PM6/AMBER | 108.3 kJ/mol (scan) | - | pending |
| Case study 3 | beta-Phosphoglucomutase | 22.5 kJ/mol (scan path) | - | **skipped: .pkl not in repo** |

See each `tutorial_NN_*/README.md` for details, including two real,
documented limitations found along the way (both already worked around):

1. **Mass-weighted `multiple_distance` restraints dilute the effective
   force constant** (tutorial 2): a restraint on a mass-weighted linear
   combination is only as stiff, in real units, as `k*sigma^2` per bond --
   much weaker than `k` alone suggests. Fixed by dropping mass-weighting
   for FENEB's own per-image restraint (even when the paper/tutorial's own
   *scan* used it) and calibrating `k` directly in real Angstrom units.
2. **`GrowingStringInitialPath` can badly clump images for a genuinely 2D
   path** whose real chemistry happens late/sharply along the path
   (tutorial 3's Diels-Alder, unlike case 1/2's smoothly-varying ALAD
   dihedral change) -- 3+ consecutive images collapsing together makes the
   band's own tangent/spring-force correction numerically unstable (a
   near-zero vector being normalized), and running more iterations does not
   fix it. Fixed by building the initial band as a uniformly-spaced linear
   interpolation instead (the same thing a relaxed scan already does),
   loaded via `input_type=1` instead of `input_type=3`.

General, cross-cutting finding: **force constants and timesteps are not one-
size-fits-all** -- a setting that works for alanine dipeptide's dihedral-
based band (case 1/2) was not automatically right for a gas-phase, light-
atom, stiff distance-based system (tutorial 2's first few attempts): check
the raw initial band's own energies/spacing, and the sampled std vs window
spacing, before trusting a run's barrier.
