# FENEB validation tutorial: input files, scripts and results

Files of the tutorial *Free-energy paths with FENEB: three model systems*
(`docs/site/feneb_validation_tutorial.md`; the PDF is written here by `docs/site/build_site.py`).

## Inputs (`inputs/`)

| File | Content |
|---|---|
| `cyclohexane/cyclohexane_DYFF.pkl` | cyclohexane, DYFF (`dyff-1.0-eh`), NB cut-off model, coordinates = minimized chair |
| `cyclohexane/chair.pkl`, `.xyz` | the chair (DYFF minimum) |
| `cyclohexane/twistboat.pkl`, `.xyz` | the twist-boat in the chair's own atom labelling (DYFF minimum, superimposed on the chair) |
| `cyclohexane/initial_band.ptGeo` | 15-image initial band: ring carbons interpolated linearly, every image minimized with its carbons tethered |
| `alanine_dipeptide_amber/ALAD_AMBER_vacuum.pkl` | alanine dipeptide, AMBER topology of the authors' FENEB tutorial, in vacuo, no cut-off |
| `alanine_dipeptide_amber/C7eq_start.pkl`, `.xyz` / `C7ax_start.*` | the starting structures of the extremes in the authors' tutorial (MD snapshots, not minima) |
| `alanine_dipeptide_opls/ALAD_OPLS_vacuum.pkl` | alanine dipeptide, OPLS-AA (`examples/pkl/bALA_eq_OPLS.pkl`) |
| `alanine_dipeptide_opls/C7eq.pkl`, `.xyz` / `C7ax.*` | the two minima of a relaxed (φ, ψ) scan with this force field |

All atom indices are 0-based. Ring carbons of cyclohexane: 0 3 6 9 12 15. Alanine dipeptide:
φ = 4-6-8-14, ψ = 6-8-14-16; the Cartesian RCS of the paper is C4 N6 CA8 C14 N16.

**Provenance of the AMBER system.** `ALAD_AMBER_vacuum.pkl` and the two `*_start` structures are
built from `ALAD.prmtop` and the `.rst7` files of the tutorial in
[github.com/MALBECC/feneb](https://github.com/MALBECC/feneb) (Semelak *et al.*), copied to
`src/pdynamo3-eh/examples/addOns/pyFENEB/data/alad_vacuum/amber_tutorial/`. That repository has no license
file: check redistribution before publishing these files.

## Scripts (`scripts/`)

Run from this folder with `PYTHONPATH=<EasyHybrid>/src/pdynamo3-eh`. Outputs go to
`$PDYNAMO3_SCRATCH/feneb_validation_tutorial/<run>/` (or `output/<run>/` here).

| Script | What it does | Time (32 cores) |
|---|---|---|
| `make_inputs.py` | rebuilds `inputs/` from the sources above | seconds |
| `run_cyclohexane.py [--seed N]` | system 1 | ~1 min |
| `run_alad_amber.py --variant executable\|text [--no-align] [--seed N]` | system 2 (paper protocol) | 15-30 min |
| `run_alad_opls.py [--seed N]` | system 3 (dihedral RCS) | ~10-15 min |
| `scan_phi_psi.py amber\|opls` | relaxed potential-energy map E(φ, ψ) for the path figures | ~5 min |
| `collect_results.py [runs] [reference.log]` | copies the run histories into `results/` and prints the summary tables | seconds |
| `make_figures.py [folder]` | the figures of the tutorial | seconds |

The cyclohexane harmonic reference comes from `src/pdynamo3-eh/examples/addOns/pyFENEB/FENEBCyclohexaneHarmonic.py`.

## Results (`results/`)

The per-iteration histories (`*.json`) and (φ, ψ) maps (`*.npz`) the figures are made from.
