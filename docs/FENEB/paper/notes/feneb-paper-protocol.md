---
name: feneb-paper-protocol
description: "Semelak et al. 2023 FENEB paper (local PDF) and authors' MALBECC/feneb code — protocol facts needed to reproduce case 1 (ALAD vacuo)"
metadata:
  node_type: memory
  type: reference
  originSessionId: 4aa081c0-3e7c-4576-aa51-da6df27e478a
  modified: 2026-11-25T11:04:02.987Z
---

Paper PDF (submitted manuscript, no SI): ~/Documents/books/FENEB.pdf (same as ~/Downloads/FENEB.pdf).
Authors' code: https://github.com/MALBECC/feneb (branch master; Fortran + AMBER sander; tutorial/ = ALAD in vacuo).

Case 1 protocol (paper §2.3 + repo tutorial):
- RCS = Cartesian x,y,z of the 5 Ramachandran atoms, 1-based 5 7 9 15 17 (0-based 4 6 8 14 16 = union of our phi/psi atoms). No alignment/RMSD fit anywhere.
- Bias E = 0.5*kref*dx^2 (code: grad = kref*(<x>-x0); AMBER restraint_wt = kref/2). Paper: kref 500 kcal/mol/A^2 for band (tutorial uses 1000), 100 for extremes; spring 500. pDynamo k = kref/2.
- MD: AMBER14, Langevin gamma 5 ps^-1, 300 K, dt 1 fs, 10 ps per iteration with first 5 ps discarded (also 200 ps variant); force field not stated (tutorial ALAD.prmtop).
- Extremes FE-optimized first (single replica, smartstep, ftol 2.25 kcal/mol/A). Band: 15 images (tutorial), linear interpolation of RCS atoms only, other atoms copied from reactant.
- Optimizer: steepest descent from the mean: z_new = <x> + stepl*F/|F|max, stepl by |F|max (0.005/0.002/0.001/0.0001 A); uncoupled = perp step then spring-only relaxation to equal spacing (maxdist 0.001). Metric |grad_perp A|max = max over images and atoms of the atomic force norm (Fortran getmaxforce; = our atom_max) (kcal/mol/A); plateaus ~5±2, criterion 2.25 not reached. Paper barrier 7.9 (200 ps) / 8.0 (10 ps) kcal/mol after 100 steps.

Verified by reading/compiling MALBECC f1ff54f (2026-11-25): tangent, perpendicular projection and springs are PER ATOM (paper text writes full 3S space); default tangoption 0 (central, = paper eq. 6) until 2022-12-28, 1 afterwards; smartstep thresholds 11.5/2.3/0.23 kcal/(mol A) -> 0.005/0.002/0.001/0.0001 (paper text says 5/2.5); getdistrightminusleft checks only the last atom (bug); no alignment; tutorial ig=2022 fixed seed. adaptive_sampling (Ochsenfeld) works in full space, per-image step normalization, no alignment. Table: EasyHybrid3_dev/examples/validation/feneb_estrin2023/reference_code_comparison/README.md.

Implemented 2026-11-25: projection='per_atom' + MalbeccStepRule (+ tangent central) in pyFENEB; 04 script flags --projection/--step-rule/--tangent. ALAD with per_atom+code+central+align: 8.2-8.6 kcal/mol, plateau atom_max 4.9-5.3 = Fig. 4; full-space text variant gives the barrier but plateau 6.4-7.0.

Related: [[feneb-addon-status]]
