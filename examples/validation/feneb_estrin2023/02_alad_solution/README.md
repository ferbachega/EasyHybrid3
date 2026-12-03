# Case 2: alanine dipeptide in aqueous solution

Paper: Semelak et al. 2023, section 3.2. Same molecule and (phi, psi) RCS as
case 1, now with explicit TIP3P solvent (paper: 1469 waters; here: a 10 A
cubic padding around the solute, OPLS-AA + TIP3P, no counter-ions needed
since the solute is neutral).

Pipeline (each step a script here):

1. `01_solvate.py` -- notes on how `bALA_solvated` was built (terminal
   `solvate` command on the case-1 vacuum system) and equilibrated (heating
   0->300 K, then a short NPT run to relax the box density) -- mirrors the
   paper's own section 2.3.1 protocol, shortened (20 ps heating + 10 ps NPT
   here vs the paper's 100 ps + 50 ps) since exact density equilibration
   precision is not the point of this check.
2. `02_locate_extremes.py` -- re-locate the C^I/C^II minima *in solution*:
   unlike case 1 (cheap enough for a full 2D scan), with ~700 explicit waters
   a brute-force relaxed scan is not worth it. Instead, each extreme is
   relaxed directly with a short biased MD + steepest-descent loop at the
   case-1 vacuum (phi, psi) values as the initial reference (the paper's own
   method for extremes, generalized to free-energy space -- see its section
   2.2.2), confirming a true new local minimum (gradient drops to ~0) rather
   than assuming the vacuum values carry over unchanged.
3. `03_feneb_run.py` -- the FENEB band itself, same RC1/RC2 (phi, psi)
   construction as case 1, with the solvated system, started from C^I.

Target from the paper: barrier 6.6 kcal/mol (both 10 ps and 200 ps MD, after
100 optimization steps), 7.3/7.6 kcal/mol after only 10 steps -- i.e. cases
1 and 2 have a SIMILAR, not identical, barrier (6.6 vs 7.9-8.0): the point of
this case is less about an exact number and more about the method handling a
system with many more (solvent) degrees of freedom and noisier gradients
(the paper's own Figure 8 shows visual convergence only by ~150 ps of MD,
vs ~10 ps for the vacuum case) without otherwise changing.

Status: solvation + equilibration (step 1) started; extremes/FENEB (steps
2-3) follow the same pattern as case 1 once that finishes.
