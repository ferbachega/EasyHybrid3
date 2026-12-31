# E. Tutorial: metadynamics on a distance

**You will learn** how to run metadynamics on the distance between two atoms with EasyHybrid, how the hill parameters change the result, and how to tell a converged free energy from one that is still growing. The example is the cyclohexane DYFF system (atoms 1 and 4, 0-based; the distance is about 2.5 Å in the unbiased run), T = 300 K, timestep 1 fs.

## E.1 The principle, in four lines

  - Choose a **collective variable**: here the distance *s* between two atoms.
  - Every *pace* steps a Gaussian hill of height *h* and width *σ* is deposited at the current distance. The bias is the sum of all hills, and it pushes the system out of the wells it has visited.
  - In the long run the bias is minus the free energy: *F(s) ≈ −V(s)*. The well-tempered variant shrinks each new hill (bias factor γ) and gives *F = −(γ/(γ−1))V*.
  - The free energy is reliable when the bias **stops growing** where the system has already been: a bias that keeps rising means the run is too short.

The equations are in [chapter 33](metadynamics.md).

## E.2 Step by step in EasyHybrid

1.  Load the system (**File > Open**). Metadynamics runs on the active system.
2.  Open **Simulate > Metadynamics...**. Set **Collective variable** to *Distance*, and **Atoms** to `1, 4` (0-based indices). Set the **Hill width sigma** to **0.08 Å**, the **Hill height** to **1.5 kJ/mol**, the **Pace** to **25 steps**, the **Steps** to **20000** (20 ps at 1 fs), the **Time step** to **0.001 ps** and the **Temperature** to **300 K**. The other variables are chosen in the same window, from the same list.
3.  Name the run *tut_constant* and leave **Well-tempered** unchecked: every hill has the same height. Press **Start**. The job appears in the Process Manager, like any simulation.
4.  When the job finishes, press **Show results**. The window plots the free energy along the distance (from `fes.dat`) and the distance at each hill (from `hills.dat`).
5.  Repeat with the name *tut_wt* and **Well-tempered** checked (γ = 8). Start, wait, and press Show results again.

![Figure T4. The Metadynamics window with the default values of the example. The intro line states the equations; the hint below the inputs gives the typical ranges of σ, the height and the pace.](figures/tutorial/metad_01_window.png)

![Figure T5. Constant height (1.5 kJ/mol), 20 ps. The distance spreads from 1.7 to 3.5 Å (standard deviation 0.45 Å), and the free energy at the edges is about 171 kJ/mol: the bias is still growing (132 kJ/mol at the last hill). This run is not converged, even though its profile looks complete.](figures/tutorial/metad_02_constant_results.png)

![Figure T6. The same run well-tempered (γ = 8). The hills shrink to 0.08 kJ/mol, the bias settles at 52 kJ/mol, and the distance spreads from 1.9 to 3.1 Å (standard deviation 0.24 Å). The free energy edges are about 62 kJ/mol, and the bottom is at 2.45 Å, where the unbiased run also sits.](figures/tutorial/metad_03_wellTempered_results.png)

**Reading the plots.** The top plot is the free energy: its minimum is the most populated distance, and its edges are where the bias has filled the wells. The bottom plot is the distance at each hill: a well-explored run covers the range of the plot evenly, and a run that drifts to one side has not converged.

Checked against unbiased MD, over the distances both runs sample, the well-tempered free energy agrees with the histogram of an unbiased run to 0.82 ± 0.19 kJ/mol (5 seeds), the constant-height run to 1.15 ± 0.43 kJ/mol.

## E.3 How to judge a result

1.  **Does the bias stop growing?** Check the bias at the last hill (in `hills.dat`). A constant-height run keeps growing (132 kJ/mol here); a well-tempered run settles.
2.  **Is the sampling wide enough?** The hill distances must cover the wells you care about. If they do not, the barrier is not explored.
3.  **Is the free energy consistent?** Compare with an unbiased MD histogram over the distances both runs sample.
4.  **Are the parameters sensible?** σ should be a fraction of the well you want to resolve (here 0.08 Å in a well about 0.5 Å wide). A height that is too large makes the bias noisy; a pace that is too short makes many hills in one place.
5.  **Repeat with other seeds**: the spread across seeds is the uncertainty of the free energy. Five seeds gave 0.24 ± 0.002 Å in the distance spread for the well-tempered run.

## E.4 The output files

Each run writes `<name>/hills.dat`, `<name>/fes.dat` and the trajectory `<name>.ptGeo` in the working folder. The Metadynamics window reads them from the last run it started.

## E.5 Exercises

  - Run the well-tempered case with **γ = 4** and with **γ = 20**. How does the spread of the distance change?
  - Halve σ to 0.04 Å. Does the free energy become noisy? How many hills are needed to fill a well?
  - Run plain MD (height 0) with the same seed. Compare its distance spread with the biased runs.
  - Extend the well-tempered run to 60000 steps and check whether the bias at the last hill has settled.

## E.6 Pitfalls

  - **Too short**: a bias that still grows gives a free energy that is not an estimate yet (the constant-height run above).
  - **Wrong collective variable**: the hills only push along the distance. If the slow motion is an angle or a torsion, the run will not explore it.
  - **Seeds**: one run is one sample. Report the spread over seeds.
  - **Units**: σ is in Å, the height in kJ/mol, the time step in ps. The window and the API use the same units.

See also the [MBAR tutorial](tutorial-mbar.md) and [chapter 33](metadynamics.md).

