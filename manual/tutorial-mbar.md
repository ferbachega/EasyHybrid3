# D. Tutorial: MBAR free energies from an umbrella sampling run

**You will learn** how an umbrella sampling run is turned into a free-energy profile with MBAR in EasyHybrid, how to read the result, and which checks decide whether it can be used. The example is the 15-window umbrella run on the cyclohexane DYFF system (distance RC1 from 2.07 to 2.61 Å, T = 300 K). Energies are in kJ/mol, distances in Å.

## D.1 The principle, in four lines

  - Umbrella sampling restrains a distance to 15 centres, one simulation per centre. Each window samples the region around its centre, including regions the unbiased system would rarely visit.
  - Every window's histogram is shifted by its own bias, so the windows must be joined. Joining needs **overlap**: neighbouring windows must share samples.
  - **MBAR** finds one free energy per window that makes all windows consistent, using every sample (no histogram bins). The PMF is *F = −kT ln P* of the unbiased distribution *P* built from those weights.
  - The result is trustworthy only when the iteration **converged**, the windows overlap in the region you report, the error band is narrower than the feature you report, and the temperature and units are the right ones.

## D.2 Inputs: the windows of an umbrella run

EasyHybrid reads an umbrella folder with the files written by the run:

    umbrella/
      data_collection/window0.ptRes ... window14.ptRes   restraint target, force constant and sampled distance of each window
      wham/wham_pmf.log                                  WHAM result, used for comparison when present
      output.log                                         the run log

Before analysing a run, check its windows: `us_check` in the automation API (or the Umbrella Sampling Browser ([chapter 24](umbrella-sampling-analysis.md))) must pass, the window centres must be evenly spaced, and the sampled distance must stay near each centre.

## D.3 Step by step in EasyHybrid

1.  Open the main window with the umbrella run loaded, then go to **Analysis > MBAR Free Energy...**. The window opens with the folder of the current working directory. Choose the umbrella folder with **Browse...** (or type it).
2.  Keep the defaults: 100 bins for the PMF and 100 bootstrap resamples for the error band. Leave **Temperature** empty, so the temperature of the run is used.
3.  Press **Compute**. The bootstrap runs in the background: the status line says when it is done, and the window stays responsive.
4.  Read the side panel: first the **Converged** line, then the window free energies and the BAR differences of neighbours, then the highest point of the PMF and the local maxima and minima.
5.  Read the plot: the blue curve is the MBAR PMF, the dashed blue lines the 95 % bootstrap band, and the red dashed curve the WHAM result of the same run, for comparison.

![Figure T1. The MBAR window before any computation. The folder and the options are on top, the PMF plot and the summary below. The text is in English, as every string of the interface.](figures/tutorial/mbar_01_window.png)

![Figure T2. The same run with 100 resamples at the run's temperature. Converged, 105 iterations. The highest PMF point is 12.33 kJ/mol at 2.079 Å and the minimum is at 2.470 Å. MBAR and WHAM agree on the barrier within the band; on the 2.15-2.30 Å slope WHAM lies higher (see the MBAR page).](figures/tutorial/mbar_02_good_result.png)

**Reading the numbers.** The bootstrap standard error at the barrier is about 1.2 to 1.4 kJ/mol. A barrier of 12.3 kJ/mol is therefore resolved; a feature smaller than the band is not.

![Figure T3. The same windows analysed at 350 K instead of 300 K (Temperature field = 350). The window reports Converged: True (90 iterations), and the barrier rises to 14.42 kJ/mol. The convergence flag does not detect the wrong temperature: the check is the temperature of the run and a comparison with WHAM or with the run's own settings.](figures/tutorial/mbar_03_wrong_temperature.png)

This is the main lesson of the tutorial: a converged MBAR result can still be wrong. The checks are listed in section 4.

## D.4 How to judge a result

1.  **Converged**: must be True, with an iteration count far from the limit. A result with `converged: false` is not an estimate (the API reports it, and the window shows a red warning).
2.  **Temperature and units**: the temperature field must be the temperature of the simulation. A wrong value changes the scale of the PMF and is not caught by the convergence flag (case 350 K above).
3.  **Overlap**: neighbouring windows must share samples over the region you report. Look at the window histograms of the Umbrella Sampling Browser ([chapter 24](umbrella-sampling-analysis.md)); an isolated window makes the PMF unreliable there.
4.  **Error band**: compare its width at the feature you report with the feature's height. Here the band is about 1.2 to 1.4 kJ/mol at the barrier.
5.  **Agreement with WHAM**: a reference for the shape, not a test by itself. The two estimators differ by 1 to 2 kJ/mol even for the good run.
6.  **Sensitivity**: remove an end window or a middle window (in the API, the folder of a subset) and check whether the barrier moves. The good run moves by about 1.5 kJ/mol when four windows are removed.

## D.5 The output file

The result is written to `mbar/<name>_pmf.dat`: distance, PMF, standard error, lower and upper 95 % limit.

## D.6 Exercises

  - Run with **resamples = 0**: the band disappears. Does the PMF change? (It should not.)
  - Set the bins to 30 and to 300. Which features survive at 30 bins?
  - Analyse the run at 310 K. How much does the barrier move per kelvin? Compare with the 350 K case.
  - Remove windows 5 to 8 (copy the folder without them) and compare the barrier with the full run.

## D.7 Pitfalls

  - **Correlated samples**: the bootstrap assumes independent samples, and MD samples are correlated. The bands are optimistic; a block bootstrap would be more honest (not implemented).
  - **Empty bins** are shown as nan in the PMF file. Do not report a PMF across them.
  - **The reference state**: the PMF is shifted so that its minimum is zero. Only differences are meaningful.

See also the MBAR and WHAM page of the free-energy report (`report/free_energy_tools/mbar.html`) for more examples of good and bad results, and [appendix E](tutorial-metadynamics.md) for the metadynamics tutorial.

