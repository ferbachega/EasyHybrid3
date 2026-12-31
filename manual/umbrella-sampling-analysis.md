# 24. Umbrella sampling analysis

An umbrella sampling run ([chapter 21](umbrella-sampling.md)) gives, for each window, the values of the
reaction coordinate (RC) sampled under a harmonic restraint. Two tools turn them into results:

| Tool (menu **Analysis**) | What it does |
|---|---|
| **WHAM** | pDynamo's WHAM: the potential of mean force (PMF) in 1D or 2D, optionally with bootstrap errors |
| **Umbrella Sampling Browser...** | checks the windows (overlap, drift, coverage), computes the PMF and its convergence, finds the lowest-barrier path in 2D, and loads or exports the structures of the windows |

Use the Browser first: a PMF is only as good as the overlap between the windows, and WHAM returns a
smooth curve even when the windows are disconnected.

The examples use the SN2 reaction Cl⁻ + CH₃Br (AM1, 31 windows, k = 600 kJ mol⁻¹ Å⁻²) of the
tutorial of [chapter 30](tutorial-umbrella-sampling-runs.md).

## 24.1 The files of a run

**Simulate → Umbrella Sampling** writes one folder per run, `<name>_umb_sam/`:

| Item | Content |
|---|---|
| `output.log` | the run parameters: temperature, RC atoms, number of windows, k, step |
| `data_collection/window{i}[_{j}].ptRes` | the RC at every saved step of the data collection, with the target x₀ and force constant k of the window |
| `data_collection_traj/window*.ptGeo` | coordinates of the data collection |
| `equilibration/window*.ptGeo` | coordinates of the equilibration |
| `optmization.ptGeo/frame*.pkl` | the starting structure of each window |
| `wham/*_pmf.log` | PMFs written by the WHAM tool |

Windows are named `window{i}` in 1D and `window{i}_{j}` in 2D; the Browser calls them `w{i}` and
`w{i},{j}`. Only the data collection enters the analyses; the equilibration is discarded.

### Which data each analysis uses

| Analysis | Source |
|---|---|
| RC distributions, mean, std, drift, deviation from the target (σ) | `data_collection/window*.ptRes` |
| Overlap of neighbours, coverage (2D) | `data_collection/window*.ptRes` |
| *WHAM computed here*, convergence by halves and quarters | `data_collection/window*.ptRes` |
| Target x₀ and force constant k of each window | `header.pkl` of each `.ptRes` (pDynamo's restraint models) |
| Loading structures (one object per window, a trajectory, representative frames) | `data_collection_traj/window*.ptGeo` (or `equilibration/`, `optmization.ptGeo/`) |
| *pDynamo WHAM* PMF | the `*_pmf.log` file written by **Analysis → WHAM** |

The `.ptRes` folder is pDynamo's restraint trajectory: the value of the RC at every step of the data
collection (the `trajectory_frequency_dc_ptRes` of the run, 1 by default), stored in pieces
`block0.pkl`, `block1.pkl`, ... with the restraint models in `header.pkl`. The Browser joins the
pieces in order, as pDynamo's `SystemRestraintTrajectoryDataHandler` does for its WHAM, so both
read exactly the same samples. These `block*.pkl` files are only how pDynamo splits the file; they
are not the *blocks* of the convergence test, which are the halves and quarters of the samples of
each window.

The saved trajectories hold one frame every `trajectory_frequency_dc_ptGeo` steps (100 by default)
and enter no statistics. The only link is the representative frame of a window: frame m matches
sample m × 100 of the `.ptRes`, and the frame whose sample is closest to the target is chosen.

pDynamo writes the restraint energy as E = k (x − x₀)², without a factor ½; every formula in this
chapter uses that convention. The RC is in Å for distances and combinations of distances, and in
degrees for dihedrals.

## 24.2 WHAM

![WHAM Analysis](figures/umbrella/19_wham_browse_button.png)

1. **System**: the system of the run; its summary is written to the log.
2. **PMF type**: *1D* or *2D*; **Bins [RC1]** (and **Bins [RC2]** in 2D) set the grid of the PMF.
3. **Log frequency**, **Maximum iterations** and **RMS Gradient Tolerance** control the
   conjugate-gradient solution of the WHAM equations (pDynamo `WHAM_ConjugateGradientMinimize`).
4. **Temperature**: the temperature of the run (K).
5. **Bootstrap errors** and the number of resamples: the standard error and 95 % interval of the
   PMF by bootstrap resampling (pDynamo `WHAM_Bootstrapping`). Each resample repeats the WHAM
   solution, so this multiplies the time.
6. **Add trajectory block**: choose the `data_collection` folder(s) of the run. Several blocks (for
   example runs that extend the RC range) can be combined; uncheck a block to leave it out.
   **Clear list** empties the list.
7. **Log file** and **Working Folder**: where the results go. **Browse Windows...** opens the
   chosen run in the Umbrella Sampling Browser.
8. **Run**.

The result opens in plot windows: in 1D the histograms of the windows and the PMF, in 2D the PMF
map. The histograms are drawn as probability densities (counts / samples / bin width), so the
windows can be compared with one another and with the distributions of the Browser. Each window
keeps its own 360-bin grid, so their curves are finer than the Browser's common 120-bin grid. The
`.dat` files keep the raw counts. When neighbouring windows do not overlap (1D), the final message
warns that the PMF between them is not determined by the data (section 24.5). Moving the mouse over a plot shows the values in the status bar of the window; clicking a
curve of the histograms names its window. The files are written in the working folder:
`<log file>_pmf.log` (x, F; or x, y, F in 2D), the histogram of each window (`<log file>_window*_histogram.dat`, 1D), `<log file>_pmf_errors.log` with
bootstrap, and in 1D the two plots as PNG.

## 24.3 The Umbrella Sampling Browser

![Umbrella Sampling Browser: the window map of the 1D SN2 run](figures/umbrella/01_map_1d.png)

Open it from **Analysis → Umbrella Sampling Browser...**, or with **Browse Windows...** in the WHAM
window. At the top:

| Control | What it does |
|---|---|
| **Folder** / **Browse...** | the `<name>_umb_sam` folder. The line under it summarizes the run: dimension, windows (and missing ones), temperature, samples and frames per window, RC atoms, start, step and k |
| **System** | the system the run was made on. Loaded frames become new objects of this system, so it must have the same atoms |
| **Coordinates** | the frames loaded: *Data collection*, *Equilibration* or *Initial structure* |
| **Stride** | every n-th frame of each window, for loading and exporting |
| **PMF** | the PMF of the free-energy views: a WHAM file of the run (`wham/..._pmf.log`) or *WHAM computed here* (section 24.5) |
| **Energy** | kJ/mol or kcal/mol |

On the left, the list of views (*Windows*, *Diagnostics*, *Free energy*), the **Selected windows**
and the **Load / export the selected windows** buttons. On the right, the plot, with **View**,
**Color by** (window map), **Colors** (the palette of the maps), **Export Image...** and **Save
Table...**, and the **Table** and **Details** tabs.

Two quantities appear in every view:

- the **restraint width** σₖ = √(k_B T / 2k): the standard deviation of the RC in a window on a
  flat surface, the narrowest a window can be (0.050 Å for k = 500 at 300 K, 0.025 Å for k = 2000);
- **neighbours**: consecutive windows along the RC; in 2D, (i, j) with (i+1, j) and with (i, j+1).
  WHAM joins the free energies of two windows only through the RC values both visited.

## 24.4 Diagnostics

### Window map

*View → Windows → Window map.* One cell per window (a strip in 1D, a matrix in 2D), colored by the
metric chosen in **Color by**: number of frames, deviation (|mean − target| / σₖ), drift, RC spread,
lowest overlap with a neighbour, or PMF at the target. The text names the windows with an overlap
below 0.03 or a deviation above 3. The **Table** lists every window: target, mean RC, std, drift,
deviation, lowest overlap, samples and frames. The map is also where windows are selected.

### RC distributions and overlap

![RC distributions of the 1D SN2 run](figures/umbrella/02_distributions_1d.png)

*Diagnostics → RC distributions and overlap* (1D) draws the normalized histogram of the RC of each
window on a common grid. The **overlap** of two neighbours is Σ min(p, q) over the bins: 1 for
identical distributions, 0 for disjoint ones. Healthy runs have 0.1–0.4 between all neighbours.
Below **0.03** (centres more than about 4.3 σ apart) a pair is marked **LOW**: the windows meet
only in the tails of their distributions.

On a flat surface, windows Δ apart with force constant k overlap by erfc(Δ / (2√2 σₖ)); plan for
at least 0.2. For example, Δ = 0.1 Å with k = 4000 gives at most 0.005; Δ = 0.05 Å with k = 2000
gives about 0.3.

### Overlap between neighbours

![Overlap between neighbours](figures/umbrella/03_overlap_1d.png)

One bar per pair in 1D (red below 0.03); in 2D three maps: the lowest overlap of each window, the
overlap along RC1 and along RC2. One low pair splits the PMF in two pieces whose relative height
WHAM cannot fix. Isolated low pairs need a window between them; low pairs everywhere, a smaller
spacing or a softer k; low pairs at the barrier only, a smaller spacing (see the next view).

### Mean RC against the target

![Mean RC − target](figures/umbrella/04_mean_vs_target_1d.png)

For each window: the mean and std of the RC, the **deviation** |mean − x₀| / σₖ and the **drift**
(mean of the second half − mean of the first half). Where the PMF has a slope F′ across the window,
the mean moves downhill by F′ / 2k, so the deviation measures that slope: deviation =
|F′| / √(2k k_B T). Above about 3, the window slides away from its target and leaves a gap; this
happens at transition states, where both windows next to the top are pushed downhill. A drift
comparable to the std means that something was still changing: short equilibration, a slow side
chain or water, a change of basin. In 2D the view draws an arrow from each target to its mean (red
above 3).

### RC along the run

![RC along the run](figures/umbrella/06_rc_series_1d.png)

The RC at every saved step of up to 8 selected windows, with the targets dashed (the middle window
when nothing is selected).

| Pattern | Meaning |
|---|---|
| fast noise around a constant level | a well-behaved window |
| a slow trend at the start, then flat | equilibration too short |
| jumps between two levels | two basins, not converged |
| a constant level far from the target | the restraint is too weak for the local slope |

### Coverage of the RC space (2D)

![Coverage of the RC plane of the 2D SN2 run](figures/umbrella/13_coverage_2d.png)

All samples of all windows on one 80 × 80 histogram (log₁₀ of the counts; grey = no sample), with
the targets as black dots and the selection in red. The PMF is unknown in grey bins. Empty bins at
the edges are expected; holes between targets are not, and a hole on the reaction path means its
barrier is not measured.

## 24.5 Free energy

### Where the PMF comes from

**PMF** offers the files written by the **WHAM** tool, read as they are, or **WHAM computed here**:
the Browser solves the WHAM equations (Kumar et al., 1992) by iteration on the RC samples of the
data collection, on 100 bins (1D) or 60 × 60 (2D) over the sampled range, until the window free
energies change by less than 10⁻⁶ kJ/mol. Empty bins stay empty. It takes a few seconds in 1D and
about 20 s in 2D, in the background.

**When the two PMFs agree.** On the same data, with the same bins and temperature, the two WHAM
solutions agree within 0.01 kJ/mol. This was checked on three runs of the case studies: bALA (20
windows), chorismate mutase with k = 600 (32 windows) and with k = 2000 (64 windows). They differ
when **neighbouring windows do not overlap**. WHAM joins two windows only through the RC values both
sampled; across a gap the relative height of the two pieces is not determined by the data, and
each program settles it its own way. pDynamo minimizes to a gradient tolerance; the Browser
iterates the self-consistent equations. The two curves then differ, possibly by tens of kJ/mol.
For example, a chorismate mutase run with 30 windows 0.1 Å apart and k = 4000 (σ = 0.018 Å) gave a
barrier of 184 kJ/mol with pDynamo's WHAM and 167 kJ/mol here. Its overlaps were all below 0.03, so
neither value is a result. Both the WHAM tool and the *PMF and windows* view now warn when
neighbours do not overlap. The remedy is in the run, not in the analysis: more windows, or a
smaller k (section 24.4, *RC distributions and overlap*).


### PMF and windows

*Free energy → PMF and windows*: in 1D the PMF with the value at each target (black) and the
selected windows (red); the summary gives the barrier as the maximum minus the minimum over the
sampled range (the real barrier only when the reactant minimum and the top are both inside it). In
2D the PMF map with the targets. A click near a target selects or unselects that window.

A smooth PMF says nothing about the overlap: read this view together with the diagnostics.

### Convergence

![Convergence of the 1D SN2 run](figures/umbrella/07_convergence_1d.png)

**Compute** runs the WHAM of the Browser on all samples, on the first and second half of each
window and, in 1D, on each quarter. In 1D, *Halves* plots the three PMFs, with the largest
difference between halves in the title, and *Quarters* the four blocks; in 2D four maps (the
difference of the halves, and the PMF of all data and of each half), with the mean difference
within 30 kJ/mol of the minimum.

- Quarters scattered with no order: statistical noise; the error of the full PMF is about half the
  difference of the halves. 1–2 kJ/mol at the barrier is good.
- Quarters moving steadily in one direction: the system was still relaxing. Longer sampling does
  not fix that; run a longer equilibration and check the drift.

The halves only see changes that happen during the run: a slow motion that never happens leaves
them identical. Independent runs from different starting structures are the stronger test.

### Lowest-barrier path (2D)

![Lowest-barrier path on the 2D PMF of the SN2 run](figures/umbrella/15_path_2d.png)

The path between two cells whose highest point is as low as possible (through the free-energy
saddle), following the valley floor among paths with the same top. By default it goes from the
global minimum to the lowest cell at least 30 % of the grid diagonal away; **Set start** and **Set
end** then a click on the PMF choose the ends. *Path on the PMF* draws it, *Profile along the path*
gives the PMF against the path length and the barrier, and the summary gives the RC of the saddle.
**Use these windows** selects the windows along the path, in order.

## 24.6 Selecting, loading and exporting windows

**Selecting.** Click windows in the window map or near their targets on the PMF; a second click
unselects. The order of the clicks is kept: it is the order of the frames when loaded. **Clear**,
**All**, **Range** (1D: every window between the first and last selected), **Row** / **Column**
(2D: the windows with the same RC1 / RC2 index as the last one). A double-click on a window row of
a table loads that window; on a pair row, selects both windows.

**Loading** (new objects of the **System**, from the **Coordinates** with the **Stride**):

| Button | Result |
|---|---|
| **One object per window** | one object per window, with all its frames |
| **One trajectory (windows in order)** | one object with the frames of all the selected windows, in selection order |
| **Representative frames (one per window)** | one object with one frame per window: a movie along the RC |

The representative frame of a window is the frame whose RC is closest to the target (each RC scaled
by the window's std); frame 0, the starting structure, is skipped. For the equilibration and
initial structures it is the first frame. It is one snapshot, not an average: for a transition
state, look at several frames of the windows at the top.

![Representative frames along the RC](figures/umbrella/08_representative_frames.png)

**Export...** writes the representative frames or all frames of the selection; the format follows
the extension: `.dcd` (one trajectory), `.xyz` (one multi-frame file) or `.pdb` (one file per
frame).

## 24.7 Checklist

| Step | View | Pass | If not |
|---|---|---|---|
| 1 | Window map, lowest overlap | no window below 0.03 | more windows or a smaller spacing where it fails |
| 2 | Mean RC against the target | deviation ≤ 3; small drift | smaller spacing at the barrier; longer equilibration |
| 3 | RC along the run (bad windows) | stationary series | longer equilibration; check for two basins |
| 4 | Coverage (2D) | no holes on the path | windows in the holes |
| 5 | PMF and windows | minima and top inside the sampled range | extend the RC range |
| 6 | Convergence | halves agree, no trend in the quarters | longer data collection, or longer equilibration |

Steps 1–3 need only the restraint data and can be checked before any WHAM.

## 24.8 Limits

- The bins of the overlap, coverage and WHAM of the Browser are fixed; very narrow windows on a
  wide RC range fall into few bins.
- The overlap sees only the RC: two windows can overlap in the RC and still differ in a slow
  orthogonal coordinate.
- The bootstrap of the WHAM tool treats every sample as independent: with correlated MD samples it
  underestimates the error, and it cannot see slow systematic changes. The halves test complements
  it.
- The temperature comes from `output.log` (300 K when missing).
- The lowest-barrier path is a path on the grid of the PMF; its saddle is only as precise as the
  bin size.
