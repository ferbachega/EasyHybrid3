# 21. Umbrella sampling

Umbrella sampling gives the free energy (the potential of mean force, PMF) along one or two reaction
coordinates. The RC range is split into **windows**; in each window a harmonic restraint holds the
RC near a target value while a molecular dynamics samples the rest of the system. WHAM then joins the
windows into one PMF. Each window must overlap its neighbours: the RC values sampled by consecutive
windows must have a good part in common.

**Simulate → Umbrella Sampling** (toolbar) sets up and runs the windows; **Analysis → WHAM** and the
**Umbrella Sampling Browser** analyze them ([chapter 24](umbrella-sampling-analysis.md)).

![Umbrella Sampling](figures/simulations/umbrella_sampling.png)

## 21.1 Input and reaction coordinates

**Input Type**:

| Type | Windows start from | Runs |
|---|---|---|
| **From Coordinates (sequential)** | one structure (**Coordinates**): the first window starts from it, and each next window from the end of the previous one, after moving the restraint by one step | one window after the other |
| **From Trajectory (parallel)** | the structures of a scan (its `.ptGeo` folder, 1D or 2D): one window per frame, its target being the RC value measured in that structure | several windows at once (**Number of CPUs**) |
| **From Multi-frame Object (parallel)** | the frames of an object of the session (**Coordinates**): a scan, a NEB path or an imported trajectory. They are written as `frame<i>.pkl` to `<Name>_input_frames/` in the working folder, and the run goes on as **From Trajectory**. 1D only | several windows at once (**Number of CPUs**) |

The parallel input is the usual one: run a relaxed scan first ([chapter 19](scans.md)), check it in
the PES Analysis, then start one window from each of its structures.
**From Multi-frame Object** does the same without a folder: any object with several frames gives
one window per frame, for example the images of a NEB path, or a scan imported and trimmed in the
session. A one-frame object, or a second reaction coordinate, is refused with a message (for 2D,
use the folder of a 2D scan, whose frames are named `frame<i>_<j>.pkl`).

The reaction coordinates are set as in the scans: **Advanced mode (weighted distance list)** (the
default here) or the simple shapes (distance, multiple distance, dihedral), **Reaction Coordinate 2**
for a 2D run, and **Initial Distance**, **Step Size**, **Number of Steps** and **Force Constant** for
the sequential input (the parallel input takes the targets from the structures of the scan).

**Force constant and spacing** decide the overlap ([section 24.4](umbrella-sampling-analysis.md#244-diagnostics)):
on a flat surface the RC of a window spreads by σ = √(k_BT / 2k), and windows Δ apart overlap by
erfc(Δ / (2√2 σ)). Plan for at least 0.2: Δ = 0.05 Å with k = 2000 kJ mol⁻¹ Å⁻² gives about 0.3, while
Δ = 0.1 Å with k = 4000 gives less than 0.01 (windows that do not overlap; [chapter 31](tutorial-linb-sn2.md)
shows such a run and how it was fixed).

## 21.2 Optimization and dynamics

- **Optimize Geometry**: optimizes each window with its restraint before the dynamics (method,
  maximum iterations, RMS gradient tolerance). Useful with the sequential input, where each window
  starts from the previous one.
- **Molecular Dynamics**: the **Integrator** (Langevin is the usual choice), **Temperature**, **Time
  Step (ps)**, **Random Seed**, **Log Frequency**, **Temp. Scale Frequency**, and two lengths:
  - **Equilibration**: steps run first and discarded (they bring the window to its target);
  - **Data Collection**: the steps whose RC values enter WHAM.
- **Trajectory Frequency**: how often the coordinates (**ptGeo**) and the RC values (**ptRes**) of
  the data collection are saved. WHAM needs only the RC values (save them often, every 1–10 steps);
  the coordinates are for loading structures (every 100–1000 steps).
- **Type**: the **Name** and the **Working Folder** of the run.

**Export Script** writes the run as a Python script, to run on a cluster; **Run** starts it as a job
([chapter 15](process-manager.md)).

## 21.3 Output

The run writes one folder `<name>_umb_sam/` with the log, the restraint data of each window
(`data_collection/window{i}[_{j}].ptRes`), their coordinates (`data_collection_traj/`,
`equilibration/`) and the starting structures ([section 24.1](umbrella-sampling-analysis.md#241-the-files-of-a-run)).
Then:

1. **Analysis → Umbrella Sampling Browser...**: check the windows (overlap, drift, coverage) before
   trusting any PMF;
2. **Analysis → WHAM**: the PMF from pDynamo's WHAM, with bootstrap errors if wanted;
3. the Browser again: the PMF and its convergence, the lowest-barrier path in 2D, and the
   structures of the windows as objects.

## 21.4 Practical notes

- Equilibrate the whole system before (MM dynamics), and each window long enough: the drift of the
  windows in the Browser tells whether it was.
- QC/MM windows are expensive: a few ps of data collection per window with a semiempirical method
  is typical; the convergence check of the Browser (halves and quarters) says whether it is enough.
- Windows near a barrier slide downhill if the force constant is too weak for the slope there:
  use a smaller spacing rather than a softer restraint at the top.
- Dihedral coordinates are restrained periodically (the target wraps at ±180°).
