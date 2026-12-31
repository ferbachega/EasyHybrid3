# 15. Running jobs: the Process Manager

The simulations of the **Simulate** menu (energies, optimizations, dynamics, normal modes, scans,
paths, umbrella sampling) run as **jobs**, each in its own process, so EasyHybrid stays usable while
they run. A job works on a copy of the system made when **Run** is pressed: changing the system
afterwards does not change the running job.

## 15.1 Starting a job

Every simulation window has the same parts:

- **Coordinates**: the object (and, where asked, the frame) whose coordinates start the job. The
  default is the last object of the active system.
- the parameters of the method;
- the output: the **Working Folder** and the name of the job (a trajectory or log name, made of the
  system number, name, tag, model and job type, for example
  `4-MolSys_AMBER_PM6_QC24_geo_opt`). **Save Trajectory** writes the frames (pDynamo `.ptGeo`
  folders, or DCD, mdcrd or xyz where offered) every **Trajectory Frequency** steps.
- **Export Script** (scans, NEB, umbrella sampling): writes a Python script with the same settings,
  to run the job outside EasyHybrid (for example on a cluster).

The working folder of a system is set when the system is created, and changed with **System →
Change Working Folder...** or from the menu of the system in the Objects tree.

## 15.2 The Process Manager

![Process Manager](figures/jobs/process_manager.png)

**Process Manager** in the toolbar lists the jobs of the session:

| Column | Content |
|---|---|
| **id**, **System Name**, **Tag** | the job number and its system |
| **Job Type**, **job** | the kind of simulation and the name of the job |
| **Potential** | the energy model (force field, QC method) |
| **Status** | *Running...*, *Finished*, *Finished (not converged)*, *Error!*, *Aborted* |
| **Started**, **Ended** | the times |

**System** shows the jobs of one system or of all of them. *Right-click* a job (several can be
selected with <kbd>Ctrl</kbd> and <kbd>Shift</kbd>):

| Item | What it does |
|---|---|
| **View Log** | opens the log of the job |
| **Import Data...** | opens **Import Data** filled in with the results of the job (section 15.3) |
| **Rerun** | runs the job again with the same settings |
| **Abort** | stops a running job |
| **Remove** | removes the selected jobs from the list, after a confirmation (running jobs are skipped; the files stay on disk) |
| **Clear List** | clears the whole job history, after a confirmation |

The Status panel at the bottom of the main window also reports the start and the end of each job.

## 15.3 Results

When a job finishes, the *Finished!* message opens:

- most jobs (optimizations, dynamics, TS searches) add their **final structure** as a new object of
  the system, named after the job type (for example `Geometry_Optimization_3`);
- **Import...** in the message opens **Import Data** ([section 5.3](systems-and-files.md#53-adding-results-import-data))
  with the trajectory and the log of the job already chosen: the frames of a dynamics or the
  structures of a scan, with their energies, ready for the PES Analysis or the trajectory tools.

A job that reaches its maximum number of steps without converging is reported as *Finished (not
converged)*, with the last values in the message and the log: its structure is not a converged
minimum (or saddle point).

## 15.4 Logs and files

Each job writes a log (`output.log` or `<name>.log`) in its folder, with the summary of the
system, the parameters and the progress of the method; the energies of scans and umbrella sampling
windows are read back from it. The folders of a job:

| Job | Folder |
|---|---|
| geometry optimization, TS search, dynamics | `<name>.ptGeo/` (trajectory) and the log |
| normal modes | `<name>/mode<k>.ptGeo/` with a `frequency.log` each |
| 1D and 2D scans | `<name>.ptGeo/frame<i>[_<j>].pkl` and `output.log` |
| umbrella sampling | `<name>_umb_sam/` ([section 24.1](umbrella-sampling-analysis.md#241-the-files-of-a-run)) |

The appendix *Files and folders* ([appendix A](files.md)) describes them all.

## 15.5 The log window: plots of the job

A double click on a job (or **View Log**) opens its log in a window with tabs:

- **pDynamo**: the log of the job.
- **ORCA** or **xTB**: the log of the QC program, when the job used one.
- **Plots**: what the log says, as a summary and graphs.
- **ORCA plots** or **xTB plots**: the files of the QC program next to the log.

The plot tabs are built when first opened, so the log appears as fast as before. **Refresh**
reads the log again, for a job that is still running. **Save Image...** under each graph writes
it as PNG or SVG.

| Job | Summary | Graphs |
|---|---|---|
| Geometry optimization | status of the minimizer (converged or why not), iterations, final energy, change from the start, final RMS gradient | energy and log₁₀ RMS gradient per iteration; the energy terms of the last evaluation |
| Molecular dynamics | time and points; means ± std of temperature, total and potential energy (and pressure, volume) over the last 4/5 of the run; drift of the total energy | energies; temperature; pressure and volume when present |
| Relaxed scan (1D) | barriers (local maxima), local minima, highest point, first → last | energy profile |
| Relaxed scan (2D), 2D energy refinement | grid, lowest and highest cells, barrier and top of the lowest-barrier path between the two minima, reaction energy | energy map with the path (white), its ends (black) and its top (red) |
| Nudged elastic band | images, highest image, barrier from the first image, last − first, largest RMS gradient of the inner images | energy along the path (arc length); RMS gradient of each image |
| Umbrella sampling (1D) | lowest overlap of neighbours, pairs below 0.03, windows more than 3 σ from their targets, verdict | overlap of each pair (line at 0.03); deviation of each window (line at 3) |
| Normal modes | number of frequencies, imaginary ones (below −20 cm⁻¹), lowest real frequency | frequencies, with the IR intensities when computed |
| ORCA files | calculations found, last energy, span of the energies, cycles of the last SCF, last HOMO–LUMO gap | energy of each calculation (relative); log₁₀ \|ΔE\| of the last SCF per cycle |
| xTB files | calculations found, last energy, span, range of the HOMO–LUMO gap | energy of each calculation (relative); HOMO–LUMO gap |

In scans every point has its own QC file (`frame<i>[_<j>].xtb.out`), so the QC graphs follow the
scan point by point: jumps of the energy or of the gap mark points where the QC calculation changed
state. The barriers and the 2D path use the same analysis as the PES Analysis window and the
`pes` command ([chapter 23](pes-analysis.md)). For umbrella sampling, the
[Umbrella Sampling Browser](umbrella-sampling-analysis.md) gives the full diagnostics.

