# 23. PES analysis and energy refinement

A relaxed scan ([chapter 19](scans.md)) or any trajectory with energies gives a potential energy
surface (PES): an energy profile in 1D, a map in 2D. **Analysis → PES Analysis** shows these data
next to the 3D view, finds paths and barriers, and moves the 3D view to the structure of each point.
**Analysis → Energy Refinement** recomputes the energies of a scan or trajectory with another
method, for example a scan made with AM1 refined with a DFT or xTB single point at each structure.

![PES Analysis of a 2D scan, with the lowest-barrier path and the saddle point](figures/pes/pes_2d.png)

## 23.1 Data for the PES Analysis

The PES Analysis reads the energies imported with an object: a scan or other job imported with its
`output.log` ([section 5.3](systems-and-files.md#53-adding-results-import-data)). An object can
hold several datasets (the scan itself, one or more energy refinements); choose them in
**Coordinates** and **Dataset**, at the top of the sidebar.

Open the window from **Analysis → PES Analysis**, or from the menu of the object.

## 23.2 The window

The window has a sidebar with the tools and, on the right, the plots: the **2D energy surface** (2D
data only) and the **1D energy profile**, side by side or stacked (buttons at the top). **Hide
tools** hides the sidebar, leaving only the plots, the slider and the readout line: the compact
layout to keep next to the 3D view.

Under the plots:

- the **slider** walks along the profile; each point moves the 3D view to its structure (frame);
- **E =** shows the energy of that point;
- the **readout line** shows the barrier of the profile or path, where its top is, and the
  reaction energy, for example *Barrier 44.56 kJ/mol (top at point 9: RC1 2.401, RC2 1.999) ·
  reaction energy +22.73 kJ/mol · 17 points*. The barrier is measured from the first point.

Hovering over the 2D map shows the indexes, the two reaction coordinates and the energy of the cell.

## 23.3 2D surfaces

**Paths.** *Left click* on the map adds points to a path; with **Interpolate clicks** on, the cells
between two clicks are added too. The 1D profile shows the energy along the path. A click outside
the map clears the path. Three tools make paths for you:

| Tool | What it does |
|---|---|
| **Lowest-barrier path** | the path whose highest point is as low as possible (the route through the lowest saddle point), between the first and the last points picked, or between the two lowest minima when fewer than two points are picked. Also in the *right click* menu |
| **Optimize Pathway** (*right click* menu) | relaxes the path picked by hand on the grid, like a nudged elastic band |
| **Clear path** | removes the path |

**Mark minima and saddle points** puts circles on the local minima of the grid and diamonds on its
saddle points; the readout lists them with the lowest saddles.

**2D surface tools:**

| Setting | Effect |
|---|---|
| **Color map** | the palette of the map |
| **Threshold** | energies above it take the last color (to see detail near the minima) |
| **Smooth image** | interpolated colors instead of cells |
| **Show contours**, **levels** | contour lines and their number |
| **RC label type** | label the axes with frame numbers or with the reaction coordinate values |
| **Colors...** | colors of the plot |

## 23.4 1D profiles

For 1D scans and paths the profile shows the energy of each point; the barrier and reaction energy
are in the readout.

**Path and energy:**

| Setting | Effect |
|---|---|
| **Energy** | kJ/mol or kcal/mol for the map, profile, readout and table |
| **Profile x** | *Point index*, or *Reaction coordinate*: the RC of 1D scans, or the length of the path in RC units for 2D paths |
| **Save table...** | the points of the profile as CSV: point, i, j, RC1, RC2, x, energy and frame |

**1D profile tools:** the maximum number of labels on the x axis, **Export path** (a new object
with the frames of the path, for example to export or to start a transition state search), and
**Colors...**.

**Export PNG** above each plot saves it as an image.

## 23.5 Energy refinement

![Energy Refinement](figures/pes/energy_refinement.png)

**Analysis → Energy Refinement** computes a single-point energy for every structure of a scan or
trajectory with the **current model of the active system** (QC method, QC/MM setup, force field).
To refine a scan with another method:

1. Prepare a system with the same atoms and the method you want (for example, the scan's system
   with a different QC model: **Quantum Chemistry** in the toolbar).
2. Open **Energy Refinement**. In **Input Type** choose the coordinates: an object already loaded,
   a *pklfolder* (a 1D scan or trajectory folder, `.ptGeo`) or a *pklfolder2D* (a 2D scan folder).
3. Choose the folder. EasyHybrid reads the scan's `output.log` and fills in the reaction coordinates
   (atoms and type) used to label the energies; set them by hand for other trajectories.
4. **Set MM Charges to Zero** removes the MM point charges from the QC calculation (gas-phase
   energies of the QC region).
5. Choose the log file name, the working folder and, for 2D data, the number of CPUs; **Run**.

The job appears in the Process Manager. When it finishes, **Import...** in the *Finished!* message
brings the structures and the new energies as an object, ready for the PES Analysis.
