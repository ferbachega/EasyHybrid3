# 19. Reaction coordinate scans

A relaxed scan follows a reaction coordinate (RC) step by step: at each value, a harmonic restraint
holds the RC and the rest of the system is optimized. One coordinate gives an energy profile; two
give an energy surface (a 2D map). Scans give a first picture of a reaction, starting structures for
transition-state searches, and the windows of an umbrella sampling run.

**Simulate → Reaction Coordinate Scans** (toolbar) and **Simulate → Advanced RC Scans** open the
same window, in simple or advanced mode.

![Reaction Coordinate Scans](figures/simulations/scan.png)

## 19.1 The reaction coordinates

**Simple mode** (the default): the RC has a fixed shape, chosen in **Coordinate Type**:

| Type | Atoms | RC |
|---|---|---|
| **simple distance** | 2 | the distance d(1–2) |
| **multiple distance** | 3 | d(1–2) − d(2–3): the bond 1–2 breaks while 2–3 forms (the usual coordinate of a transfer, an SN2 or a proton transfer) |
| **multiple distance *4 atoms** | 4 | d(1–2) − d(3–4) |
| **dihedral** | 4 | the dihedral angle 1–2–3–4 (degrees) |

The atoms are typed by index, or picked in the 3D view (Picking mode, [section 4.2](selections.md#42-picking-atoms))
and read with **Import from Picking Selection**, which also fills the names and the current value.
**Apply Mass Weighted Restraints** weights the two distances of a multiple distance by the masses
of the end atoms 1 and 3 (m₁/(m₁+m₃) and m₃/(m₁+m₃)), the usual choice for a proton or hydride
transferred between two heavy atoms.

**Advanced mode** (**Advanced mode (weighted distance list)**): the RC is a weighted sum of any
number of distances, edited as a table (atom 1, index, atom 2, index, weight, distance); for
concerted mechanisms where three or more bonds change at once.

![Advanced mode: a weighted list of distances](figures/simulations/scan_advanced.png)

For each coordinate:

| Field | Meaning |
|---|---|
| **Initial Distance** | the first value of the RC (Å, or degrees for a dihedral); filled with the current value when picked |
| **Step Size** | the change of the RC at each step (negative values decrease it) |
| **Number of Steps** | the number of steps |
| **Force Constant** | of the harmonic restraint, in kJ mol⁻¹ Å⁻² (kJ mol⁻¹ rad⁻² for dihedrals). 4000 holds a distance to a few hundredths of Å |

**Reaction Coordinate 2** adds a second coordinate: the scan becomes a 2D grid, RC1 × RC2.

**TS-centered mode** (simple mode): starts from a transition state (or any structure in the middle
of the path) and scans in both directions: **Number of Steps** forward and the number given in
the extra field backward, each direction starting again from the starting structure. The
**Initial Distance** is the value at the starting structure. In 1D the frames are numbered along the
coordinate (the backward points first), so the profile reads from one end to the other; in 2D each
coordinate is scanned both ways around the starting point.

## 19.2 The optimization at each point

| Field | Meaning |
|---|---|
| **Coordinates** | the starting structure (the first point of the scan) |
| **Method** | Conjugate Gradient, FIRE, L-BFGS or Steepest Descent |
| **Maximum iterations**, **RMS Grad. Tolerance** | of each optimization ([chapter 16](energy-and-optimization.md)) |
| **Number of CPUs** | 2D scans: the columns of the grid are computed in parallel |
| **Trajectory Name**, **Working Folder** | the folder `<name>.ptGeo` with one structure per point (`frame<i>.pkl`, or `frame<i>_<j>.pkl` in 2D) and the `output.log` with the energies and RC values |

**Export Script** writes a Python script with the same scan, to run elsewhere.

## 19.3 Results

When the scan finishes, **Import...** in the *Finished!* message brings the structures and their
energies as an object (**Import Data** with the type *pklfolder* or *pklfolder2D* and the log). The
**PES Analysis** ([chapter 23](pes-analysis.md)) shows the profile or the map, finds the barrier,
the lowest-barrier path on a 2D surface and the stationary points, and moves the 3D view to each
structure. **Energy Refinement** recomputes the energies of the scan with another method.

## 19.4 Practical notes

- A relaxed scan follows the lowest path *with the RC held*: if other coordinates change abruptly
  (hysteresis), scan back from the end and compare.
- The energy of a scan includes the restraint energy (small with a stiff force constant). The
  barrier of a scan is a potential energy barrier, not a free energy: use umbrella sampling
  ([chapter 21](umbrella-sampling.md)) for the free energy.
- The maximum of a scan is not a transition state: refine it with **Search Transition State
  (Baker)** ([chapter 20](reaction-paths.md)).
- 2D scans with a QC/MM model cost N × M optimizations: start with a coarse grid and a
  semiempirical method.
