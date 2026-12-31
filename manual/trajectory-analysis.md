# 25. Trajectory analysis

These tools analyse the frames of an object: a molecular dynamics run, a scan, the windows of an
umbrella sampling run, a trajectory imported from NAMD (DCD) or AMBER (NetCDF). The examples in
this chapter use 101 frames of a molecular dynamics of the solvated chignolin (1UAO, OPLS-AA,
2135 atoms) from [tutorial 29](tutorial-rdf.md).

| Tool (menu **Analysis**) | What it gives |
|---|---|
| **Align Trajectory** | superposes every frame on a reference frame |
| **Reimaging (Wrapping)** | puts the molecules back in the periodic box |
| **Distances, Angles and Dihedrals** | measures between picked atoms along the trajectory |
| **RMSD tool** | the RMSD of the selected atoms against a frame or the average structure |
| **RMSF Analysis** | the fluctuation of each atom or residue |
| **RDF Analysis (g(r))** | radial distribution functions between two groups |
| **Box Density Analysis** | the mass density of the box in each frame |
| **Ramachandran Plot** | φ/ψ of the protein residues |
| **Trajectory Analysis...** | 15 analyses in one window: size, secondary structure, surface, hydrogen bonds, contacts, interaction energies, electron-transfer pathways, PCA, cross-correlation, clustering, B-factors, entropy, rotamers, diffusion and statistics |

Most windows choose the **System** and the **Object** (trajectory) at the top, and the frames in a
**Frame range** (*from*, *to*, with −1 = the last frame, and a step). **Plot the result** opens the
plot in a window with **Export Image...** (PNG or SVG).

## 25.1 Align Trajectory

![Align Trajectory](figures/trajectory/align.png)

Superposes every frame of the object on the frame given in **Reference**, by least squares on the
atoms chosen in **By**: *Protein*, *Backbone (N, CA, C, O)*, *Backbone subset (N, CA, C)*,
*C-alpha only* or the *Current Selection*; **Ignore Hydrogens** leaves hydrogens out of the fit.
The frames of the object are replaced by the aligned ones (save the session before, or work on a
copy of the object). Align a trajectory before computing RMSF, B-factors, PCA or the average
structure, which compare coordinates frame by frame.

## 25.2 Reimaging (Wrapping)

![Reimaging](figures/trajectory/reimaging.png)

For periodic systems: molecules that left the box during the dynamics are moved back into it, by
their geometric center. **Center the selection in the box** first moves the selected atoms (for
example the protein) to the center of the box, so that the solute does not appear split across
the boundaries. The object must carry its cell (systems prepared with **Solvate**, NPT
trajectories).

## 25.3 Distances, angles and dihedrals

![Distances, angles and dihedrals](figures/trajectory/distances.png)

1. In Picking mode, pick two, three or four atoms in the 3D view
   ([section 4.2](selections.md#42-picking-atoms)).
2. Press **Distance #1 - #2**, **Angle #1-#2-#3** or **Dihedral #1-#2-#3-#4** to add the measure
   to the list; pick other atoms and add more. **Clear List** empties it.
3. **Run** measures them in every frame of the object of the picked atoms. The values are shown in
   a table, written to the **log file** in the **Working Folder** (one column per measure) and
   plotted together.

## 25.4 RMSD

![RMSD of the Cα atoms of chignolin](figures/trajectory/rmsd.png)

1. Select the atoms in the 3D view (Viewing mode), for example the Cα atoms
   (`select obj=1 name=CA` in the Terminal).
2. Open **RMSD tool**, choose the frames and the **Reference**: a frame, or the average structure.
3. **Superpose each frame on the reference (Kabsch)**, on by default, fits the selected atoms of
   each frame onto the reference before measuring, so that only the change of shape counts. Turn it
   off only for a trajectory already aligned on these atoms.
4. **Run**. The RMSD of each frame (Å) is listed and plotted, with its mean in the title.

The average structure is the mean of the coordinates of all frames: align the trajectory first
when you use it as reference.

## 25.5 RMSF

![RMSF Analysis](figures/trajectory/rmsf.png)

The root-mean-square fluctuation of each atom around its mean position, over the frames chosen.
**Limit to current viewer selection** and **Backbone atoms only** restrict the atoms; **Group by
Residue** averages over the atoms of each residue (the usual per-residue profile). Align the
trajectory first. **Save results to text file** writes the values to the folder given.

## 25.6 Radial distribution functions

![RDF Analysis](figures/trajectory/rdf.png)

The g(r) between **Group A** and **Group B** (the same group for a self-RDF), with **r max** and the
**bin width**, and the running coordination number N(r) on the right axis. The groups come from the
selection list: select the atoms (for example the water oxygens) and **Send to Selection List**
first. [Tutorial 29](tutorial-rdf.md) shows the whole procedure.

## 25.7 Box density

The mass density of the box (g/cm³) in each frame: the total mass of the atoms divided by the
volume of the cell. It needs the cell of each frame, so it is meaningful for constant-pressure
(NPT) runs; in constant-volume runs it is constant. The values are written to the **Log file**.

## 25.8 Ramachandran plot

![Ramachandran plot of chignolin, all frames](figures/trajectory/ramachandran.png)

The φ/ψ angles of every protein residue, colored by kind (general, glycine, proline, pre-proline),
over the allowed regions. **Use all trajectory frames** plots every frame (otherwise the current
one); **Limit to current viewer selection** keeps only selected residues. Hover over a point to see
the residue and frame. A **left click** selects the residue (a ring marks it) and its atoms in the 3D view; the **middle button**
centres the 3D view on it. **Export PNG...** saves the plot; **Save results to text file** the angles.

## 25.9 The Trajectory Analysis window

![Trajectory Analysis: radius of gyration of chignolin](figures/trajectory/ta_rg.png)

**Analysis → Trajectory Analysis...** gathers 15 analyses in one window. The layout is the same
for all of them:

- **Trajectory** (top): the **System** and the **Object**, the frames (**First frame**, **Last**,
  with −1 = the last frame, **Step**) and the **Time per frame (ps)**. With a time per frame the
  x axes are in ps instead of frame numbers (and the MSD gives a diffusion coefficient).
- **Atom set**: the **Whole object** or the **Current selection** of the 3D view. **Ignore water
  and ions**, on by default, leaves the solvent and the counter-ions out of the atom set.
- the list of analyses (left), grouped as *Structure*, *Interactions*, *Dynamics* and *Statistics*;
  under it, the **Options** of the chosen analysis, **Run** / **Cancel**, the progress line and a
  short note on the method.
- the results (right): a **View** menu with the plots of the analysis, **Export Image...** (PNG or
  SVG), **Save Data...** (the numbers as a text file), a **Table** and a **Summary** tab. Some
  analyses add buttons under the table.

The analyses run in the background: the window and the 3D view stay usable. A result stays on
screen until the same analysis is run again, so you can switch between analyses and compare them.
Clicking a point of a plot against time moves the 3D view to that frame; clicking a cell of a map
or double-clicking a row of a table selects the atoms or residues it refers to.

### Structure

| Analysis | Options | Views and results |
|---|---|---|
| **Radius of gyration** | **Mass weighted** | Rg (Å) against time |
| **Secondary structure (DSSP)** | – | *DSSP map* (residue × frame, colored by the DSSP class: α, 3₁₀ and π helix, strand, bridge, turn, bend, coil) and *Content vs time*. The table gives the percentage of each class per residue and the most frequent one. Amide hydrogens missing from the structure are placed by the DSSP rule |
| **Solvent accessible surface (SASA)** | **Probe radius (Å)**, **Points per atom** | *Total SASA vs time*, *SASA per residue*, *Relative exposure* (the percentage of the theoretical maximum of the residue, Tien et al., 2013). The surface is the one of the atom set alone, without the other atoms (Shrake–Rupley) |

![DSSP map](figures/trajectory/ta_dssp.png)

### Interactions

| Analysis | Options | Views and results |
|---|---|---|
| **Hydrogen bonds** | **Between**: the atom set itself, the atom set and the rest, the atom set and water; **D...A distance**, **H-D...A angle**, **Minimum occupancy (%)** | *Number vs time*, *Occupancy (top 25)*. Each hydrogen bond of the table has its donor, hydrogen, acceptor, occupancy, mean distance and angle, and the longest run of frames where it exists. Double-click a row to select the three atoms and go to a frame where the bond is present. The criterion is GROMACS' (distance D…A and angle H–D…A) |
| **Contact / distance map** | **Map**: *Contact frequency*, *Mean CA-CA distance* or *Contact change (2nd half - 1st half)*; **Contact cutoff (Å)**, **Heavy atoms only** | a residue × residue map. A contact exists when any two atoms of the residues are closer than the cutoff. Click a cell to select the two residues |
| **Interaction energy** | **Partner group**: the rest of the system, the rest without water and ions, water and ions; **Cutoff (Å, 0 = none)** | *Energy vs time* (total, Coulomb, Lennard-Jones) and *Per residue (25 strongest)* of the partner. Uses the MM charges and Lennard-Jones parameters of the system, so it needs a force field; the energies are in kJ/mol |
| **Electron transfer pathways** | **Donor**, **Acceptor**, **Through-space cutoff (Å)** | *Coupling vs time*: the coupling of the best path in each frame (Beratan–Onuchic Pathways model: covalent steps 0.6, hydrogen bonds and through-space jumps decaying with distance). The table lists the distinct best paths, the percentage of frames in which each one is the best, its mean coupling, the equivalent decay length σ and the number of covalent (C), hydrogen-bond (H) and through-space (S) steps. Double-click a row to select the path |

The donor and acceptor of the ET analysis are saved selections: select the atoms (for example the
ring of a tyrosine) and **Send to Selection List** ([section 4.3](selections.md#43-the-selection-list-and-restraints)), or use the
*Current selection*. The atom set is the medium of the paths; water counts only with **Ignore
water and ions** off.

![Electron transfer pathways from Tyr2 to Trp9](figures/trajectory/ta_et.png)

### Dynamics

These analyses superpose the frames on their average structure first, so that the overall
rotation and translation do not count. **Atoms** chooses the atoms used: *CA atoms*, *Backbone (N,
CA, C, O)*, *Heavy atoms* or *All atoms* (of the atom set).

| Analysis | Options | Views and results |
|---|---|---|
| **Principal components (PCA)** | **Atoms**, **Mass weighted**, **Components shown** | *Variance per component* (with the cumulative %), *PC1 vs PC2*, *PC1 vs time*, *PC1 per atom*. **Animate PC1** / **Animate PC2** create an object that moves along the component; **Color by PC1 weight** colors the atoms by their part in it |
| **Cross-correlation (DCCM)** | **Atoms** | the matrix C<sub>ij</sub> = ⟨Δr<sub>i</sub>·Δr<sub>j</sub>⟩ / √(⟨Δr<sub>i</sub>²⟩⟨Δr<sub>j</sub>²⟩): +1 (red) for atoms moving together, −1 (blue) for opposite motions. The table lists the strongest pairs |
| **Clustering** | **Atoms**, **RMSD cutoff (Å)** | *Cluster vs time*, *Cluster sizes*, *RMSD matrix*. GROMOS method (Daura et al., 1999) on the pairwise RMSD. **Create Object with Representatives** makes an object with the central frame of each cluster; double-click a row to go to that frame |
| **B-factors and average structure** | **Atoms**, **Superpose on** (CA, backbone, heavy atoms or nothing) | *B per residue*, *RMSF per atom*; B = 8π²⟨Δr²⟩/3 and the anisotropic U tensors, as pDynamo's `CoordinateFluctuations`. **Create Average Structure** makes a one-frame object; **Color by B** colors the atoms; **Export PDB with B and ANISOU...** writes a PDB with the B-factors and the anisotropic records |
| **Quasi-harmonic entropy** | **Atoms**, **Temperature (K)** | *Entropy per mode*, *Frequencies*: quasi-harmonic modes of the mass-weighted covariance (Andricioaei & Karplus, 2001) and Schlitter's upper bound for the entropy. The estimate needs many more frames than 3 × the number of atoms |
| **Side-chain rotamers (chi1, chi2)** | – | χ1 and χ2 of the protein residues: the circular mean, the populations of g+, t and g− and the number of transitions. Double-click a row to see that dihedral in *Selected dihedral vs time* and *Selected dihedral histogram* |
| **Diffusion (MSD)** | **Atoms**: *Water oxygens* or the atom set; **Fit from** / **Fit to (% of lags)** | the mean square displacement against the lag time, averaged over time origins, with the jumps across the periodic box removed. The linear fit between the two limits gives the diffusion coefficient (MSD = 6Dt); set the **Time per frame** to get D in physical units |

![Principal components of the Cα atoms](figures/trajectory/ta_pca.png)

### Statistics of a series

![Statistics of the MSD series](figures/trajectory/ta_stats.png)

**Statistics of a series** works on any series computed in the window (Rg, SASA, number of hydrogen bonds,
energies, couplings...), chosen in **Series**, or on a column of a text file (**Load from
File...**). **Discard first (%)** leaves out the equilibration. It gives the mean, the standard
deviation, the standard error by block averaging (Flyvbjerg & Petersen, 1989) and the naive one,
the integrated autocorrelation time and the number of independent samples; the views are *Series
and running mean*, *Histogram*, *Autocorrelation* and *Block averaging*. When the block-averaged
error is much larger than the naive one, the frames are correlated and the run is shorter than it
looks (in the example, 51 points are only about 3 independent samples).

### Tips

- Run the analyses of motion on the protein (or the solute) with **Ignore water and ions** on:
  with the 2000 atoms of water, the dynamics analyses get slow and meaningless.
- The example run is short (101 frames): the clustering finds a single cluster at 1.5 Å and the
  quasi-harmonic entropy is not converged. These analyses need long runs.
- **Save Data...** writes what is shown, so choose the **View** first.
