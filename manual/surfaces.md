# 27. Orbitals and surfaces

EasyHybrid draws two kinds of surfaces:

| Kind | Where | For |
|---|---|---|
| **Molecular surfaces**: van der Waals, solvent accessible, solvent excluded | menu of an object in the Objects tree: **Representation → New Surface...** | any system, with or without a QC model |
| **Orbitals and QC surfaces**: molecular orbitals, electron density, electrostatic potential, MEP, cube files | **Analysis → Surfaces** (the **Orbitals and Surfaces** window) | systems with a QC model (and cube files from other programs) |

Each surface is a new object, listed under its object in the Objects tree: show or hide it with
its **V** box, and right-click it for **Rename**, **Setup** (section 27.5) and **Delete**.

## 27.1 Molecular surfaces

![New Molecular Surface](figures/surfaces/new_surface.png)

| Option | Meaning |
|---|---|
| **Surface type** | **Van der Waals (VWS)**: the union of the atomic spheres; **Solvent-Accessible (SAS)**: the surface traced by the center of a solvent probe rolling on the molecule; **Solvent-Excluded / Connolly (SES)**: the surface of the volume the probe cannot enter, the usual "molecular surface" |
| **Probe radius (Å)** | the radius of the solvent probe, for SAS and SES (1.4 Å for water) |
| **Grid spacing (Å)** | the grid on which the surface is built: smaller is finer and slower (0.5–1.0 Å for proteins) |
| **Color by** | **Atom colors** (the colors of the atoms in the 3D view), **Chain**, or **Carbon color (system)** |
| **Smooth (Taubin), iterations** | smooths the triangulated surface without shrinking it |

**Generate** builds the surface, one per frame of the object. Its total area appears in the status
bar (for several frames, the range; the values per frame are printed in the console).

![Solvent-excluded surface of chignolin, colored by atom](figures/surfaces/ses.png)

## 27.2 The Orbitals and Surfaces window

![Orbitals and Surfaces: the LUMO of acetone (AM1)](figures/surfaces/orbitals_window.png)

**Analysis → Surfaces** opens a window in three parts:

- **Structure** (top): the **System**, the **Object** and the **Frame** whose wave function is
  analyzed. **Compute Orbitals** runs the SCF of that frame (on a copy of the system, in the
  background); the line beside it gives the method, the number of basis functions and the
  HOMO and LUMO energies. Semiempirical wave functions of up to about 150 QC atoms are computed as
  soon as the window opens or the frame changes; DFT/HF wave functions need the button.
- **Surface** and **Options** (left): the kind of surface, its options and **Render**.
- the **orbitals** (right): an energy-level diagram, the atom contributions of the selected
  orbital and three tabs: **Orbitals**, **Composition (LCAO)** and **Summary**.

Orbitals need one of pDynamo's own QC methods: the semiempirical MNDO family (MNDO, AM1, PM3, PM6,
RM1...), set with the pDynamo engine of the QC model window ([chapter 11](qc-region.md)), or DFT
and HF for systems built with pDynamo scripts. xTB, DFTB+, ORCA and MOPAC do not give their orbitals
to EasyHybrid: use their cube files (section 27.4).

## 27.3 Molecular orbitals

### The energy-level diagram

Each orbital is a level: occupied levels in blue with their electrons, virtual levels in orange;
the HOMO-LUMO gap is marked on the right. *Click* a level to select it.

The energy range can be set by the user:

| Action | Effect |
|---|---|
| mouse wheel | zooms around the energy under the pointer |
| *drag* | moves the range up or down |
| *double-click*, **Fit** | back to the automatic range around the HOMO and LUMO |
| **E (eV) ... to ...** | the range typed exactly |
| **Levels** | the automatic range: this number of levels below the HOMO and above the LUMO |

Levels closer than a few pixels at the current scale (degenerate, or just close in energy) are
drawn side by side, in columns, so they never overlap; with many levels the diagram looks like a
density of states, and zooming in separates them. The footer gives the number of levels shown.

### Composition of an orbital (LCAO)

For the selected orbital:

- the **bar plot** gives the contribution of each atom (%); *click* a bar to select the atom in
  the 3D view;
- **Orbitals** lists every orbital (highest first) with its occupancy, its energy in eV and
  hartree and its **Main contributions**, for example *O3 2p 59%, C1 2p 14%*;
- **Composition (LCAO)** lists the atomic orbitals of the selected orbital: atom, atomic orbital
  (2s, 2px, 2py, 2pz, 3dxy...), coefficient and population (%); *double-click* a row to select the
  atom;
- **Summary** gives the method, the number of electrons and occupied orbitals, the HOMO, the LUMO
  and the gap.

The contribution of an atomic orbital is its population in the molecular orbital; the populations
of one orbital add up to 100%:

- **semiempirical methods**: the basis is orthogonal (the NDDO approximation), and the population
  is the squared coefficient, c²;
- **DFT and HF**: the Gaussian basis is not orthogonal; the population is Mulliken's,
  c<sub>μ</sub>(**S**c)<sub>μ</sub>, with the overlap matrix **S**. Single Mulliken populations can be
  slightly negative. pDynamo numbers the shells of each atom in sequence (6-31G*: 1s core, 2s/2p
  inner and 3s/3p outer valence, 4d polarization), so the main contributions add them by angular
  momentum (*O3 p 64%*).

**Render Orbital** draws the selected orbital with the options on the left; **Select Main Atoms**
selects the atoms with at least 10% of it; **Save Table...** writes the orbitals and the LCAO of
the selected one as text; **Export Image...** saves the diagram or the bar plot (PNG or SVG).

Orbital energies of semiempirical methods are not quantitative: compare them within one method.
With HF, −E(HOMO) approximates the ionization energy (Koopmans' theorem).

![The LUMO of acetone (AM1): the C=O π*](figures/surfaces/lumo.png)

## 27.4 Surface options

| Surface | Options |
|---|---|
| **Molecular orbitals** | **Isovalue** (a.u., 0.03–0.06), **Grid spacing** (bohr, 0.3–0.5), colors of the **Positive** and **Negative lobe** |
| **Electron density** | isovalue (e/bohr³), grid spacing, color |
| **Electrostatic potential** | isosurfaces at ± the isovalue (a.u.), grid spacing, two colors |
| **MEP (density + potential)** | the **Density isovalue** (0.002–0.02), the grid spacing, **MEP min / max** (a.u.; empty = the 2nd and 98th percentiles of the values on the surface), the **Colormap** (diverging maps such as coolwarm, the default, put red at negative and blue at positive values) and the **Potential spacing** (a coarser grid for the potential only; empty = 2.5 × the grid spacing) |
| **Cube file** | the **File** (a density or orbital, for example from ORCA's `orca_plot`), the isovalue and two colors. The molecule of the file must be the system chosen |

**Frames**: **Current frame** draws the surface of the frame chosen at the top; **All frames**
draws one per frame of the object (in parallel, up to 12 processes), so the surface follows a
trajectory. **Render** creates the surface object; the right side of the window then reports its
size and, for the MEP, the range of the potential on the surface (a.u. and kJ/mol/e).

The MEP colors the density surface by the electrostatic potential on it: red for negative regions
(lone pairs, anions, where a cation or a hydrogen-bond donor binds), blue for positive ones. Set
the same MEP min and max to compare molecules.

![MEP of acetone (AM1)](figures/surfaces/mep.png)

## 27.5 Surface setup

Right-click a surface in the Objects tree and choose **Setup**:

| Option | Effect |
|---|---|
| **Wireframe** | shows the triangles instead of a filled surface |
| **Opacity** | transparency, to see the atoms inside |
| **Smooth shading** | smooth normals instead of flat faces |
| **Decimate** | merges vertices closer than the distance given (Å): fewer triangles for big surfaces |
| **Smooth (Taubin)** | smooths the surface |
| **Color (+)** / **Color (−)** | the colors of the surface (of the two lobes of an orbital) |

**Apply** applies the decimation and smoothing, which change the mesh. The other settings apply at
once.
