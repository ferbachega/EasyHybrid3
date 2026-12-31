# 5. Systems, files and sessions

This chapter covers how systems enter EasyHybrid, how trajectories and other results are added to
them, and how the work is saved.

## 5.1 Creating a system

**File → New** (or **New system** in the toolbar) opens *Import New System*:

![Import New System](figures/files/new_system.png)

1. Give the system a **Name**, a short **Tag** (used in file names; a random one is proposed) and a
   reference **Color**.
2. Choose the **System Type**. Its tooltip lists the files it needs:

   | System type | Files |
   |---|---|
   | **AMBER** | topology (`prmtop`, `top`) and coordinates (`crd`, `inpcrd`, `pdb`, `xyz`...) |
   | **CHARMM** | parameter files (`prm`, `par`, one or more), topology (`psf`) and coordinates |
   | **OPLS** | a structure (`pdb`, `mol2`, `mol`) and the OPLS parameter folder (pDynamo's own by default) |
   | **DYFF** | a structure (`pdb`, `mol2`, `mol`) and the DYFF parameter folder |
   | **pdynamo files** | a pDynamo system saved as `pkl` or `yaml`, with its force field, QC model, fixed atoms and restraints |
   | **other** | a structure (`pdb`, `xyz`, `mol2`...) without force field |

3. **Load Files** adds the files; the list shows the type recognized and the number of atoms of
   each. **Remove** takes one out.
4. **Create Folder**, ticked, creates the system's **working folder**, `<Name>_<Tag>`, inside the
   folder chosen beside it. Simulations of the system write their results there.
5. **Import System**.

A structure opened as *other* has no force field. Give it one with **System → Force Field**
(DYFF or OPLS-AA, [chapter 9](force-fields.md)), or define a QC model for all its atoms. The quickest way
to open a structure is **File → Open**, which treats `.pdb`, `.xyz` and `.mol2` files the same way.

## 5.2 Opening files

**File → Open** (toolbar **Open**) reads:

- **EasyHybrid sessions** (`.easy`): everything saved by **Save** (section 5.4);
- **pDynamo systems** (`.pkl`, `.yaml`): one system each;
- structures (`.pdb`, `.mol2`, `.xyz`...) with *All files*.

**File → Open Recent** lists the last files opened.

When a session or system uses an external QC program (ORCA, xTB, DFTB+) whose path does not exist
on this computer, EasyHybrid lists the problems in a *QC Engine Path Check* window and points the
system to the program found here, when there is one.

## 5.3 Adding results: Import Data

Simulations write their results to the working folder. When a job finishes, the *Finished!*
message offers **Import...**, which opens **Import Data** filled in with that job's files. The
window can also be opened with **File → Import Data...** or the system menu.

![Import Data](figures/files/import_data.png)

| Field | Meaning |
|---|---|
| **Load data for** | the system the data belong to (the files must have its atoms, in the same order) |
| **Format** | what is read (table below) |
| **File / Folder** | the file, or the folder for the folder formats |
| **Log file** | optional: the `output.log` of the job, which brings its energies (for the PES Analysis and the plots) |
| **Frames** | for trajectories: the first and last frame to read (last −1 = the end) and the stride |
| **As a new object** / **Append to the object** | create a new object or add the frames to an existing one |
| **Keep window open** | for importing several files in a row |

| Format | Content |
|---|---|
| pkl file | one structure written by pDynamo (`.pkl`) |
| pkl folder | a pDynamo trajectory: a `.ptGeo` folder of `frame*.pkl` (optimizations, dynamics, 1D scans, NEB) |
| pkl folder 2D | a 2D scan: a `.ptGeo` folder of `frame<i>_<j>.pkl` |
| pdb file | one structure |
| pdb folder | a folder of `.pdb` files, one frame each, in numeric order (`frame2` before `frame10`) |
| dcd | a CHARMM/NAMD binary trajectory |
| crd, xyz, mol2 | one structure |
| netcdf | an AMBER NetCDF trajectory (`.nc`) |
| log | only the energies of an EasyHybrid/pDynamo `output.log`, for an object already loaded (choose it in **Append to the object**) |
| charges | atomic charges from a `mol2`, `aux` or text file, given to the system |

## 5.4 Saving the session

**File → Save** writes the whole session to a `.easy` file: every system (with its force field, QC
model, fixed atoms, restraints, selections and annotations), every object with all its frames, the
energies imported from logs, surfaces, the view and the window size. **Save As** writes it under a
new name. Closing EasyHybrid with unsaved changes asks whether to save.

**Autosave.** While you work, EasyHybrid saves a copy of the session next to it, as
`<session>.easy~` (or in EasyHybrid's temporary folder if the session was never saved). The
frequency is set in **Edit → Preferences**. After a crash, open the `.easy~` file (choose *All
files* in the Open dialog) and save it under a new name.

## 5.5 Exporting

**File → Export As...** (or **Export As...** in a system or object menu) writes a system or its
coordinates:

![Export Data](figures/files/export_data.png)

| Format | Writes |
|---|---|
| pkl / yaml - pDynamo system | the whole system, to open again in EasyHybrid or in pDynamo scripts |
| pkl - pDynamo coordinates | coordinates only |
| pdb, xyz, mol, mol2, crd | coordinates (and topology, for pdb and mol2) |
| NAMD | PSF, PRM, PDB and a configuration file, for DYFF and OPLS systems (below) |

Choose the **Coordinates** (object) to export, and for trajectories **Single file** or **Multiple
files** and the frames (first, last, stride; for 2D scans both directions). **Export QC atoms only**
writes only the QC region.

**Export to NAMD.** The format *NAMD - psf/prm/pdb + config (DYFF, OPLS)* writes what NAMD needs to
run a DYFF or OPLS system (the Terminal does the same with `namd prefix=/path/name`):

| File | Contents |
|---|---|
| `name.psf` | topology in CHARMM format: atoms, types, charges, bonds, angles, dihedrals and impropers |
| `name.prm` | parameters in CHARMM format, one atom type per distinct environment: exact torsions, exact Lennard-Jones (through `vdwGeometricSigma yes`), angles and out-of-plane terms in the harmonic approximation |
| `name.pdb`, `name.crd` | coordinates of the chosen frame |
| `name_minimize.namd` | a NAMD configuration that minimizes the system, with the cell of a periodic system |

AMBER and CHARMM systems are not exported this way: NAMD reads their own topology files. The
conversion was checked against pDynamo: the exact terms agree within 4×10⁻⁴ kcal/mol, minimized
structures are within 0.2 Å heavy-atom RMSD, and 1 ns Langevin runs of the same molecule in both
programs differ less than independent replicas of each program. NAMD trajectories (DCD) can be
imported back with **Import Data**.

## 5.6 Managing systems

These commands are in the **System** menu and in the system menu of the Objects tree:

| Command | Effect |
|---|---|
| **Info** | a summary of the system: atoms, force field terms, QC model, nonbonded model, fixed atoms, charge |
| **Rename** | changes the name (and tag) |
| **Change Working Folder...** | where the next simulations of the system write their results |
| **Reference Color** | the color of the system's carbons and of its square in the lists |
| **Clone** | a copy of the system, with the coordinates of the chosen object |
| **Merge With...** | a new system made of two systems (each with the coordinates of one of its objects), for example a protein and a ligand prepared apart |
| **Prune to QC Region** | a new system with only the QC atoms |
| **Selection → Prune System to Selection** | a new system with only the selected atoms |
| **Edit in Builder** | opens the system in the Builder ([chapter 8](builder.md)) |
| **Delete** | removes the system and its objects (asks first) |
