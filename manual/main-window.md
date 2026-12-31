# 1. The main window

Everything in EasyHybrid starts from the main window. It shows the loaded systems and their
coordinate sets, draws them in 3D, and gives access to every tool through the menus and toolbars.

![The main window with the zinc finger 1ZNF loaded](figures/main_window/main_window.png)

| | Area | What it holds |
|---|---|---|
| 1 | Menu bar | every tool, grouped by task (table below) |
| 2 | Toolbars | the most used tools ([chapter 2](toolbars.md)) |
| 3 | Selection mode | **Viewing** / **Picking** and *selecting by* (section 1.4) |
| 4 | Objects tree | the systems and their coordinate sets (section 1.1) |
| 5 | Mini player | plays the frames of the selected object (section 1.2) |
| 6 | 3D view | the molecules ([chapter 3](viewing.md)) |
| 7 | Bottom panel | **Status** messages, **Annotations** and the **sequence** (section 1.3) |
| 8 | Status bar | the active system and the atom under the mouse (section 1.5) |

The divider between the 3D view and the bottom panel can be dragged; drag it down to give the 3D
view the whole height.

## 1.1 Systems and objects

EasyHybrid separates two things that other programs often mix:

- A **system** is a pDynamo system: the atoms and bonds, the force field (MM model), the QC region
  and its method, fixed atoms, restraints and the nonbonded model. Simulations run on systems.
- An **object** is a set of coordinates of a system: one structure (one frame) or a trajectory (many
  frames). A system has one or more objects: its starting coordinates, the result of an
  optimization, the frames of a scan or of a molecular dynamics run, a surface.

The Objects tree shows each system with its objects under it:

![Objects tree with two systems](figures/main_window/object_tree.png)

| Column | Meaning |
|---|---|
| **A** | the round button marks the **active system**. Most tools (simulations, Selection and System menus, the Terminal) act on the active system. |
| **System** | the system number and name (systems), or the object name (objects). The colored square is the system's reference color, used for its carbon atoms and in every list that shows systems. |
| **V** | shows or hides the object in the 3D view |
| **F** | the number of frames of the object |

Object names start with the number of their system (`1_scan_2D` belongs to system 1).

**Right click** on a row opens its menu:

| On a system | On an object |
|---|---|
| Info | Rename |
| Rename | Representation (Lines, Sticks, Nonbonded, Cartoon, Cartoon Setup..., New Surface...) |
| Change Working Folder... | Frames → Edit (**Delete / Reverse Frames...**, **Interpolate**: a midpoint between every pair of frames) and Current (delete, extract or copy the current frame) |
| Import Data... | Go To Atom |
| Reference Color | View Log (objects produced by a simulation) |
| Representation (the same entries, for all objects of the system) | Export As... |
| Export As... | Delete |
| Merge With..., Clone System, Edit in Builder | |
| Delete | |

**Double click** on an object selects it as the current object for the trajectory tools (the mini
player and the Trajectory Player).

The **working folder** of a system is where its simulations write their results; it is set when
the system is created and can be changed from the menu above.

## 1.2 The mini player

The bar under the Objects tree plays the frames of the selected object: first frame, previous,
play / pause (loops), next, last, and a slider. The mouse wheel over the slider moves one frame
per step. The counter on the right shows the current frame and the number of frames.

For the playing speed (frames per second) and step use the **Trajectory Player**
(**View → Show Trajectory Tool** or its toolbar button).

## 1.3 The bottom panel

The panel under the 3D view has three tabs.

**Status** lists what EasyHybrid did and when: files loaded, systems created, jobs started and
finished, warnings. The colored square tells which system a message refers to.

![The Status tab](figures/main_window/status_panel.png)

**Annotations** is a free text box for notes about the active system. The text is kept with the
system and saved in the session file (`.easy`).

**sequence** shows the sequence of every visible object, one line per chain. Residues outside the
20 amino acids (ligands, ions, modified residues) are shown as `%`; water is left out.

![The sequence tab of 1ZNF](figures/main_window/sequence_panel.png)

In the sequence:

- *left click* selects a residue, and dragging selects a range;
- *middle click* centers the 3D view on the residue;
- *right click* opens the same selection menu as the 3D view.

## 1.4 Viewing and picking

The two controls on the right of the toolbars set what a click in the 3D view does.

- **Viewing** (default): clicks build a **selection** for viewing and editing: change
  representations and colors, define the QC region, fix atoms, extend the selection, delete atoms.
  *Selecting by* sets the unit of a click: `atom`, `residue`, `chain`, `molecule`, `c-alpha` or
  `solvent`.
- **Picking** (press the button; it then reads *Picking*): clicks pick up to four atoms, marked
  1–4. EasyHybrid shows the distances, the angle and the dihedral between them. Picked atoms also
  define the reaction coordinates of scans
  and umbrella sampling, which read them with their **Import from Picking Selection** buttons.

The same choices are in the **Selection** menu (**Selection Mode** and **Selecting By**).
Selections are described in [chapter 4](selections.md).

## 1.5 The status bar

The left side of the status bar shows the active system: its name, number of atoms and number of
fixed atoms. The right side shows the atom under the mouse in the 3D view, for example
`HIS(19) H/HD1 (308)`: residue name and number, element / atom name, and the atom index.

## 1.6 The menus

| Menu | What it contains |
|---|---|
| **File** | new system, open, recent files, save and save as (`.easy` sessions), export, Import Data (coordinates, trajectories, logs), quit |
| **Edit** | Go To Atom, clear the logs, Preferences |
| **Selection** | the selection list and restraints, selection mode and unit, extend the selection, color, set as QC / fixed / free atoms, prune the system to the selection |
| **View** | Trajectory Tool, Terminal, show or hide the toolbars and panels, background color, orientation axes |
| **System** | information, rename, working folder, reference color, cell and symmetry, QC region, charges, force fields, solvation, merge, clone, prune |
| **Simulate** | energy, geometry optimization, transition state search, IRC, CPR, molecular dynamics, normal modes, excited states, reaction coordinate scans, NEB, umbrella sampling |
| **Analysis** | normal modes, PES analysis, energy refinement, trajectory tools (align, reimage, distances, RMSD, RMSF, RDF, density, Ramachandran, Trajectory Analysis), molecular properties, IR spectrum, surfaces, WHAM and the Umbrella Sampling Browser |
| **Help** | About |

Each tool has its own chapter; the [contents](index.md) list them by task.
