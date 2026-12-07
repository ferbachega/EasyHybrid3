# The interface

The main window has a menu bar, a toolbar, the molecular viewer and a message area.
The menus are File, Edit, Selection, View, System, Simulate, Analysis, Extras and Help.
Menu items are named as they appear in the program.

## File

| Item | What it does |
|---|---|
| New, Open, Open Recent | Create a system, open a saved session, or reopen a recent one. |
| Save, Save As | Save the session: the system, its settings and its results. |
| Export As ... | Write the system or its results to a file. |
| Import Data... | Load data into the current system. |
| Quit | Close the program. |

## Edit

| Item | What it does |
|---|---|
| Go To Atom... | Find and select an atom. |
| Clear Logs | Empty the log windows. |
| Preferences | Display options: colours, cartoon, background, fog and icon set. |
| AI Assistant (Local Model)... | Chat with a model that runs on this computer. |
| AI Control Server, AI Control Settings... | Let scripts and AI tools drive the program through a local socket. |

## Selection

Selections are the basis of most operations: QC atoms, fixed atoms, free atoms, restraints.

- **Selection Mode:** *Viewing* shows the current selection; *Picking* lets you click atoms
  to select them.
- **Selecting By:** the unit of selection, *Atom*, *Residue*, *Chain* or *Molecule*.
- **Extend:** add the atoms bonded to the current selection.
- **Selections and Restraints:** the list of stored selections and of restraints.
- **Send to Selection List:** store the current selection under a name.
- **Change Color:** colour the selected atoms.
- **Set as QC Atoms, Set as Fixed Atoms, Set as Free Atoms:** assign the selection to the
  QM/MM partition, or to the fixed or free sets used in optimisations.
- **Prune System to Selection:** keep only the selected atoms.

## View

- **Show Trajectory Tool**, **EasyHybrid Terminal**, **File Tools**, **Message Window**:
  open these windows.
- **Selection Toolbar**, **pDynamo Toolbar**, **Selection Type Box**: show or hide toolbars.
- **Set Background Color**, **Orientation Axes**: display options.

## System

System holds the information and the preparation of the current system.

- **Info** and **Rename**. **Change Working Folder...** changes the folder where this system
  keeps its files. **Reference Color** sets the colour of the reference.
- **Cell and Symmetry:** show, hide and edit the periodic cell; centre the system in the cell;
  expand to P1 or to a supercell.
- **Setup QC Region** defines the QM/MM partition.
- **Charges:** the *Charge Block Inspector*, *Fragment-Based Charge Assignment* and
  *ESP / RESP Charges...*.
- **Remove:** delete restraints, fixed atoms, QC atoms, custom colours, the non-bonded model
  or PES data.
- **Force Field:**
  - *Force Field Parameters...* and *Parametrization Report...* show the parameters in use.
  - *Define Force Field* starts a force field: **Prepare OPLS System...**, **Prepare CHARMM
    System...**, **Prepare DYFF System...**, and the parameter combiners for OPLS and CHARMM
    (**Combine OPLS Parameters...**, **Combine CHARMM Parameters...**). **Load DYFF
    Parametrization...** loads DYFF results.
  - *Remove Force Field* deletes the force field from the system.
- **Solvate System...**, **Add** (adds a non-bonded model), **Merge With...**, **Clone**,
  **Prune to QC Region**.

Long preparations, such as the xTB steps of DYFF, show a progress window. The system cannot
be exported or simulated until the preparation finishes.

## Simulate

Each item opens a window to set up one kind of calculation. The job runs on the local computer,
or on a [remote machine](remote-machines.md) chosen in **Run Simulations On**.

- **Single Point Energy**, **Geometry Optimization**, **Molecular Dynamics**, **Normal Modes**,
  **Excited States (MNDO-CI / MOM)**.
- **Reaction Coordinate Scans** and **Advanced RC Scans**: energy along one or two coordinates.
- **Nudged Elastic Band (NEB)**: a minimum energy path between two structures.
- **FENEB...**: free energy along a NEB path.
- **Umbrella Sampling**: sampling along a reaction coordinate with restraints.
- **Search Transition State (Baker)...**, **IRC / Reaction Path...**,
  **Conjugate Peak Refinement...**: transition states and reaction paths.
- **Run Simulations On** and **Remote Machines...**: where jobs run.

## Analysis

Analysis windows open on the results of a calculation or on a trajectory.

- **Align Trajectory**, **Reimaging (Wrapping)**, **Trajectory Analysis...**.
- **Distances, Angles and Dihedrals**, **RMSD tool**, **RMSF Analysis**, **RDF Analysis (g(r))**,
  **Ramachandran Plot**, **Box Density Analysis**.
- **Normal Modes**, **PES Analysis**, **Energy Refinement**.
- **Molecular Properties...**, **Cavities and Pockets...**, **Ligand Interactions...**.
- **Surfaces**: isosurfaces and property maps.
- **FENEB Analysis**, **WHAM**, **Umbrella Sampling Browser...**: the results of FENEB and
  umbrella sampling.

## Extras

Tools that use external programs or preparation steps.

- **Run Packmol...**
- **Amber:** **Prepare AMBER System (tLeap)...**, **Prepare AMBER System (Metalloprotein)...**,
  **Prepare Ligand (Antechamber)...**.
- **NAMD:** **Run NAMD...**, **Run SMD...**.
- **Run AutoDock Vina...**, **Run AutoDock-GPU...**, **Run DYFFDock...**.
- **Add Missing Hydrogens...**.

## Help

**About** shows the version and the authors.
