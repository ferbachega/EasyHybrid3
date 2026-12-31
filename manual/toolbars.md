# 2. Toolbars and icons

The main window has four toolbars in one row, and the **Builder** adds a fifth row while it is
on. *Hover* over any button to see its tooltip. Each toolbar can be hidden from the **View** menu
(**File Tools**, **Selection Toolbar**, **pDynamo Toolbar**, **Selection Type Box**).

![The toolbars of the main window](figures/toolbars/main_toolbars.png)

## 2.1 File tools

![File tools](figures/toolbars/file_tools.png)

| Icon | Button | What it does |
|---|---|---|
| ![](figures/icons/icon_new_project.png) | **New system** | opens *Import New System*: create a system from structure files (PDB, mol2, xyz...) or from AMBER, CHARMM, OPLS or DYFF topology and parameter files. Same as **File → New**. |
| ![](figures/icons/icon_open.png) | **Open** | opens EasyHybrid sessions (`.easy`) and pDynamo files (`.pkl`, `.yaml`) or structures. Same as **File → Open**. |
| ![](figures/icons/icon_save.png) | **Save** | saves the session (all systems and objects) to its `.easy` file; asks for a name the first time |
| ![](figures/icons/icon_save_as.png) | **Save As** | saves the session under a new name |

## 2.2 Selection toolbar

![Selection toolbar](figures/toolbars/selection_toolbar.png)

| Icon | Button | What it does |
|---|---|---|
| ![](figures/icons/icon_terminal.png) | **Terminal** | shows or hides the EasyHybrid Terminal, the command line of EasyHybrid |
| ![](figures/icons/icon_trajectory_player.png) | **Trajectory Player** | shows or hides the Trajectory Player: frame slider, back, stop, play and forward, and the speed (frames per second) and step |
| ![](figures/icons/icon_edit_and_build.png) | **Edit and Build** | turns the **Builder** on and off. With systems loaded it asks whether to build a new molecule or edit an existing system ([chapter 8](builder.md)). |
| ![](figures/icons/icon_selections.png) | **Selections and Restraints** | the list of saved selections and the restraints of the active system |
| ![](figures/icons/icon_go_to_atom.png) | **Go To Atom** | lists the residues of an object (filtered by chain and residue type) and their atoms with MM types and charges; a double click on a residue or an atom centers the view on it |
| ![](figures/icons/icon_extend_selection.png) | **Extend Selection** | changes the current selection: **Expand** it by a radius, select what is **Around** it, **Complete** it, or take its **ByComplement** (everything else); the result is then completed to whole atoms, residues, molecules or chains |
| ![](figures/icons/icon_qc_setup.png) | **Quantum Chemistry** | defines the QC model of the active system: the engine (pDynamo's semiempirical methods AM1, AM1/d-PhoT, PM3, PM6, RM1 and MNDO; ORCA; DFTB+; xTB), charge, multiplicity and restricted or unrestricted wave function. The QC region is the current selection (or the whole system). |

## 2.3 pDynamo toolbar

![pDynamo toolbar](figures/toolbars/pdynamo_toolbar.png)

Each button opens the setup window of a pDynamo calculation on the active system. The calculation
runs in the background, listed in the Process Manager.

| Icon | Button | What it does |
|---|---|---|
| ![](figures/icons/icon_energy.png) | **Single Point Energy** | the energy of the current structure, with its components |
| ![](figures/icons/icon_geometry_optimization.png) | **Geometry Optimization** | minimizes the energy (conjugate gradient, steepest descent, L-BFGS, quasi-Newton or FIRE) |
| ![](figures/icons/icon_molecular_dynamics.png) | **Molecular Dynamics** | velocity Verlet, leapfrog or Langevin dynamics |
| ![](figures/icons/icon_normal_modes.png) | **Normal Modes** | the Hessian, vibrational frequencies and modes |
| ![](figures/icons/icon_pes_scan.png) | **Reaction Coordinate Scans** | relaxed scans of one or two reaction coordinates |
| ![](figures/icons/icon_umbrella_sampling.png) | **Umbrella Sampling** | free energy along one or two reaction coordinates (then WHAM) |
| ![](figures/icons/icon_neb.png) | **Nudged Elastic Band** | the reaction path between two structures |
| ![](figures/icons/icon_export_image.png) | **Export Image** | exports the 3D view as an image, a movie or a flat figure, with a preview |
| ![](figures/icons/icon_process_manager.png) | **Process Manager** | the running and finished jobs, their logs, and importing their results |

The other simulations (transition state search, IRC, CPR, excited states, advanced scans) are in
the **Simulate** menu.

## 2.4 Selection mode

![Selection mode](figures/toolbars/selection_mode.png)

**Viewing / Picking** sets what a click in the 3D view does: build a selection (*Viewing*) or pick
up to four atoms (*Picking*). **selecting by** sets the unit of a selection click: atom, residue,
chain, molecule, c-alpha or solvent. See [section 1.4](main-window.md#14-viewing-and-picking).

## 2.5 Builder toolbar

While the Builder is on, a second row of buttons appears under the toolbars, with a side panel on
the right of the 3D view. The Builder is described in [chapter 8](builder.md); its buttons are:

![Builder toolbar](figures/toolbars/builder_toolbar.png)

| Icon | Button | What it does |
|---|---|---|
| ![](figures/icons/icon_editing.png) | **Editing on/off** | pauses atom placement and deletion, to rotate or inspect the molecule without leaving the Builder |
| ![](figures/icons/icon_add.png) | **Add** | click to place an atom or attach a fragment (chosen in the side panel) |
| ![](figures/icons/icon_delete.png) | **Delete** | click an atom or a bond to remove it |
| ![](figures/icons/icon_bond_order.png) | **Bond Order** | click two atoms to set the order of their bond (chosen in the side panel) |
| ![](figures/icons/icon_move.png) | **Move** | drag atoms |
| ![](figures/icons/icon_dihedral.png) | **Dihedral** | click four atoms; atoms 2 and 3 define the axis, and the side panel rotates the dihedral |
| ![](figures/icons/icon_transform.png) | **Transform** | translate and rotate the selected atoms with sliders |
| ![](figures/icons/icon_undo.png) | **Undo** | undoes the last edit |
| ![](figures/icons/icon_redo.png) | **Redo** | redoes the last edit undone |
| ![](figures/icons/icon_add_hydrogens.png) | **Add Hydrogens** | adds the missing hydrogens (residue templates for standard residues, OpenBabel for the rest) |
| ![](figures/icons/icon_optimize.png) | **Optimize** | a quick DYFF force-field minimization of the molecule being edited |
| ![](figures/icons/icon_solvate.png) | **Solvate** | puts the molecule being edited in a solvent box |
| ![](figures/icons/icon_force_field_settings.png) | **Force Field Settings** | the force field given to the molecules built when the Builder closes |
| ✕ | **Close** | ends the editing session (at the right end of the row) |

Add Hydrogens, Optimize and Solvate change the molecule like any other edit and can be undone with **Undo**.
