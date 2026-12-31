# 4. Selections

Most commands that change what is drawn, and many that change the system, act on **the
selection**: a set of atoms chosen in the 3D view, the sequence or the Terminal. EasyHybrid has two
kinds of selection, switched with the **Viewing / Picking** button of the toolbar.

| Mode | What a click does | Used for |
|---|---|---|
| **Viewing** | adds or removes atoms, residues, chains... to the selection | representations, colors, QC region, fixed atoms, pruning, saved selections |
| **Picking** | picks one atom as #1, #2, #3 or #4 | distances, restraints, bonds, reaction coordinates |

## 4.1 Viewing selections

In Viewing mode:

- *left click* on an atom adds it to the selection, or removes it if it was already selected.
  **selecting by** (toolbar) sets the unit: the atom, its residue, chain or molecule, the Cα of its
  residue, or the whole solvent;
- <kbd>Shift</kbd> + *left drag* draws a box and selects everything inside it;
- *left click* on the background clears the selection;
- in the **sequence** tab of the bottom panel, *left click* selects a residue and dragging selects a
  range ([section 1.3](main-window.md#13-the-bottom-panel));
- the Terminal selects by object, chain, residue number or name, atom name and element:
  `select obj=0 chain=A resi=10-30`, `select obj=0 resn=HIS`, `deselect`.

Selected atoms are marked with small cyan dots. *Right click* on the selection opens the selection
menu ([section 3.3](viewing.md#33-the-menus-of-the-3d-view)), and the **Selection** menu of the
menu bar has the same commands.

### Extending a selection

**Extend Selection** (toolbar, selection menu or **Selection → Extend**) changes the current
selection:

![Extend Selection](figures/selections/extend_selection.png)

| Type | Result |
|---|---|
| **Expand** | the selection plus every atom within the radius |
| **Around** | only the atoms within the radius, without the selection itself |
| **Complete** | the selection completed to whole units (no radius) |
| **ByComplement** | everything except the atoms within the radius |

**Select by** then completes the result to whole atoms, residues, molecules or chains. For example,
*Expand* by *Residue* with 6 Å selects every residue that has an atom within 6 Å of the
selection, the usual way to choose a QC region or the flexible part of a system around an active
site.

### What the selection is used for

| Command | Where | Effect |
|---|---|---|
| Show / Hide, Change Color | selection menu | representations and colors of the selected atoms ([chapter 3](viewing.md)) |
| Set as QC Atoms | selection menu, Selection menu | the selection becomes the QC region; the QC setup opens ([chapter 11](qc-region.md)) |
| Set as Fixed Atoms / Set as Free Atoms | selection menu, Selection menu | fixed atoms do not move in optimizations and dynamics |
| Add Restraint | selection menu | a position restraint on the selected atoms |
| Prune to Selection | selection menu, **Selection → Prune System to Selection** | a new system with only the selected atoms (with its force field and charges) |
| Send to Selection List | selection menu, Selection menu | saves the selection by name (section 4.3) |

## 4.2 Picking atoms

Press **Viewing** in the toolbar: it changes to **Picking**, and *left click* now picks atoms in
order: #1, #2, #3 and #4. EasyHybrid draws the picked atoms with their numbers and:

- the **distances** #1–#2, #2–#3 and #3–#4, as dashed lines with their values in Å;
- with three atoms, the **angle** #1-#2-#3, as an orange arc at #2 with its value in degrees;
- with four atoms, only the **dihedral** #1-#2-#3-#4 (the angle arc is hidden), as a blue arc
  around the #2–#3 bond, from #1 to #4, with its value in degrees (−180 to 180).

All values follow the trajectory when the frame changes. *Left click* on a picked atom removes it;
*left click* on the background removes all.

![Four atoms picked around the zinc: two cysteine sulfurs, the zinc and a histidine nitrogen](figures/selections/picking.png)

Picked atoms are read by:

- the reaction coordinate boxes of the **Reaction Coordinate Scans**, **Umbrella Sampling**,
  **NEB** and **Energy Refinement** windows (**Import from Picking Selection**): two atoms for a
  distance, three for a difference of distances, four for a dihedral;
- the picking menu (*right click*): **Add Harmonic Restraint** between #1 and #2, **Bond** and
  **Unbond** #1–#2;
- the Terminal: `bond order=2` and `unbond` act on #1 and #2;
- <kbd>Shift</kbd> + *wheel*: with four atoms picked it rotates the dihedral #1-#2-#3-#4 (the side
  of #3 moves); with two picked it moves the side of #2 along the #1–#2 bond. This edits the
  coordinates of the object.

To follow distances, angles and dihedrals over a whole trajectory, as plots and tables, use
**Analysis → Distances, Angles and Dihedrals** ([chapter 25](trajectory-analysis.md)).

## 4.3 The selection list and restraints

**Selections and Restraints** (toolbar, **Selection → Selections and Restraints** or *Show
Selection List* in the background menu) lists, for each system, its saved selections and its
restraints.

![Selections and restraints of 1ZNF](figures/selections/selection_list.png)

- **Saved selections.** **Send to Selection List** stores the current selection as `sel_0`,
  `sel_1`... with its number of atoms. *Double click* a row to select those atoms again in the object
  chosen in **Coordinates**. *Right click* a row to **Rename** it (type the name and press
  <kbd>Enter</kbd>) or **Delete** it. Saved selections are kept with the system and saved in the
  session.
- **Restraints.** The lower table lists the restraints of the system by type (*distance* or
  *position*): whether it is active (**A**), its atoms, target distance and force constant.
  *Right click* to **Edit** or **Delete** one. Active restraints are applied to every simulation
  of the system; untick **A** to switch one off. **System → Remove → Restraints** removes all of
  them.

Distance restraints are drawn in the 3D view as dashed lines between the two atoms.
