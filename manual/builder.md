# 8. The Builder

The Builder draws new molecules and edits existing systems: add and delete atoms, set bond
orders, attach fragments and complete structures, move atoms, rotate dihedrals, add hydrogens,
minimize with DYFF and solvate. When it closes, the molecule becomes a pDynamo system, with a force
field if you ask for one.

![The Builder with a coumarin molecule](figures/builder/builder.png)

## 8.1 Opening and closing the Builder

**Edit and Build** in the toolbar turns the Builder on. With systems already loaded it asks:

- **New (blank) system** – an empty molecule to draw;
- **Edit an existing system** – the chosen system is copied into the Builder. Its force field and
  QC model are removed by the editing (EasyHybrid warns first) and given back when the Builder
  closes, if you choose so.

**Edit in Builder** in the system menu of the Objects tree does the same for one system.

While the Builder is on, a second toolbar row holds its tools, and a panel on the right of the 3D
view shows the options of the current tool. **Close** (✕ at the right end of the row, or **Edit and
Build** again) ends the session. If the session leaves a system with atoms, EasyHybrid applies the
force field chosen in **Force Field Settings** (section 8.6): automatically, or after asking,
depending on *On close*.

**Editing on/off** (the pencil at the left of the row) pauses the drawing tools so that clicks
rotate, select and pick as usual, without leaving the Builder. While editing is on, selections are
not shown.

## 8.2 Drawing

### Add

![Add panel](figures/builder/add_panel.png)

With **Add** (or the <kbd>a</kbd> key), choose an **Element** or a **Fragment** in the panel:

| Action | Result |
|---|---|
| *click* on the background | a new atom of the chosen element |
| *click* on an atom | changes it to the chosen element |
| *drag* from an atom | a new atom bonded to it. The **bond order** follows the length of the drag: a ring around the atom shows it while dragging (green single, orange double, red triple) |
| *drag* from an atom onto another atom | bonds the two atoms (the target lights up when the drag snaps to it) |
| *click* on a hydrogen, with a fragment chosen | replaces the hydrogen with the fragment |

**Other...** opens the periodic table for any element. The fragment buttons are carboxylic acid,
carboxylate, amides, sulfone, phosphono, methoxy, nitro, phenyl and cycloalkyl rings; **Other**
opens the **Fragment Library**.

**Adjust hydrogen count**, on (default), keeps every atom at its usual valence: hydrogens are added
or removed automatically as atoms and bonds change. Turn it off to build unusual valences, such as
an ammonium nitrogen with four bonds (or use **Protonate**, section 8.6).

**Structures** (the second tab of the panel) lists complete molecules by category: rings and
heterocycles, amino acids, nucleotides, sugars, lipids, cofactors, vitamins, metal complexes...
Choose one (a preview appears below the list), then *click* in the 3D view to place it.

![Structures tab and Transform panel](figures/builder/structures_transform.png)

### Delete

With **Delete** (or <kbd>d</kbd>), *click* an atom or a bond to remove it. The panel chooses what
an atom click removes: the **Atom**, its **Residue**, its **Molecule** (every atom bonded to it) or
its **Chain**. With **Adjust hydrogen count** on, the hydrogens of deleted atoms go too and their
neighbors get new ones.

With editing paused, select atoms (*Shift* + *click* or *Shift* + *drag*) and press
<kbd>Delete</kbd> to remove them.

### Bond Order

With **Bond Order**, choose *Single*, *Double* or *Triple* in the panel and *click* the two atoms of
an existing bond; the hydrogens are updated. <kbd>Ctrl</kbd> + *click* on a bond applies the
order chosen in the panel directly. With two atoms selected, <kbd>b</kbd> bonds them with that order.

### Move, Dihedral and Transform

| Tool | Use |
|---|---|
| **Move** | *drag* an atom to a new position |
| **Dihedral** | *click* four atoms; atoms 2 and 3 define the axis and the side of atom 4 turns. Set the angle with the slider, the field or the buttons *180*, *+60*, *−60*, *0* |
| **Transform** | moves the selected atoms (editing is paused to let you select them). Sliders translate them along x, y, z (Å) and rotate them around their center; each drag is one Undo step |

## 8.3 Undo and Redo

**Undo** goes back one edit; **Redo** repeats an edit undone, until a new edit is made. Every tool,
including Add Hydrogens, Optimize, Solvate and Transform, counts as one step.

## 8.4 Add Hydrogens, Optimize and Solvate

| Button | Effect |
|---|---|
| **Add Hydrogens** | adds the missing hydrogens. Standard residues use pDynamo's residue templates (with a dialog to review their protonation); other molecules use OpenBabel |
| **Optimize** | a quick DYFF minimization (up to 100 steps) of the molecule being edited; good to clean a drawn structure before a real optimization |
| **Solvate** | puts the molecule in a box or sphere of water (or another solvent) with counter-ions and salt ([chapter 13](solvation-and-cells.md)) |

## 8.5 Hover information

With the mouse over an atom, the Builder highlights it and writes below it its number, element,
name and residue (`#5/C/C3 - DOP/1`). The DYFF types are in **DYFF Parameters** (section 8.6).

## 8.6 Force field of the new system

**Force Field Settings** (the last button of the row) chooses the force field given to the molecule
when the Builder closes:

![Force Field Settings](figures/builder/ff_settings.png)

| Choice | Result |
|---|---|
| **None** | a system without force field |
| **DYFF** | DYFF atom types and parameters from the bond orders |
| **DYFF + xTB refinement** | DYFF with CM5 charges, bonds and angles from the xTB Hessian and torsions from xTB scans (standard residues from the residue library); runs in the background after closing. Options: method (GFN2-xTB or g-xTB), implicit water (ALPB), Hessian terms, CM5 charge scale |
| **OPLS-AA** | OPLS-AA atom types, with CM5 charges scaled as set |

**Nonbonded** sets the nonbonded model of the new system (cut-off or full) and **On close** whether
EasyHybrid asks before applying the force field.

**DYFF Parameters and Protonation...** opens a table of the molecule (or of the selected atoms):

![DYFF Parameters](figures/builder/dyff_parameters.png)

- the **Atoms** tab: DYFF type (editable), hybridization, formal and partial charge (*Formal q*,
  *Partial q*), and a **Quality** column: the strain of each term at the current geometry (green
  < 2, yellow < 8, red ≥ 8 kJ/mol);
- the **Bonds**, **Angles**, **Dihedrals**, **Impropers** and **Lennard-Jones** tabs: the
  parameters DYFF builds, editable. **Show in the 3D view** marks the atoms of the selected row;
  on the Dihedrals tab, **Fit with xTB scan...** fits that torsion;
- on the left, three groups, each showing its current state:
  - **Selected atoms** (rows selected in the Atoms tab): **Protonate (+1)**, **Deprotonate (−1)**
    (formal charge ±1, with the hydrogen placed), **Reset Type**, **Rename Residue...**;
  - **Partial charges**: **CM5 (xTB)...** computes them, **Clear** removes them;
  - **xTB refinement**: **Refine...** gives the bonds and angles from the xTB Hessian and/or fits
    the torsions of the rotatable bonds (DFT library or xTB scans), for the molecule or the
    selected atoms; **Clear** goes back to the DYFF rules.

Edits made here are kept by Undo and used by **Optimize** and by the force field applied on
closing. Force fields are described in [chapter 9](force-fields.md) and DYFF in [chapter 10](dyff.md).

## 8.7 Keyboard

| Key | Effect (while editing) |
|---|---|
| <kbd>a</kbd> | Add tool |
| <kbd>d</kbd> | Delete tool |
| <kbd>b</kbd> | bonds the two selected atoms with the order of the panel |
| <kbd>Delete</kbd> | deletes the selected atoms (editing paused) |
| <kbd>Ctrl</kbd> + *click* on a bond | applies the order of the panel |

The Terminal has Builder commands too: `new`, `add`, `delete`, `bond`, `unbond`
([chapter 6](terminal.md)).
