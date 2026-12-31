# 13. Solvation and cells

| Tool | Menu | For |
|---|---|---|
| **Solvate System** | **System → Solvate System...** | a DYFF or OPLS system in a box or a droplet of TIP3P water, with ions |
| **Solvate in the Builder** | Builder toolbar | a molecule being built, in water or another solvent ([chapter 8](builder.md)) |
| **Prepare OPLS System**, Solvation tab | **System → Force Field → Define Force Field** | solvation as part of the OPLS preparation ([chapter 9](force-fields.md)) |
| **Cell and Symmetry** | **System → Cell and Symmetry** | show, edit, center and expand the periodic cell (section 13.2) |
| **Merge With...** | **System → Merge With...** | a solute and a solvent box, or two molecules, as one system (section 13.3) |

## 13.1 Solvate System

**System → Solvate System...** puts a system that already has its force field (DYFF or OPLS) in
TIP3P water, with counter-ions and salt. The water and the ions get the solute's force field; the
solute keeps its parameters. The result is a new system. AMBER and CHARMM systems are solvated by
the programs that wrote their topology (tLeap, CHARMM-GUI, psfgen); the window says so.

![Solvate System](figures/solvation/solvate.png)

| Field | Meaning |
|---|---|
| **System**, **Coordinates** | the solute and the object (and its current frame) used as the starting structure. The system must have an OPLS or DYFF force field and no QC region |
| **Shape** | **Cube** (periodic; edge = largest solute extent + 2 × padding), **Rectangular box** (periodic; each edge = the extent along that axis + 2 × padding) or **Sphere** (a water droplet, not periodic; for cluster models and QC/MM) |
| **Padding (Å)** | water between the solute and the edge of the box or the droplet surface. 10 Å is the usual choice for MD with a 10–12 Å cut-off |
| **Water–solute distance (Å)** | waters with any atom closer than this to the solute are removed (2.4 Å, the tLeap default) |
| **Align the solute's principal axes with the box edges** | rectangular box only: the longest dimension along x, for a smaller box |
| **Neutralize the system (counter-ions)** | cations or anions until the total charge is zero |
| **Salt (mol/L)** | extra cation/anion pairs on top of the counter-ions (0.15 M is physiological; 0 adds counter-ions only) |
| **Cation**, **Anion** | OPLS: Na⁺, K⁺, Cl⁻. DYFF: also Li⁺ and Br⁻ |
| **New system** | the name of the solvated system |

**Solvate** builds the new system. Selections and fixed atoms of the solute are copied; restraints
must be defined again. The non-bonded model is set with a cut-off and periodic boundary conditions.

![1ZNF solvated: 1976 waters, 9 Cl⁻ and 5 Na⁺ in a 41.2 Å cube](figures/forcefields/s12_solvated.png)

The water box is a replicated pre-equilibrated TIP3P box: periodic boxes lose a few percent of
density at the boundaries. Minimize the solvated system and equilibrate it at constant pressure
before production. With DYFF, the water is TIP3P charges on DYFF bonded terms: it is not a
validated water model, so check the density during equilibration.

## 13.2 The periodic cell

**System → Cell and Symmetry**:

| Item | What it does |
|---|---|
| **Show Cell** / **Hide Cell** | draws the edges of the cell in the 3D view |
| **Edit Cell** | the cell of a system (below) |
| **Center in Cell...** | moves the molecules back into the cell, optionally with the selection at its center |
| **Expand to P1 / Supercell...** | a new system with every symmetry image and, optionally, several cells |

![Edit Cell](figures/solvation/edit_cell.png)

**Edit Cell**: choose the **System** and the **Object / frame**, tick **Periodic system (cell /
symmetry enabled)** for a system without a cell, choose the **Crystal system** (cubic, tetragonal,
orthorhombic, monoclinic, triclinic, hexagonal) and give **a, b, c** (Å) and **alpha, beta, gamma**
(°); the fields that the crystal system fixes are disabled. **Apply** keeps the window open, **OK**
closes it.

![Center in Cell](figures/solvation/center_in_cell.png)

**Center in Cell...** (pDynamo `CrystalCenterCoordinates`, on the frame shown): **Wrap** *whole
molecules (bonded groups)* or single *atoms* back into the cell; **Put the selection at the centre
of the cell** first moves the selected atoms (a protein, a solute) to the center. The result is a
new object of the system; QC atoms are kept together.

![Expand to P1 / Supercell](figures/solvation/expand_p1.png)

**Expand to P1 / Supercell...** (pDynamo `CrystalExpandToP1`): every symmetry image of the
asymmetric unit, in na × nb × nc cells (the window gives the resulting number of atoms). The result
is a new system; the force field and the non-bonded model are kept.

The Trajectory tools **Reimaging (Wrapping)** and **Box Density** work on the cell of every frame
([chapter 25](trajectory-analysis.md)).

## 13.3 Merging systems

**System → Merge With...** makes a new system from two systems, each with the coordinates of one of
its objects: a protein and a ligand prepared apart, or a solute and a solvent box. It uses
pDynamo's `MergeByAtom`, so both systems must have the same kind of energy model (for example two
OPLS or two DYFF systems); the new system gets a cut-off non-bonded model. Give the **System Name**,
the **System Tag** and the **Color** of the new system.
