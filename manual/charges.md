# 12. Atomic charges

The MM charges carry the electrostatics of a force field and, in QC/MM, the field felt by the QC
region. Force fields from topology files and from the preparation tools bring their charges; the
tools of **System → Charges** compute new ones or correct them:

| Tool | What it does |
|---|---|
| **Charge Block Inspector** | shows the charge of every residue against an integer and corrects it, with a report (section 12.1) |
| **Fragment-Based Charge Assignment** | xTB charges of a large system, computed fragment by fragment in the field of the others (section 12.2) |
| **ESP / RESP Charges...** | charges fitted to the electrostatic potential of a molecule: ESP and the two-stage RESP of AMBER (section 12.3) |

The Builder computes CM5 charges of the molecule being edited ([chapter 8](builder.md)), and
the DYFF and OPLS preparations give charges to every residue they parametrize
([chapters 9](force-fields.md) and [10](dyff.md)).

## 12.1 Charge Block Inspector

Residues whose MM charges do not add up to an integer (charges read from files with few decimals,
edited by hand, copied between systems or computed for fragments) leave the system with a
fractional total charge. **System → Charges → Charge Block Inspector** shows how far each residue is
from an integer charge, what the correction would change, and applies it only when asked.

![Charge Block Inspector: the deviation of each residue of a chignolin with perturbed charges](figures/charges/charge_block_inspector.png)

**System** (top): the system, with its number of atoms and residues and its total MM charge.

**Options** (left):

| Option | Meaning |
|---|---|
| **Tolerance (e)** | residues whose charge is within this distance of their target are left as they are (10⁻⁴ e by default) |
| **Correction** | how the difference is spread over the atoms of a residue: **Same shift on every atom** (the classic correction: Δq = d/n on each of the n atoms), or **Proportional to \|q\|** (each atom takes a share proportional to its charge; atoms without charge, such as nonpolar hydrogens or dummy atoms, keep zero) |
| **Show** | the residues listed: all, the non-integer ones, or those whose target was set by hand |

The line under the buttons summarizes the result: how many residues will change, the total charge
before and after, and the largest change on one atom. **Nothing changes until Apply.**

**The plot** shows the deviation of each residue from its target (charge − target, in e): red bars
for residues with too much charge, blue for too little (the 60 largest, when there are more). A
*click* on a bar selects the residue in the 3D view and in the table. When every residue is already
integer, the plot shows the charged residues instead.

**The tabs**:

- **Residues**: residue, chain, number of atoms, current **Charge**, **Target**, **Deviation**, the
  **Shift per atom** of the correction and the **Status**. The target is the nearest integer; it
  can be typed in the table (an integer) to give a residue another charge, for example when a
  protonation state was assigned the wrong charge. **Reset Targets** goes back to the nearest
  integers. A *double-click* selects the residue in the 3D view.
- **Atoms**: the atoms of the residue chosen in the table, with their charge **Before** and
  **After** the correction and the **Change**.
- **Report**: the number of residues and atoms changed, the total charge before and after, the
  largest change on one atom, the tolerance, the correction and the residue with the largest
  deviation, followed by every residue that changes. Targets set by hand far from the nearest
  integer are listed under a warning.

![The report, with a target set by hand (ASP.3 to 0) and the proportional correction](figures/charges/charge_block_report.png)

**Actions**:

| Button | What it does |
|---|---|
| **Apply** | writes the corrected charges into the MM model of the system and reports it in the Status panel. The corrected charges also become the reference charges used when a QC region is defined later ([chapter 11](qc-region.md)) |
| **Undo** | brings back the charges before the last Apply (the window keeps one step per Apply) |
| **Select Non-integer Residues** | selects in the 3D view every residue that the correction changes |
| **Export Report...** | writes the report and every change of charge, atom by atom (atom, residue, name, before, after, change), as a text file |

**Systems with a QC region**: the window shows the diagnosis, but **Apply** is disabled: the MM
charges around the QC atoms are already redistributed when a QC region is defined. Correct the
charges first (remove the QC region with **System → Remove → QC Atoms** if needed), then define the
QC region.

**Notes**

- A deviation of a few thousandths of e is rounding; a deviation near ±1 means a residue with the
  wrong charge (a protonation state, a missing or extra hydrogen): fix the structure or the
  protonation rather than spreading a whole charge over the atoms.
- The proportional correction changes the charged atoms more and leaves the nonpolar hydrogens
  untouched; the same shift on every atom is the usual choice for small roundings.
- The correction never changes the integer charge of a residue that is already integer within the
  tolerance.

## 12.2 Fragment-based xTB charges

![xTB fragment charges](figures/charges/fragment_charges.png)

**System → Charges → Fragment-Based Charge Assignment** computes xTB charges for a whole system (a
protein, a solvated complex) that is too large for one xTB calculation:

1. **Fragment level**: *residue*, *segment* or *chain*, or *selection* to build fragments from the
   current selection. **Build fragments** fills the table with one row per fragment and a suggested
   formal **Charge** and **Mult**iplicity, which can be edited. **Use** decides which fragments are
   recomputed (unchecked fragments keep their MM charges but still enter the embedding).
2. **Method** (GFN1, GFN2 or GFN0) and **Charge model** (CM5, only with GFN1; Mulliken with any
   GFN). **Boundary** decides what happens to the charge of the capping hydrogens:
   *redistribute* (added to the atom they cap), *discard*, or *keep_on_boundary*.
3. **Tolerance** (largest change of an atomic charge between cycles, in e), **Max cycles**,
   **Processes** (fragments computed in parallel), **Factor** (a scale applied to the final
   charges), the **xTB path** and a **Temp folder**.
4. **Run**: every fragment is computed with xTB in the point charges of the others, and the cycles
   repeat until the charges stop changing. **Apply to system** writes the converged charges into the
   MM charges of the system.

The in-situ charges are more polar than gas-phase CM5 charges of the same residues; compare
energies and structures before using them in production.

## 12.3 ESP and RESP charges

![ESP / RESP Charges](figures/charges/esp_resp.png)

**System → Charges → ESP / RESP Charges...** fits atomic charges to the electrostatic potential
of a molecule, as AMBER does for its force fields:

1. **Atoms**: the **Whole active system** or the **Selected molecule(s)** (select by molecule;
   **Refresh** reads the selection again). The fit treats the molecule in the gas phase.
2. **Calculation**: the **QC level**, the **Charge** and the **Multiplicity**. HF/6-31G* is the
   level of the AMBER force fields and GAFF; B3LYP and PBE with 6-31G* or def2-SVP are also offered.
   These run in the gas phase with ORCA when it is installed ([chapter 14](external-programs.md)),
   otherwise with pDynamo's own SCF (practical only for small molecules); the potential is computed on Merz–Kollman
   surfaces at 1.4–2.0 × the van der Waals radii. GFN2-xTB (gas phase or ALPB water) is fast but
   approximate (about 0.05 e from HF/6-31G* RESP on average); it uses `xtb --esp` on its own grid.
3. **Run**. The table lists, for every atom, the **Current MM** charge and the fitted **ESP**,
   **RESP-1** and **RESP-2** charges. RESP uses hyperbolic restraints on the heavy atoms (a =
   0.0005 in stage 1, 0.001 in stage 2, b = 0.1), with CH₂ and CH₃ groups refitted in stage 2 and
   equivalent atoms averaged (Bayly et al., 1993); the results match the AmberTools `resp` program.
4. Choose the **Charge set** (RESP-2, the AMBER two-stage charges, is the default) and **Apply to MM
   Model** to replace the MM charges of these atoms. **Show as Labels** writes the charges in the
   3D view; **Export...** saves the table.

RESP charges at HF/6-31G* are the natural choice for MM regions around a DFT QC region; CM5 charges
go better with NDDO and xTB QC regions.

## References

- CM5: Marenich, A. V.; Jackson, S. V.; Cramer, C. J.; Truhlar, D. G. *J. Chem. Theory Comput.*
  **2012**, *8*, 527–541.
- RESP: Bayly, C. I.; Cieplak, P.; Cornell, W.; Kollman, P. A. *J. Phys. Chem.* **1993**, *97*,
  10269–10280.
- Merz–Kollman surfaces: Singh, U. C.; Kollman, P. A. *J. Comput. Chem.* **1984**, *5*, 129–145.
