# 9. Force fields

Every system that is simulated with molecular mechanics (MM), alone or in a QC/MM setup, needs a
force field: atom types, charges, bonded terms and Lennard-Jones parameters. EasyHybrid gets them
in one of three ways:

| Origin | How |
|---|---|
| **Topology files** (AMBER prmtop, CHARMM psf + parameters, GROMACS top, OPLS parameter folders) | **File → New** ([section 5.1](systems-and-files.md#51-creating-a-system)): the force field comes with the files |
| **Prepared by EasyHybrid** | **System → Force Field → Define Force Field**: **Prepare OPLS System...** (OPLS-AA), **Prepare CHARMM System...** (CHARMM c36a2, section 9.3) or **Prepare DYFF System...** ([chapter 10](dyff.md)) |
| **Drawn in the Builder** | the force field chosen in **Force Field Settings** is applied when the Builder closes ([section 8.6](builder.md#86-force-field-of-the-new-system)) |

All force-field tools are in **System → Force Field**:

| Menu item | What it does |
|---|---|
| **Force Field Parameters...** | every parameter of the MM model of a system, measured against the structure (section 9.7) |
| **Parametrization Report...** | the report of the last DYFF modified parametrization ([section 10.5](dyff.md#105-the-parametrization-report)) |
| **Define Force Field → Prepare OPLS System...** | types a protein, nucleic acid or solvated system with OPLS-AA (section 9.2) |
| **Define Force Field → Prepare CHARMM System...** | types a standard protein with pDynamo3's native CHARMM parameter set (section 9.3) |
| **Define Force Field → Combine CHARMM Parameters...** | merges an externally-parametrized ligand (CHARMM `.prm`+`.psf`, e.g. from CGenFF) into a copy of a CHARMM set (section 9.5) |
| **Define Force Field → Combine OPLS Parameters...** | merges an externally-parametrized ligand (Tinker `.key`+`.xyz`, e.g. from LigParGen) into a copy of an OPLS set (section 9.6) |
| **Define Force Field → Prepare DYFF System...** | gives any structure the DYFF force field, metalloproteins included ([chapter 10](dyff.md)) |
| **Define Force Field → Load DYFF Parametrization...** | applies a saved DYFF parametrization folder again |
| **Remove Force Field** | removes the MM model, its charges and the non-bonded model of the active system. Remove the QC region first |

## 9.1 Which force field?

| You have | Use |
|---|---|
| A protein or nucleic acid without metals, for long MD in explicit water | **Prepare OPLS System**: OPLS-AA has a validated water model and good relative conformer energies. Or **Prepare CHARMM System** if you specifically need the CHARMM C36 energy function (e.g. to compare against a CHARMM-GUI/NAMD run) |
| A protein with a ligand or cofactor you already parametrized elsewhere (CGenFF, LigParGen) | **Combine CHARMM Parameters** or **Combine OPLS Parameters** first (section 9.4), then **Prepare CHARMM/OPLS System** pointed at the combined folder |
| A metalloprotein (Zn, Cu, Fe, Ni, Co, Mn...) | **Prepare DYFF System**, DYFF modified: neither OPLS nor pDynamo3's native CHARMM set accepts these ions ([chapter 28](tutorial-metalloprotein.md)) |
| A protein with unusual residues, ligands or protonation states, and no externally-computed parameters at hand | **Prepare DYFF System**: every residue outside the library is parametrized with xTB |
| A small molecule, a metal complex | the Builder, with **DYFF + xTB refinement** |
| A system with AMBER or CHARMM topology files already built by another program | import it with **File → New** |

## 9.2 Prepare OPLS System

**System → Force Field → Define Force Field → Prepare OPLS System...** types a structure with
OPLS-AA and, optionally, solvates it.

![Prepare OPLS System](figures/forcefields/prepare_opls.png)

1. Choose the **System** and **Coordinates** and press **Analyze**. EasyHybrid reads the residues,
   chain breaks, disulfide bridges, protonation states and the residues without OPLS templates.
2. **Residues** tab: every residue, its kind, what will be done and its protonation state. **Show**
   filters the list (needs attention, titratable residues, ligands); the protonation of HIS, ASP,
   GLU, LYS and CYS can be changed in the table. **Residues with missing heavy atoms**: **Rebuild
   them** (default: the atoms are placed from the template, with the side-chain rotamer away from
   the other atoms; minimize and check them) or **Truncate them** (the side chain is removed: ALA,
   or GLY without CB).
3. **Ligands** tab: with **Parametrize residues without OPLS templates** on, ligands, cofactors and
   metal ions get OPLS-AA atom classes by rules and GFN1-xTB CM5 charges. Check the **pH** (for
   ligands without hydrogens), the **CM5 scale factor** (1.00 for xTB; the 1.20 and 1.27 factors of
   the literature are for DFT CM5), the path of **xtb**, and the **Total charge** and **Multiplicity**
   of each ligand. **Review protonation...** (or a double-click on a ligand) shows its N, O and S
   atoms and lets you add or remove protons.
4. **Solvation** tab (optional): **Solvate (TIP3P water)** with the shape, margin, solute–water
   distance, neutralization and salt, as in **Solvate System** ([chapter 13](solvation-and-cells.md)).
5. **Output** tab: **Parameter set** (built-in `protein` by default, or a folder imported with a
   **Combine OPLS Parameters** run — section 9.4), the **New system name** and the **Working
   folder**. A subfolder receives the OPLS parameter set of the system, the ligand files (xTB logs)
   and a report (`prepare_opls_report.md`). **Open the Force Field Parameters window when done**
   opens the window of section 9.7 at the end.
6. **Result**: **New system** (default: the original is kept) or **Replace this system** (prepared in
   place; QC region, selections and restraints are kept where the atoms still exist; **Undo
   replace** brings the original back). Press **Prepare**.

Two atoms of different residues closer than a bond (for example a peptide cap bonded to the first
residue) stop the preparation with a question: answer it to treat only the drawn bonds as bonds,
or remove the cap first. Zn, Cu, Fe and similar ions are not supported by OPLS: use Prepare DYFF
System.

## 9.3 Prepare CHARMM System

**System → Force Field → Define Force Field → Prepare CHARMM System...** types a structure with
pDynamo3's own, native CHARMM parameter set (by default **c36a2**, the CHARMM36 protein force
field bundled with pDynamo3). It is a trimmed sibling of Prepare OPLS System: same residue table,
protonation editing and Replace/New-system machinery, but **no ligand parametrization and no
solvation step**, because the key concept to understand before using it is its scope:

> **c36a2 only covers the 20 standard amino acids, water and Na⁺/K⁺/Cl⁻.** It has no entry for
> ligands, cofactors, nucleic acids or metal ions. A residue outside that list is reported as
> **unsupported** and blocks preparation — it is never silently skipped or guessed. If you need one
> of those residues, either parametrize it yourself and use **Combine CHARMM Parameters**
> (section 9.5) first, or use **Prepare DYFF System** instead ([chapter 10](dyff.md)), or (for
> metalloproteins) **Prepare DYFF System**/DYFF modified ([chapter 28](tutorial-metalloprotein.md)).

![Prepare CHARMM System: the Residues tab after Analyze](figures/forcefields/prepare_charmm_residues.png)

1. Choose the **System** and **Coordinates** and press **Analyze**. EasyHybrid reads the residues,
   chain breaks, disulfide bridges, protonation states and the residues without a CHARMM template —
   exactly the same structural analysis Prepare OPLS System uses, just typed afterwards with CHARMM
   instead of OPLS.
2. **Residues** tab: every residue, its kind and status. **Show** filters the list (**All
   residues**, **Needs attention**, **Titratable** HIS/ASP/GLU/LYS/CYS, or **Unsupported (no CHARMM
   template)** — use this last filter to see at a glance what would block preparation). The
   protonation state of a titratable residue can be edited directly in the table.
   **Residues with missing heavy atoms**: **Rebuild them** (default) or **Truncate them**, same
   meaning as in Prepare OPLS System.
3. **Output** tab: **Parameter set** (section 9.4), **New system name** and **Working folder**. The
   folder receives a report, `prepare_charmm_report.md`. **Open the Force Field Parameters window
   when done** shows the resulting CHARMM term counts immediately (section 9.7).
4. **Result**: **New system** or **Replace this system**, with **Undo replace** — identical to
   Prepare OPLS System.
5. Press **Prepare**.

If **Analyze** finds any unsupported residue, **Prepare** refuses with a clear message naming them,
instead of building a system with holes in its force field:

```
Residues without a CHARMM (c36a2) template: ADN, MG.
Not supported by this tool (ligands, cofactors and metal ions need a different force field,
e.g. AMBER/tleap for metalloproteins or OPLS for small-molecule parametrization).
```

### Case study: a standard protein and a protein with a cofactor

**1L2Y** (Trp-cage, 20 standard residues, no water or ions) analyzes cleanly — every residue reads
`ok` or a titratable default — and **Prepare** succeeds directly. Opening **Force Field
Parameters...** afterwards confirms the full CHARMM term set was built from the structure alone:

![Force Field Parameters of the prepared CHARMM system: 53 bond, 123 angle, 42 Urey-Bradley, 9
out-of-plane, 6 CMAP and 131 Fourier-dihedral parameters, 25 Lennard-Jones types](figures/forcefields/prepare_charmm_report.png)

**1BX4** (a kinase with three Mg²⁺ ions and two copies of an adenosine cofactor, ADN) is the
opposite case: with the **Unsupported** filter, the five offending residues stand out immediately —

![Prepare CHARMM System: 1BX4 filtered to "Unsupported (no CHARMM template)" — three Mg2+ and two
copies of ADN](figures/forcefields/prepare_charmm_unsupported.png)

— and pressing **Prepare** stops with the message quoted above, naming `ADN` and `MG`, rather than
building a protein with the metal sites or the cofactor silently missing their force field. For
this kind of system, either parametrize ADN externally and bring it in with **Combine CHARMM
Parameters** (section 9.5), or switch to **Prepare DYFF System** for the whole structure.

## 9.4 Choosing or combining a parameter set

Both Prepare OPLS System and Prepare CHARMM System have a **Parameter set** combobox on their
Output tab. The key concept behind it: **pDynamo loads exactly one parameter-set folder per force
field, never two at once** — a protein's native set and a ligand's externally-computed parameters
cannot both be active for the same system at the same time. So, when a system needs something the
bundled set does not have, EasyHybrid's answer is to **merge the two into one new folder on disk**
first (sections 9.5 and 9.6), and only then point the preparation tool at that merged folder.

![The Parameter set picker, pointed at a folder combined earlier with Combine CHARMM
Parameters](figures/forcefields/parameter_set_picker.png)

- The combobox always lists the **built-in sets** pDynamo3 ships (`c36a2` for CHARMM, `protein` for
  OPLS) first.
- **Import folder...** (the last entry) opens a folder chooser for any other pDynamo-format
  parameter-set folder — typically one written by **Combine CHARMM/OPLS Parameters**, but any
  folder with the right files is accepted. It is checked before being accepted (it needs
  `atomTypes.yaml` plus either a `components/` sub-folder or a `patterns.yaml`); an unrelated
  folder is rejected with a clear message instead of failing later during preparation.
- Once imported, the folder is listed as **"\<name\> (imported)"** for the rest of that window
  session and stays selected until you pick another one.

## 9.5 Combine CHARMM Parameters

**System → Force Field → Define Force Field → Combine CHARMM Parameters...** merges a CHARMM
`.prm` (parameters) + `.psf` (XPLOR-format structure) pair — the kind of files produced by
[CGenFF](https://cgenff.com) or CHARMM-GUI for one ligand — into a copy of a native
CHARMM set, writing a brand-new folder with everything merged.

![Combine CHARMM Parameters, after Analyze: the report lists exactly what would be
added](figures/forcefields/combine_charmm_analyze.png)

1. **Base parameter set**: the set to start from (default `c36a2`).
2. **Parameter file(s) (.prm)**: one or more CHARMM parameter files (**Add files...**/**Remove
   selected**); several are merged together, as CHARMM itself does when you give it more than one
   `toppar` file.
3. **Structure file (.psf)**: the one XPLOR-format PSF for the molecule being added. A legacy PSF
   that uses plain integer atom-type codes instead of text labels is rejected with a message asking
   you to regenerate it in XPLOR format.
4. **Output folder** and **New folder name** (defaulted from the base and PSF names).
5. **Analyze**: parses the files and fills the report below **without writing anything** — new
   atom types, new Lennard-Jones entries, new bonds/angles/Urey-Bradley/dihedrals (and how many of
   each were already in the base set, reused as-is), the residue found, and the impropers (next
   paragraph). Review it, then press **Build Combined Folder** to actually write the new folder.

**Nothing in the base set is ever overwritten.** Every new atom type, bonded term and residue is
checked against what the base folder already has; only genuinely new material is appended, and a
name that collides (an atom type, a specific bond/angle/dihedral, or a residue name already used by
the base set) is reported, never silently replaced.

### Key concept: why some impropers are reported as "needs manual review"

pDynamo's own CHARMM sets store improper (out-of-plane) terms as a force-constant-only, always-
planar quantity — there is no column for the equilibrium angle at all. A raw CHARMM `.prm` improper,
on the other hand, can have a non-zero reference angle (`psi0`). **Combine CHARMM Parameters only
converts an improper automatically when its source `psi0` is (numerically) planar**; anything else
is left out of the combined folder and listed explicitly, with its atoms and `psi0`, instead of
being silently added with the wrong reference angle or silently dropped without a trace:

```
## Impropers
- Converted (planar, psi0 ~= 0): 0.
- **Needs manual review** (non-planar psi0, not added):
  - D0-D1-D8-D2 (psi0 = 180.00 deg, Kpsi = 1.5186)
  - D1-D2-D4-D3 (psi0 = 180.00 deg, Kpsi = 12.8664)
  ...
```

When this happens, the molecule still gets every bond, angle, Urey-Bradley, dihedral and
Lennard-Jones term it needs — only those specific out-of-plane restraints are missing, which in
practice shows up as slightly softer out-of-plane flexibility at that one centre, not as a crash or
a wrong energy elsewhere. Check the listed atoms against the source `.prm`'s documentation if you
need that restraint; it is usually safe to proceed without it for a single ring or exocyclic centre.

### Case study: adding a ligand (theophylline) to c36a2

Using the CHARMM-format files in `examples/dyff_eh_namd_export/output/theophylline/`
(`theophylline.prm`+`theophylline.psf`, a 21-atom ligand) against base set `c36a2`:

1. Base parameter set `c36a2`, Parameter file `theophylline.prm`, Structure file
   `theophylline.psf`, **Analyze**. The report reads: *21 new atom types, 0 reused, 21 new
   Lennard-Jones entries; 22 bonds added, 37 angles added, 48 new dihedral angle combinations (72
   terms); residue LIG added.* All 8 distinct out-of-plane centres this ligand needs come back
   under "needs manual review" (`psi0 = 180°` throughout — a convention of the exporter that wrote
   this particular pair, not something this tool can safely auto-correct).
2. **Build Combined Folder** writes `c36a2_plus_theophylline/` and confirms:

   ![Combine CHARMM Parameters, after Build: the new folder's path is shown at the bottom and in
   the report](figures/forcefields/combine_charmm_done.png)

3. Back in **Prepare CHARMM System**, the Parameter set combobox's **Import folder...** picks that
   new folder up (screenshot in section 9.4) — from here on, preparing any system whose sequence
   includes a `LIG` residue types it with the merged set, bonds/angles/dihedrals/LJ included.

## 9.6 Combine OPLS Parameters

**System → Force Field → Define Force Field → Combine OPLS Parameters...** is the OPLS sibling of
section 9.5: it merges an externally-parametrized ligand into a copy of a native OPLS set (default
`protein`). The external format here is **Tinker** (`.key` parameters + `.xyz` structure) — the
format [LigParGen](https://zarbi.chem.yale.edu/ligpargen/) (the standard OPLS-AA/CM1A web service)
offers under its "TINKER" download option, among several others.

![Combine OPLS Parameters, after Analyze](figures/forcefields/combine_opls_analyze.png)

1. **Base parameter set** (default `protein`), **Parameter file (.key)**, **Structure file (.xyz)**.
2. **Residue name**: unlike a PSF, a plain TINKER `.xyz` file carries **no residue name at all** —
   just atom names, positions, a Tinker atom-type number per atom, and bonded-neighbour indices.
   EasyHybrid suggests one from the file name (uppercased, up to 4 characters); rename it to
   whatever 3–4 letter code you want the residue to have in the structures you will build later.
3. **Output folder** and **New folder name**.
4. **Analyze**, review the report, **Build Combined Folder** — same two-step flow as section 9.5.

The same "never overwrite, always report" rule applies: an atom type, bonded term or residue name
already in the base set is reused, never duplicated or replaced. Out-of-plane (improper) terms need
no special caution here, unlike CHARMM's: OPLS's own native format is already force-constant-only,
matching how LigParGen's own Tinker output already represents them, so there is no separate
"needs manual review" case for this tool.

### Case study: a minimal worked example

No real LigParGen download was used for this walkthrough — the point here is to show the mechanics
with a small, hand-built Tinker pair (not a real drug). The fragment has two carbons (`CT`, already
in `protein`), several hydrogens (`HC`, already in `protein`), and one placeholder substituent type
(`ZZ`, standing in for whatever element a real ligand would bring) on the first carbon:

1. Base parameter set `protein`, the `.key`/`.xyz` pair, residue name `LIG`, **Analyze**. The
   report reads: *1 new atom type (ZZ, the carbons and hydrogens are reused from `protein` as-is),
   1 new Lennard-Jones entry; 1 bond added (the carbon–ZZ bond — the carbon–carbon and carbon–
   hydrogen bonds were already in `protein`), 2 angles added, 1 out-of-plane term added.* This is
   exactly the point of the tool: only the genuinely new material around the new substituent gets
   added, everything the base OPLS-AA set already defines for ordinary sp³ carbons and hydrogens is
   reused untouched.
2. **Build Combined Folder** writes `protein_plus_LIG/`:

   ![Combine OPLS Parameters, after Build](figures/forcefields/combine_opls_done.png)

3. The new folder is then selectable from Prepare OPLS System's **Parameter set** picker exactly as
   in the CHARMM case study.

With a real LigParGen Tinker download the steps are identical; only the numbers in the report
change (more atom types and terms for a real drug-like molecule, and real OPLS-AA/CM1A charges
instead of a placeholder).

## 9.7 Force Field Parameters

**System → Force Field → Force Field Parameters...** shows the MM model of any system: DYFF, OPLS,
AMBER or CHARMM.

![Force Field Parameters of an AMBER system](figures/forcefields/ff_parameters.png)

- **Sidebar**: **Report** (a summary: atoms, total charge, number of parameters and terms of each
  kind), then one page per kind of parameter (charges, harmonic bonds, angles, dihedrals,
  impropers, Lennard-Jones types) with its count.
- **Tables**: one row per parameter, with its atom types, its values and the number of terms that
  use it.
- **Detail pane**: select a row to see the parameter, the value measured in the structure, and its
  atoms highlighted in the 3D view (**Show in 3D**); the arrows go through every term that uses it.

![The Zn–NE2 bond of a DYFF system: r0 and k from the xTB Hessian, against the distance measured](figures/forcefields/s09_ff_bonds.png)

For OPLS systems prepared by EasyHybrid the window is also an editor: each parameter has a
quality color (green, yellow, red), a filter shows only the problems, the values can be edited
and applied, and a dihedral can be fitted to a relaxed xTB scan (**Fit with xTB scan**). Other
systems are read-only (the header says *read-only*).

Units are pDynamo's: kJ/mol and Å; harmonic terms are E = k (x − x₀)², without the factor ½. The
Terminal command `ffinfo` prints the same summary as the Report page.

## 9.8 The non-bonded model

The non-bonded model decides how the electrostatic and Lennard-Jones interactions are summed:

- **full**: every pair, without a cut-off (small systems, molecules in vacuum);
- **cut-off**: pairs within an inner/outer cut-off (8/12 Å by default), the usual choice for large
  and periodic systems.

The preparation tools set it automatically (full without periodicity, cut-off in boxes).
**System → Add → NB Model** defines a cut-off model on the active system, and **System → Remove →
NB Model** removes it. QC/MM systems that use ORCA or DFTB+ get the non-bonded model of that
program when the QC region is defined ([chapter 11](qc-region.md)).

## 9.9 Removing a force field

**System → Force Field → Remove Force Field** removes the MM model, the MM charges and the
non-bonded model of the active system; the coordinates, bonds and selections stay. Remove the QC
region first (**System → Remove → QC Atoms**). DYFF edits and charges stored on the objects are
cleared too.
