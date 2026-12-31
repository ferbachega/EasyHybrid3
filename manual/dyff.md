# 10. DYFF

**DYFF**, the *Dynamo Force Field*, is pDynamo's general force field. It comes from the Universal
Force Field (UFF) of Rappé et al., with the metal-organic framework extensions of Addicoat et al.
and Coupry et al. It has two useful properties:

- **atom types come from the chemistry alone**: element, hybridization and bond orders. Any
  molecule, including ones with metals, can be typed without a residue template;
- **it has no electrostatics of its own**: the charges must come from elsewhere.

Plain UFF is meant for rough geometries, not for production simulations. EasyHybrid adds several
layers on top of pDynamo's `dyff-1.0` parameters to make DYFF usable in production simulations;
the result is **DYFF modified**.

| Layer | What it adds |
|---|---|
| **Charges** | CM5 charges from GFN1-xTB for small molecules (or RESP, [chapter 12](charges.md)); charges from the residue library for proteins |
| **Polar-hydrogen LJ** | H bonded to N, O or S gets a small Lennard-Jones type (σ = 1.0 Å), so that hydrogen bonds do not sit inside the repulsive wall of plain UFF hydrogens |
| **xTB refinement** | bond and angle force constants from an xTB Hessian (modified Seminario method), calibrated against DFT for each chemical environment |
| **DFT torsion library** | torsion profiles for each chemical environment, fitted to ~18 000 B3LYP-D3BJ/DZVP torsion scans; rotatable bonds not in the library can get a relaxed xTB scan |
| **Residue library** | ready-made, force-matched parameters and charges for the standard amino acids and their protonation states |
| **Metal sites** | metal–donor bonds, DYFF metal types, and xTB parameters for the metal and its ligands |
| **Water and ions** | TIP3P charges and oxygen LJ for water; formal charges for ions |

The result is an ordinary pDynamo MM model: minimization, molecular dynamics, scans, umbrella
sampling and QC/MM all work with it. xTB must be configured in **Preferences**
([chapter 7](preferences.md)).

## 10.1 Which path to follow

| You have | Follow |
|---|---|
| A small molecule, an isolated ligand or metal complex | **Path A**: the Builder, with **DYFF + xTB refinement** ([chapter 8](builder.md#86-force-field-of-the-new-system)) |
| A protein, with or without ligands, cofactors, solvent or metal ions | **Path B**: **System → Force Field → Define Force Field → Prepare DYFF System...** |

## 10.2 Path A: small molecules in the Builder

1. Open the molecule in the Builder: **New** to draw or build from the libraries, or **Edit an
   existing system** for a loaded mol2, sdf or pdb file (bond orders are perceived).
2. Check the chemistry: bond orders (aromatic rings, carboxylates, charged groups), formal charges
   (**Protonate** / **Deprotonate**) and hydrogens. DYFF types, environment codes and library
   matches all depend on it.
3. In **Force Field Settings**, choose **DYFF + xTB refinement**: method (GFN2-xTB with implicit
   water, or g-xTB, gas phase only), **Implicit water (ALPB)** (use it whenever the molecule has a
   formal charge), Hessian bonds/angles and torsions, CM5 charge scale, non-bonded model, and
   whether EasyHybrid asks on closing.
4. Close the Builder and answer **Yes** to *Incorporate ... with the DYFF + xTB refinement force
   field?*. The xTB refinement runs in the background; the status bar and the Status panel report
   how many terms were calibrated, how many torsions came from the library and from scans, and any
   warning.
5. Check the parameters in **Force Field Parameters...** ([chapter 9](force-fields.md)) or in
   the Builder's **DYFF Parameters and Protonation...** window.

## 10.3 Path B: proteins and metalloproteins

**System → Force Field → Define Force Field → Prepare DYFF System...** first asks which version
to use and where to put the result:

![Choosing the DYFF version](figures/forcefields/s03_dyff_version.png)

| Version | What it does |
|---|---|
| **DYFF modified** (recommended) | standard residues from the residue library; the rest (ligands, metal sites, unusual residues) refined with xTB on capped fragments: CM5 charges, bonds and angles from the xTB Hessian, torsions from the DFT library. A raw structure is prepared first |
| **DYFF 1.0-EH** | the DYFF rules with the extra atom types of EasyHybrid (aromatic P, Se and B, boranes, metals). Needs bond orders; charges already on the object are kept, otherwise there are none |
| **DYFF 1.0** | pDynamo's original parameter set, unchanged |

**Result**: **New system** (default) creates a copy named `<system>_DYFF` and keeps the original;
**Apply to this system** changes the active system. A raw structure always gives a new system. A
system with a QC region must have it removed first (**System → Remove → QC Atoms**).

### The preparation window

A structure without bonds, such as a PDB file without CONECT records, opens the preparation
window. It shows what was found in the file and what will be done:

![Preparation window for 1ZNF: two peptide caps to remove and one zinc site with four donors](figures/forcefields/s04_dyff_prepare.png)

| Section | What to check |
|---|---|
| **Summary** | number of residues, chain breaks and disulfides |
| **Covalently bound residues** | peptide caps (ACE, NME, NH2) and covalent ligands cannot be linked; **Remove them** (default) leaves a free N- or C-terminus |
| **Truncated residues** | residues with missing heavy atoms. **Complete** (default) places the missing atoms with standard geometry, choosing the rotamer that avoids clashes; minimize and check them |
| **Metal sites** | one row per metal: donors and distances (Å), **Model**, **Charge** and **Multiplicity**, all editable. *Bonded*: metal–donor bonds, refined with xTB together with the donor residues (coordinating Cys become thiolates, His is protonated on the other nitrogen, Asp and Glu are deprotonated, coordinated water is left unbonded). *Ionic*: a point charge with Lennard-Jones (default for Mg and Ca). A bonded site with fewer than 2 donors in the file becomes ionic, with a warning |
| **Ligands** | hydrogens and bond orders at the chosen **pH** |
| **Options** | **Ligand charges**: **CM5** (GFN1-xTB, the default), **RESP on the GFN2-xTB potential** (fast) or **RESP on the HF/6-31G\* potential** (the AMBER level; with ORCA when installed, otherwise pDynamo, up to about 22 atoms); **Implicit water (ALPB)** for the CM5 charges and Hessians; **Hessian method** GFN2-xTB or g-xTB (gas phase only); **CM5 charge scale**; **New system name**; **Scan with xTB** the flexible bonds that the torsion library does not cover (slow, off by default; section 10.4) |

Typical multiplicities: Zn(II) 1, Cu(II) 2, high-spin Fe(II) 5, high-spin Fe(III) 6.

Click **Prepare and apply DYFF**. The new system is built, and then EasyHybrid asks the charge and
multiplicity of the xTB calculations:

![Charge and multiplicity of the xTB calculations](figures/forcefields/s05_dyff_charge.png)

The default charge is the sum of the formal charges; the default multiplicity is the metal site's.
The multiplicity must agree with the number of electrons: odd (1, 3, 5) for an even count, even
(2, 4, 6) for an odd one. The xTB calculations run in the background (1–5 minutes per metal site
with GFN2-xTB; g-xTB is 2–3 times slower); the result is reported in the status bar and in the
Status panel. The new system has:

- hydrogens, bond orders and residue names;
- metal–donor bonds and DYFF metal types (for example `Zn:Tet:+2`, `Ca:Oct:+2`);
- the standard residues from the residue library;
- the out-of-library groups (the metal with its donor residues, ligands, unusual residues), each
  refined in a capped sub-system: CM5 charges with the site multiplicity, an xTB Hessian
  calibrated to DFT where an environment code exists, torsions from the DFT library;
- water and ions: TIP3P charges and oxygen LJ for water, formal charges for ions.

A system that already has bonds and bond orders (an OPLS system, a mol2 file, a system drawn in
the Builder) opens the shorter **DYFF + residue library** dialog: the residue match, the same xTB
options, and the charge and multiplicity.

[Chapter 28](tutorial-metalloprotein.md) goes through the whole preparation of a zinc finger and
of rubredoxin.

## 10.4 Automatic xTB torsion scans

By default, out-of-library groups take their torsions only from the DFT torsion library; a
rotatable bond whose environment is not in the library keeps the generic DYFF rule. The final
message reports the coverage: *X of Y rotatable bonds from the DFT torsion library*.

**Scan with xTB and fit the flexible bonds not in the torsion library** gives those bonds their own
torsion:

1. **Which bonds**: only flexible bonds of the atoms outside the residue library. Bonds in rings,
   double, triple and aromatic bonds, amide-like bonds (amides, ureas, carbamates, amidines),
   symmetric terminal rotors (CH₃, NH₂, NH₃⁺) and bonds already in the library are skipped.
2. **The scan**: a relaxed GFN2-xTB scan (24 points, every 15°, with the implicit-solvent setting of
   the charges), on the capped sub-system used for the Hessian; the scans run in parallel.
3. **The fit**: the torsion is fitted self-consistently to the xTB profile, on top of the Seminario
   bonds and angles and the CM5 charges.
4. **Acceptance**: a fit is kept only if it lowers the error against the xTB profile by at least
   10%; fits still above 2 kcal/mol are reported with a warning.

One scan costs from seconds to a few minutes (ATP: 4 bonds in 160 s; folic acid: 1 bond in 67 s).
A large remaining error means that the relaxed xTB profile is not a pure torsion (internal hydrogen
bonds forming and breaking, as in phosphates and polyols): check these bonds before production.

## 10.5 The parametrization report

Every DYFF modified run writes a folder `dyff_param_<system>_<date>/` in the working folder of the
system: `parametrization.json` (everything needed to apply the parameters again), `report.html`
and the original xTB (or ORCA) logs. After an interactive run, the **Parametrization Report**
window opens; open it later with **System → Force Field → Parametrization Report...**.

![The DYFF Parametrization window: CM5 against RESP charges of ATP](figures/forcefields/parametrization_report.png)

The tree on the left has the views: Overview, charges (per atom, CM5 against RESP, RESP fits),
bonds, angles, library torsions, the scan overview and one entry per scanned bond (profiles of xTB,
the DYFF rule and the fit), and the logs. Rows can be selected in the 3D view, the atoms colored
by charge, and the frames of a scan played in the 3D view. **Check selected / all with xTB scan**
compares library torsions with an xTB scan of the same fragment.

![Scanned torsions of ATP: error of the DYFF rule and of the fit against the xTB profiles](figures/forcefields/parametrization_scans.png)

**System → Force Field → Define Force Field → Load DYFF Parametrization...** applies a saved folder
to a system with the same atoms (for example the same ligand loaded again), without running xTB.
The Terminal command is `dyffload folder=...`.

## 10.6 Transition metals

- DYFF types the metals, and the xTB Hessian gives the bonds and angles around them. In
  sub-systems, a metal always keeps its ligands and never gets a capping hydrogen.
- **Not validated against DFT**: the DFT libraries contain no metals, so these terms keep their
  xTB values. Compare with crystal structures before a production run.
- **Metal-containing cofactors (heme, Fe–S clusters) are not supported yet**; the window warns
  about them.
- **Weak axial bonds** are too short with GFN2-xTB (type-1 copper: Cu–S(Met) 2.8 Å in the crystal,
  2.4 Å after preparation). Prefer g-xTB for copper.

## 10.7 After preparation

1. **Solvate** with **System → Solvate System...** ([chapter 13](solvation-and-cells.md)). The
   water gets TIP3P charges on DYFF bonded terms: it is not a validated water model, so equilibrate
   under constant pressure and check the density before a production run.
2. **Non-bonded model**: set automatically (full interactions without periodicity, cut-off in
   boxes); change it with **System → Add → NB Model**.
3. **Simulate** with any EasyHybrid method, or export to NAMD ([section 5.5](systems-and-files.md#55-exporting)).
4. **Save the session** (`.easy`): term edits, charges and the model are stored.

## 10.8 Decision guide

| Question | Recommendation |
|---|---|
| Charges or not? | Charges for solvent, intermolecular interactions, proteins and complexes. Plain DYFF, without charges, only for isolated gas-phase conformations |
| DFT library or xTB scans? | Keep the library on: it carries DFT data and costs nothing. In the Builder, scans fill the gaps automatically; in Path B the gaps keep the DYFF rule unless the automatic scans are on |
| ALPB implicit water? | Whenever there is a formal charge: isolated ions are poorly described by xTB in the gas phase |
| DYFF or OPLS-AA for proteins? | DYFF + library: better forces and energies for distorted geometries, more protonation states, metals. OPLS-AA: better relative conformer energies and a validated water model; for long explicit-water production runs it is still the conservative choice |
| Out-of-plane (improper) terms? | Leave them alone: fitting them to the xTB Hessian made results worse, so they keep the DYFF rules |

## 10.9 Troubleshooting

| Message or symptom | Cause and fix |
|---|---|
| "no bonds or no bond orders" | the system was read from a PDB without CONECT records: prepare it with Path B |
| Few residues recognized | non-standard residue names, missing heavy atoms or unusual protonation; unrecognized residues are treated as out-of-library groups (slower, but it works) |
| "N imaginary frequencies" | the geometry was not at an xTB minimum: optimize the molecule first |
| "scan changed the bonding" | proton transfer or bond breaking during a torsion scan; use ALPB and check the protonation. That bond keeps the DYFF torsion |
| "the fit does not improve on the DYFF rule ..., rule kept" | the fitted torsion was not 10% better than the rule |
| "dihedral cut by the subsystem" | the four atoms of the dihedral are not all in the capped sub-system; the bond keeps the DYFF torsion |
| "term(s) kept the DYFF value" | a non-physical constant came out of the Hessian (common for gas-phase anions); ALPB usually removes it |
| "Per-atom ... edits were NOT applied" | the molecule changed after the refinement; open it in the Builder and close it again with DYFF + xTB refinement |

## References

- UFF: Rappé, A. K.; Casewit, C. J.; Colwell, K. S.; Goddard, W. A.; Skiff, W. M. *J. Am. Chem.
  Soc.* **1992**, *114*, 10024–10035.
- UFF metal extensions: Addicoat, M. A.; Vankova, N.; Akter, I. F.; Heine, T. *J. Chem. Theory
  Comput.* **2014**, *10*, 880–891. Coupry, D. E.; Addicoat, M. A.; Heine, T. *J. Chem. Theory
  Comput.* **2016**, *12*, 5215–5225.
- GFN1-xTB: Grimme, S.; Bannwarth, C.; Shushkov, P. *J. Chem. Theory Comput.* **2017**, *13*,
  1989–2009. GFN2-xTB: Bannwarth, C.; Ehlert, S.; Grimme, S. *J. Chem. Theory Comput.* **2019**,
  *15*, 1652–1671. ALPB: Ehlert, S.; Stahn, M.; Spicher, S.; Grimme, S. *J. Chem. Theory Comput.*
  **2021**, *17*, 4250–4261.
- CM5: Marenich, A. V.; Jackson, S. V.; Cramer, C. J.; Truhlar, D. G. *J. Chem. Theory Comput.*
  **2012**, *8*, 527–541.
- Seminario method: Seminario, J. M. *Int. J. Quantum Chem.* **1996**, *60*, 1271–1277; modified
  version: Allen, A. E. A.; Payne, M. C.; Cole, D. J. *J. Chem. Theory Comput.* **2018**, *14*,
  274–281.
- TIP3P: Jorgensen, W. L.; Chandrasekhar, J.; Madura, J. D.; Impey, R. W.; Klein, M. L. *J. Chem.
  Phys.* **1983**, *79*, 926–935.
