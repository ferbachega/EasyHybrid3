# 11. The QC region

A QC/MM system (called QM/MM in much of the literature) describes a small region with a quantum chemical (QC) method, for example
the atoms that react, and the rest with the force field. In EasyHybrid the QC region is a list of
atoms of a system that already has a force field; a system without force field can also be
treated entirely with QC (choose all its atoms).

## 11.1 Defining the QC region

1. Select the atoms of the QC region in the 3D view (Viewing mode, [chapter 4](selections.md)).
   Selecting by residue, then removing atoms, is the usual way; **Selection → Extend** and the
   Terminal (`select`) help with large regions.
2. **Selection → Set as QC Atoms** (also in the menu of the 3D view). EasyHybrid asks *A new
   quantum region has been defined. Would you like to set up your QC parameters now?*
3. Answer **Yes**, or later press **Quantum Chemistry** in the toolbar (**System → Setup QC
   Region**), and set the method (section 11.2).

The QC atoms are shown with their own representation and listed in the Selections window as *QC
atoms*. **System → Remove → QC Atoms** removes the region; **System → Prune to QC Region** makes a
new system with only the QC atoms (for gas-phase calculations of the active site).

**Covalent boundaries.** When a bond crosses the boundary, pDynamo puts a link atom (a hydrogen)
on the QC side, along the broken bond. Cut single C–C bonds far from the chemistry (for example
between CA and CB of a side chain), never polar or multiple bonds.

**MM charges.** The QC atoms keep no MM charge. The MM atoms of a residue cut by the boundary are
corrected so that the MM part of each residue has an integer charge: the difference is spread over
its MM atoms. The original charges are kept, so a new QC region starts again from them.

**Fixed atoms.** QC/MM simulations of large systems usually fix the atoms far from the QC region:
select them and **Selection → Set as Fixed Atoms** (**Set as Free Atoms** undoes it; **System →
Remove → Fixed Atoms** frees all). Fixed atoms speed up optimizations and are required by normal
modes and transition-state searches of large systems.

## 11.2 The QC model

![The QC model window](figures/qc/qc_setup.png)

| Field | Meaning |
|---|---|
| **Number of Atoms** | atoms of the QC region (link atoms not counted) |
| **QC Engine** | the program that computes the QC energy: **pDynamo**, **ORCA**, **DFTB+** or **xTB** |
| **Charge**, **Multiplicity** | total charge and spin multiplicity (2S+1) of the QC region |
| **Method** | for the pDynamo engine: the semiempirical Hamiltonian (AM1, AM1/d-PhoT, PM3, PM6, RM1, MNDO) |
| **Restricted** / **Unrestricted** | closed- or open-shell SCF (unrestricted for radicals and most open shells) |
| **DIISSCF Converger** | density and energy tolerances and maximum iterations of the SCF |

The engines:

| Engine | What it gives | Setup |
|---|---|---|
| **pDynamo** | semiempirical NDDO methods, fast and integrated: orbitals, densities and surfaces ([chapter 27](surfaces.md)), excited states ([chapter 22](excited-states.md)) | the method list of the window |
| **ORCA** | ab initio and DFT methods (HF, B3LYP, ωB97X-D, MP2...) through the ORCA program | **ORCA Setup**: the **Type** (Hartree-Fock, DFT...), **Method**, **SCF convergence**, **Excited States**, the **Basis Set Group** and **Basis Set**, the **Number of CPUs**, the **Scratch Folder** (or a **Random Scratch**). The **ORCA Input File Header** is built from these choices and can be edited directly |
| **DFTB+** | DFTB (SCC-DFTB, DFTB3) through the DFTB+ program | **DFTB+ Setup**: the Slater–Koster files (**SKF Path**), the **Scratch Folder**, the maximum SCC iterations, the SCC tolerance, the Fermi temperature, the Gaussian blur width, **Use SCC**, **Delete Job Files**, **Random Scratch** and **Extended Input** |
| **xTB** | GFN0, GFN1 and GFN2-xTB through the xtb program | **xTB Setup**: the **GFN type**, the **Number of CPUs**, **Accuracy**, **Iterations**, **Fermi Temperature**, **Additional keywords**, the **Scratch Folder**, and the **Backup Files**: which xTB files to keep (output, input, gradient, point charges, coordinates, Molden orbitals) |

![ORCA Setup](figures/qc/orca_setup.png)

![xTB Setup](figures/qc/xtb_setup.png)

![DFTB+ Setup](figures/qc/dftb_setup.png)

The external programs are found through environment variables (`PDYNAMO3_XTBCOMMAND`,
`PDYNAMO3_ORCACOMMAND`, `PDYNAMO3_DFTBCOMMAND`); their installation and setup windows are described
in [chapter 14](external-programs.md).
When a session is opened, EasyHybrid checks the paths of the QC engines of its systems and
reports those that do not exist on this computer.

**OK** defines the QC model; the status bar shows the method, the QC atoms, the charge and the
multiplicity. Check the energy with **Simulate → Single Point Energy** before longer jobs.

## 11.3 Charges and the QC model

- For NDDO and xTB QC regions, the MM charges that work best with them are CM5-like; for DFT, ESP
  or RESP charges at HF/6-31G* ([chapter 12](charges.md)).
- With ORCA and DFTB+, the MM charges enter the QC calculation as point charges (electrostatic
  embedding); the non-bonded model of that program is set when the QC region is defined.
- The Charge Block Inspector (**System → Charges**) shows its diagnosis with a QC region but applies
  only without one: correct the charges first, then define the QC region.

## 11.4 Practical notes

- Start with a semiempirical method (AM1, PM6) to set up and test: scans and paths are cheap, and
  the structures can be refined later with DFT (**Analysis → Energy Refinement**,
  [chapter 23](pes-analysis.md)).
- Keep the QC region as small as the chemistry allows; every QC atom counts in the cost of each
  energy, and normal modes and TS searches need 6 gradients per free atom.
- The charge of the QC region is that of the atoms chosen (not of the link atoms): a cut Asp side
  chain is −1, a cut Lys side chain +1.
