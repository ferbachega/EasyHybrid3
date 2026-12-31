# 14. External QC programs: xTB, ORCA and DFTB+

pDynamo computes semiempirical QC energies itself. Three external programs extend it:

| Program | Gives | Used by EasyHybrid for |
|---|---|---|
| **xTB** (Grimme group) | GFN0, GFN1 and GFN2-xTB tight-binding energies, gradients, charges, Hessians | a QC engine ([chapter 11](qc-region.md)); the DYFF and OPLS preparations (CM5 charges, Hessians, torsion scans); the Builder's DYFF + xTB refinement; fragment charges; GFN2-xTB ESP/RESP charges and excited states |
| **ORCA** | ab initio and DFT methods (HF, DFT functionals, MP2, coupled cluster), TD-DFT and CIS excited states | a QC engine for QC/MM with DFT; the HF/DFT potentials of ESP/RESP charges ([chapter 12](charges.md)); RESP-HF charges of DYFF ligands |
| **DFTB+** | density-functional tight binding (SCC-DFTB, DFTB3) with Slater–Koster parameter sets | a QC engine |

None of them is needed to start EasyHybrid; each feature that uses one reports clearly when the
program is missing.

## 14.1 Installing and pointing EasyHybrid to the programs

EasyHybrid uses pDynamo's convention: the programs are found through environment variables, set
before starting EasyHybrid (for example in `~/.bashrc`):

```bash
export PDYNAMO3_XTBCOMMAND=/path/to/xtb-6.7.1/bin/xtb
export PDYNAMO3_ORCACOMMAND=/path/to/orca_6/orca          # the full path: ORCA runs its parallel parts
export PDYNAMO3_DFTBCOMMAND=/path/to/dftbplus/bin/dftb+
export PDYNAMO3_SCRATCH=/path/to/scratch                  # temporary files of the QC programs
```

| Program | How it is found |
|---|---|
| xTB | `PDYNAMO3_XTBCOMMAND`, then `xtb` in the `PATH`, then `$XTBHOME/bin/xtb`, then `~/programs/xtb-*/bin/xtb` (the newest). The windows that run xTB directly (OPLS preparation, fragment charges) show the path found and let you change it |
| ORCA | `PDYNAMO3_ORCACOMMAND`, then `orca` in the `PATH`. The ESP/RESP charges also need `orca_vpot`, next to `orca` |
| DFTB+ | `PDYNAMO3_DFTBCOMMAND`; the Slater–Koster files are chosen in the DFTB+ setup (**SKF Path**) |

ORCA is free for academic use and must be downloaded from its own site; xTB and DFTB+ are
open-source (also available from conda-forge).

**Sessions moved between computers.** A `.easy` file stores the QC model of each system with the
paths of its program, scratch folder and (DFTB+) Slater–Koster folder. When a session is opened,
EasyHybrid checks these paths on this computer, redirects the scratch and SKF folders to valid
ones when it can, and lists what is still missing (the executables are never guessed): set the
environment variables and open the QC setup of the system again.

## 14.2 xTB

![xTB Setup](figures/qc/xtb_setup.png)

**As a QC engine** (**Quantum Chemistry** → *QC Engine*: **xTB** → **xTB Setup**):

| Field | Meaning |
|---|---|
| **GFN type** | GFN0, GFN1 or GFN2-xTB (GFN2 is the usual choice; GFN1 gives CM5 charges) |
| **Number of CPUs** | OpenMP threads of xtb |
| **Accuracy**, **Iterations**, **Fermi Temperature** | xtb's `--acc`, the SCC iterations and the electronic temperature (K) |
| **Additional keywords** | anything else for the xtb command line (for example `--alpb water`) |
| **Scratch Folder** | where xtb runs; each energy is one xtb run |
| **Backup Files** | which files to copy out of the scratch folder after each run: output (`.log`), input, gradient (`.engrad`), point charges (`.pc`) and their gradient (`.pcgrad`), coordinates (`.coord`), Molden orbitals |

In QC/MM, the MM charges enter xtb as point charges (electrostatic embedding). xTB does not give
its orbitals to EasyHybrid: for orbital surfaces, write a cube file with xtb and use **Cube file** in
the Orbitals and Surfaces window ([chapter 27](surfaces.md)).

**Inside other tools** (no setup needed beyond the path):

- **DYFF modified** ([chapter 10](dyff.md)): CM5 charges (GFN1-xTB), bonds and angles from the
  GFN2-xTB (or g-xTB) Hessian, relaxed torsion scans, all on capped fragments, with ALPB implicit
  water as an option; the logs are kept in the parametrization report folder;
- **Prepare OPLS System** ([chapter 9](force-fields.md)): CM5 charges of the ligands;
- **the Builder** ([chapter 8](builder.md)): DYFF + xTB refinement, and the CM5 charges, Hessian
  and torsion fits of the DYFF Parameters window;
- **Force Field Parameters**: **Fit with xTB scan** of a dihedral;
- **Fragment-Based Charge Assignment** ([chapter 12](charges.md));
- **ESP / RESP Charges** and **Excited States** (MOM): the GFN2-xTB levels.

## 14.3 ORCA

![ORCA Setup](figures/qc/orca_setup.png)

**As a QC engine** (*QC Engine*: **ORCA** → **ORCA Setup**):

| Field | Meaning |
|---|---|
| **Type** | the family of methods: Hartree-Fock; local and gradient-corrected functionals; hybrid functionals; meta-GGA and hybrid meta-GGA; double hybrids; second-order perturbation theory (MP2, RI-MP2, SCS-MP2); high-level single-reference methods (CCSD, CCSD(T), QCISD...); semiempirical methods (ZINDO, NDDO, MNDO, AM1, PM3) |
| **Method** | the method of that family (for example B3LYP among the hybrid functionals) |
| **SCF convergence** | ORCA's convergence keywords |
| **Excited States** | **TD-DFT** with a functional, **CIS** or **CIS(D)** with Hartree-Fock, in each energy calculation |
| **Basis Set Group**, **Basis Set** | Pople, def2, cc-pVnZ... and the basis set |
| **Number of CPUs** | ORCA's parallel processes (`%pal nprocs`): ORCA must be called with its full path |
| **Scratch Folder**, **Random Scratch** | where ORCA runs; a random subfolder avoids clashes between jobs that run at the same time |
| **ORCA Input File Header** | the keyword lines of the input, built from the choices above; it can be edited directly (for example to add a dispersion correction or RI options) |

In QC/MM the MM charges are written as ORCA point charges, and the gradient on them is read back.
ORCA energies cost seconds to minutes each: use them for single points, short optimizations and
energy refinements of structures obtained with a semiempirical method
([chapter 23](pes-analysis.md)).

**Inside other tools**: the **ESP / RESP Charges** window computes the HF and DFT potentials with
ORCA when it is installed (otherwise with pDynamo's own SCF, practical only for small molecules),
and the **Ligand charges: RESP-HF** option of Prepare DYFF System uses it for the ligands.

## 14.4 DFTB+

![DFTB+ Setup](figures/qc/dftb_setup.png)

**As a QC engine** (*QC Engine*: **DFTB+** → **DFTB+ Setup**):

| Field | Meaning |
|---|---|
| **SKF Path** | the folder of Slater–Koster files (for example 3ob-3-1 for DFTB3, mio for SCC-DFTB); it must cover every element of the QC region |
| **Scratch Folder** | where DFTB+ runs |
| **maximumSCCIterations**, **sccTolerance** | the SCC cycles and their convergence |
| **fermiTemperature**, **gaussianBlurWidth** | electronic temperature and the smearing of the point charges |
| **Use SCC** | self-consistent charges (off: non-SCC DFTB) |
| **Delete Job Files**, **Random Scratch** | clean the scratch folder after each run; use a random subfolder |
| **Extended Input** | write the extended DFTB+ input (options not in the window) |

In QC/MM the MM charges enter as external charges. DFTB+ is fast (between semiempirical and xTB)
and well tested for biological QC/MM with the 3ob parameters.

## 14.5 Choosing a QC program

| Need | Choice |
|---|---|
| Fast exploration (scans, paths, umbrella sampling) of organic chemistry | pDynamo's AM1, PM6 or RM1 ([chapter 11](qc-region.md)) |
| Metals, unusual bonding, robust geometries at low cost | GFN2-xTB |
| Biological QC/MM with a DFT-like method at semiempirical cost | DFTB3/3ob (DFTB+) |
| Reference energies, barriers, excited states | DFT with ORCA (single points or energy refinement of the semiempirical structures) |
| Orbitals and surfaces in EasyHybrid | pDynamo's semiempirical methods (or cube files from xTB and ORCA) |

## 14.6 Troubleshooting

| Symptom | Cause and fix |
|---|---|
| *xtb not found*, *ORCA not installed* (`NotInstalledError`) | the environment variable is not set or points to a missing file: set it and restart EasyHybrid |
| ORCA stops at once in parallel runs | ORCA was called without its full path, or its MPI is not in the `PATH`/`LD_LIBRARY_PATH` |
| DFTB+ fails with a missing Slater–Koster file | the SKF set does not cover an element of the QC region (for example metals in 3ob): choose another set |
| A session from another computer fails at the first energy | the paths stored in the session do not exist here: see section 14.1 |
| The scratch folder fills the disk | untick the job files you do not need, or use **Delete Job Files** (DFTB+); clean `PDYNAMO3_SCRATCH` from time to time |

## References

- xTB: Bannwarth, C.; Caldeweyher, E.; Ehlert, S.; Hansen, A.; Pracht, P.; Seibert, J.; Spicher, S.;
  Grimme, S. *WIREs Comput. Mol. Sci.* **2021**, *11*, e1493.
- ORCA: Neese, F. *WIREs Comput. Mol. Sci.* **2022**, *12*, e1606.
- DFTB+: Hourahine, B. et al. *J. Chem. Phys.* **2020**, *152*, 124101.
- DFTB3/3ob: Gaus, M.; Goez, A.; Elstner, M. *J. Chem. Theory Comput.* **2013**, *9*, 338–354.
