# Appendix B. Troubleshooting

## Files and systems

| Symptom | Cause and fix |
|---|---|
| A PDB file opens with no bonds or wrong bonds | PDB files without CONECT records are read without bonds; EasyHybrid perceives them from distances. Force-field preparation builds the chemistry ([chapters 9](force-fields.md) and [10](dyff.md)) |
| An object is invisible after opening a PDB | alternate locations (altloc) can leave duplicated atoms; check the atoms with **Go To Atom** |
| *The object does not match the system* | the object has a different number of atoms than the system (frames imported into the wrong system): import the data into the right system |
| A saved session does not open | a session written by another version of pDynamo or NumPy, or a file cut by a crash: open its autosave copy `<session>.easy~`, or the systems saved as `.pkl` |
| A QC engine path is reported missing after opening a session | the session was saved on another computer: set the paths of xTB, ORCA or DFTB+ in Preferences and in the QC model window ([chapter 11](qc-region.md)) |

## Energies and jobs

| Symptom | Cause and fix |
|---|---|
| A very high energy | overlapping atoms (after building, solvating or merging) or missing parameters: minimize with steepest descent or FIRE first; check the Force Field Parameters ([chapter 9](force-fields.md)) |
| The SCF does not converge | wrong charge or multiplicity of the QC region, a QC region cutting polar or multiple bonds, or a distorted structure: check the region and the electron count ([chapter 11](qc-region.md)) |
| *the multiplicity must be odd/even* | with an even number of electrons the multiplicity is odd (1, 3, 5); with an odd number, even (2, 4, 6) |
| *Finished (not converged)* | the job reached its maximum number of steps: run it again from the last structure, with more steps or another method |
| *Error!* in the Process Manager | **View Log** in the menu of the job shows pDynamo's message |
| A DFT/HF system from a `.pkl` or `.easy` file fails with *'QCModelBaseState' object has no attribute 'fitBases'* | an older version of EasyHybrid: pDynamo does not pickle the fitting basis. EasyHybrid now defines the QC model again when such a system is opened |
| Normal modes with small imaginary frequencies | the structure is not at a minimum: optimize to an RMS gradient of 0.001–0.01 ([chapter 18](normal-modes.md)) |

## Analysis

| Symptom | Cause and fix |
|---|---|
| The PES Analysis shows no data | the object was imported without its log: import it again with the `output.log` of the job ([chapter 23](pes-analysis.md)) |
| A smooth PMF with a barrier that changes from run to run | the windows do not overlap or did not stay at their targets: check them in the Umbrella Sampling Browser before trusting the PMF ([chapter 24](umbrella-sampling-analysis.md)) |
| The WHAM tool and the Umbrella Sampling Browser give different PMFs | with the same data, bins and temperature they agree within 0.01 kJ/mol; a difference means that neighbouring windows do not overlap, so the PMF across the gaps is not determined by the data (both now warn). Add windows or lower k ([chapter 24](umbrella-sampling-analysis.md)) |
| The histograms of the WHAM tool and the distributions of the Browser look different | before 3.2 the WHAM tool drew raw counts on a separate grid for each window; it now draws probability densities, like the Browser |
| No orbitals in the Orbitals and Surfaces window | the QC model is xTB, ORCA, DFTB+ or MOPAC, which do not give their orbitals to EasyHybrid: use a cube file ([chapter 27](surfaces.md)) |
| The IR spectrum is empty | the normal modes were computed without **Compute IR intensities** ([chapter 18](normal-modes.md)) |

## Interface

| Symptom | Cause and fix |
|---|---|
| The 3D view is empty after opening a system | the object may be hidden (its **V** box in the Objects tree) or the camera far from it: use the Terminal command `center`, or **Go To Atom** |
| Atoms cannot be selected | the selection mode is *Picking*: switch to *Viewing* ([chapter 4](selections.md)); in the Builder, turn Editing off |
| Something else | the Status panel at the bottom of the main window and the terminal where EasyHybrid was started show the messages; please report problems with them |
