# Appendix A. Files and folders written by EasyHybrid

## Sessions and systems

| File | Content |
|---|---|
| `name.easy` | a session: every system (the pDynamo system with its force field, QC model, selections, restraints, fixed atoms, DYFF edits and charges), its objects with their frames, the energies imported from logs, surfaces, the view and the window size ([section 5.4](systems-and-files.md#54-saving-the-session)) |
| `name.easy~` | the autosave copy of the session, written while you work (every few minutes or changes, [section 5.4](systems-and-files.md#54-saving-the-session)); sessions never saved are autosaved in the temporary folder |
| `name.pkl` | one pDynamo system (pickled), from **File → Export As** or pDynamo scripts |
| `name.yaml` | one pDynamo system in YAML |
| `.config.json` (EasyHybrid folder) | the preferences, the recent files and the paths of the external programs ([chapter 7](preferences.md)) |

`.easy` and `.pkl` files are Python pickles: they depend on the versions of pDynamo and NumPy that
wrote them. EasyHybrid reads older files written with NumPy 1.x. DFT/HF systems read from a pickle
get their QC model defined again (pDynamo does not save part of it).

## Jobs

Each job writes into the **Working Folder** of its system ([chapter 15](process-manager.md)):

| Job | Files |
|---|---|
| single point energy | `<name>.log` |
| geometry optimization, TS search (Baker) | the log, and with **Save Trajectory** `<name>.ptGeo/frame<i>.pkl` (or `.dcd`, `.mdcrd`, `.xyz`) |
| molecular dynamics | `<name>.ptGeo/` (frames) and `output.log` |
| normal modes | `<name>/<name>.log`, `<name>/mode<k>.ptGeo/frame<i>.pkl` and `<name>/mode<k>.ptGeo/frequency.log` (frequency, symmetry, IR intensity) |
| relaxed scan | `<name>.ptGeo/frame<i>.pkl` (1D) or `frame<i>_<j>.pkl` (2D), and `output.log` with the energies and RC values |
| NEB, CPR, IRC | `<name>.ptGeo/` (the path) and the log |
| umbrella sampling | `<name>_umb_sam/`: `output.log`, `data_collection/window{i}[_{j}].ptRes` (RC values), `data_collection_traj/`, `equilibration/`, `optmization.ptGeo/` (starting structures), `wham/` ([section 24.1](umbrella-sampling-analysis.md#241-the-files-of-a-run)) |
| WHAM | `<log>_pmf.log`, `<log>_window*_histogram.dat`, `<log>_pmf_errors.log` (bootstrap), PNG plots |
| energy refinement | `output.log` with the new energies (the structures stay in the source trajectory) |

`.ptGeo` folders are pDynamo trajectories: one `frame<i>.pkl` per frame. `.ptRes` folders hold the
restraint values of umbrella sampling windows.

## Force fields and parametrizations

| Folder or file | Content |
|---|---|
| `dyff_param_<system>_<date>/` | a DYFF modified parametrization: `parametrization.json`, `report.html` and the xTB/ORCA logs ([section 10.5](dyff.md#105-the-parametrization-report)) |
| OPLS preparation subfolder | the OPLS parameter set of the system, the ligand files (xTB logs) and `prepare_opls_report.md` ([section 9.2](force-fields.md#92-prepare-opls-system)) |
| CHARMM preparation subfolder | `prepare_charmm_report.md` ([section 9.3](force-fields.md#93-prepare-charmm-system)) |
| `<base>_plus_<name>/` (Combine CHARMM/OPLS Parameters) | a copy of the chosen base parameter set with the external `.prm`/`.psf` or `.key`/`.xyz` material merged in, plus `combine_provenance.json` (every added/reused/missing term, machine-readable) ([sections 9.5–9.6](force-fields.md#95-combine-charmm-parameters)) |
| `name.psf`, `name.prm`, `name.pdb`, `name.crd`, `name_minimize.namd` | the NAMD export of a DYFF or OPLS system ([section 5.5](systems-and-files.md#55-exporting)) |

## External QC programs

xTB, ORCA and DFTB+ calculations of QC models run in the scratch folder (`PDYNAMO3_SCRATCH`, or the
folder of their setup window) and keep there the files chosen in the setup
([chapter 14](external-programs.md)). xTB runs of the DYFF tools keep their logs in the
parametrization report folder.
