# Changelog

## 3.4.0 (2026-12-29)

This release accompanies the paper *Assessing Convergence and Restraint Effects in Free-Energy Nudged Elastic Bands* (manuscript submitted for publication). It includes pyFENEB 0.2.0. The 3.3.x versions were never released, so their changes are listed here too.

### Free energy
- FENEB (free-energy nudged elastic band, pyFENEB 0.2.0):
  - Simulate > FENEB and Analysis > FENEB Analysis;
  - the Criterion tab, with the paper's stopping rule, quality checks Q1–Q5 and a radar plot;
  - remote runs;
  - export of scripts.
- MBAR window:
  - PMF with block-bootstrap errors, barrier and reaction free energy, and overlap and convergence checks;
  - an optional WHAM on the same data;
  - A/B clicks on the PMF to measure barriers;
  - Basic and Advanced tabs.
- Metadynamics: setup and analysis windows, nine collective variables, and examples.
- Umbrella sampling: Slurm array tasks for remote runs. The window distributions now use one common grid in the WHAM plot, the Umbrella Sampling Browser and MBAR.

### AI control
- The MCP server reports the EasyHybrid version and has longer timeouts for long simulations. Its instructions now cover FENEB, MBAR and metadynamics.
- Running Python code through the control server is off by default (Edit > AI Control Settings).
- The AI Control dialog can register EasyHybrid in Claude Code at user scope.
- The documentation is in `src/automation/README.md`.

### Interface and tools
- Export Image and Movie use the graphics_engine Export window.
- New: structure fetch, structure figures and glycans in SNFG style.
- Remote Machines and Run Simulations On are enabled.
- Metadynamics, MBAR and Metadynamics Analysis are regular items in the glade file.
- New setup windows for PySCF and ORCA; xTB can ignore MM point charges (g-xTB).
- Parallel surface-scan QC workers each run in their own scratch folder.

### Installation and repository
- pdynamo3-eh, graphics_engine and dyff-1.0eh are submodules; dyffdock is optional.
- The installer looks for QC engines, checks the cairo development files, and can load pDynamo's environment from `~/.bashrc`.
- `docs/` was removed from the repository.
- CI moved to `.github/workflows/ci.yml`.

## 3.2.1 (2026-11-21)

See the GitHub release notes.
