# Case study 7: FENEB in an enzyme (2), beta-phosphoglucomutase

The inputs (QC/MM system, end points, initial 60-image band, settings) and the runs analysed in
`feneb_pgm_case_study.pdf` are in the dataset of the FENEB convergence manuscript (Zenodo,
doi:10.5281/zenodo.25746045). They are not copied here. Download them with the script of the
pyFENEB repository, which checks the checksums:

    cd src/pdynamo3-eh/pyFENEB/paper/feneb_convergence_2026
    python3 fetch_data.py

Inputs: `systems/21_enzyme_pgmase/` (`system.pkl`, `endpoints.ptGeo`, `band.ptGeo`, `protocol.json`).
Runs: `archive/data/extension/base.gz` (100 iterations), `restart.gz` (extended to 146),
`archive/data/enzyme/pr60.gz` (continuation) and `pr5.gz` (5-atom RCS). To open a run in
Analysis > FENEB Analysis, unpack it into its own folder:

    mkdir -p pgm_base && zcat archive/data/extension/base.gz > pgm_base/feneb_history.jsonl
