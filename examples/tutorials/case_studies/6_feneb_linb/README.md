# Case study 6: FENEB in an enzyme (1), LinB

The inputs (QC/MM system, end points, initial 60-image band, settings) and the 150-iteration run
analysed in `feneb_linb_case_study.pdf` are in the dataset of the FENEB convergence manuscript
(Zenodo, doi:10.5281/zenodo.25746045). They are not copied here (about 130 MB). Download them with
the script of the pyFENEB repository, which checks the checksums:

    cd src/pdynamo3-eh/pyFENEB/paper/feneb_convergence_2026
    python3 fetch_data.py

Inputs: `systems/18_enzyme_linb/` (`system.pkl`, `endpoints.ptGeo`, `band.ptGeo`, `protocol.json`).
Runs: `archive/data/enzyme/lf60.gz` (fresh band) and `linb_resume.gz` (continuation). To open a run
in Analysis > FENEB Analysis, unpack it into its own folder:

    mkdir -p linb_lf60 && zcat archive/data/enzyme/lf60.gz > linb_lf60/feneb_history.jsonl
