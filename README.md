# Ferroptosis signatures in colon cancer: a random-gene-set benchmark

Code for the paper *"A Benchmarked Pipeline for Ferroptosis-Associated Prognosis, Classification and Drug-Response Analysis in Colon Cancer: Evidence Against Gene-Set Specificity"* (Bhardwaj, Sarma, Bhuvanesh and Bhattacharya, Vellore Institute of Technology).

Every result obtained with a 36-gene ferroptosis panel is compared with 200 random gene sets of the same size that go through exactly the same procedure. The pipeline covers:

- a ridge Cox prognosis model trained on TCGA-COAD and frozen before testing in three GEO cohorts
- dMMR (mismatch-repair deficiency) classification
- unsupervised ferroptosis subtypes
- prediction of cell-line GPX4 dependence and chemotherapy IC50

## Files

| File | What it does |
|---|---|
| `ferro_pipeline.py` | Full pipeline (v1.5.0): download, preprocessing, all analyses, tables and figures |
| `make_paper_figures.py` | Redraws the paper figures from `results/csv` (no model fitting, no downloads) |
| `config/ferroptosis_genes.csv` | The 36-gene panel (16 drivers, 20 suppressors) |
| `config/config.yaml`, `config/drug_panel.csv` | Settings and drug tiers used for the paper |
| `results/csv/` | Result tables reported in the paper |

## Setup

Python 3.10 to 3.12.

```
python -m venv .venv
# Windows:      .venv\Scripts\activate
# Linux/macOS:  source .venv/bin/activate
pip install -r requirements.txt
```

## Run

Full analysis (downloads public data on the first run, takes a few hours because of the random-gene-set controls):

```
python ferro_pipeline.py --final
```

Single stages, for example only the prognosis model and its benchmark:

```
python ferro_pipeline.py --accept-provisional-panel --stage prognosis benchmark
```

Paper figures from the saved results (EPS and PNG, written to `new_images/`):

```
python make_paper_figures.py
```

Outputs go to `results/csv`, `results/figures`, `results/reports` and `results/provenance` (with a download manifest and checksums).

## Data

All data are public and downloaded by the pipeline:

- TCGA-COAD RNA-seq and clinical data (GDC API)
- GEO series GSE39582, GSE17536 and GSE14333 (GPL570)
- DepMap expression and CRISPR gene effect; GDSC2 fitted dose-response

Raw data are not stored in this repository.

## Reproducibility

- Fixed seed 42 for every random step
- The prognosis model is frozen before any external cohort is touched
- 95 GSE14333 samples that duplicate GSE17536 are removed automatically

## Note

This is research code. Results describe cell-line response and retrospective cohorts; they are not clinical doses or treatment recommendations.

## License

MIT, see `LICENSE`.