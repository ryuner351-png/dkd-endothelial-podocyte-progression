# Reproducibility

## Environment

- Python 3.12
- NumPy, pandas, SciPy, scikit-learn and matplotlib
- harmonypy, leidenalg and python-igraph for single-cell integration

Install with:

```bash
pip install -r requirements.txt
```

## Expected raw-data layout

The original public data are not redistributed. Place downloaded resources under:

```text
data/
  GSE142025_samples/
  GSE30528_series_matrix.txt.gz
  GSE96804_series_matrix.txt.gz
  GSE30529_series_matrix.txt.gz
  GSE261545/
  GSE307817/
  GSE131882_matrix/
  GSE209781_extracted/
  GSE195460/
  annotation_packages/
```

The processed results needed to inspect the reported analyses are already in `results/`.

## Main analysis command

```bash
python code/upgrade_immune_deconvolution_risk.py
python code/run_d9_exploratory_mr.py
```

## Figure commands

Run scripts from the repository root or from `code/`:

```bash
python code/figure1_evidence_design_v4.py
python code/figure2_progression_validation_v4.py
python code/figure3_immune_risk_v4.py
python code/figure3_spatial_direction.py
python code/figure4_singlecell_direction.py
python code/figure6_exploratory_triangulation_v4.py
python code/figure5_formula_mapping.py
python code/figure6_database_crossvalidation.py
```

## Version

The files in this repository correspond to manuscript release v1.0.2. Commit hash, tag and release metadata provide the exact computational snapshot.
