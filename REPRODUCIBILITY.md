# Reproducibility

## Environment

- Python 3.12
- NumPy, pandas, SciPy, scikit-learn and matplotlib
- harmonypy, leidenalg and python-igraph for single-cell integration
- RDKit, Meeko, Gemmi, NetworkX and AutoDock Vina 1.2.7 for docking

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
  KDR_2OH4.pdb
  GIG.cif
  annotation_packages/
```

The processed results needed to inspect the reported analyses are already in `results/`.

## Main analysis command

```bash
python code/upgrade_immune_deconvolution_risk.py
python code/analyze_progression_readout.py
python code/run_d9_exploratory_mr.py
python code/audit_d9_mr_robustness.py
python code/run_virtual_perturbation.py
python code/prepare_kdr_docking_inputs.py
python code/run_kdr_docking.py
python code/run_formula_kdr_virtual_screen.py
python code/validate_kdr_docking.py
python code/run_kdr_seed_replicates.py
python code/build_computational_evidence_ladder.py
python code/build_priority_decision_rule.py
python code/build_paperword_submission_package.py
```

## Figure commands

Run scripts from the repository root or from `code/`:

```bash
python code/figure1_evidence_design_v4.py
python code/figure2_progression_validation_v4.py
python code/figure3_immune_risk_v4.py
python code/figure3_progression_readout_v6.py
python code/figure_ed3_progression_readout_stability_v6.py
python code/figure3_spatial_direction.py
python code/figure4_singlecell_direction.py
python code/figure6_exploratory_triangulation_v4.py
python code/figure7_evidence_ladder_v5_2.py
python code/figure8_docking_prioritization_v5.py
python code/figure5_formula_mapping.py
python code/figure6_database_crossvalidation.py
```

## Version

The files in this repository correspond to manuscript release v1.0.23. Commit hash, tag and release metadata provide the exact computational snapshot.
