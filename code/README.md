# Code

The analysis scripts use the repository root as the working project and expect public raw data under `data/` as described in `../REPRODUCIBILITY.md`.

Core scripts:

- `upgrade_immune_deconvolution_risk.py`: single-cell reference construction, marker-constrained NNLS, immune meta-analysis and initial progression-score validation.
- `analyze_progression_readout.py`: nested leave-one-out Platt calibration, calibration metrics, decision curves, ordinal staging and leave-B/plasma-out sensitivity analysis.
- `run_d9_exploratory_mr.py`: exploratory pQTL MR.
- `audit_d9_mr_robustness.py`: instrument-level Wald ratios, cis/trans annotation, leave-one-out IVW and robustness classification.
- `run_virtual_perturbation.py`: pseudobulk mass-action communication perturbation, bootstrap, exact permutation and module-coupling tests.
- `build_computational_evidence_ladder.py`: integrates claim ceilings across genetic, observational, perturbation and structural layers.
- `build_priority_decision_rule.py`: applies the hierarchical target and compound track assignment without cross-gate weights.
- `build_paperword_submission_package.py`: builds the supplementary tables and generic cover letter from processed results.
- `filter_bibtex_to_citations.py`: reduces the bibliography to the 52 cited, verified journal articles.
- `prepare_kdr_docking_inputs.py`, `run_kdr_docking.py`, `run_formula_kdr_virtual_screen.py`, `validate_kdr_docking.py` and `run_kdr_seed_replicates.py`: KDR docking, formula screening, redocking RMSD, contact analysis and seed-replicate QA.
- `verify_v5_references.py`: DOI and metadata verification for the v5 bibliography.
- `audit_manuscript_key_claims.py`: deterministic comparison of 64 manuscript claims against processed result tables.
- `figure*.py`: manuscript figure generation and alignment/collision QA.
- `figure_utils.py` and `audit_panel_alignment.py`: local plotting and alignment helpers.

The manuscript was compiled with `md-to-word 4.1.0` using the supplied Word-format specification. The ready-to-review Markdown, DOCX and PDF are in the repository root.
