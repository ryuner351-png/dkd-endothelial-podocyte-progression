# Code

The analysis scripts use the repository root as the working project and expect public raw data under `data/` as described in `../REPRODUCIBILITY.md`.

Core scripts:

- `upgrade_immune_deconvolution_risk.py`: single-cell reference construction, marker-constrained NNLS, immune meta-analysis and progression-score validation.
- `run_d9_exploratory_mr.py`: exploratory pQTL MR.
- `audit_manuscript_key_claims.py`: deterministic comparison of 31 manuscript claims against processed result tables.
- `figure*.py`: manuscript figure generation and alignment/collision QA.
- `figure_utils.py` and `audit_panel_alignment.py`: local plotting and alignment helpers.

The manuscript was compiled with `md-to-word 4.1.0` using the supplied Word-format specification. The ready-to-review Markdown, DOCX and PDF are in the repository root.
