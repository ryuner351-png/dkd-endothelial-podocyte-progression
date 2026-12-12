# DKD manuscript v5.4 revision notes

## Version boundary

- Retained source: `DKD_manuscript_paper_word_format_v5_3.*` and GitHub release `v1.0.6`.
- New source: `DKD_manuscript_paper_word_format_v5_4.md`.
- New deliverables: matching v5.4 DOCX, PDF, supplementary tables, cover letter, editable figures and reference-verification reports.
- GitHub release target: `v1.0.7`; `v1.0.6` remains unchanged.

## Reviewer corrections implemented

### Mendelian randomization

- The prespecified primary estimator for two or more instruments is now DerSimonian-Laird additive random-effects IVW.
- Fixed-effect and multiplicative random-effects IVW are retained only as sensitivity analyses.
- `KDR`-eGFR primary estimate: beta `-0.0016`, 95% CI `-0.0050` to `+0.0018`, `P = 0.349`, BH `q = 0.585`.
- The fixed-effect sensitivity remains `beta = -0.0021`, 95% CI `-0.0032` to `-0.0010`, `P < 0.001`, but is explicitly interpreted as heterogeneity-sensitive.
- Instrument order and signs are corrected: cis rs34231037 `+0.00017`; trans rs635634 `-0.0033`.
- The trans variants rs635634 and rs8176743 are identified as ABO-locus variants.
- Omitting the SEMA6A trans ABO variant leaves cis-only `beta = -0.0104`, 95% CI `-0.0200` to `-0.0008`, nominal `P = 0.034`, BH `q = 0.168`.
- Weighted median and MR-Egger are not used to define significance because one to three instruments are insufficient for reliable pleiotropy-robust inference.
- CKDGen outcome sources, sample sizes and ancestry limits are stated in Methods.

### Single-cell and spatial analyses

- GSE209781 donor NM03 has no podocytes; its direction index is undefined and excluded rather than assigned zero.
- Evaluable GSE209781 controls and DKD donors are reported separately; the descriptive mean difference is `0.230` without an unstable inferential interval.
- The marker-only GSE131882 analysis is primary and podocyte rescue is a sensitivity analysis.
- The two-cohort DerSimonian-Laird sensitivity estimate is `0.089` (95% CI `-0.128` to `0.305`; `I2 = 0.76`) and is labelled numerically unstable.
- The minimum attainable two-sided exact donor-label `P` for three versus three is stated as `0.10`.
- Spatial methods distinguish the `+0.426` support-component difference from the `+0.06` distance-aware bounded index.
- Figure 3c displays centered linear predictors to avoid sigmoid saturation and to restore the disease observations in GSE142025.

### Formula and docking

- The formula is named Buyang Huanwu Decoction/Buyang Huanwu Tang in the Abstract, Introduction, Methods and Extended Data.
- All seven herbs, Latin names, medicinal parts, OB/DL filters and the absence of a TCMSP Dilong record are stated.
- The focused compound set is unified across figures and tables: paeoniflorigenone, baicalin, luteolin, quercetin, kaempferol and baicalein.
- Figure 8d uses the corrected ascending quick-screen ranking and shows all six focused candidates.
- Figure 8c has a minimum-distance color bar and separates common contacts from polar N/O contacts.
- Table 4 uses `mean +/- seed SD`, preserving three decimals without line-splitting the values.
- Table 5 uses a readable six-column layout; Table 6 keeps herb, MOL_ID, OB/DL, Vina and assay role while moving detailed physicochemical descriptors to Table 4 and Source Data.
- PDB 2OH4 is identified as a DFG-out type II inhibitor-bound conformation.
- ATP-site occupancy is framed as an inhibitor-compatible structural probe, not evidence of KDR activation or efficacy.
- PDB-to-UniProt numbering is documented: CYS917/Cys919, GLU883/Glu885 and ASP1044/Asp1046.

### Tables and references

- Tables 1-6 and all Extended Data figures, tables and protocol are cited from the main text.
- The 38-gene deconvolution panel, direction-index formula, spatial preference formula, model labels, scaling rules, partial-correlation method, clustering resolutions and docking criteria are defined.
- The final reference set contains 50 unique entries.
- Crossref/DataCite verification returned 50/50 `VERIFIED`.
- Every journal reference in the PDF displays a DOI.

## Remaining author-owned fields

- Final author names and affiliations.
- CRediT contributions.
- Funding statement.
- Journal-specific ethics wording beyond the public-data statement.
- Zenodo DOI, if the authors choose to create a separate archive; no DOI has been fabricated.

## Study boundary

- No wet-lab experiment was performed.
- No molecular dynamics or MM/PBSA calculation was performed.
- The structural, genetic and formula layers define prioritization and testable hypotheses, not efficacy or causality.
