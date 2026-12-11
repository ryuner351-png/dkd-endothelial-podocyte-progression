# DKD manuscript v5.3 revision notes

## Version boundary

- Source retained: `DKD_manuscript_paper_word_format_v5_2.*`
- New source: `DKD_manuscript_paper_word_format_v5_3.md`
- New deliverables: matching v5.3 DOCX, PDF, supplementary tables and cover letter
- GitHub release reserved for v1.0.6; v1.0.5 remains unchanged

## Major reviewer corrections

### 1. MR estimator and KDR–eGFR claim

- Replaced the fixed-effect calculation previously labelled random-effect IVW with prespecified DerSimonian–Laird additive random-effect IVW for estimates containing two or more instruments.
- Retained fixed-effect and multiplicative random-effect IVW as sensitivity analyses.
- Recomputed BH q values across all 15 exposure–outcome estimates.
- Corrected instrument order: KDR–eGFR cis rs34231037 = +0.00017; trans rs635634 = −0.0033.
- New primary KDR–eGFR estimate: β = −0.0016, 95% CI −0.0050 to +0.0018, P = 0.349, q = 0.585.
- Fixed-effect sensitivity: β = −0.0021, 95% CI −0.0032 to −0.0010, P < 0.001, I² = 0.88.
- Multiplicative random-effect sensitivity: P = 0.200.
- SEMA6A–diabetic eGFR remains the only primary estimate with q < 0.05 (β = −0.0076, q = 0.049).
- Added CKDGen outcome sources: CKD/eGFR from Wuttke et al. 2019 and diabetic eGFR from Winkler et al. 2022, with sample sizes and source-file identifiers.
- Removed weighted median and MR-Egger as interpretive claims because 1–3 instruments are insufficient for reliable pleiotropy-robust inference.

### 2. GSE209781 missing podocytes

- NM03 has zero podocytes, so its direction index is now `NA`, not zero.
- NM03 is excluded from group summaries but retained in source data with an explicit undefined flag.
- Evaluable GSE209781 comparison: two control and three DKD donors.
- New descriptive difference: 0.230, bootstrap 95% CI 0.010–0.450.
- Text now states that a 3-versus-3 two-sided exact permutation test cannot attain P < 0.05; its minimum attainable P is 0.10.

### 3. KDR docking candidate set and ranking

- Unified the formula set as Paeoniflorigenone, baicalin, luteolin, quercetin, kaempferol and baicalein.
- Removed residual ellagic acid, Bifendate and Myricanone labels from Figure 8c.
- Corrected Figure 8d sorting from descending to ascending Vina score, so the six focused candidates appear in the actual top 15.
- Updated contact maps and Table 6 to the same six compounds.

### 4. KDR pharmacology direction

- Methods now states that PDB 2OH4 is a DFG-out, type II inhibitor-bound conformation.
- The manuscript explicitly states that ATP-site occupancy is compatible with kinase inhibition and cannot demonstrate receptor activation.
- The BHD/compound hypothesis is framed as a target-engagement and chemical-contrast experiment, not as evidence of efficacy.
- PDB-to-UniProt residue mapping is documented: CYS917→Cys919, GLU883→Glu885, ASP1044→Asp1046.

### 5. Formula identity

- The formula is now named in Abstract, Introduction, Methods and Extended Data.
- Name: Buyang Huanwu Decoction / Buyang Huanwu Tang.
- Seven herbs are listed with Latin names and medicinal parts.
- OB ≥ 30% and DL ≥ 0.18 filters are stated.
- Six of seven herbs have TCMSP records; Dilong has no TCMSP entry.

## Results, figures and tables

- EDN1–EDNRA progression wording corrected to early-low/late-high.
- GSE30529 is consistently described as tubulointerstitial; the pooled set is called discovery plus two glomerular cohorts.
- Figure 2c now retains gene-pair labels.
- Figure 3c plots the training-scaler linear predictor rather than probability, eliminating cross-platform sigmoid saturation.
- Figure 3 citations now map correctly to panels a–d.
- Figure 4d text now reports direction preference instead of pair abundance.
- Figure 4a is labelled row-scaled with untransformed values and NS flags; the 25% leave-one-out boundary is stated in the caption.
- Figure 5a includes Mesangial and Podocyte percentages.
- Figure 5d marks NM03 as undefined rather than zero.
- Figure 7a and 7b are now cited in Results; `dm eGFR` is replaced by `diabetic eGFR` and colour semantics are defined.
- Figure 8 uses the unified compound set and corrected top-15 ranking.
- Tables 1–6 and Extended Data Figures/Tables/Protocol are all cited from the main text.
- Table 4 seed standard deviations are reported to three decimal places.
- Table 5 corrects FGF1 database support and FGFR3 instrument counts.

## Methods definitions added

- Direction-index formula and undefined-value rule.
- Spatial direction-preference formula.
- Distinction between the +0.426 support-component scale and +0.06 distance-aware index.
- Endothelial identity module and scoring algorithm.
- GSE142025 binary label definition.
- Partial-correlation residualization method.
- Platform identifiers and microarray probe collapsing.
- Complete 38-gene deconvolution marker list.
- Justification and boundary for the low-immune GSE131882 reference.
- Objective six-candidate selection rule.
- Meeko charge/protonation handling.
- PDB numbering caveat.

## References

- Final count: 50.
- All 50 references are journal articles with DOI.
- Crossref/DataCite verification: 50/50 `VERIFIED`.
- Added GEO source papers where a trustworthy publication could be identified.
- GSE209781 is cited by accession because its GEO record did not provide an unambiguous matching paper; no unrelated publication was substituted.
- Added CKDGen outcome papers, HGNC, MuSiC, Leiden and DerSimonian–Laird references.
- Corrected citation placement for HGNC, KEGG, MR, bootstrap and formula databases.
- Exported CSL now prints DOI for every journal reference.

## Remaining author-owned fields

- Final author names and affiliations.
- CRediT contributions.
- Funding.
- Any journal-specific ethics wording beyond the public-data statement.

