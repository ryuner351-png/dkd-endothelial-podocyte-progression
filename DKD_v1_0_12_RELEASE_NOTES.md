# DKD v1.0.12 release notes

This release supersedes `v1.0.11` without altering earlier archives.

## Figure 7d

- The plot now uses the actual VEGFA-KDR pair-specific leave-target-out module.
- Module genes are `PECAM1`, `EMCN`, `FLT1` and `EGFL7`.
- Ligand VEGFA and receptor KDR are excluded.
- Pearson r = 0.42 (P = 0.395) and Spearman rho = 0.43 (P = 0.417) are calculated from the same per-donor data that are plotted.

## GSE307817

- Replaced 5,000 Monte Carlo permutations with complete exact enumeration.
- Complete metrics enumerate all C(12,4) = 495 DKD/reference label assignments.
- Metrics missing in one slice enumerate C(11,4) = 330 assignments.
- Two-sided P values use twice the smaller tail divided by all assignments.
- VEGFA-KDR direction preference: P = 0.00404, FDR = 0.027.
- Endothelial program: P = 0.00404, FDR = 0.027.

## Manuscript corrections

- FGFR3 is described as null after correction.
- Subfigure anchors now point to the panels that actually contain the evidence.
- American spelling is standardized.
- GEO and KEGG are not expanded again after first definition.
- Data and code links point to the public GitHub repository and release.

## Verification

- Manuscript key-claim audit: 55/55 PASS.
- References: 50/50 VERIFIED.
- GitHub release assets are provided separately from the repository.
