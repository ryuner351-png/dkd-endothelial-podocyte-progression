---
bibliography: DKD_v5_references.bib
csl: nature.csl
---

%% Title Cross-cohort progression-associated VEGFA attenuation, immune remodeling and evidence-ladder prioritization of a VEGFA–KDR axis in diabetic nephropathy

%% Author Author names and affiliations to be completed

%% Abstract Title Abstract

%% Abstract **Background:** Diabetic nephropathy (DN) is a heterogeneous progressive microvascular disease. Existing network-pharmacology studies often rank formula targets without testing whether a candidate axis tracks disease progression, survives independent cohorts, or reflects immune microenvironment remodeling.

%% Abstract **Methods:** We integrated four bulk kidney cohorts, including the independent tubulointerstitial GSE30529 cohort, two spatial resources, three single-cell or single-nucleus cohorts, single-cell-reference deconvolution, cross-cohort progression-score validation, exploratory plasma-protein Mendelian randomization (MR) with instrument-level robustness auditing, communication-level virtual perturbation, structure-based docking of formula components to VEGFA receptor 2 (KDR), and exploratory Traditional Chinese Medicine Systems Pharmacology Database and Analysis Platform (TCMSP), HERB 2.0 and Encyclopedia of Traditional Chinese Medicine (ETCM) 2.0 annotation.

%% Abstract **Results:** VEGFA–KDR abundance declined along the GSE142025 progression trajectory and in independent glomerular cohorts. In GSE30529, the VEGFA–KDR effect remained directionally negative and EDN1–EDNRA remained positive. Deconvolution identified a consistent increase in B/plasma-cell signal across four cohorts (pooled Hedges g = 1.14, 95% CI 0.76 to 1.52) and a smaller myeloid-cell increase (g = 0.58, 0.22 to 0.94); T/NK changes were not consistent. A five-feature progression-associated score had leave-one-out area under the receiver-operating-characteristic curve (AUC) 0.96 and external AUCs of 0.94, 0.79 and 0.86. Its stable coefficient was VEGFA–KDR rather than the immune fractions. MR remained exploratory. KDR–estimated glomerular filtration rate (eGFR) reached q = 0.0027 but had opposite-direction instruments and I² = 0.88, whereas SEMA6A–diabetic eGFR had concordant instruments (q = 0.024). Communication-level perturbation did not resolve a disease difference (exact P = 0.80). KDR redocking reproduced the 2OH4 co-crystal ligand pose (0.86 Å), and three-seed docking prioritized luteolin, quercetin and baicalein for experimental testing without establishing binding or efficacy. A hierarchical rule assigned KDR to a formula–structural hypothesis track and SEMA6A to a parallel genetic-lead track, rather than declaring one global winner.

%% Abstract **Conclusions:** Across staged and independent cohorts, more advanced DN was associated with coordinated attenuation of VEGFA–KDR abundance and reproducible immune-composition remodeling. A cross-sectional composite score transports across independent cohorts, but is not a time-to-event prognostic model. Genetic, perturbation and docking evidence prioritizes testable hypotheses rather than causality, receptor modulation or clinical efficacy; wet-lab validation remains necessary.

%% Keywords **Keywords:** Diabetic Nephropathy; Disease Progression; Immune Microenvironment; VEGFA–KDR; Deconvolution; Mendelian Randomization; Molecular Docking; Tongluo Formula

# 1. Introduction

DN remains a leading cause of kidney failure, but patients with similar glycaemic exposure differ markedly in progression [@alicic2017; @martinezleon2025]. Clinical staging alone does not explain why some kidneys retain capillary and podocyte architecture while others develop albuminuria, glomerulosclerosis and interstitial immune activation [@thomas2015; @reidy2014; @mohandes2023; @hu2024].

The glomerular endothelial cell and podocyte unit is a useful progression model because it couples vascular signalling to filtration-barrier integrity. Podocyte-derived VEGFA supports endothelial survival through KDR (also known as VEGFR2) and FLT1, whereas endothelial injury can feed back on podocyte adhesion and repair [@jin2012; @schrijvers2004; @sison2010; @barutta2022; @yang2022; @gil2021]. Endothelin signalling provides a second, frequently opposing vascular axis [@ebefors2019; @qi2016; @schiffrin2024].

Immune remodeling is increasingly recognized as part of kidney disease progression rather than a late histological accompaniment [@conway2020; @ferreira2021; @wilson2019; @wu2022]. Bulk samples lose cell-level resolution, and single-cell suspensions can underrepresent fragile glomerular cells. Single-cell-informed deconvolution offers a bridge, but its estimates require marker-score sensitivity analysis and independent cohorts [@newman2015; @cable2021].

Network-pharmacology studies of Tongluo formulas commonly stop at component–target prediction. Such analyses can describe target accessibility but cannot establish whether a target program changes with disease progression, is immune-context dependent, or causally affects kidney outcomes [@zhang2019; @tang2021; @wu2021; @yang2024]. The present study therefore places formula mapping after disease-progression and immune analyses.

We asked three questions. First, which endothelial–podocyte programs track DN progression and reproduce in independent cohorts? Second, is immune composition reproducibly altered, and does it add information beyond VEGFA signalling? Third, does exploratory human genetics or formula-target mapping support a bounded translational hypothesis without being mistaken for causal or efficacy evidence?

# 2. Methods

## Data sources and analysis units

Bulk discovery and staging used GSE142025 (36 samples: 9 controls, 6 early DN and 21 advanced DN). Independent glomerular validation used GSE30528 (13 controls and 9 diabetic kidney disease (DKD)) and GSE96804 (20 controls and 41 DKD). Independent compartment-complementary validation used microdissected tubulointerstitial GSE30529 (12 controls and 10 DKD; GPL571) [@woroniecka2011]. Spatial localization used GSE261545 and the GSE307817 boundary cohort. Directional analysis used GSE131882, GSE209781 and GSE195460 at the donor or library level. Plasma-protein MR used the Sun et al. 2018 OpenGWAS protein quantitative trait locus (pQTL) summary data [@sun2018]. TCMSP, HERB 2.0 and ETCM 2.0 were used only for exploratory formula-target annotation [@ru2014; @gao2024; @zhang2023].

Biological samples, donors, glomeruli or libraries were treated as the analysis unit. Spots and cells were never treated as independent patients. GSE30529 measures tubulointerstitial tissue and was therefore used to test cross-compartment abundance concordance and immune signals, not as a glomerular replication cohort.

## Bulk progression statistics

Candidate pair scores were formed by averaging gene-level expression after within-cohort standardization. Disease–control effects were summarized as Hedges g. Glomerular cohorts were combined with DerSimonian–Laird random effects; GSE30529 was analyzed separately because its anatomical compartment differs. Stage associations used Pearson correlation with 5,000 label permutations and Benjamini–Hochberg correction across the prespecified pair family. Per-cohort immune comparisons used two-sided Mann–Whitney U tests with within-dataset BH correction before random-effects synthesis. Bias-corrected and accelerated (BCa) bootstrap intervals used 5,000 resamples, and ordered logistic models were retained only as sensitivity analyses because several small-sample coefficients showed quasi-separation.

## Single-cell-reference deconvolution and progression score

GSE131882 Harmony/Leiden cell labels were used as the reference. Immune cells were split into myeloid, T/NK and B/plasma compartments by assigning each immune cell to its highest standardized marker score. Marker-constrained non-negative least squares (NNLS) was fitted to each bulk sample with 38 shared marker genes [@newman2015; @kleshchevnikov2022]. Bulk genes were standardized within cohort and scaled, reference profiles were scaled, and NNLS coefficients were normalized to sum to one. A marker-score model without NNLS was fitted as an orthogonal sensitivity analysis.

Five features were evaluated: VEGFA–KDR, EDN1–EDNRA, myeloid fraction, B/plasma fraction and T/NK fraction. Logistic models used L2 regularization (C = 0.5), standardization within the training fold, leave-one-out validation in GSE142025, and external application to GSE30528, GSE30529 and GSE96804. Vascular-only, immune-only and combined models were compared. Area under the receiver-operating-characteristic curve (AUC) confidence intervals used 2,000 bootstrap resamples; coefficient stability used 500 bootstrap fits. External cohorts were never used for model fitting. As unlabeled transport sensitivity analyses, within-cohort z standardization and rank-normal transformation were also evaluated. No time-to-event outcome was available, so the result is described as a progression-associated cross-sectional score.

## Spatial and single-cell directional analysis

GSE261545 spots were deconvolved by reference-based NNLS and aggregated to glomeruli. A Gaussian distance kernel, with width equal to twice the median nearest-neighbour distance, weighted podocyte–endothelial pairs. Spatial significance used 1,000 within-pathology permutations. GSE307817 was retained as a boundary analysis because disease status is confounded with biopsy versus nephrectomy procurement [@ferreira2021; @jain2024; @williams2022].

Single-cell integration used Harmony on 30 TruncatedSVD components, followed by Leiden clustering at resolutions 0.8, 1.0 and 1.2 [@korsunsky2019; @butler2018; @wolf2018]. Cluster labels were assigned from marker-gene z scores. Direction indices were recalculated with and without podocyte rescue. Donor-level differences used BCa intervals and a two-cohort random-effects synthesis.

## OmniPath and candidate screening

OmniPath `ligrecextra` supplied 6,555 human directed ligand–receptor pairs [@turei2021]. CellChat and NicheNet supplied orthogonal communication frameworks [@jin2021; @browaeys2019]. Full-library screens were used for prioritization, but consensus stimulation semantics did not override the empirical bulk, spatial or single-cell evidence. The final panel retained VEGFA–KDR, VEGFA–FLT1, FGF1–FGFR3, EDN1–EDNRA and SEMA6A–PLXNA2 for comparison.

## Exploratory plasma-protein Mendelian randomization

pQTL instruments were selected at P < 5 × 10−8 and pruned by approximate 1 Mb physical distance. Palindromic A/T and C/G variants were removed. A Wald ratio was used for one instrument; random-effect inverse-variance weighting (IVW) and weighted median with 2,000 bootstraps were used for two or more instruments; MR-Egger was estimated only when at least three instruments were available. Analyses covered chronic kidney disease (CKD), estimated glomerular filtration rate (eGFR) and diabetic eGFR [@burgess2013; @bowden2015; @bowden2016]. Instrument counts were 1–3, and the exposure source was the Sun et al. 2018 OpenGWAS `prot-a` pQTL subset rather than the UK Biobank Pharma Proteomics Project (UKB-PPP) 2023 [@sun2018]. Benjamini–Hochberg (BH) q values used all 15 exposure-outcome estimates. Results are exploratory and are not interpreted as established causal effects.

Each instrument was additionally annotated as cis or trans using a ±1 Mb window around the GRCh37 gene coordinates. We reported instrument-level Wald ratios and inverse-variance weights, repeated IVW after omission of each instrument, and assessed whether all Wald ratios shared the same sign. An estimate was classified as directionally robust and exploratory only when it had at least two instruments, at least one cis instrument, concordant Wald ratios, stable leave-one-out direction, I² < 0.5 and BH q < 0.05. Trans-pQTL instruments were explicitly treated as potentially affected by linkage or vertical pleiotropy. These descriptive criteria do not replace colocalization or conditional analysis.

## Communication-level virtual perturbation

GSE131882 pseudobulk expression was calculated within each annotated cell type for all six donors. Genes were normalized to 10,000 counts per cell, log1p-transformed and averaged before donor-level analysis. For a directed ligand–receptor pair, the communication score was `expm1(ligand) × expm1(receptor)`. We evaluated ligand and receptor knockout by setting the relevant component to zero and a communication-restoration proxy by resetting ligand and receptor expression in disease donors to the control mean. Group differences used 10,000 donor bootstrap resamples and a two-sided exact donor-label permutation test. Endothelial identity coupling used the corresponding receiver-cell module and 10,000 permutations of Pearson and Spearman correlations. This mass-action perturbation changes modelled communication input; it is not a gene-regulatory-network knockout, an overexpression experiment or a measured signalling response.

## KDR structural docking and formula prioritization

The KDR (VEGFR2) kinase-domain structure 2OH4 (chain A) and its GIG co-crystal ligand were used [@pdb2oh4]. Waters, sulfate and phosphate groups were removed; phosphotyrosine was converted to tyrosine. Receptor and ligand AutoDock PDBQT files were prepared with Meeko 0.8.0, and docking used AutoDock Vina 1.2.7 [@trott2010; @eberhardt2021]. The search box was a 24 Å cube centered on the GIG coordinates. Co-crystal redocking used exhaustiveness 32 and nine modes; element- and connectivity-preserving graph isomorphism was used to obtain the minimum symmetry-corrected heavy-atom root-mean-square deviation (RMSD) without receptor alignment. A threshold below 2 Å was prespecified as protocol recovery.

A total of 91 unique TCMSP-derived formula structures were standardized with RDKit. Missing explicit stereochemistry was not inferred. Three-dimensional conformers were generated with ETKDGv3 and Merck molecular force field (MMFF) optimization, and failed embeddings were recorded rather than replaced. A quick screen used exhaustiveness 8, followed by focused docking of six formula candidates and the GIG control at exhaustiveness 32 with three independent seeds. InChIKey comparison found no duplicate constitutional or stereochemical structures among the 91 inputs. Residues were counted as contacts at a minimum heavy-atom distance below 4 Å. Polar contacts were defined only as ligand–protein N/O pairs within 3.5 Å and are not equivalent to geometrically assigned hydrogen bonds. No molecular dynamics or molecular mechanics/Poisson–Boltzmann surface area (MM/PBSA) calculation was performed.

## Priority decision rule

We used a hierarchical decision rule to assign each target, axis or compound to an evidence track and a maximum claim. The rule was formalized after the computational analyses and before wet-lab selection. It is a reporting framework, not a weighted score, and it does not replace the component analyses.

The first gate was disease relevance. A target entered the disease-axis track only when its cross-cohort direction was reproducible or explicitly retained as an unresolved boundary. The second gate was cell context. Single-cell direction, donor count and external replication determined whether an endothelial–podocyte interpretation was permitted. The third gate was genetic stability. For genetic prioritization, at least two instruments, concordant Wald ratios, stable leave-one-out direction and I² < 0.5 were required; a target failing these criteria could remain an exploratory lead but not a robust genetic anchor.

The fourth gate was structural and translational actionability. A target required formula-database mapping before entering the formula–structural track, and a compound required successful co-crystal redocking, stable three-seed docking, recurrent KDR pocket contacts and a prespecified cell-assay tractability check before wet-test assignment. The tractability check recorded molecular weight, topological polar surface area (TPSA), hydrogen-bond donors and rotatable bonds but did not replace measured permeability or exposure.

The fifth gate concerned comparator design. When several compounds had similar docking support, we selected a minimal chemical-contrast panel rather than declaring a unique numerical winner. Luteolin, quercetin and baicalein were assigned to the primary assay panel to contrast B-ring hydroxylation and 3-hydroxyl status. Kaempferol was retained as a close quercetin analogue, while Paeoniflorigenone and baicalin were retained as scaffold and glycosylation comparators. No post hoc weights were applied across gates. Consequently, KDR and SEMA6A entered different tracks, and the highest docking scores did not automatically determine wet-test order.

## Formula mapping, multiple testing and reproducibility

TCMSP targets were harmonized to HUGO Gene Nomenclature Committee (HGNC) symbols [@wu2013; @kanehisa2023]. HERB required candidate-target false discovery rate (FDR) < 0.01, and ETCM required an ingredient-target record with activity and reference annotation [@fang2021]. Genes present in at least two databases were labeled cross-database consensus targets. SwissTargetPrediction remained a separate prediction layer and did not contribute to consensus counts.

Benjamini–Hochberg correction was applied within prespecified bulk, external, spatial, immune and model families [@benjamini1995; @diciccio1996]. Scripts, source data, manifests and checksums were retained. DGIdb, DisGeNET, STRING, MSigDB, UKB-PPP 2023, single-cell RNA sequencing (scRNA-seq) expression quantitative trait locus (eQTL) data and single-cell MR were not available locally and were not imputed.

## Role of computational inference

Abundance, colocalization, direction, genetic liability and structure-based occupancy are distinct quantities. Spatial compatibility and ligand–receptor scores nominate possible communication but do not measure ligand release, receptor occupancy or signal transfer [@dimitrov2022]. MR tests genetically proxied protein liability and does not replace perturbation experiments. Docking scores are search-engine estimates and do not establish binding affinity, cellular exposure, receptor agonism or antagonism. The accompanying wet-lab protocol describes the experiments required before any target-engagement or efficacy claim can be made; no wet-lab result is reported here.

{{< pagebreak >}}

%% Table Caption **Table 1.** Data resources and analysis roles

| Resource | Layer | Samples or units | Primary role |
|----------------|----------------|----------------|----------------|
| GSE142025 | Bulk | 36 (9 control, 6 early, 21 advanced) | Progression discovery |
| GSE30528 | Bulk glomerular | 22 (13 control, 9 DKD) | Independent validation |
| GSE96804 | Bulk glomerular | 61 (20 control, 41 DKD) | Independent validation |
| GSE30529 | Bulk tubulointerstitial | 22 (12 control, 10 DKD) | Compartment-complementary validation |
| GSE261545 | Spatial | 82 glomeruli from one section | Spatial compatibility |
| GSE307817 | Spatial FFPE | 12 slices | Procurement-confounded boundary |
| GSE131882 | Single-nucleus | 6 donors (3 versus 3) | Directional discovery |
| GSE209781 | Single-nucleus | 6 donors (3 versus 3) | Directional replication |
| GSE195460 | Single-cell | 3 libraries | Directional sensitivity |
| Sun et al. pQTL | Plasma protein genetics | 5 proteins; 1–3 instruments | Exploratory MR |
| TCMSP/HERB/ETCM | Formula knowledge bases | 7 herbs; 1,366 ETCM ingredients | Exploratory annotation |

%% Table Note DKD, diabetic kidney disease; FFPE, formalin-fixed paraffin-embedded; MR, Mendelian randomization; pQTL, protein quantitative trait locus.

# 3. Results

## An evidence architecture centered on progression and immune state

The analysis design separates disease progression, immune composition, spatial localization, directional architecture and exploratory translation (Fig. 1a,b). Four bulk cohorts provide progression and external validation, including tubulointerstitial GSE30529. Single-cell data define the reference and directional unit, spatial data test glomerular compatibility, and MR and formula databases are placed downstream of the disease analyses.



![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure1_evidence_design.png){width=15.8cm}

%% Image Caption **Figure 1.** Evidence architecture for progression, immune remodeling and the endothelial–podocyte interface. a, Resources by modality and analysis unit. Bubble size is proportional to the square root of samples, donors, slices, glomeruli or proteins and is not a precision measure. b, Capability matrix. “yes” and “partial” indicate whether a resource can directly support each inference. pQTL MR was marked partial for progression because it tests kidney outcomes rather than stage progression. Formula databases do not establish disease progression or causality.

## VEGFA-axis abundance tracks progression and validates across compartments

In GSE142025, VEGFA–KDR decreased from control through early to advanced DN, whereas EDN1–EDNRA increased (Fig. 2a). After adjustment for podocyte and endothelial program scores, the VEGFA–KDR stage correlation was −0.692 (FDR = 0.00185); EDN1–EDNRA was +0.495 (FDR = 0.0101). SEMA6A–PLXNA2 remained near the control level.

Both independent glomerular cohorts reproduced the principal signs (Fig. 2b,c). In GSE30528, Hedges g was −2.28 for VEGFA–KDR, −2.51 for VEGFA–FLT1, −1.43 for FGF1–FGFR3 and +1.49 for EDN1–EDNRA. GSE96804 showed the same ordering, with −1.18, −1.03, −0.79 and +1.08, respectively. SEMA6A–PLXNA2 did not replicate consistently.

The independent tubulointerstitial cohort GSE30529 showed a directionally concordant but smaller signal: Hedges g was −0.46 for VEGFA–KDR and +0.94 for EDN1–EDNRA (Fig. 2d). The VEGFA–KDR confidence interval crossed zero, so this cohort supports compartment-level concordance rather than a precise glomerular effect estimate. Across the three glomerular cohorts, pooled VEGFA–KDR was −2.01 (−3.15 to −0.88; I² = 0.87) and EDN1–EDNRA was +1.14 (0.83 to 1.46; I² = 0).



![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure2_progression_validation.png){width=15.8cm}

%% Image Caption **Figure 2.** Progression-associated vascular attenuation across independent cohorts. a, GSE142025 trajectory centered to the control mean. b–d, Hedges g with bootstrap 95% confidence intervals in independent glomerular cohorts. d, VEGFA–KDR and EDN1–EDNRA in the independent tubulointerstitial GSE30529 cohort. Positive values indicate higher scores in disease. GSE30529 is compartment-complementary and is not pooled with glomerular cohorts.

## Immune remodeling is reproducible, while the composite score remains vascular

Marker-constrained deconvolution separated B/plasma, myeloid and T/NK compartments (Fig. 3a,b). Across four cohorts, the B/plasma fraction increased with a pooled Hedges g of 1.14 (0.76 to 1.52; I² = 0) and the marker-score sensitivity estimate was 0.97 (0.60 to 1.34). Myeloid signal also increased (fraction g = 0.58, 0.22 to 0.94), but the marker-score estimate was heterogeneous (g = 1.20, 0.22 to 2.19; I² = 0.83). The NNLS myeloid fraction was zero-bounded in several control cohorts, so myeloid evidence is weaker than the B/plasma result and depends on the marker-score sensitivity analysis. T/NK changes were not consistent (g = 0.14, −0.29 to 0.58).

A five-feature progression-associated score achieved leave-one-out AUC 0.96 (0.89 to 1.00) in GSE142025 and external AUCs of 0.94 (0.80 to 1.00) in GSE30528, 0.79 (0.57 to 0.96) in GSE30529 and 0.86 (0.75 to 0.95) in GSE96804 (Fig. 3c). The score correlated with GSE142025 stage (Spearman ρ = 0.81, P = 2.7 × 10−9). Vascular-only AUC was 0.94, 0.61 and 0.86; immune-only AUC was 0.82, 0.91 and 0.75 in GSE30528, GSE30529 and GSE96804.

Bootstrap coefficients exposed the model's center of gravity (Fig. 3d). VEGFA–KDR remained negative in 100% of fits (median −1.35, 95% interval −1.68 to −0.89). EDN1–EDNRA and the immune coefficients crossed zero. The score therefore summarizes progression-associated vascular and immune information, but it is not an immune-specific biomarker and not a validated time-to-event prognostic model. Unlabeled within-cohort z standardization gave external AUCs of 0.93, 0.75 and 0.86; rank normalization gave 0.94, 0.74 and 0.87. The transport signal therefore persisted without using external labels, although calibration was not assessed.



![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure3_immune_progression_risk.png){width=15.8cm}

%% Image Caption **Figure 3.** Immune remodeling and progression-associated score. a, External AUC for vascular, immune and combined models. b, Immune Hedges g from deconvolution fractions and marker scores. c, Score distributions; labels show AUC. d, Bootstrap coefficients; percentages show same-sign fits. AUC, area under the receiver-operating-characteristic curve; DKD, diabetic kidney disease.

{{< pagebreak >}}

%% Table Caption **Table 2.** Cross-cohort progression and immune evidence

| Readout | Effect or performance | Heterogeneity or caveat | Interpretation |
|----------------|----------------|----------------|----------------|
| VEGFA–KDR abundance | Pooled g = −2.01 (−3.15 to −0.88) | I² = 0.87; three glomerular cohorts | Consistent direction, heterogeneous magnitude |
| EDN1–EDNRA abundance | Pooled g = +1.14 (0.83 to 1.46) | I² = 0 | Opposing progression signal |
| GSE30529 VEGFA–KDR | g = −0.46 | Tubulointerstitial; CI crosses zero | Compartment-level concordance only |
| B/plasma fraction | Pooled g = 1.14 (0.76 to 1.52) | Four cohorts; I² = 0 | Most reproducible immune signal |
| Myeloid fraction | Pooled g = 0.58 (0.22 to 0.94) | Marker-score estimate heterogeneous | Supportive but less stable |
| T/NK fraction | Pooled g = 0.14 (−0.29 to 0.58) | I² = 0.29 | Not cross-cohort consistent |
| Combined score | AUC 0.94/0.79/0.86 | Cross-sectional; LOO AUC 0.96 | Transports externally but is not prognostic |
| Transport sensitivity | Cohort-normalized AUC 0.93/0.75/0.86 | Rank-normal AUC 0.94/0.74/0.87 | Signal persists without external labels |
| Dominant coefficient | VEGFA–KDR median −1.35 | 100% bootstrap sign stability | Composite score is vascular-centered |

%% Table Note Values are Hedges g with 95% confidence intervals unless stated. AUC, area under the receiver-operating-characteristic curve; CI, confidence interval; LOO, leave-one-out.

{{< pagebreak >}}

## Spatial evidence supports VEGFA–KDR interface compatibility

GSE261545 was aggregated from 345 glomerular spots to 82 glomeruli before statistical testing. VEGFA–KDR had a higher pair score in diabetic kidney disease glomeruli (DKDG) than in segmental glomerulosclerosis (SGS) or global glomerulosclerosis (GGS) (1.44, 0.92 and 0.54, respectively; Fig. 4a). Its endothelial–podocyte direction preference was +0.426 (95% bootstrap CI +0.248 to +0.602), and all 2,000 within-class resamples retained a positive preference. VEGFA–FLT1 also showed a positive preference (+0.348, CI +0.145 to +0.554). FGF1–FGFR3 was weaker and its interval crossed zero (+0.152, CI −0.054 to +0.319). EDN1–EDNRA and SEMA6A–PLXNA2 did not show spatial directional preference.

The VEGFA–KDR spatial association was robust to removing any one glomerulus. Its Kruskal–Wallis statistic ranged from 54.47 to 58.84 on the 82-glomerulus scale, a relative range of 7.8% (Fig. 4c). The pathology-class effect remained after adjustment for the number of spots per glomerulus, explaining 74.1% of the VEGFA–KDR score variation in the exploratory linear model. By contrast, EDN1–EDNRA and SEMA6A–PLXNA2 changed by more than 100% under leave-one-glomerulus-out analysis.

We next examined the 12-slice GSE307817 formalin-fixed paraffin-embedded (FFPE) resource. A total of 22,052 spots were normalized using the full transcriptome library size per spot, and 278 glomerular-like spots were defined as the highest 1.2% podocyte-marker score within each slice. VEGFA–KDR pair abundance did not differ between DKD and reference samples (−0.018, 95% CI −0.295 to +0.245; Fig. 4d). The endothelial program was higher in DKD (+0.529, CI +0.347 to +0.741; FDR = 0.022), consistent with an altered endothelial state. Nonetheless, all four DKD samples were biopsies whereas all eight reference samples were nephrectomies. Disease status and tissue procurement were therefore completely confounded, and slice-level P values for candidate-axis changes should not be interpreted as disease effects.

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure4_spatial_validation_v4.png){width=15.8cm}

%% Image Caption **Figure 4.** Spatial compatibility and directional stability of VEGFA–KDR. a, GSE261545 pair score by DKDG, SGS and GGS; colors are row-centered and numbers show the untransformed score. b, Podocyte-to-endothelial minus endothelial-to-podocyte support with 2,000-resample 95% confidence intervals. c, Leave-one-glomerulus-out relative change in the Kruskal–Wallis statistic. d, GSE307817 slice-level direction preference, where disease status is confounded with tissue source.

{{< pagebreak >}}

## Directional architecture is preserved rather than reversed

The GSE131882 primary cohort yielded 27,651 cells after quality control (15,491 control and 12,160 DKD). The three DKD donors contributed 224, 166 and 169 podocytes, respectively. Cell-type composition varied between donors but retained identifiable podocyte, endothelial, mesangial, tubular and immune populations (Fig. 5a).

At the donor level, VEGFA–KDR direction indices were 0.995, 1.000 and 0.978 in controls and 0.986, 0.990 and 0.996 in DKD (Fig. 5b). VEGFA–FLT1 indices were similarly high in both groups. The DKD−control difference was −0.0006 for VEGFA–KDR (95% bootstrap CI −0.0110 to +0.0117) and −0.0031 for VEGFA–FLT1 (CI −0.0211 to +0.0150; Fig. 5c). FGF1–FGFR3, EDN1–EDNRA and SEMA6A–PLXNA2 had intervals crossing zero. Thus, the primary single-cell cohort did not support a disease-induced reversal of the VEGFA podocyte-to-endothelial direction.

The second 3-versus-3 cohort, GSE209781, retained 37,140 cells. Because podocytes were sparse in the whole-kidney suspension, cells expressing at least two of NPHS1, NPHS2, WT1 and PLA2R1 were rescued from their nearest cluster; 76 podocytes were available across the six donors. VEGFA–KDR direction was higher in DKD than in control by 0.487 (bootstrap CI +0.010 to +1.000), but one control donor contained no rescued podocytes. This cohort therefore supports directional consistency but is not precise enough for an independent disease effect. In GSE195460, VEGFA–KDR direction was 0.983 in the single control and 0.988–0.998 in the two DKD libraries (Fig. 5d).

Taken together with the bulk results, the single-cell data favor a model of reduced ligand–receptor abundance with preservation of the podocyte-oriented direction. The evidence does not support a transition from podocyte→endothelial to endothelial→podocyte signaling.

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure5_singlecell_direction_v4.png){width=15.8cm}

%% Image Caption **Figure 5.** Single-cell directional conservation in DKD. a, GSE131882 cell-type proportions. b, Donor-level VEGFA–KDR and VEGFA–FLT1 direction indices. c, Donor-bootstrap group differences. d, Second-cohort direction indices in GSE209781 and GSE195460. The direction index measures sender-to-receiver compatibility, not physical signal transfer.

{{< pagebreak >}}

## Genetic and formula evidence remain exploratory

MR was feasible for VEGFA, KDR, SEMA6A, FGF1 and FGFR3, but instrument counts were only 1–3 (Fig. 6a–c). VEGFA showed a near-null Wald-ratio estimate for CKD (β = −0.0010, 95% interval −0.039 to 0.037) or eGFR (β = 0.0007, −0.0007 to 0.0021). SEMA6A had an exploratory positive CKD estimate (β = 0.050, 0.008 to 0.093) and a negative diabetic-eGFR estimate (β = −0.0076, −0.0127 to −0.0025). After BH correction across all 15 estimates, KDR–eGFR (q = 0.0027), SEMA6A–diabetic eGFR (q = 0.024) and FGF1–diabetic eGFR (q = 0.038) were prioritized; SEMA6A–CKD did not remain below q = 0.05 (q = 0.077).

Instrument-level auditing qualified these results. KDR–eGFR combined one cis and one trans instrument whose Wald ratios had opposite signs (−0.0033 and +0.00017), with I² = 0.88 and unstable leave-one-out direction. SEMA6A–diabetic eGFR combined one cis and one trans instrument with concordant negative ratios (−0.0104 and −0.0065), I² = 0 and stable leave-one-out direction. Thus, SEMA6A had the more internally stable genetic signal, whereas KDR remained a fragile genetic lead. The trans instruments, including the chromosome 9 ABO-region signal, can reflect linkage or vertical pleiotropy and do not establish target-specific effects.

Formula databases are shown in the final panel rather than as a separate main claim (Fig. 6d). VEGFA was present in TCMSP, HERB and ETCM; KDR in TCMSP and ETCM; and TGFB1 in TCMSP and HERB. These records indicate cross-database target accessibility. They do not show ligand-dependent activation, achievable glomerular exposure or therapeutic benefit.



![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure6_exploratory_triangulation.png){width=15.8cm}

%% Image Caption **Figure 6.** Exploratory causal and formula-target triangulation. a–c, MR estimates with 95% confidence intervals for CKD, eGFR and eGFR among people with diabetes. One instrument uses the Wald ratio; two or more use random-effect IVW. Label parentheses show the number of instruments. Blue and red indicate negative and positive point estimates. d, Candidate presence in TCMSP, HERB and ETCM and the number of MR instruments. MR results are exploratory, BH q values are reported in Table 3 and Source Data, and formula presence does not establish efficacy.

## Communication perturbation does not resolve the VEGFA–KDR mechanism

We next asked whether the prioritised axis remained coherent at the level of modelled communication. Across the six GSE131882 donors, the mean VEGFA–KDR communication score was 1.31 in control and 1.13 in disease (difference −0.18, bootstrap 95% CI −1.18 to 0.99; exact donor-label P = 0.80; Fig. 7c). Resetting disease ligand and receptor input to control means produced a communication-restoration proxy, but the interval remained compatible with no difference. Endothelial identity coupling was positive but imprecise (Pearson r = 0.63, permutation P = 0.175; Spearman ρ = 0.37, P = 0.49; Fig. 7d).

These analyses show that the observed bulk association was not reproduced as a statistically resolved communication-level perturbation in six donors. This null result is informative: it argues against treating the mass-action score as a validated mechanism or as evidence for a specific ligand–receptor flux. It also explains why the subsequent docking analysis is framed as candidate prioritization rather than confirmation.

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure7_evidence_ladder_v5.png){width=15.8cm}

%% Image Caption **Figure 7.** Evidence ladder for the VEGFA–KDR hypothesis. a, Genetic, observational, perturbation, structural and wet-lab layers with their maximum permitted claim. b, Instrument-level Wald ratios for KDR–eGFR and SEMA6A–diabetic eGFR; KDR instruments have opposite signs, whereas SEMA6A instruments are concordant. c, Donor-level VEGFA–KDR communication scores and exact donor-label permutation result (n = 3 control and 3 disease donors). d, Communication score versus endothelial identity module at the donor level (n = 6). Error bars in b are 95% confidence intervals. The communication score is a mass-action proxy, not a knockout or measured signalling response. Source data are provided.

## Structure-based screening prioritizes compounds for experimental testing

The 2OH4 GIG co-crystal ligand was reproduced by Vina with a symmetry-corrected heavy-atom RMSD of 0.86 Å, below the prespecified 2 Å threshold (Fig. 8a). Among 91 unique formula structures, 88 completed quick docking and three complex bridged or macrocyclic structures failed 3D embedding and were retained as missing rather than imputed. Focused docking at exhaustiveness 32 gave mean affinities of −9.92, −9.83, −9.60, −9.52, −9.43 and −9.35 kcal/mol for Paeoniflorigenone, baicalin, luteolin, quercetin, kaempferol and baicalein, respectively, compared with −11.88 kcal/mol for the GIG control (Fig. 8b,d).

The lowest-energy poses of luteolin, quercetin and baicalein occupied the KDR ATP-site region and contacted CYS917, PHE916, GLU915, GLU883, ASP1044 and PHE1045 (Fig. 8c). The three-seed standard deviations were 0.010, 0.003 and 0.008 kcal/mol for luteolin, quercetin and baicalein, respectively, indicating search stability rather than experimental binding affinity. We therefore retained these three compounds as wet-test candidates because of their stable docking scores, KDR pocket contacts and prior presence in the formula mapping. This selection does not establish binding, selectivity, agonism, antagonism, cellular exposure or efficacy.

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure8_docking_prioritization_v5.png){width=15.8cm}

%% Image Caption **Figure 8.** KDR docking validation and formula-candidate prioritization. a, Redocking RMSD of the GIG co-crystal ligand into 2OH4. b, Three-seed Vina affinities for the GIG control and six formula candidates; points are seeds and bars are mean ± SD. c, Minimum-distance contact map for the KDR ATP-site residues; darker cells indicate closer contacts and red dots indicate at least one ligand–protein N/O pair within 3.5 Å. d, Top 15 formula components from the quick virtual screen; red markers are the prespecified six focused candidates. LUT, luteolin; QUE, quercetin; BAI, baicalein; ELL, ellagic acid; BIF, Bifendate; MYR, Myricanone. Docking scores are not binding affinities and do not establish efficacy. Source data are provided.

## The decision rule separates target and compound tracks

Applying the hierarchical rule separated, rather than merged, two target tracks (Table 5). KDR passed the disease-progression, cell-context, formula-mapping and structural gates but failed the genetic-stability gate. It therefore remained an endothelial–podocyte and formula–structural hypothesis, not a robust genetic anchor. SEMA6A passed the genetic-stability gate but lacked corresponding formula and structural evidence and was retained as a parallel genetic lead. FGF1 and FGFR3 had genetic signals but did not pass enough downstream gates to enter either primary track. The evidence therefore does not identify one globally superior target.

At the compound level, all six focused candidates passed protocol recovery and produced stable docking scores. The primary assay panel was selected for chemical contrast rather than by declaring the numerically highest docking score the winner. Luteolin, quercetin and baicalein contrast B-ring hydroxylation and 3-hydroxyl status; kaempferol is their closest reserve analogue. Paeoniflorigenone and baicalin remain important comparators because their higher scores arise from a distinct tetracyclic scaffold or a glycosylated structure with high TPSA. These assignments define the order of experimental testing, not efficacy or target engagement.

## Sensitivity analyses and boundaries

Bulk conclusions were unchanged after leave-one-sample-out analysis. Harmony–Leiden clustering produced 26 clusters with adjusted Rand index 0.87 between resolutions 0.8 and 1.0. VEGFA–KDR donor-level differences were 0.0024 without podocyte rescue and 0.00005 with rescue; both intervals included zero. The two-cohort random-effects direction estimate was 0.18 (−0.28 to 0.64; I² = 0.73).

Distance-aware spatial analysis retained a positive VEGFA–KDR preference (0.06; spatial FDR = 0.012). The GSE307817 FFPE cohort remained a boundary case because pathology and procurement were completely confounded. Formula enrichment and cross-database target consistency were retained as extended analyses and did not enter the progression-score model.

{{< pagebreak >}}

%% Table Caption **Table 3.** Selected exploratory plasma-protein MR estimates

| Exposure | Outcome | IVs (cis/trans) | β (95% CI) | P / BH q | I² | Direction audit |
|--------------------|--------------------|--------------------|----------------------------|------------------|------------|----------------------------|
| VEGFA | CKD | 1 (1/0) | −0.001 (−0.039, 0.037) | 0.961 / 0.961 | — | Single instrument |
| VEGFA | eGFR | 1 (1/0) | 0.001 (−0.001, 0.002) | 0.317 / 0.465 | — | Single instrument |
| VEGFA | Diabetic eGFR | 1 (1/0) | −0.003 (−0.007, 0.001) | 0.182 / 0.342 | — | Single instrument |
| KDR | CKD | 2 (1/1) | 0.013 (−0.015, 0.041) | 0.372 / 0.465 | 0.78 | Fragile |
| KDR | eGFR | 2 (1/1) | −0.0021 (−0.0032, −0.0010) | 0.00018 / 0.0027 | 0.88 | Opposite signs; fragile |
| SEMA6A | CKD | 3 (1/2) | 0.050 (0.008, 0.093) | 0.021 / 0.077 | 0 | Stable signs; q > 0.05 |
| SEMA6A | eGFR | 2 (1/1) | −0.002 (−0.003, 0.000) | 0.054 / 0.161 | 0.78 | Fragile |
| SEMA6A | Diabetic eGFR | 2 (1/1) | −0.0076 (−0.0127, −0.0025) | 0.0032 / 0.024 | 0 | Concordant; directionally robust |
| FGF1 | Diabetic eGFR | 1 (0/1) | −0.017 (−0.030, −0.005) | 0.0077 / 0.038 | — | Single trans instrument |

%% Table Note IVs, number of genetic instruments; IVW, inverse-variance weighting; BH, Benjamini–Hochberg; CI, confidence interval. One instrument uses the Wald ratio, and I² is not defined in that setting. Cis is defined as within ±1 Mb of the GRCh37 gene window. BH q values use all 15 exposure-outcome estimates; all 15 results are shown in Fig. 6 and Source Data. All estimates are exploratory. One or two instruments preclude reliable pleiotropy assessment; physical-distance pruning is approximate; trans instruments may reflect linkage or vertical pleiotropy; the pQTL source is Sun et al. 2018 `prot-a`, not UKB-PPP 2023. CKD estimates are log odds ratios and eGFR estimates are SD-unit changes per genetically predicted SD higher protein.

{{< pagebreak >}}

%% Table Caption **Table 4.** KDR docking validation and focused formula candidates

| Compound | Mean Vina score (kcal/mol) | Seed SD | KDR ATP-site contacts | Priority |
|--------------------------|----------------------------|------------|--------------------------------------|-----------------------------|
| GIG co-crystal control | −11.88 | 0.09 | CYS917, GLU883, ASP1044, PHE1045 | Protocol positive control |
| Paeoniflorigenone | −9.92 | 0.02 | KDR pocket contact profile retained in Source Data | Structural comparator |
| Baicalin | −9.83 | 0.01 | KDR pocket contact profile retained in Source Data | Structural comparator |
| Luteolin | −9.60 | 0.01 | CYS917, PHE916, GLU915, GLU883, ASP1044, PHE1045 | Wet-test candidate |
| Quercetin | −9.52 | 0.003 | CYS917, PHE916, GLU915, GLU883, ASP1044, PHE1045 | Wet-test candidate |
| Kaempferol | −9.43 | 0.004 | KDR pocket contact profile retained in Source Data | Structural comparator |
| Baicalein | −9.35 | 0.008 | CYS917, PHE916, GLU915, GLU883, ASP1044, PHE1045 | Wet-test candidate |

%% Table Note Values are three-seed mean best Vina scores and seed standard deviations. The GIG co-crystal ligand redocked with 0.86 Å symmetry-corrected heavy-atom RMSD. Luteolin, quercetin and baicalein were advanced as the primary chemical-contrast panel after passing the structural and tractability gates. Paeoniflorigenone and baicalin had higher scores but were retained as scaffold and glycosylation comparators pending exposure testing. Docking scores are not measured binding affinities, and none of these compounds has demonstrated KDR engagement or efficacy.

{{< pagebreak >}}

%% Table Caption **Table 5.** Hierarchical priority rule for target tracks

| Target | Disease | Cell context | Genetics | Formula/structure | Assigned track and claim ceiling |
|----------------|------------------|----------------|----------------|------------------|--------------------------------------------|
| KDR | Pass | Partial | Fail | Pass | Formula–structural translational hypothesis; not a causal anchor |
| SEMA6A | Partial | Partial | Pass | None | Parallel genetic lead; no formula or docking claim |
| FGF1 | Exploratory | None | Mixed | None | Secondary genetic lead only |
| FGFR3 | Exploratory | None | Single IV | None | Not prioritized |

%% Table Note Tracks are assigned by the lowest gate that determines the permitted inference, not by a weighted composite score. Disease “pass” requires reproducible cross-cohort direction. Cell-context “pass” requires a sufficiently resolved directional comparison; KDR is partial because the communication perturbation was unresolved. Genetic “pass” requires at least two instruments, concordant Wald ratios, stable leave-one-out direction and I² < 0.5. Formula/structure “pass” requires formula mapping, successful redocking and recurrent pocket contacts. “Pass” does not mean causality or clinical utility.

{{< pagebreak >}}

%% Table Caption **Table 6.** Compound decision rule and primary assay panel

| Compound | Vina mean (kcal/mol) | MW / TPSA | HBD / RotB | CYS917 polar | Assigned use |
|------------------------------|----------------------|----------------|----------------|------------------|----------------------------------------------------|
| Paeoniflorigenone | −9.92 | 318 / 82 | 1 / 3 | No | Distinct tetracyclic-scaffold comparator |
| Baicalin | −9.83 | 446 / 187 | 6 / 4 | Yes | Glycoside and exposure comparator |
| Luteolin | −9.60 | 286 / 111 | 4 / 1 | Yes | Primary panel: B-ring 3′,4′-dihydroxy flavone |
| Quercetin | −9.52 | 302 / 131 | 5 / 1 | Yes | Primary panel: 3-hydroxy flavonol |
| Kaempferol | −9.43 | 286 / 111 | 4 / 1 | Yes | Reserve close analogue of quercetin |
| Baicalein | −9.35 | 270 / 91 | 3 / 1 | Yes | Primary panel: flavone lacking B-ring hydroxyls |

%% Table Note MW, molecular weight; TPSA, topological polar surface area; HBD, hydrogen-bond donors; RotB, rotatable bonds. These descriptors define a provisional cell-assay tractability gate and are not measured permeability or exposure. The primary panel was chosen as a minimal chemical-contrast set among compounds with stable docking and recurrent KDR pocket support. The highest docking score does not automatically determine wet-test order.

# 4. Discussion

This analysis centers on disease progression and immune remodeling rather than formula-target prediction. Across staged and independent bulk cohorts, lower VEGFA–KDR abundance was the most stable interface signal, while EDN1–EDNRA moved in the opposite direction [@schiffrin2024; @daehn2014; @weil2012]. The single-cell and spatial layers add a bounded interpretation: disease is associated with reduced axis abundance more clearly than with reversal of sender–receiver architecture.

The immune findings broaden the mechanism beyond endothelial–podocyte signalling. B/plasma-cell signal increased consistently across four cohorts, with a smaller myeloid increase. The B/plasma result was recovered by both NNLS fractions and marker-score sensitivity analysis. Myeloid NNLS estimates were zero-bounded in several controls, so the myeloid result is supportive rather than definitive. T/NK changes were inconsistent. Bulk deconvolution cannot distinguish resident immune populations from circulating cells or tertiary-lymphoid organization; the result should therefore motivate targeted imaging and flow validation [@conway2020; @ferreira2021].

A regularized composite score transported across cohorts, but its coefficients clarify what the score represents. VEGFA–KDR remained stable across bootstrap fits, whereas immune coefficients were less certain and often crossed zero. The score is useful as a compact progression-associated summary, not as an immune biomarker or a substitute for eGFR, albuminuria or time-to-event validation. Within-cohort normalization preserved discrimination, but calibration, decision-curve utility and prospective validation remain to be tested.

Directionality was preserved in the primary single-cell comparison, but the donor-level differences were imprecise and second-cohort estimates were heterogeneous. This supports conservation of a podocyte-oriented VEGFA axis rather than an absence of disease effect [@eremina2003]. Spatial compatibility likewise prioritizes VEGFA–KDR but remains a co-localization-derived inference [@lettieri2023; @keir2016].

The MR analysis does not provide robust causal support for VEGFA or KDR. KDR–eGFR had the smallest exploratory q value, but its two Wald ratios pointed in opposite directions, I² was 0.88 and leave-one-out direction was unstable. SEMA6A–diabetic eGFR was more internally concordant, yet it also depended on only one cis and one trans instrument. The appropriate use of these estimates is therefore to rank follow-up hypotheses, not to infer that either protein causally changes kidney function.

The communication-level perturbation adds a second qualification. Resetting disease ligand and receptor input to control means did not produce a statistically resolved shift in modelled communication, and endothelial identity coupling was imprecise at six donors. This null result does not contradict the cross-sectional abundance association, because the two analyses estimate different quantities. It does show that the mass-action score cannot carry a mechanism claim on its own and that a gene-regulatory or experimental perturbation is still required.

The docking layer changes the role of the formula analysis from target ranking to assay prioritization. Redocking recovered the 2OH4 reference pose, and luteolin, quercetin and baicalein repeatedly occupied the KDR ATP-site region with stable search scores. The pockets shared contacts with CYS917, PHE916, GLU915, GLU883, ASP1044 and PHE1045. These results make the three compounds reasonable first experimental probes. They do not show that the compounds bind KDR, inhibit or activate the receptor, reach glomerular endothelial cells or improve barrier function. Paeoniflorigenone and baicalin scored higher but were retained as structural comparators because scaffold complexity or glycosylation may complicate cellular exposure.

The hierarchy supplies the conceptual bridge between these heterogeneous results. It prevents a false contest in which KDR and SEMA6A are ranked as if they had been measured on the same scale. KDR occupies a translational formula–structural track because it has the necessary disease and actionability context, while SEMA6A occupies a genetic-lead track because its instrument behaviour is more stable. The compound panel follows the same logic. Its purpose is to test defined chemical contrasts while retaining higher-scoring but less tractable structures as comparators, not to claim an efficacy ranking from docking alone.

Formula databases are therefore deliberately demoted to an annotation layer. VEGFA, KDR and TGFB1 have repeated database accessibility, but these databases do not encode receptor agonism, antagonism, tissue exposure or clinical benefit [@tang2021; @shen2024]. The mapping supports hypothesis generation after the progression and immune analyses [@wu2021; @yang2024], not an efficacy narrative.

The main limitations are cross-sectional bulk phenotypes, sparse glomerular single-cell donors, absence of continuous eGFR or albuminuria in most cohorts, marker-constrained deconvolution with zero-bounded myeloid estimates, no score calibration, approximate MR pruning and limited external spatial data. The external expressions span different platforms; transport analyses were therefore robustness tests rather than clinical validation. GSE30529 validates the tubulointerstitial compartment but cannot replace glomerular replication. Three formula structures failed 3D embedding, docking covered a single KDR crystal conformation and no molecular dynamics, MM/PBSA or wet-lab experiment was performed. The next discriminating experiments are endothelial KDR CRISPRi/RNAi with orthogonal rescue, podocyte VEGFA knockdown in co-culture, and CETSA or SPR followed by dose-response testing of the three compounds. These experiments are specified in the accompanying protocol but have not been executed.

# 5. Conclusion

Across staged and independent cohorts, more advanced DN was associated with lower VEGFA–KDR abundance and reproducible immune-composition remodeling, particularly a B/plasma-cell signal. A cross-sectional composite score transported across independent cohorts, but its stable component was vascular rather than immune. Spatial and single-cell data supported preservation of the principal sender–receiver direction. A hierarchical decision rule separated KDR into a formula–structural hypothesis track and SEMA6A into a parallel genetic-lead track, rather than forcing a single global ranking. Structural docking then prioritized a chemically contrasted wet-test panel containing luteolin, quercetin and baicalein. No receptor modulation or clinical efficacy is established.

# 6. Declarations

## Data availability

All primary human datasets are public Gene Expression Omnibus (GEO) resources: GSE142025, GSE30528, GSE96804, GSE30529, GSE261545, GSE307817, GSE131882, GSE209781 and GSE195460 (accessed 10 December 2026). Sun et al. 2018 pQTL summary statistics were accessed through OpenGWAS, and TCMSP, HERB 2.0 and ETCM 2.0 records were obtained from their public query interfaces. The KDR structure (PDB: 2OH4) was obtained from the Protein Data Bank. Derived tables, priority-rule source data, figure source data, docking poses, checksums and analysis outputs generated in this study are available in the [project GitHub release](https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.4). Raw GEO, OpenGWAS and proprietary TCM database exports are not redistributed.

## Code availability

Analysis, MR robustness auditing, virtual-perturbation, priority-decision, docking and figure-generation code are available at the [project GitHub repository](https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression) and archived in [release v1.0.4](https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.4).

## Ethics approval and consent to participate

This study used de-identified public data and generated no new human participant data. Additional ethics approval and participant consent were therefore not required.

## Authors' contributions

Author names, affiliations and Contributor Roles Taxonomy (CRediT) contribution details are to be completed after the final author list is confirmed.

## Funding

Funding information is to be completed by the authors.

## Declaration of generative AI and AI-assisted technologies in the writing process

OpenAI Codex was used as a coding and editorial assistant for analysis orchestration, statistical and figure quality control, literature-consistency checks and language editing. It did not generate patient-level data or serve as an author. The authors verified the analyses, references, interpretation and all submitted text and take full responsibility for the publication.

## Consent for publication

Not applicable.

## Clinical trial number

Not applicable.

## Competing interests

The authors declare no competing interests.

{{< pagebreak >}}

# 7. Extended Data

## Extended Data Figure 1

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\ExtendedData_Figure1_formula_crossvalidation.png){width=15.8cm}

%% Image Caption **Extended Data Figure 1.** Cross-database formula-target consensus. a, Herb coverage in TCMSP, HERB and ETCM. b, Candidate-target support and database edge counts; rows are TCMSP, HERB and ETCM from top to bottom. c, Consensus tiers. d, Edges for targets present in at least two databases; bars are TCMSP, HERB and ETCM in that order. Presence indicates target annotation, not modulation direction or efficacy.

## Extended Data Figure 2

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\ExtendedData_Figure2_formula_target_mapping.png){width=15.8cm}

%% Image Caption **Extended Data Figure 2.** Exploratory formula target and pathway mapping. a, Ingredients retained at oral bioavailability (OB) ≥ 30% and drug-likeness (DL) ≥ 0.18 by herb. b, Direct TCMSP edges to VEGFA or KDR. c, Five VEGF receptor (VEGFR)-associated Kyoto Encyclopedia of Genes and Genomes (KEGG) pathways. d, Evidence ladder separating accessibility from disease association and unresolved pharmacology.

## Extended Data Table 1

%% Table Caption **Extended Data Table 1.** Three-database candidate-target consensus



| Gene | TCMSP | HERB | ETCM | Databases | SwissTarget |
|----------------|----------------|----------------|----------------|----------------|----------------|
| VEGFA | Yes | Yes | Yes | 3 | 5 |
| KDR | Yes | — | Yes | 2 | 44 |
| TGFB1 | Yes | Yes | — | 2 | 0 |
| FGF1 | — | — | Yes | 1 | 1 |
| FLT1 | — | — | Yes | 1 | 8 |
| NOS3 | — | Yes | — | 1 | 0 |
| EDN1 | — | — | — | 0 | 0 |
| EDNRA | — | — | — | 0 | 13 |
| FGFR3 | — | — | — | 0 | 2 |
| PLXNA2 | — | — | — | 0 | 0 |
| SEMA6A | — | — | — | 0 | 0 |



%% Table Note SwissTargetPrediction is a separate computational prediction layer and is not counted as database evidence.

## Extended Data Protocol 1

**Extended Data Protocol 1.** Planned wet-lab validation of the VEGFA–KDR axis. The protocol has not been executed.

Human glomerular microvascular endothelial cells and human podocytes will be sourced with traceable donor and ethics information. Endothelial identity will be confirmed with PECAM1, VE-cadherin, KDR and von Willebrand factor, and podocyte identity with NPHS1, NPHS2, WT1 and podocin. At least three biological donors will be analyzed, with technical replicates summarized within donor.

KDR dependence will be tested using two independent CRISPR interference (CRISPRi) single-guide RNAs (sgRNAs) and two independent small interfering RNAs (siRNAs) against non-targeting controls, followed by an sgRNA/siRNA-resistant KDR rescue construct. Podocyte VEGFA will be reduced by siRNA or neutralized with an antibody, and endothelial cells will be exposed to conditioned medium or cultured in Transwell or microfluidic co-culture.

Primary endothelial endpoints are phosphorylated KDR at Y1175 (pKDR-Y1175), phosphorylated AKT at S473, phosphorylated endothelial nitric oxide synthase at S1177, VE-cadherin localization, transendothelial electrical resistance (TEER) and 70 kDa dextran permeability. Podocyte endpoints are NPHS1, NPHS2, cleaved caspase-3, reactive oxygen species and cytoskeletal integrity. Inflammatory readouts include ICAM1, VCAM1, CCL2 and IL-6.

Luteolin, quercetin and baicalein will first be tested from 0.3 to 30 µM for cytotoxicity, with 0.1% dimethyl sulfoxide (DMSO) as vehicle. Only non-cytotoxic concentrations will enter dose-response experiments. Direct target evidence will require reproducible cellular thermal shift assay (CETSA), surface plasmon resonance (SPR) or isothermal titration calorimetry (ITC) results across independent donors, with a known KDR inhibitor as positive control and VEGFR-family counterscreens. NanoBRET target engagement will be used where available.

Continuous endpoints will use linear mixed-effects models with donor and batch random intercepts, prespecified contrasts and Benjamini–Hochberg correction. A compound will advance only when at least two donors show concordant direct target engagement and cellular pathway or barrier effects, and the result is recovered by orthogonal KDR perturbation. Structure-only scores will not justify animal or clinical claims.

%% References Title References
