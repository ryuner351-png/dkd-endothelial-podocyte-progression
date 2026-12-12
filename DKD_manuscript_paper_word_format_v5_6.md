---
bibliography: DKD_v5_6_references.bib
csl: nature-doi.csl
---

%% Title Cross-cohort progression-associated VEGFA attenuation, immune remodeling and evidence-ladder prioritization of a VEGFA–KDR axis in diabetic kidney disease

%% Author Author names and affiliations to be completed

%% Abstract Title Abstract

%% Abstract **Background:** Diabetic kidney disease (DKD) is a progressive microvascular complication. Network-pharmacology studies often rank formula targets without testing progression, cohort reproducibility or immune context.

%% Abstract **Methods:** We integrated four bulk kidney cohorts, two spatial resources and three single-cell or single-nucleus cohorts. Analyses covered deconvolution, a progression-associated score, exploratory plasma-protein Mendelian randomization (MR), communication perturbation, KDR docking and annotation of Buyang Huanwu Decoction (BHD; also known as Buyang Huanwu Tang), a seven-component Tongluo formula comprising six botanical herbs and one animal-derived material.

%% Abstract **Results:** *VEGFA*–*KDR* abundance declined along the discovery trajectory (GSE142025) and in independent glomerular cohorts. The tubulointerstitial cohort GSE30529 showed a directionally negative *VEGFA*–*KDR* and positive *EDN1*–*EDNRA* signal. B-cell/plasma-cell (B/plasma) signal increased across four cohorts (pooled Hedges g = 1.15, 95% confidence interval 0.77 to 1.52), whereas the myeloid increase was smaller (g = 0.56, 0.20 to 0.92). A progression-associated score reached external areas under the receiver-operating-characteristic curve of 0.94, 0.78 and 0.86. Under DerSimonian–Laird random-effects inverse-variance weighting, *KDR*–estimated glomerular filtration rate (eGFR) was not significant (P = 0.349, q = 0.585); fixed-effect significance reflected I² = 0.88 heterogeneity. *SEMA6A*–diabetic eGFR retained false discovery rate (FDR) significance only when the *ABO* trans variant was included (q = 0.049; cis-only q = 0.168) and did not form a robust genetic anchor. Communication perturbation remained unresolved with n = 3 versus 3 donors (P = 0.800; minimum attainable exact P = 0.10). *KDR* redocking reproduced the Protein Data Bank entry 2OH4 co-crystal ligand pose with a symmetry-corrected heavy-atom RMSD of 0.86 Å, but ATP-site occupancy cannot establish receptor activation. Docking prioritized luteolin, quercetin and baicalein for experimental testing. A hierarchy assigned *KDR* to a formula–structural track and *SEMA6A* to a fragile genetic-lead track.

%% Abstract **Conclusions:** DKD progression is associated with lower *VEGFA*–*KDR* abundance and reproducible immune remodeling. Genetic, perturbation and docking evidence prioritizes testable hypotheses and compounds; causality, receptor direction and efficacy require direct experiments.

%% Keywords **Keywords:** Diabetic Kidney Disease; Disease Progression; *VEGFA*–*KDR*; Immune Remodeling; Molecular Docking

# 1. Introduction

Diabetic kidney disease (DKD) remains a leading cause of kidney failure, but patients with similar glycemic exposure differ markedly in progression [@thomas2015; @reidy2014]. Clinical staging alone does not explain why some kidneys retain capillary and podocyte architecture while others develop albuminuria and glomerulosclerosis [@thomas2015; @mohandes2023]. Interstitial immune activation accompanies this progression [@mohandes2023].

The glomerular endothelial cell and podocyte unit is a useful progression model because it couples vascular signaling to filtration-barrier integrity. Podocyte-derived *VEGFA* supports endothelial survival through *KDR* (also known as VEGFR2) and *FLT1* [@jin2012; @schrijvers2004; @sison2010; @eremina2003]. Endothelial injury can feed back on podocyte adhesion and repair, linking microvascular damage to glomerulosclerosis [@sison2010; @reidy2014]. Endothelin signaling provides a second vascular axis [@ebefors2019; @qi2016]. Its effect frequently opposes *VEGFA* signaling [@schiffrin2024].

Immune remodeling is increasingly recognized as part of kidney disease progression rather than a late histological accompaniment [@conway2020; @ferreira2021]. Single-cell studies provide additional evidence for immune involvement [@wu2022]. Bulk samples lose cell-level resolution, and single-cell suspensions can underrepresent fragile glomerular cells. Single-cell-informed deconvolution offers a bridge, but its estimates require marker-score sensitivity analysis and independent cohorts [@newman2015; @cable2021].

Network-pharmacology studies of Tongluo formulas commonly stop at component–target prediction [@zhang2019; @tang2021]. Here, the indexed formula was Buyang Huanwu Decoction (BHD; also known as Buyang Huanwu Tang), a seven-component preparation containing six botanical herbs and one animal-derived material, Dilong. Such analyses can describe target accessibility but cannot establish whether a target program changes with disease progression, is immune-context dependent or causally affects kidney outcomes [@wu2021; @yang2024]. The present study therefore places formula mapping after disease-progression and immune analyses.

We asked three questions. First, which endothelial–podocyte programs track DKD progression and reproduce in independent cohorts? Second, is immune composition reproducibly altered, and does it add information beyond *VEGFA* signaling? Third, does exploratory human genetics or formula-target mapping support a bounded translational hypothesis without being mistaken for causal or efficacy evidence?

# 2. Methods

## Data sources and analysis units

Bulk discovery and staging used Gene Expression Omnibus (GEO) series GSE142025 (GPL20301; 36 samples: 9 controls, 6 early DKD and 21 advanced DKD) [@fan2019]. Independent glomerular validation used GSE30528 (GPL571; 13 controls and 9 DKD) [@woroniecka2011] and GSE96804 (GPL17586; 20 controls and 41 DKD) [@pan2018]. Microdissected tubulointerstitial GSE30529 (GPL571; 12 controls and 10 DKD) provided compartment-complementary validation [@woroniecka2011]. Spatial localization used GSE261545 (GPL24676) [@isnard2025] and the procurement-confounded GSE307817 boundary cohort (GPL24676) [@ferreiramelo2026]. Directional analysis used GSE131882 (three controls and three DKD donors) [@wilson2019], GSE209781 (three controls and three DKD donors) and GSE195460 (one control and two DKD libraries) [@wilson2022], all on GPL24676. The GSE209781 GEO record did not contain an unambiguous peer-reviewed source citation; we therefore cite the accession only and do not attribute the series to an unrelated article.

Plasma-protein MR used the Sun et al. 2018 OpenGWAS protein quantitative trait locus (pQTL) summaries [@sun2018]. Exposure dataset identifiers were `prot-a-3198` (*VEGFA*), `prot-a-1622` (*KDR*), `prot-a-1088` (*FGF1*), `prot-a-1103` (*FGFR3*) and `prot-a-2678` (*SEMA6A*). Chronic kidney disease (CKD) and estimated glomerular filtration rate (eGFR) outcome genome-wide association study (GWAS) summaries were obtained directly from CKDGen consortium files `ckd_wuttke2019`, `egfr_wuttke2019` and `egfr_diabetes_winkler2022`; we did not substitute OpenGWAS endpoint IDs for these files [@wuttke2019; @winkler2022]. The public trans-ancestry CKD meta-analysis included 625,219 individuals (64,164 cases; European subset 480,698 individuals and 41,395 cases). The public trans-ancestry eGFR file included 765,348 individuals (European discovery subset 567,460). Diabetic eGFR included 178,691 individuals with diabetes. The Sun et al. pQTL discovery population is predominantly European, whereas the outcome files are multi-ancestry; this ancestry mismatch is a limitation of the exploratory MR. TCMSP 2.3 (Traditional Chinese Medicine Systems Pharmacology Database and Analysis Platform) and HERB 2.0 supplied formula-target annotation [@ru2014; @gao2024]. ETCM 2.0 (Encyclopedia of Traditional Chinese Medicine) supplied an additional annotation layer [@zhang2023]. The archived ETCM formula query returned 1,366 ingredients, 555 targets in the formula-detail view and 6,430 ingredient-target edges; these are query-snapshot counts for BHD rather than a mirror of the complete ETCM database.

The indexed formula was Buyang Huanwu Decoction (BHD; also known as Buyang Huanwu Tang), a seven-component Tongluo preparation containing six botanical herbs and one animal-derived material: Huangqi (*Astragalus membranaceus* (Fisch.) Bunge; root), Danggui (*Angelica sinensis* (Oliv.) Diels; root), Chishao (*Paeonia lactiflora* Pall.; root), Chuanxiong (*Ligusticum chuanxiong* Hort.; rhizome), Taoren (*Prunus persica* (L.) Batsch; seed), Honghua (*Carthamus tinctorius* L.; flower) and Dilong (*Pheretima aspergillum* (E. Perrier); dried body). Ingredients were retained at oral bioavailability (OB) ≥ 30% and drug-likeness (DL) ≥ 0.18. Six botanical components had TCMSP records; Dilong had no TCMSP entry and was not imputed.

Biological samples, donors, glomeruli or libraries were treated as the analysis unit. Spots and cells were never treated as independent patients. GSE30529 measures tubulointerstitial tissue and was therefore used to test cross-compartment abundance concordance and immune signals, not as a glomerular replication cohort.

## Bulk progression statistics

For cross-cohort Hedges g and stage-correlation analyses, candidate pair scores were formed by averaging the two gene-level values after within-cohort standardization. Disease–control effects were summarized as Hedges g. Vascular GSE142025 effects used advanced DKD versus control (21 versus 9); immune fractions and the primary progression label used all non-control samples versus control (27 versus 9). The advanced-only label was retained for vascular staging because the discovery cohort explicitly separated early and advanced DKD, and an all-non-control sensitivity was run for the pooled vascular result. For microarray cohorts, platform annotation mapped probes to Human Genome Organisation Gene Nomenclature Committee (HGNC) symbols and multiple probes for one symbol were averaged. GSE142025 per-sample matrices were used on the archived log2 expression scale distributed by GEO; no additional global transformation was applied before gene-wise standardization. Genes absent from a platform were recorded as unavailable and were not imputed. The primary descriptive synthesis combined GSE142025 with the two independent glomerular cohorts; a sensitivity synthesis pooled only GSE30528 and GSE96804. GSE30529 was excluded from both syntheses because its anatomical compartment differs. Standard errors for Hedges g used the large-sample analytic variance for standardized mean differences, based on the two group sizes and the observed effect.

Stage associations used Pearson correlation with 5,000 label permutations and Benjamini–Hochberg (BH) correction across the prespecified pair family [@benjamini1995]. Partial correlations residualized pair score and ordinal stage by ordinary least squares on pair-specific podocyte and endothelial programs, after removing the pair ligand and receptor from the corresponding program. The podocyte markers were *NPHS1*, *NPHS2*, *PODXL* and *WT1*; the endothelial markers were *PECAM1*, *EMCN*, *FLT1* and *KDR*. Significance used the same permutation rule. Per-cohort immune comparisons used two-sided Mann–Whitney U tests with within-dataset BH correction before random-effects synthesis. Bias-corrected and accelerated (BCa) bootstrap intervals, reported as 95% confidence intervals (CIs), used 5,000 resamples [@diciccio1996]. Ordered logistic outputs are provided in Source Data only; several pairs showed quasi-separation (`|beta| > 5`) and did not support inferential testing.

Immune deconvolution intentionally included GSE30529 because the tubulointerstitium contains a substantial immune compartment and because the hypothesis concerned cross-compartment immune remodeling. A three-cohort glomerular-only synthesis was prespecified as a sensitivity analysis for every immune compartment.

## Single-cell-reference deconvolution and progression score

Marker-constrained non-negative least squares (NNLS) used GSE131882 marker-only Harmony/Leiden labels as the single reference for deconvolution, direction analysis and donor pseudobulk perturbation. Immune cells were split into myeloid, T-cell/natural killer (T/NK) and B-cell/plasma-cell (B/plasma) compartments by assigning each immune cell to its highest standardized marker score. Newman et al. introduced signature-matrix deconvolution, whereas Wang et al. provided the single-cell-reference weighted NNLS framework [@newman2015; @wang2019]. NNLS was fitted with `scipy.optimize.nnls` for each bulk sample using 38 shared marker genes: *ACTA2*, *AQP2*, *CD14*, *CD3E*, *COL1A1*, *COL3A1*, *CUBN*, *DCN*, *EGF*, *EGFL7*, *EMCN*, *FLT1*, *GNLY*, *GPX3*, *ITGA8*, *JCHAIN*, *KDR*, *KLRD1*, *KRT7*, *LRP2*, *LUM*, *LYZ*, *MS4A1*, *NKG7*, *NPHS1*, *NPHS2*, *PDGFRB*, *PECAM1*, *PLA2R1*, *PODXL*, *PTPRC*, *SCNN1G*, *SLC12A1*, *SLC12A3*, *SLC34A1*, *TAGLN*, *UMOD* and *WT1*. Bulk genes were standardized within cohort and scaled, reference profiles were scaled, and NNLS coefficients were normalized to sum to one. A marker-score model without NNLS was fitted as an orthogonal sensitivity analysis.

Five features were evaluated: *VEGFA*–*KDR*, *EDN1*–*EDNRA*, myeloid fraction, B/plasma fraction and T/NK fraction. The binary label in GSE142025 was any non-control stage (early or advanced) versus control. The primary model was L2-penalized logistic regression with `C = 0.5` and the `liblinear` solver. It received platform-distributed feature values and a `StandardScaler` fitted only within each training fold; external cohorts were transformed with the frozen training scaler. The input pair scores were therefore not pre-standardized within cohort for the primary model, whereas the descriptive cross-cohort effect summaries used within-cohort standardization before averaging. This primary model was not recalibrated within external cohorts. Vascular-only, immune-only and combined models were compared. Area under the receiver-operating-characteristic curve (AUC) confidence intervals used 2,000 bootstrap resamples; coefficient stability used 500 bootstrap fits. External cohorts were never used for model fitting. As prespecified unlabeled transport sensitivity analyses, within-cohort z standardization and rank-normal transformation were also evaluated. The display version centers and scales the model linear predictor within each cohort; this preserves within-cohort ranking and AUC while preventing platform scale from dominating the plot. No time-to-event outcome was available, so the result is described as a progression-associated cross-sectional score.

The marker-only GSE131882 reference contained unrounded relative immune fractions of 3.9% to 11.2% (displayed at one decimal as 4.0% to 11.2%). This relative range is higher than typical whole-kidney immune estimates because every cluster was hard-assigned to its highest marker score, so low-expression or mixed clusters can be labeled immune. It was used to estimate relative marker-constrained profiles rather than population prevalence. This choice can preserve disease contrast without providing absolute immune abundance; NNLS zero-boundary behavior and the marker-score sensitivity analysis were therefore reported explicitly.

## Spatial and single-nucleus/single-cell directional analysis

GSE261545 primary spatial support used within-pathology correlations between ligand and podocyte program and between receptor and endothelial program; it did not use GSE131882-derived NNLS weights. The podocyte program was the mean of *NPHS1*, *NPHS2*, *PODXL* and *WT1*, and the endothelial program was the mean of *PECAM1*, *EMCN*, *FLT1* and *KDR*. For each pair, the ligand and receptor were removed from the corresponding program before correlation to avoid target-program circularity. Podocyte→endothelial support was min[max(r_ligand,podocyte, 0), max(r_receptor,endothelial, 0)], and the reverse score was defined analogously. The spatial direction preference was P→E support minus E→P support. A separate distance-aware NNLS sensitivity used the GSE131882 marker-only reference and 32 shared signature genes: *ACTA2*, *AQP2*, *COL1A1*, *COL3A1*, *CUBN*, *DCN*, *EGF*, *EGFL7*, *EMCN*, *FLT1*, *GPX3*, *ITGA8*, *KDR*, *KRT7*, *LRP2*, *LUM*, *LYZ*, *MS4A1*, *NPHS1*, *NPHS2*, *PDGFRB*, *PECAM1*, *PLA2R1*, *PODXL*, *PTPRC*, *SCNN1G*, *SLC12A1*, *SLC12A3*, *SLC34A1*, *TAGLN*, *UMOD* and *WT1*. The six bulk markers absent from this spatial signature were *CD14*, *CD3E*, *GNLY*, *JCHAIN*, *KLRD1* and *NKG7*. This NNLS analysis used a Gaussian kernel with width equal to twice the median nearest-neighbor distance and the bounded index (P→E − E→P)/(P→E + E→P). It is a sensitivity analysis, and its scale is not interchangeable with the primary marker-program support difference. Spatial significance used 1,000 within-pathology permutations, and 2,000 within-class glomerulus bootstraps were used for confidence intervals. For Fig. 4c, the 25% relative-change threshold for leave-one-glomerulus-out stability was prespecified before the calculation; values above this boundary were classified as unstable rather than used as inferential tests. GSE307817 used the same pair-specific leave-target-out program rule. Its analysis unit was the slice, and glomerular-like spots were defined within each slice at or above the 98.8th percentile of the podocyte-marker score (top 1.2%). For each metric, the two-sided exact P value enumerated every unique 4-of-12 DKD/reference label assignment (C(12,4) = 495). When one slice lacked a metric, all 4-of-11 assignments were enumerated (C(11,4) = 330). The P value was twice the smaller tail divided by the total number of assignments, capped at 1. BH correction used the 27 prespecified metrics (five pairs × five metrics plus two programs). GSE307817 was retained as a boundary analysis because disease status is confounded with biopsy versus nephrectomy procurement.

Single-cell and single-nucleus libraries were filtered to cells with at least 500 total counts, at least 200 detected genes and mitochondrial fractions no greater than 20%. Counts were normalized to 10,000 per cell and log1p-transformed. Integration used Harmony on 30 TruncatedSVD components [@korsunsky2019]. Leiden clustering used resolutions 0.8, 1.0 and 1.2 on a 15-nearest-neighbor graph [@traag2019]; resolution 1.0 was the prespecified primary partition (26 clusters), with 0.8 and 1.2 retained for stability analysis. Cluster labels were assigned from marker-gene z scores. The primary GSE131882 analysis used marker-only Harmony–Leiden labels; podocyte rescue was a prespecified sensitivity analysis. For a ligand L and receptor R, the donor direction index was (L_pod × R_endo − L_endo × R_pod)/(L_pod × R_endo + L_endo × R_pod + 10⁻⁹). It is undefined when either compartment is absent and was never assigned a numerical value in that case. Donor-level differences used BCa intervals. A two-cohort DerSimonian–Laird summary was reported only as a numerical sensitivity because the GSE209781 donor distribution was degenerate.

## OmniPath and candidate screening

OmniPath `ligrecextra` supplied 6,555 human directed ligand–receptor pairs [@turei2021]. CellChatDB and NicheNet database objects were used only to cross-check the candidate ligand–receptor universe; no CellChat or NicheNet inference was run on donor samples [@jin2021; @browaeys2019]. Full-library screens were used for prioritization, but database communication semantics did not override the empirical bulk, spatial or single-nucleus/single-cell evidence. The final panel retained *VEGFA*–*KDR*, *VEGFA*–*FLT1*, *FGF1*–*FGFR3*, *EDN1*–*EDNRA* and *SEMA6A*–*PLXNA2* for comparison.

## Exploratory plasma-protein Mendelian randomization

pQTL instruments were selected at P < 5 × 10⁻⁸ and pruned by approximate 1 Mb physical distance. Palindromic A/T and C/G variants were removed. A Wald ratio was used for one instrument. For two or more instruments, the primary method was DerSimonian–Laird additive random-effects inverse-variance weighting (IVW), with τ² estimated from Cochran's Q [@burgess2013; @dersimonian1986]. Fixed-effect IVW and multiplicative random-effects IVW were retained as sensitivity analyses. Weighted median and MR-Egger were not used to define significance because instrument counts were too small for reliable pleiotropy-robust inference. Analyses covered CKD, eGFR and diabetic eGFR; CKD effects are on the natural-log odds scale and eGFR effects on the natural-log eGFR scale because those are the CKDGen distributed phenotype scales. Instrument counts were 1–3, and the exposure source was the Sun et al. 2018 OpenGWAS `prot-a` pQTL subset rather than the UK Biobank Pharma Proteomics Project (UKB-PPP) 2023 [@sun2018]. BH q values were recomputed across all 15 exposure-outcome estimates. Results were exploratory and used for hypothesis prioritization.

Each instrument was additionally annotated as cis or trans using a ±1 Mb window around the GRCh37 gene coordinates. We reported instrument-level Wald ratios and inverse-variance weights. We repeated IVW after omission of each instrument and assessed whether all Wald ratios shared the same sign. Directionally consistent exploratory estimates required at least two instruments and at least one cis instrument. They also required concordant Wald ratios, stable leave-one-out direction, I² < 0.5 and BH q < 0.05. Trans-pQTL instruments were treated as potentially affected by linkage or horizontal pleiotropy. The *ABO*-locus trans variants rs635634 and rs8176743 were not treated as target-specific. These descriptive criteria do not replace colocalization or conditional analysis.

## Communication-level virtual perturbation

GSE131882 pseudobulk expression was calculated within each marker-only annotated cell type for all six donors. Genes were normalized to 10,000 counts per cell, log1p-transformed and averaged before donor-level analysis. For a directed ligand–receptor pair, the communication score was `expm1(ligand) × expm1(receptor)`. Source Data include the mathematical zero-input result for setting either component to zero; this identity is not used as biological evidence. A communication-restoration proxy reset ligand and receptor expression in disease donors to the control mean. Group differences used 10,000 donor bootstrap resamples and a two-sided exact donor-label permutation test. Endothelial identity coupling used the leave-target-out receiver modules generated for each pair. For *VEGFA*–*KDR*, the prespecified module was *PECAM1*, *EMCN*, *FLT1* and *EGFL7*, with both ligand *VEGFA* and receptor *KDR* removed. The module score was the donor-level arithmetic mean of the four log-normalized, gene-wise standardized values. Pearson and Spearman correlations each used 10,000 permutations. With three controls and three disease donors, the minimum attainable two-sided exact donor-label P value is 2/20 = 0.10. The observed communication P = 0.800 therefore indicates non-resolution, not evidence of no effect. This mass-action perturbation changes modeled communication input; it is not a gene-regulatory-network knockout, an overexpression experiment or a measured signaling response.

## KDR structural docking and formula prioritization

The KDR (vascular endothelial growth factor receptor 2 [VEGFR2]) kinase-domain structure Protein Data Bank (PDB) entry 2OH4 (chain A) and its GIG co-crystal ligand were used [@hasegawa2007]. GIG is a type II KDR inhibitor. 2OH4 captures an Asp-Phe-Gly (DFG)-out, inhibitor-bound conformation and is not an active *VEGFA*-bound receptor state. Waters, sulfate and phosphate groups were removed; phosphotyrosine was converted to tyrosine. Receptor and ligand AutoDock PDBQT coordinate files were prepared with Meeko 0.8.0, and docking used AutoDock Vina 1.2.7 [@trott2010; @eberhardt2021]. Meeko retained the formal charges encoded in the TCMSP/RDKit structures and used Gasteiger partial charges; no pH-dependent protonation-state enumeration was performed. The search box was a 24 Å cube centered on the GIG coordinates. Co-crystal redocking used exhaustiveness 32 and nine modes; element- and connectivity-preserving graph isomorphism was used to obtain the minimum symmetry-corrected heavy-atom root-mean-square deviation (RMSD) without receptor alignment. A threshold below 2 Å was prespecified as protocol recovery.

A total of 91 unique TCMSP-derived formula structures were standardized with RDKit 2026.09.3. Missing explicit stereochemistry was not inferred. Three-dimensional conformers were generated with ETKDGv3 and Merck molecular force field (MMFF) optimization; MOL001351, MOL007014 and MOL007012 failed embedding and were retained as missing rather than replaced. A quick screen used exhaustiveness 8. The six focused candidates were the six highest-ranked chemically interpretable formula structures with source mapping and successful conformer generation. They were docked with the GIG control at exhaustiveness 32 using three independent Vina seeds (20261210, 20261211 and 20261212). Full InChIKey comparison found no duplicate constitutional or stereochemical structures among the 91 inputs. Campesterol (MOL000493) and campest-5-en-3β-ol (MOL005043) remained distinct because their archived structures encode different stereochemical InChIKeys (SGNBVLSWZMBQTH-XQBXDOQXSA-N and SGNBVLSWZMBQTH-PODYLUTMSA-N, respectively); missing stereochemistry was not imputed to merge them. Residues were counted as contacts at a minimum heavy-atom distance ≤4.0 Å. Polar contacts were defined only as ligand–protein N/O pairs within 3.5 Å and are not equivalent to geometrically assigned hydrogen bonds. PDB 2OH4 numbering maps to UniProt P35968 by a strict +2 offset: PDB CYS917/GLU883/ASP1044 correspond to UniProt Cys919/Glu885/Asp1046. No molecular dynamics or molecular mechanics/Poisson–Boltzmann surface area (MM/PBSA) calculation was performed. ATP-site occupancy cannot by itself distinguish kinase inhibition or activation.

Analyses used Python 3.12.10, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, statsmodels 0.15.0 and scikit-learn 1.9.1. Single-cell decomposition used scikit-learn `TruncatedSVD`; integration and clustering used harmonypy 0.0.10, leidenalg 0.12.0 and python-igraph 1.0.0 [@korsunsky2019; @traag2019]. Scanpy was not used in the final pipeline. Docking used RDKit 2026.09.3 (https://www.rdkit.org), Meeko 0.8.0 (https://github.com/forlilab/Meeko) and AutoDock Vina 1.2.7 [@trott2010; @eberhardt2021]. Random seeds were fixed at 20261207 for initial screens, 20261208 for the spatial and upgraded single-cell runs, and 20261210 for the final model and perturbation reruns; exact seeds are recorded in the repository scripts.

## Priority decision rule

We used a hierarchical decision rule to assign each target, axis or compound to an evidence track and a maximum claim. The rule was formalized after the computational analyses and before wet-lab selection. It is a reporting framework rather than a weighted score. It does not replace the component analyses.

The first gate was disease relevance. A target entered the disease-axis track when its cross-cohort direction was reproducible or explicitly retained as an unresolved boundary. The second gate was cell context. Single-nucleus/single-cell direction, donor count and external replication determined whether an endothelial–podocyte interpretation was permitted. The third gate was genetic stability. Genetic prioritization required at least two instruments, at least one cis instrument, concordant Wald ratios, stable leave-one-out direction, I² < 0.5, BH q < 0.05 and independence from an ABO-locus trans instrument. A target failing these criteria remained an exploratory lead rather than a robust genetic anchor.

The fourth gate was structural and translational actionability. A target required formula-database mapping before entering the formula–structural track. A compound required successful co-crystal redocking, stable three-seed docking and recurrent KDR pocket contacts. It also required a prespecified cell-assay tractability check before wet-test assignment. The tractability check recorded molecular weight, topological polar surface area (TPSA), hydrogen-bond donors and rotatable bonds. These descriptors did not replace measured permeability or exposure.

The fifth gate concerned comparator design. When several compounds had similar docking support, we selected a minimal chemical-contrast panel rather than declaring a unique numerical winner. Luteolin, quercetin and baicalein were assigned to the primary assay panel to contrast B-ring hydroxylation and 3-hydroxyl status. Kaempferol was retained as a close quercetin analog, while paeoniflorigenone and baicalin were retained as scaffold and glycosylation comparators. No post hoc weights were applied across gates. Consequently, *KDR* and *SEMA6A* entered different tracks, and docking scores informed wet-test order together with tractability and comparator design.

## Formula mapping, multiple testing and reproducibility

TCMSP targets were harmonized to HGNC symbols [@seal2023]. HERB required candidate-target false discovery rate (FDR) < 0.01, and ETCM required an ingredient-target record with activity and reference annotation [@gao2024; @zhang2023]. The 11-gene formula-annotation panel comprised the nine unique ligand–receptor panel genes plus *TGFB1* and *NOS3* as fibrosis and endothelial-nitric-oxide context targets; these two context genes were not part of the communication or direction panels. Genes present in at least two databases were labeled cross-database consensus targets. SwissTargetPrediction was accessed at https://www.swisstargetprediction.ch/predict.php with human organism settings; all 100 returned predictions per molecule were retained without an additional probability cutoff and did not contribute to database-consensus counts. This produced 44 *KDR*, 13 *EDNRA*, 8 *FLT1* and 5 *VEGFA* candidate-axis rows; full counts are in Extended Data Table 1.

BH correction was applied within prespecified bulk, external, spatial, immune and model families [@benjamini1995]. Scripts, source data, manifests and checksums were retained. DGIdb, DisGeNET, STRING, MSigDB, UKB-PPP 2023, single-cell RNA sequencing (scRNA-seq) expression quantitative trait locus (eQTL) data and single-cell MR were not available locally and were not imputed. Pathway annotation used the Kyoto Encyclopedia of Genes and Genomes (KEGG) [@kanehisa2023].

## Role of computational inference

Abundance, colocalization, direction, genetic liability and structure-based occupancy are distinct quantities. Spatial compatibility and ligand–receptor scores nominate possible communication [@dimitrov2022]. MR estimates genetically proxied protein liability. Docking scores estimate search-engine fit. The accompanying wet-lab protocol (Extended Data Protocol 1) defines the experiments needed to test target engagement and cellular response.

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
| GSE209781 | Single-cell | 6 donors (3 versus 3) | Directional replication |
| GSE195460 | Single-nucleus | 3 libraries | Directional sensitivity |
| Sun et al. pQTL | Plasma protein genetics | 5 proteins; 1–3 instruments | Exploratory MR |
| CKDGen outcomes | Kidney outcome GWAS | 625,219 CKD; 765,348 eGFR; 178,691 diabetic eGFR | MR outcome association |
| TCMSP/HERB/ETCM | Formula knowledge bases | BHD: 7 herbs, 6 with TCMSP records; 1,366 ETCM ingredients | Exploratory annotation |

%% Table Note DKD, diabetic kidney disease; FFPE, formalin-fixed paraffin-embedded; MR, Mendelian randomization; pQTL, protein quantitative trait locus. CKDGen outcome files were used for CKD, eGFR and diabetic eGFR.

# 3. Results

## An evidence architecture centered on progression and immune state

The analysis design separates disease progression, immune composition, spatial localization, directional architecture and exploratory translation (Fig. 1a,b). Four bulk cohorts provide progression and external validation, including tubulointerstitial GSE30529. The single-nucleus reference and single-cell/single-nucleus cohorts define the directional unit, spatial data test glomerular compatibility, and MR and formula databases are placed downstream of the disease analyses (Table 1).



![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure1_evidence_design.png){width=15.8cm}

%% Image Caption **Figure 1.** Evidence architecture for progression, immune remodeling and the endothelial–podocyte interface. a, Resources by modality and analysis unit. Bubble size is proportional to the square root of samples, donors, libraries, slices, glomeruli, proteins or datasets. b, Capability matrix. “yes” and “partial” indicate whether a resource can directly support each inference; “—” denotes unavailable. pQTL MR is marked partial for disease/progression because it tests kidney outcomes rather than stage progression. CKDGen outcome summaries are marked partial for MR support because outcome GWAS alone do not supply exposure instruments.

## *VEGFA*-axis abundance tracks progression and validates across compartments

In GSE142025, *VEGFA*–*KDR* decreased from control through early to advanced DKD. *EDN1*–*EDNRA* was slightly below control in early DKD and then rose in advanced DKD (Fig. 2a). After pair-specific leave-target-out adjustment for podocyte and endothelial program scores, the *VEGFA*–*KDR* stage correlation was −0.703 (FDR = 0.002); *EDN1*–*EDNRA* was +0.495 (FDR = 0.010). *SEMA6A*–*PLXNA2* remained near the control level.

Both independent glomerular cohorts reproduced the principal signs (Fig. 2b,c). In GSE30528, Hedges g was −2.28 (95% CI −3.83 to −1.48) for *VEGFA*–*KDR*, −2.51 (−4.39 to −1.63) for *VEGFA*–*FLT1*, −1.43 (−3.04 to −0.61) for *FGF1*–*FGFR3* and +1.49 (+0.69 to +2.96) for *EDN1*–*EDNRA*. GSE96804 showed the same ordering, with −1.18 (−1.65 to −0.86), −1.03 (−1.48 to −0.74), −0.79 (−1.29 to −0.35) and +1.08 (+0.74 to +1.47), respectively. *SEMA6A*–*PLXNA2* did not replicate consistently.

The independent tubulointerstitial cohort GSE30529 showed directionally concordant signals for the first four pairs (Fig. 2d): −0.55 (−1.45 to +0.27) for *VEGFA*–*KDR*, −1.72 (−3.93 to −0.77) for *VEGFA*–*FLT1*, −1.11 (−2.49 to −0.35) for *FGF1*–*FGFR3* and +1.05 (+0.34 to +1.91) for *EDN1*–*EDNRA*. *SEMA6A*–*PLXNA2* instead showed a strong tubulointerstitial-specific decrease (−2.38, −3.93 to −1.61), contrasting with its near-null glomerular estimates. The *VEGFA*–*KDR* confidence interval crossed zero, so this cohort supports compartment-level concordance rather than a precise glomerular effect estimate. In GSE142025 alone, advanced DKD versus control gave Hedges g = −2.72 (−3.47 to −2.08) for *VEGFA*–*KDR* and +1.27 (0.52 to 2.08) for *EDN1*–*EDNRA*. Across the discovery cohort and the two independent glomerular cohorts, pooled *VEGFA*–*KDR* was −1.98 (−3.00 to −0.96; I² = 0.75). Pooled *EDN1*–*EDNRA* was +1.21 (0.79 to 1.63; I² = 0) (Table 2). A sensitivity analysis restricted to the two independent glomerular cohorts, using the same analytic Hedges g variance, gave *VEGFA*–*KDR* −1.63 (−2.69 to −0.57; I² = 0.68) and *EDN1*–*EDNRA* +1.19 (0.70 to 1.68; I² = 0). A second sensitivity using all non-control GSE142025 samples (27 versus 9) in the three-cohort synthesis attenuated but preserved the directions: *VEGFA*–*KDR* −1.77 (−2.52 to −1.01; I² = 0.60) and *EDN1*–*EDNRA* +1.02 (0.58 to 1.45; I² = 0.08).



![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure2_progression_validation.png){width=15.8cm}

%% Image Caption **Figure 2.** Progression-associated vascular attenuation across independent cohorts. a, GSE142025 trajectory centered to the control mean; three representative axes are displayed and all five are reported in Source Data. b,c, Hedges g with bootstrap 95% confidence intervals in independent glomerular cohorts. d, All five prespecified axes in the independent tubulointerstitial GSE30529 cohort. Positive values indicate higher scores in disease. GSE30529 is compartment-complementary and is excluded from both the primary three-cohort synthesis and the two-cohort pure glomerular sensitivity synthesis.

## Immune remodeling is reproducible, while the composite score remains vascular

Marker-constrained deconvolution separated B/plasma, myeloid and T/NK compartments (Fig. 3b; Table 2). Across four cohorts, the B/plasma fraction increased with pooled Hedges g = 1.15 (0.77 to 1.52; I² = 0). The marker-score sensitivity estimate was 0.97 (0.60 to 1.34). Myeloid signal also increased in univariable analysis (fraction g = 0.56, 0.20 to 0.92). The marker-score estimate was heterogeneous (g = 1.20, 0.22 to 2.19; I² = 0.83). The NNLS myeloid fraction was zero-bounded in several control cohorts. Myeloid evidence was therefore weaker than the B/plasma result. In the multivariable log-odds model its coefficient was usually negative because NNLS fractions are compositional and constrained to sum to one. This collinearity means that the univariable increase should not be interpreted as an independent protective multivariable effect. T/NK changes were not consistent (g = 0.12, −0.31 to 0.56).

A five-feature progression-associated score achieved leave-one-out (LOO) AUC 0.96 (0.90 to 1.00) in GSE142025. External AUC was 0.94 (0.80 to 1.00) in GSE30528, 0.78 (0.57 to 0.96) in GSE30529 and 0.86 (0.75 to 0.95) in GSE96804 (Fig. 3a). The linear predictor correlated with GSE142025 stage (Spearman ρ = 0.81, P < 0.001). Vascular-only AUC was 0.94, 0.61 and 0.86. Immune-only AUC was 0.83, 0.91 and 0.75 in GSE30528, GSE30529 and GSE96804. In the tubulointerstitial cohort, immune-only discrimination (0.91) exceeded the vascular (0.61) and combined (0.78) models, whereas the two glomerular cohorts retained stronger combined-model performance (Fig. 3a). Within-cohort standardized linear predictors are displayed in Fig. 3c so that platform scale does not obscure the disease groups.

Bootstrap coefficients exposed the model's center of gravity (Fig. 3d). *VEGFA*–*KDR* remained negative in 100% of fits (median −1.36, 95% CI −1.69 to −0.89). *EDN1*–*EDNRA* and the immune coefficients crossed zero. The compositional constraint also contributed to predominantly negative multivariable coefficients for both myeloid and T/NK fractions. The score therefore summarizes progression-associated vascular and immune information, but it is not an immune-specific biomarker and not a validated time-to-event prognostic model. Unlabeled within-cohort z standardization gave external AUCs of 0.92, 0.77 and 0.85; rank normalization gave 0.92, 0.75 and 0.86. The transport signal therefore persisted without using external labels, although calibration was not assessed.



![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure3_immune_progression_risk.png){width=15.8cm}

%% Image Caption **Figure 3.** Immune remodeling and progression-associated model. a, External AUC for vascular, immune and combined models; error bars are 95% bootstrap confidence intervals. External sample sizes were 22 (GSE30528), 22 (GSE30529) and 61 (GSE96804); GSE142025 contained 36 samples. b, Cross-cohort Hedges g from deconvolution fractions and marker-score sensitivity analyses. c, Model linear predictor centered and scaled within each cohort for display, preserving within-cohort rank and AUC while preventing platform scale from obscuring group separation; blue and red points denote control and disease, respectively, labels show AUC (the training column is explicitly labeled LOO AUC), and horizontal lines are medians. d, Bootstrap coefficients; percentages show the fraction of fits whose sign agreed with the reported bootstrap point estimate, not a separate inferential P value. AUC, area under the receiver-operating-characteristic curve; DKD, diabetic kidney disease.

{{< pagebreak >}}

%% Table Caption **Table 2.** Cross-cohort progression and immune evidence

| Readout | Effect or performance | Heterogeneity or caveat | Interpretation |
|----------------|----------------|----------------|----------------|
| *VEGFA*–*KDR* abundance | Pooled g = −1.98 (−3.00 to −0.96); two glomerular cohorts only −1.63 (−2.69 to −0.57) | I² = 0.75 primary; I² = 0.68 in two-cohort sensitivity | Consistent direction, heterogeneous magnitude |
| *EDN1*–*EDNRA* abundance | Pooled g = +1.21 (0.79 to 1.63); two glomerular cohorts only +1.19 (0.70 to 1.68) | I² = 0 in both analyses | Opposing progression signal |
| GSE30529 *VEGFA*–*KDR* | g = −0.55 (−1.45 to 0.27) | Tubulointerstitial; CI crosses zero | Compartment-level concordance only |
| B/plasma fraction | Pooled g = 1.15 (0.77 to 1.52) | Four cohorts; I² = 0 | Most reproducible immune signal |
| Myeloid fraction | Pooled g = 0.56 (0.20 to 0.92) | Marker-score estimate heterogeneous | Supportive but less stable |
| T/NK fraction | Pooled g = 0.12 (−0.31 to 0.56) | I² = 0.30 | Not cross-cohort consistent |
| Combined score | AUC 0.94/0.78/0.86 | Cross-sectional; LOO AUC 0.96 | Transports externally but is not prognostic |
| Transport sensitivity | Cohort-normalized AUC 0.92/0.77/0.85 | Rank-normal AUC 0.92/0.75/0.86 | Signal persists without external labels |
| Dominant coefficient | *VEGFA*–*KDR* median −1.36 | 100% bootstrap sign stability | Composite model is vascular-centered |

%% Table Note Values are Hedges g with 95% confidence intervals unless stated. All Hedges g syntheses used large-sample analytic standard errors. Vascular GSE142025 effects use advanced DKD versus control; an all-non-control sensitivity gave pooled *VEGFA*–*KDR* −1.77 (−2.52 to −1.01; I² = 0.60) and *EDN1*–*EDNRA* +1.02 (0.58 to 1.45; I² = 0.08). Immune summaries deliberately included GSE30529 because the tubulointerstitium is a major immune compartment; excluding GSE30529 gave B/plasma g = 1.07 (0.65 to 1.48), myeloid g = 0.55 (0.11 to 0.99) and T/NK g = 0.21 (−0.38 to 0.79). Vascular pair pooling excluded GSE30529 because its anatomical compartment differs. AUC, area under the receiver-operating-characteristic curve; CI, confidence interval; LOO, leave-one-out.

{{< pagebreak >}}

## Spatial evidence supports *VEGFA*–*KDR* interface compatibility

GSE261545 was aggregated from 345 glomerular spots to 82 glomeruli before statistical testing. *VEGFA*–*KDR* had a higher pair score in diabetic kidney disease glomeruli (DKDG) than in segmental glomerulosclerosis (SGS) or global glomerulosclerosis (GGS). Scores were 1.44, 0.92 and 0.54, respectively (Fig. 4a; FDR < 0.001). Its leave-target-out endothelial–podocyte support-component preference was +0.217 (95% bootstrap CI +0.049 to +0.437). A total of 99.4% of within-class resamples retained a positive preference. *VEGFA*–*FLT1* also showed a positive point estimate (+0.194, CI −0.051 to +0.445; Fig. 4b). *FGF1*–*FGFR3* was weaker and its interval crossed zero (+0.152, CI −0.054 to +0.319). *EDN1*–*EDNRA* and *SEMA6A*–*PLXNA2* did not show spatial directional preference.

The *VEGFA*–*KDR* spatial association was robust to removing any one glomerulus. Its Kruskal–Wallis statistic ranged from 54.47 to 58.84 on the 82-glomerulus scale, a relative range of 7.8% of the full-sample statistic (Fig. 4c). The pathology-class effect remained after adjustment for the number of spots per glomerulus, explaining 74.1% of the *VEGFA*–*KDR* score variation in the exploratory linear model. By contrast, *EDN1*–*EDNRA* and *SEMA6A*–*PLXNA2* changed by more than 100% under leave-one-glomerulus-out analysis.

We next examined the 12-slice GSE307817 formalin-fixed paraffin-embedded (FFPE) resource. A total of 22,052 spots were normalized using the full transcriptome library size per spot. We selected the highest 1.2% podocyte-marker-scored spots within each slice; slice-level rounding and tied scores yielded 278 glomerular-like spots overall, corresponding to 278/22,052 = 1.26% of all spots. *VEGFA*–*KDR* pair abundance did not differ between DKD and reference samples (−0.018, 95% CI −0.295 to +0.245). *VEGFA*–*KDR* direction preference was higher in DKD (+0.447, CI +0.308 to +0.571; exact two-sided P = 0.00404; FDR = 0.027; Fig. 4d), but the interval estimate and exact test cannot be separated from procurement. The endothelial program was higher in DKD (+0.529, CI +0.347 to +0.741; exact P = 0.00404; FDR = 0.027), consistent with an altered endothelial state. All four DKD samples were biopsies, whereas all eight reference samples were nephrectomies. Disease status and tissue procurement were completely confounded.

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure4_spatial_validation_v4.png){width=15.8cm}

%% Image Caption **Figure 4.** Spatial compatibility and directional stability of *VEGFA*–*KDR*. a, GSE261545 pair score by DKDG, SGS and GGS; colors scale each row separately, printed numbers are untransformed, and NS marks FDR ≥ 0.05. Three representative axes are displayed, and all five prespecified pairs are provided in Source Data. b, Podocyte-to-endothelial minus endothelial-to-podocyte support with 2,000-resample 95% confidence intervals; blue and red denote negative and positive point estimates, respectively; n = 82 glomeruli. P, podocyte; E, endothelial. c, Leave-one-glomerulus-out relative change in the Kruskal–Wallis statistic for the same three representative axes; the dashed line is the prespecified 25% stability boundary, and all five pairs are provided in Source Data. d, GSE307817 slice-level direction preference, where disease status is confounded with tissue source; n = 8 reference and 4 DKD slices. Exact two-sided tests enumerate all 495 label assignments (330 for metrics missing in one slice). Horizontal lines are medians.

{{< pagebreak >}}

## Directional architecture is preserved rather than reversed

The GSE131882 primary cohort yielded 27,651 cells after quality control (15,491 control and 12,160 DKD). Under marker-only Harmony–Leiden labels, the three DKD donors contributed 282, 194 and 151 podocytes, respectively. Cell-type composition varied between donors but retained identifiable podocyte, endothelial, mesangial, fibroblast, tubular and immune populations (Fig. 5a). Immune labels occupied an unrounded 3.9% to 11.2% of cells, and fibroblast labels ranged from 0% to 16.0%; displayed percentages were rounded by largest remainder to sum to 100.0.

Using the prespecified Harmony–Leiden marker-only labels, donor-level *VEGFA*–*KDR* direction indices were 0.998821, 1.000000 and 0.984384 in controls and 0.994867, 0.995591 and 1.000000 in DKD (Fig. 5b). The DKD−control difference was +0.0024 (95% bootstrap CI −0.0041 to +0.0127), calculated from unrounded donor values, and the podocyte-rescue sensitivity difference was +0.00005 (−0.0095 to +0.0152). The marker-only *VEGFA*–*FLT1* difference was −0.0063 (CI −0.0215 to +0.0055; Fig. 5c). *FGF1*–*FGFR3*, *EDN1*–*EDNRA* and *SEMA6A*–*PLXNA2* had intervals crossing zero. The primary single-nucleus cohort did not support a disease-induced reversal of the *VEGFA* podocyte-to-endothelial direction.

The second 3-versus-3 cohort, GSE209781, retained 37,140 cells. Podocytes were sparse in the whole-kidney suspension. Cells expressing at least two of *NPHS1*, *NPHS2*, *WT1* and *PLA2R1* were rescued from their nearest cluster. Across the six donors, 76 podocytes were available. One control donor (NM03) contained none, so its direction index was undefined and excluded. The two evaluable controls had indices 0.990 and 0.550, whereas the three DKD donors had indices 1.000, 1.000 and 1.000; the descriptive mean difference was 0.230. Because a bootstrap over these five discrete values has very limited support, we do not present its interval as inferential evidence. In GSE195460, *VEGFA*–*KDR* direction was 0.983 in the single control and 0.988–0.998 in the two DKD libraries (Fig. 5d).

Taken together with the bulk results, the single-nucleus and single-cell data favor a model of reduced ligand–receptor abundance with preservation of the podocyte-oriented direction. The evidence does not support a transition from podocyte→endothelial to endothelial→podocyte signaling.

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure5_singlecell_direction_v4.png){width=15.8cm}

%% Image Caption **Figure 5.** Single-nucleus and single-cell directional conservation in DKD. a, GSE131882 single-nucleus cell-type proportions from Harmony–Leiden marker-only labels; nine compartments, including Fibroblast, are shown and displayed percentages are rounded by largest remainder to sum to 100. b, Donor-level *VEGFA*–*KDR* (circles) and *VEGFA*–*FLT1* (squares) direction indices; blue denotes control and red denotes DKD (n = 3 per group). c, Donor-bootstrap group differences. d, Second-cohort direction indices in single-cell GSE209781 (2 evaluable control and 3 DKD donors; NM03 undefined because it had no podocytes) and single-nucleus GSE195460 (1 control and 2 DKD libraries), with horizontal lines showing group medians. The direction index measures sender-to-receiver compatibility, not physical signal transfer.

{{< pagebreak >}}

## Genetic and formula evidence remain exploratory

MR was feasible for *VEGFA*, *KDR*, *SEMA6A*, *FGF1* and *FGFR3*, but each outcome had only 1–3 matched instruments (Fig. 6a–c). *VEGFA* showed a near-null Wald-ratio estimate for CKD (β = −0.001, 95% CI −0.039 to 0.037) and eGFR (β = 0.0007, 95% CI −0.0007 to 0.0021). *SEMA6A* had an exploratory positive CKD estimate (β = 0.050, 0.008 to 0.093) and a negative diabetic-eGFR estimate (β = −0.0076, −0.0127 to −0.0025). After recomputing BH q across all 15 random-effects estimates, *SEMA6A*–diabetic eGFR retained q < 0.05 only when the *ABO* trans instrument was included (q = 0.049; cis-only q = 0.168). *FGF1*–diabetic eGFR was nominal but did not survive correction (P = 0.008, q = 0.057), and *SEMA6A*–CKD gave q = 0.103. *FGFR3* had two matched instruments for CKD (P = 0.351, q = 0.585) and one each for eGFR and diabetic eGFR (P = 0.162 and P = 0.689); these estimates were compatible with no association but were sparse and therefore inconclusive, not evidence of no effect.

Instrument-level auditing changed the *KDR* interpretation. Its eGFR estimate combined cis rs34231037 (+0.00017) and trans rs635634 (−0.0033), with I² = 0.88 and unstable leave-one-out direction. rs635634 lies in the chromosome 9 *ABO* region. The prespecified DerSimonian–Laird random-effects estimate was β = −0.0016 (95% CI −0.0050 to +0.0018; P = 0.349; q = 0.585). A fixed-effect sensitivity analysis gave β = −0.0021 (−0.0032 to −0.0010; P < 0.001), whereas multiplicative random effects gave P = 0.200. The significant fixed-effect result therefore reflects an I²-driven precision assumption rather than a robust causal signal. *SEMA6A*–diabetic eGFR combined cis rs3733724 (−0.0104) with trans rs8176743 (−0.0065), I² = 0 and stable leave-one-out direction. Both ratios point in the same direction, but rs8176743 is also an *ABO*-locus variant. After omitting rs8176743, the cis-only estimate was β = −0.0104 (95% CI −0.0200 to −0.0008; nominal P = 0.034) but BH q = 0.168. *SEMA6A* is therefore directionally consistent but ABO-dependent and not a robust genetic anchor. Trans-pQTL associations can reflect linkage or horizontal pleiotropy and do not establish target-specific effects. Selected estimates are shown in Table 3, and all 15 estimates are provided in Source Data.

Formula databases are shown in the final panel rather than as a separate main claim (Fig. 6d). *VEGFA* was present in TCMSP, HERB and ETCM; *KDR* in TCMSP and ETCM; and *TGFB1* in TCMSP and HERB. These records indicate cross-database target accessibility. Herb coverage, consensus tiers and direct *VEGFA*/*KDR* edges are shown in Extended Data Figures 1 and 2 and Extended Data Table 1.

The six docked compounds are members of the filtered BHD component library, not six compounds each with a direct TCMSP *KDR* edge. After OB/DL filtering, only two direct TCMSP edges to *KDR* remained (one Huangqi and one Chuanxiong edge). TCMSP mapped baicalin and baicalein to Honghua/Chishao records; because these compounds are commonly associated with *Scutellaria*, this mapping is treated as database annotation rather than botanical specificity. The focused set therefore combines library membership, chemical interpretability and docking ranking; it does not imply that each compound is a unique BHD marker or a validated *KDR* ligand.



![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure6_exploratory_triangulation.png){width=15.8cm}

%% Image Caption **Figure 6.** Exploratory causal and formula-target triangulation. a–c, MR estimates with 95% confidence intervals for CKD, eGFR and diabetic eGFR. One instrument uses the Wald ratio; two or more use DerSimonian–Laird random-effects IVW. Parentheses show the number of genetic instrumental variables (IVs). Blue and red indicate negative and positive point estimates, respectively. CKD estimates are natural-log odds ratios (OR), and eGFR estimates are on the natural-log eGFR scale per 1 SD higher genetically predicted protein. d, Candidate presence in TCMSP 2.3, HERB 2.0 and ETCM 2.0 and the total number of available MR instruments before outcome matching. Selected estimates are shown in Table 3; all 15 P values and BH q values are provided in Source Data.

## Communication perturbation does not resolve the *VEGFA*–*KDR* mechanism

We next placed the prioritized axis within the evidence ladder and asked whether it remained coherent at the level of modeled communication (Fig. 7a–d). Across the six GSE131882 donors, the mean *VEGFA*–*KDR* communication score was 1.60 in control and 1.40 in disease. The difference was −0.21 (bootstrap 95% CI −1.50 to 1.27; exact donor-label P = 0.800; Fig. 7c), calculated from unrounded values. Resetting disease ligand and receptor input to control means produced a communication-restoration proxy. Its interval remained compatible with no difference. Endothelial identity coupling used the leave-target-out four-gene module *PECAM1*, *EMCN*, *FLT1* and *EGFL7*. The Pearson correlation was r = 0.42 (permutation P = 0.395) and the Spearman correlation was ρ = 0.43 (permutation P = 0.417; Fig. 7d). Thus neither estimate supported resolved donor-level coupling.

The bulk association was not reproduced as a statistically resolved communication-level perturbation in six donors. With three versus three donors, however, the two-sided exact permutation test cannot produce P < 0.10, so P = 0.800 indicates non-resolution rather than evidence of no effect. This boundary narrowed the interpretation to an unresolved communication proxy. The subsequent docking analysis was therefore framed as candidate prioritization.

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure7_evidence_ladder_v5_3.png){width=15.8cm}

%% Image Caption **Figure 7.** Evidence ladder for the *VEGFA*–*KDR* hypothesis. a, Genetic, observational, perturbation, structural and experimental-validation layers with their maximum permitted claim; the single-cell/nucleus row includes both single-cell and single-nucleus data. b, Instrument-level Wald ratios for *KDR*–eGFR (teal) and *SEMA6A*–diabetic eGFR (violet); colors denote target pairs, whereas horizontal position denotes effect direction. Error bars are 95% confidence intervals. *KDR* instruments have opposite signs, whereas the *SEMA6A* instruments are concordant but include the *ABO* variant rs8176743. c, Baseline donor-level *VEGFA*–*KDR* communication scores and the exact donor-label permutation result (n = 3 control and 3 disease donors); horizontal lines are group means and the minimum attainable two-sided exact P is 0.10. d, Communication score versus the actual leave-target-out four-gene endothelial module (*PECAM1*, *EMCN*, *FLT1* and *EGFL7*) at the donor level (n = 6); the plotted values are the same per-donor module scores used for the reported Pearson r = 0.42 (P = 0.395) and Spearman ρ = 0.43 (P = 0.417). The communication score is a mass-action proxy. Source data are provided.

## Structure-based screening prioritizes compounds for experimental testing

The 2OH4 GIG co-crystal ligand was reproduced by Vina with a symmetry-corrected heavy-atom RMSD of 0.86 Å. This was below the prespecified 2 Å threshold (Fig. 8a,b,d; Table 4). Among 91 unique formula structures, 88 completed quick docking. Three complex bridged or macrocyclic structures failed 3D embedding (MOL001351, MOL007014 and MOL007012) and were retained as missing. Focused docking at exhaustiveness 32 produced mean affinities of −9.92, −9.83, −9.60, −9.52, −9.43 and −9.35 kcal/mol. These values corresponded to paeoniflorigenone, baicalin, luteolin, quercetin, kaempferol and baicalein, respectively. The GIG control scored −11.88 kcal/mol (Fig. 8b,d; Table 4).

The highest-ranked poses of paeoniflorigenone, baicalin, luteolin, quercetin, kaempferol and baicalein occupied the KDR ATP-site region and contacted CYS917, PHE916, GLU915, GLU883, ASP1044 and PHE1045 (Fig. 8c). The three-seed standard deviations for luteolin, quercetin and baicalein were 0.010, 0.003 and 0.008 kcal/mol, respectively. These values indicated search stability. We retained the three compounds as wet-test candidates because of their stable docking scores, KDR pocket contacts and filtered BHD library membership. Because 2OH4 is inhibitor-bound and the candidates occupy the ATP site, the result is compatible with kinase inhibition and does not support a claim of *VEGFA*–*KDR* activation.

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\Figure8_docking_prioritization_v5_3.png){width=15.8cm}

%% Image Caption **Figure 8.** KDR docking validation and formula-candidate prioritization. a, Redocking RMSD of the GIG co-crystal ligand into the DFG-out, type II inhibitor-bound 2OH4 structure. b, Three-seed Vina affinities for the GIG control and six formula candidates; points are seeds (n = 3) and bars are mean ± standard deviation (SD). c, Minimum-distance contact map for ten shared KDR pocket residues; darker cells indicate closer contacts and red dots indicate at least one ligand–protein N/O pair within 3.5 Å. The 2.0–4.0 Å scale covers all 60 displayed cells; any contact above 4.0 Å would be labeled `>4.0`, and absent residue matches are labeled `–`. Additional polar residues are reported in Table 4 and Source Data. PDB 2OH4 numbering maps to UniProt P35968 by a strict +2 offset; CYS917, GLU883 and ASP1044 correspond to Cys919, Glu885 and Asp1046. d, Top 15 formula components from the quick virtual screen ordered from strongest to weakest; red markers are paeoniflorigenone, baicalin, luteolin, quercetin, kaempferol and baicalein. PAE, paeoniflorigenone; BCL, baicalin; LUT, luteolin; QUE, quercetin; KAE, kaempferol; BAI, baicalein. Docking scores are search scores, not measured affinities, and ATP-site occupancy does not establish activation or efficacy. Source data are provided.

## The decision rule separates target and compound tracks

Applying the hierarchical rule separated, rather than merged, two target tracks (Table 5). *KDR* passed the disease-progression, formula-mapping and structural gates, showed partial cell-context support, and failed the genetic-stability gate. It therefore remained an endothelial–podocyte and formula–structural hypothesis, not a robust genetic anchor. *SEMA6A* showed directionally consistent genetic behavior but depended on an *ABO* trans variant and lacked corresponding formula and structural evidence; it was retained as a fragile parallel genetic lead. *FGF1* had one nominal diabetic-eGFR estimate that did not survive correction. *FGFR3* was not statistically supported after correction, but its sparse instrument set makes that result inconclusive rather than evidence of no effect. Neither passed enough downstream gates to enter either primary track. The evidence therefore does not identify one globally superior target.

At the compound level, all six focused candidates passed protocol recovery and produced stable docking scores (Table 4). The primary assay panel was selected for chemical contrast rather than by declaring the numerically highest docking score the winner. Luteolin, quercetin and baicalein contrast B-ring hydroxylation and 3-hydroxyl status. Kaempferol is their closest reserve analog. Paeoniflorigenone and baicalin remain important comparators because their higher scores arise from a distinct tetracyclic scaffold or a glycosylated structure with high TPSA. These assignments define the order of experimental testing (Table 6).

## Sensitivity analyses and boundaries

Bulk conclusions were unchanged after leave-one-sample-out analysis. Harmony–Leiden clustering produced 26 clusters. Adjusted Rand indices were 0.867 for resolution 0.8 versus 1.0, 0.753 for 1.0 versus 1.2 and 0.675 for 0.8 versus 1.2. In GSE131882, the marker-only *VEGFA*–*KDR* difference was 0.0024 and the podocyte-rescue sensitivity difference was 0.00005; both intervals included zero. A two-cohort DerSimonian–Laird sensitivity synthesis using CI-derived standard errors gave 0.089 (−0.128 to 0.305; I² = 0.76). This synthesis is unstable because GSE209781 contributes only five discrete donor values, so it is reported as a numerical sensitivity only. With three donors per group, exact donor-label tests cannot attain a two-sided P below 0.10.

The complementary marker-only NNLS sensitivity for GSE261545 retained a positive *VEGFA*–*KDR* index (+0.040); it was borderline under spatial permutation (FDR = 0.062) while remaining significant across glomerulus classes (Kruskal–Wallis FDR = 0.018). *VEGFA*–*FLT1* also remained positive (+0.041; spatial-permutation FDR = 0.035). The other pairs were near zero or negative and not significant. These NNLS results are sensitivity analyses and do not replace the primary marker-program support test. The GSE307817 FFPE cohort remained a boundary case because pathology and procurement were completely confounded. Formula enrichment and cross-database target consistency were retained as extended analyses and did not enter the progression-score model.

{{< pagebreak >}}

%% Table Caption **Table 3.** Selected exploratory plasma-protein MR estimates

| Exposure | Outcome | IVs (cis/trans) | β (95% CI) | P / BH q | I² | Direction audit |
|--------------------|--------------------|--------------------|----------------------------|------------------|------------|----------------------------|
| *VEGFA* | CKD | 1 (1/0) | −0.001 (−0.039, 0.037) | 0.961 / 0.976 | — | Single instrument |
| *VEGFA* | eGFR | 1 (1/0) | 0.0007 (−0.0007, 0.0021) | 0.317 / 0.585 | — | Single instrument |
| *VEGFA* | Diabetic eGFR | 1 (1/0) | −0.0029 (−0.0071, 0.0013) | 0.182 / 0.456 | — | Single instrument |
| *KDR* | CKD | 2 (1/1) | 0.001 (−0.065, 0.067) | 0.976 / 0.976 | 0.78 | Fragile |
| *KDR* | eGFR | 2 (1/1) | −0.0016 (−0.0050, 0.0018) | 0.349 / 0.585 | 0.88 | *ABO* trans variant; opposite signs; random-effects null |
| *SEMA6A* | CKD | 3 (1/2) | 0.050 (0.008, 0.093) | 0.021 / 0.103 | 0 | Stable signs; q > 0.05 |
| *SEMA6A* | eGFR | 2 (1/1) | −0.0012 (−0.0051, 0.0027) | 0.540 / 0.736 | 0.78 | Fragile |
| *SEMA6A* | Diabetic eGFR | 2 (1/1) | −0.0076 (−0.0127, −0.0025) | 0.003 / 0.049 | 0 | Concordant but *ABO*-dependent |
| *FGF1* | Diabetic eGFR | 1 (0/1) | −0.0171 (−0.0296, −0.0045) | 0.008 / 0.057 | — | Single trans instrument; null after BH |

%% Table Note IVs, number of genetic instruments; IVW, inverse-variance weighting; BH, Benjamini–Hochberg; CI, confidence interval. One instrument uses the Wald ratio; two or more use DerSimonian–Laird random-effects IVW. I² is not defined with one instrument. Cis is defined as within ±1 Mb of the GRCh37 gene window. *KDR* had three instruments before outcome matching; count changes after outcome matching and harmonization produced two instruments for CKD/eGFR and one for diabetic eGFR, and only matched instruments entered each estimate. The *KDR*–eGFR fixed-effect sensitivity estimate was −0.0021 (−0.0032 to −0.0010), P < 0.001, but the multiplicative random-effects P was 0.200; the additive random-effects result shown here is the prespecified primary estimate. Omitting the *ABO* trans variant rs8176743 from *SEMA6A*–diabetic eGFR gave a cis-only β of −0.0104 (95% CI −0.0200 to −0.0008; nominal P = 0.034) and BH q = 0.168. BH q values use all 15 exposure-outcome estimates; selected estimates are shown here and all 15 are provided in Source Data. All estimates are exploratory. One or two instruments preclude reliable pleiotropy assessment; physical-distance pruning is approximate; trans instruments may reflect linkage or horizontal pleiotropy; the pQTL source is Sun et al. 2018 `prot-a`, not UKB-PPP 2023. CKD estimates are natural-log odds ratios; eGFR estimates are changes in natural-log eGFR per 1 SD higher genetically predicted protein. The pQTL discovery population is predominantly European, whereas the outcome meta-analyses are multi-ancestry.

{{< pagebreak >}}

%% Table Caption **Table 4.** KDR docking validation and focused formula candidates

| Compound | Vina mean ± seed SD (kcal/mol) | Common contacts ≤4 Å | Polar contacts ≤3.5 Å | Priority |
|--------------------------|--------------------------------|--------------------------------------|--------------------------------------|-----------------------------|
| GIG co-crystal control | −11.88 ± 0.090 | GLU883, GLU915, PHE916, CYS917, ASP1044, PHE1045 | CYS917, GLU883, ASP1044, PHE1045 | Positive control |
| Paeoniflorigenone | −9.92 ± 0.020 | GLU883, GLU915, PHE916, CYS917, ASP1044, PHE1045 | GLU883, GLU915, ASP1044, PHE1045 | Comparator |
| Baicalin | −9.83 ± 0.010 | GLU883, GLU915, PHE916, CYS917, ASP1044, PHE1045 | LEU838, CYS917, GLU915, ARG1049, ASN921 | Comparator |
| Luteolin | −9.60 ± 0.010 | GLU883, GLU915, PHE916, CYS917, ASP1044, PHE1045 | LEU838, GLU883, GLU915, CYS917, ASP1044 | Primary assay |
| Quercetin | −9.52 ± 0.003 | GLU883, GLU915, PHE916, CYS917, ASP1044, PHE1045 | LEU838, GLU883, GLU915, CYS917, ASP1044, PHE1045 | Primary assay |
| Kaempferol | −9.43 ± 0.004 | GLU883, GLU915, PHE916, CYS917, ASP1044, PHE1045 | LEU838, GLU883, GLU915, CYS917 | Comparator |
| Baicalein | −9.35 ± 0.008 | GLU883, GLU915, PHE916, CYS917, ASP1044, PHE1045 | LEU838, GLU915, CYS917 | Primary assay |

%% Table Note Vina means are shown to two decimal places and seed standard deviations (SD) to three decimal places. The GIG co-crystal ligand redocked with 0.86 Å symmetry-corrected heavy-atom RMSD. Residues use PDB 2OH4 numbering. “Common contacts” lists representative recurrent KDR-pocket heavy-atom contacts ≤4.0 Å; all six listed contacts were ≤4.0 Å in every candidate, and the complete residue-distance matrix is in Source Data. Figure 8c displays ten shared core residues, whereas baicalin polar contacts to ARG1049 and ASN921 are retained in the complete matrix and this table. Polar contacts are ligand–protein N/O pairs within 3.5 Å and are not geometrically assigned hydrogen bonds. Luteolin, quercetin and baicalein were advanced as the primary chemical-contrast panel. Paeoniflorigenone and baicalin had higher scores but were retained as scaffold and glycosylation comparators pending exposure testing. Docking scores are not measured binding affinities, and none of these compounds has demonstrated KDR engagement, receptor activation or efficacy.

{{< pagebreak >}}

%% Table Caption **Table 5.** Hierarchical priority rule for target tracks

| Target | Disease | Cell context | Genetics | Formula/structure | Assigned track and claim ceiling |
|----------------|------------------|----------------|----------------|------------------|--------------------------------------------|
| *KDR* | Pass | Partial | Fail | Pass | Formula–structural translational hypothesis; not a causal anchor |
| *SEMA6A* | Partial | Partial | Partial / downgraded (*ABO*-dependent; cis-only q = 0.168) | None | Fragile parallel genetic lead; no formula or docking claim |
| *FGF1* | Pass (pair-level) | Partial (tested, unresolved) | Exploratory (1–2 IVs; no cis IV for eGFR/diabetic eGFR) | Single database; no docking | Pair-level disease replication only; not a genetic anchor |
| *FGFR3* | Pass (pair-level) | Partial (tested, unresolved) | Not statistically supported (1–2 IVs; CI includes null; BH q > 0.05) | None | Pair-level disease replication only; genetic evidence inconclusive, not proof of no effect |

%% Table Note Tracks are assigned by the lowest gate that determines the permitted inference, not by a weighted composite score. Disease “pass” indicates the same pair-level direction in the three independent bulk cohorts; “partial” indicates one-compartment or heterogeneous evidence. Cell-context “pass” requires a resolved direction in both spatial and single-nucleus/single-cell analyses; “partial” indicates that the pair was tested but at least one interval crossed zero; “none” indicates no relevant test. Genetic “pass” requires at least two instruments, at least one cis instrument, concordant Wald ratios, stable leave-one-out direction, I² < 0.5, BH q < 0.05 and independence from an ABO trans instrument. *SEMA6A* is downgraded because rs8176743 is ABO-dependent and the cis-only BH q is 0.168. Formula/structure “pass” requires formula mapping, successful redocking and recurrent pocket contacts. *FGFR3* had two available instruments before outcome matching but one instrument for eGFR and diabetic eGFR; its q values were 0.585, 0.456 and 0.795 for CKD, eGFR and diabetic eGFR, respectively. These sparse analyses are inconclusive and do not establish the absence of an effect. *FGF1* had ETCM target support without consensus or docking support. “Pass” does not mean causality or clinical utility.

{{< pagebreak >}}

%% Table Caption **Table 6.** Compound decision rule and primary assay panel

| Compound | TCMSP source (herb; MOL_ID) | OB/DL | Vina | MW/TPSA/HBD/RotB | Assay role |
|------------------------------|------------------------------------------|------------------|----------------------|----------------------|----------------------------------------------|
| Paeoniflorigenone | Chishao; MOL007016 | 65.33/0.367 | −9.92 | 318/82/1/3 | Tetracyclic scaffold comparator |
| Baicalin | Honghua, Chishao; MOL002776 | 40.12/0.753 | −9.83 | 446/187/6/4 | Glycoside and exposure comparator |
| Luteolin | Honghua; MOL000006 | 36.16/0.246 | −9.60 | 286/111/4/1 | Primary panel; B-ring catechol |
| Quercetin | Honghua, Huangqi; MOL000098 | 46.43/0.275 | −9.52 | 302/131/5/1 | Primary panel; flavonol |
| Kaempferol | Honghua, Huangqi; MOL000422 | 41.88/0.241 | −9.43 | 286/111/4/1 | Reserve quercetin analog |
| Baicalein | Honghua, Chishao; MOL002714 | 33.52/0.209 | −9.35 | 270/91/3/1 | Primary panel; B-ring-unhydroxylated flavone |

%% Table Note Herb assignments, MOL_ID, OB and DL come from the filtered TCMSP formula library. Vina is the three-seed mean best docking score in kcal/mol. MW, molecular weight; TPSA, topological polar surface area; HBD, hydrogen-bond donors; RotB, rotatable bonds. CYS917 polar contacts and the complete residue-distance matrix are provided in Table 4 and Figure 8c/Source Data. The TCMSP mapping places baicalin and baicalein in Honghua/Chishao records even though they are commonly associated with *Scutellaria*; the mapping is therefore not treated as botanical specificity. These descriptors define a provisional cell-assay tractability gate and are not measured permeability or exposure. The primary panel was chosen as a minimal chemical-contrast set among compounds with stable docking and recurrent KDR pocket support. The highest docking score does not automatically determine wet-test order.

# 4. Discussion

This analysis centers on disease progression and immune remodeling rather than formula-target prediction. Across staged and independent bulk cohorts, lower *VEGFA*–*KDR* abundance was the most stable interface signal, while *EDN1*–*EDNRA* moved in the opposite direction [@schiffrin2024; @weil2012]. The single-nucleus/single-cell and spatial layers add a bounded interpretation: disease is associated with reduced axis abundance more clearly than with reversal of sender–receiver architecture.

The immune findings broaden the mechanism beyond endothelial–podocyte signaling. B/plasma-cell signal increased consistently across four cohorts, with a smaller myeloid increase. The B/plasma result was recovered by both NNLS fractions and marker-score sensitivity analysis. Myeloid NNLS estimates were zero-bounded in several controls, so the myeloid result is supportive rather than definitive. T/NK changes were inconsistent. Bulk deconvolution cannot distinguish resident immune populations from circulating cells or tertiary-lymphoid organization; the result should therefore motivate targeted imaging and flow validation [@conway2020; @ferreira2021].

A regularized composite score transported across cohorts, but its coefficients clarify what the score represents. *VEGFA*–*KDR* remained stable across bootstrap fits, whereas immune coefficients were less certain and often crossed zero. The score is useful as a compact progression-associated summary, not as an immune biomarker or a substitute for eGFR, albuminuria or time-to-event validation. Within-cohort normalization preserved discrimination, but calibration, decision-curve utility and prospective validation remain to be tested.

Directionality was preserved in the primary single-nucleus comparison, but the donor-level differences were imprecise and second-cohort estimates were heterogeneous. This supports conservation of a podocyte-oriented *VEGFA* axis rather than an absence of disease effect [@eremina2003]. Spatial compatibility likewise prioritizes *VEGFA*–*KDR* but remains a co-localization-derived inference [@dimitrov2022; @isnard2025].

The MR analysis does not provide robust causal support for *VEGFA* or *KDR*. *KDR*–eGFR appeared significant under fixed-effect IVW, but its cis and trans Wald ratios pointed in opposite directions, I² was 0.88 and leave-one-out direction was unstable. The prespecified additive random-effects estimate crossed zero (P = 0.349; q = 0.585), and the multiplicative random-effects estimate also crossed zero. The fixed-effect result therefore demonstrates how a heterogeneity-sensitive precision calculation can create a false impression of stable evidence. *SEMA6A*–diabetic eGFR had concordant instrument directions, but its trans instrument lies in the *ABO* locus and was required to retain q = 0.049. Omitting rs8176743 left one cis instrument and increased q to 0.168. The appropriate use of these estimates is to rank follow-up hypotheses, not to infer that either protein causally changes kidney function.

The communication-level perturbation adds a second qualification. Resetting disease ligand and receptor input to control means did not produce a statistically resolved shift in modeled communication, and endothelial identity coupling was imprecise at six donors. A three-versus-three exact test cannot reach P < 0.10, so the P = 0.800 result is non-resolution rather than proof of no effect. The result does not contradict the cross-sectional abundance association because the two analyses estimate different quantities. It does show that the mass-action score cannot carry a mechanism claim on its own and that a gene-regulatory or experimental perturbation is still required.

The docking layer changes the role of the formula analysis from target ranking to assay prioritization. Redocking recovered the 2OH4 reference pose, and luteolin, quercetin and baicalein repeatedly occupied the KDR ATP-site region with stable search scores. The pockets shared contacts with CYS917, PHE916, GLU915, GLU883, ASP1044 and PHE1045. These results make the three compounds reasonable first experimental probes. They do not show that the compounds bind *KDR*, inhibit or activate the receptor, reach glomerular endothelial cells or improve barrier function.

The pharmacological direction requires an explicit caveat. 2OH4 is a DFG-out, type II inhibitor-bound KDR structure, and ATP-site occupancy by these flavonoids is more compatible with kinase inhibition than with direct activation. Because *VEGFA*–*KDR* abundance was reduced in DKD, a simple “restore *VEGFA* signaling” interpretation is not warranted. The compounds may instead probe pathological endothelial kinase activity, vascular normalization or off-target flavonoid effects. The docking result therefore defines a hypothesis for target-engagement experiments and cannot assign a therapeutic direction. Paeoniflorigenone and baicalin scored higher but were retained as structural comparators because scaffold complexity or glycosylation may complicate cellular exposure.

The hierarchy supplies the conceptual bridge between these heterogeneous results. It prevents a false contest in which *KDR* and *SEMA6A* are ranked as if they had been measured on the same scale. *KDR* occupies a translational formula–structural track because it has the necessary disease and actionability context, whereas *SEMA6A* occupies a fragile genetic-lead track because its FDR significance depends on an *ABO* trans instrument. The compound panel follows the same logic. Its purpose is to test defined chemical contrasts while retaining higher-scoring but less tractable structures as comparators, not to claim an efficacy ranking from docking alone.

Formula databases are therefore deliberately demoted to an annotation layer. *VEGFA*, *KDR* and *TGFB1* have repeated database accessibility, but these databases do not encode receptor agonism, antagonism, tissue exposure or clinical benefit [@tang2021; @shen2024]. The mapping supports hypothesis generation after the progression and immune analyses [@wu2021; @yang2024], not an efficacy narrative.

The limitations fall into four areas. First, the bulk cohorts were cross-sectional and lacked continuous eGFR or albuminuria in most samples. External expression also spanned different platforms, so the transport analyses served as robustness tests. GSE30529 measured tubulointerstitial tissue and complemented rather than replaced glomerular replication. Second, deconvolution used constrained markers and a marker-only single-nucleus reference that estimates relative rather than absolute abundance. MR used approximate pruning, one to three instruments and a predominantly European pQTL source paired with multi-ancestry outcomes. Third, the spatial and single-nucleus/single-cell analyses were small and descriptive; GSE307817 completely confounded disease with procurement, the GSE209781 donor contrast had only 2 evaluable controls and 3 DKD donors, and the two-cohort random-effects sensitivity was unstable. Fourth, docking covered one inhibitor-bound *KDR* conformation, used one protonation convention, and three formula structures failed 3D embedding. No molecular dynamics or wet-lab experiment was performed. The next experiments will combine endothelial *KDR* clustered regularly interspaced short palindromic repeats (CRISPR) interference (CRISPRi)/RNA interference (RNAi) with orthogonal rescue and podocyte *VEGFA* knockdown in co-culture. Direct engagement will use cellular thermal shift assay (CETSA) or surface plasmon resonance (SPR), followed by dose-response testing (Extended Data Protocol 1).

# 5. Conclusion

Across staged and independent cohorts, more advanced DKD was associated with lower *VEGFA*–*KDR* abundance and reproducible immune-composition remodeling, particularly a B/plasma-cell signal. A cross-sectional composite score transported across independent cohorts, but its stable component was vascular rather than immune. Spatial, single-nucleus and single-cell data supported preservation of the principal sender–receiver direction, although small samples limited precision. A hierarchical decision rule separated *KDR* into a formula–structural hypothesis track and *SEMA6A* into a fragile genetic-lead track; *KDR*’s genetic signal did not survive random-effects and heterogeneity criteria, and *SEMA6A*’s signal was *ABO*-dependent. Structural docking prioritized a chemically contrasted wet-test panel containing luteolin, quercetin and baicalein, with ATP-site occupancy framed as an inhibitor-compatible probe rather than evidence of receptor activation. Direct receptor modulation and clinical efficacy require experimental validation.

# 6. Declarations

## Data availability

All primary human datasets are public GEO resources: GSE142025, GSE30528, GSE96804, GSE30529, GSE261545, GSE307817, GSE131882, GSE209781 and GSE195460. These data were accessed on 10 December 2026. GSE209781 is identified by accession because its GEO record did not provide an unambiguous peer-reviewed source citation. Sun et al. 2018 pQTL summary statistics were accessed through OpenGWAS. CKD and eGFR outcome summaries were obtained from CKDGen. TCMSP 2.3, HERB 2.0 and ETCM 2.0 records were obtained from their public query interfaces. The KDR structure (PDB: 2OH4) was obtained from the Protein Data Bank. Derived tables, priority-rule data, figure source data, docking poses and checksums are available at [https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.14](https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.14). Raw GEO, OpenGWAS and proprietary formula-database exports are not redistributed.

## Code availability

Analysis code is available at [https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression](https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression). The code covers MR auditing, perturbation, priority assignment, docking and figure generation. The same snapshot is archived at [https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.14](https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.14).

## Ethics approval and consent to participate

This study used de-identified public data and generated no new human participant data. Additional ethics approval and participant consent were therefore not required.

## Authors' contributions

Author names, affiliations and Contributor Roles Taxonomy (CRediT) contribution details are to be completed after the final author list is confirmed.

## Funding

Funding information is to be completed by the authors.

## Declaration of generative AI and AI-assisted technologies in the writing process

OpenAI Codex was used as a coding and editorial assistant for analysis orchestration, statistical and figure quality control, literature checks and language editing. It did not generate patient-level data or serve as an author. The authors verified the analyses, references, interpretation and all submitted text and take full responsibility for the publication.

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

%% Image Caption **Extended Data Figure 1.** Cross-database formula-target consensus. a, Herb coverage in TCMSP, HERB and ETCM; six of seven BHD herbs have TCMSP records. b, Candidate-target support and edge counts; rows are TCMSP 2.3, HERB 2.0 and ETCM 2.0 from top to bottom and contain the unfiltered TCMSP candidate-target counts before OB ≥ 30%/DL ≥ 0.18 filtering and consensus de-duplication. c, Consensus tiers. d, Edges for targets present in at least two databases; blue, green and violet bars denote TCMSP, HERB and ETCM, respectively and use a symlog y-axis to display one and zero counts together. The lower direct-edge count in Extended Data Figure 2 reflects the filtered formula ingredient set rather than a contradiction. Presence indicates target annotation, not modulation direction or efficacy.

## Extended Data Figure 2

![](C:\Users\yunar\Documents\Codex\2026-12-07\c-users-yunar-desktop-1204\outputs\DKD_main_figures\ExtendedData_Figure2_formula_target_mapping.png){width=15.8cm}

%% Image Caption **Extended Data Figure 2.** Exploratory Buyang Huanwu Decoction target and pathway mapping. a, Ingredients retained at OB ≥ 30% and DL ≥ 0.18 by herb. b, Direct TCMSP edges to *VEGFA* or *KDR* after the same filters. c, Five vascular endothelial growth factor receptor (VEGFR)-associated KEGG pathways. d, Evidence ladder separating accessibility from disease association and unresolved pharmacology.

## Extended Data Table 1

%% Table Caption **Extended Data Table 1.** Three-database candidate-target consensus



| Gene | TCMSP | HERB | ETCM | Databases | SwissTarget |
|----------------|----------------|----------------|----------------|----------------|----------------|
| *VEGFA* | Yes | Yes | Yes | 3 | 5 |
| *KDR* | Yes | — | Yes | 2 | 44 |
| *TGFB1* | Yes | Yes | — | 2 | 0 |
| *FGF1* | — | — | Yes | 1 | 1 |
| *FLT1* | — | — | Yes | 1 | 8 |
| *NOS3* | — | Yes | — | 1 | 0 |
| *EDN1* | — | — | — | 0 | 0 |
| *EDNRA* | — | — | — | 0 | 13 |
| *FGFR3* | — | — | — | 0 | 2 |
| *PLXNA2* | — | — | — | 0 | 0 |
| *SEMA6A* | — | — | — | 0 | 0 |



%% Table Note *FGF1* has a single ETCM annotation and no cross-database consensus or structural support. SwissTargetPrediction is a separate computational prediction layer and is not counted as database evidence.

## Extended Data Protocol 1

**Extended Data Protocol 1.** Planned wet-lab validation of the *VEGFA*–*KDR* axis. The protocol has not been executed.

Human glomerular microvascular endothelial cells and human podocytes will be sourced with traceable donor and ethics information. Endothelial identity will be confirmed with *PECAM1*, *CDH5* (VE-cadherin), *KDR* and *VWF* (von Willebrand factor). Podocyte identity will be confirmed with *NPHS1* (nephrin), *NPHS2* (podocin), *WT1* and *SYNPO* (synaptopodin). At least three biological donors will be analyzed, with technical replicates summarized within donor.

*KDR* dependence will be tested with two independent CRISPR interference (CRISPRi) single-guide RNAs (sgRNAs) and two independent small interfering RNAs (siRNAs) against non-targeting controls. An sgRNA/siRNA-resistant *KDR* construct will test phenotypic rescue. Podocyte *VEGFA* will be reduced by siRNA or neutralized with an antibody. Endothelial cells will be exposed to conditioned medium or cultured in Transwell or microfluidic co-culture.

Compound dose-response experiments will be performed in both basal endothelial conditions and an exogenous *VEGFA*-stimulated state. Phosphorylated *KDR* at Y1175 will be measured in both conditions so that attenuation of ligand-stimulated *KDR* activity can be distinguished from direct receptor activation.

Primary endothelial endpoints include phosphorylated KDR at Y1175 (pKDR-Y1175), phosphorylated AKT at S473 and phosphorylated endothelial nitric oxide synthase at S1177. Barrier endpoints include VE-cadherin localization, transendothelial electrical resistance (TEER) and 70 kDa dextran permeability. Podocyte endpoints are *NPHS1*, *NPHS2*, cleaved caspase-3, reactive oxygen species and cytoskeletal integrity. Inflammatory readouts include *ICAM1*, *VCAM1*, *CCL2* and *IL6*.

Luteolin, quercetin and baicalein will first be tested from 0.3 to 30 µM for cytotoxicity, with 0.1% dimethyl sulfoxide (DMSO) as vehicle. Kaempferol, paeoniflorigenone and baicalin will be tested as the corresponding reserve and scaffold comparators, so that the experimental set matches Table 6. Only non-cytotoxic concentrations will enter dose-response experiments. Direct target evidence will require reproducible CETSA, SPR or isothermal titration calorimetry (ITC) across independent donors. A known KDR inhibitor will serve as a positive control, with VEGFR-family counterscreens. NanoBRET target engagement will be used where available.

Continuous endpoints will use linear mixed-effects models with donor and batch random intercepts. Prespecified contrasts will use Benjamini–Hochberg correction. A compound will advance when at least two donors show concordant target engagement and cellular pathway or barrier effects. Orthogonal *KDR* perturbation will confirm the dependency.

%% References Title References
