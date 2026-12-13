%% Title Additional file 2: Supplementary Tables S1–S9

This additional file contains the BHD component composition, shared marker genes, donor-level directional indices, complete exploratory MR table, KDR virtual-screen ranking, compound tractability rule, three-database candidate-target consensus, paired AUC differences and stage-adjusted B/plasma correlations.

Tables are numbered in the order of first citation in the main manuscript.

%% Table Caption **Supplementary Table S1.** Composition of Buyang Huanwu Decoction

| Pinyin name | Botanical or zoological name | Medicinal part | TCMSP record |
|---|---|---|---|
| Huangqi | *Astragalus membranaceus* (Fisch.) Bunge | Root | Yes |
| Danggui | *Angelica sinensis* (Oliv.) Diels | Root | Yes |
| Chishao | *Paeonia lactiflora* Pall. | Root | Yes |
| Chuanxiong | *Ligusticum chuanxiong* Hort. | Rhizome | Yes |
| Taoren | *Prunus persica* (L.) Batsch | Seed | Yes |
| Honghua | *Carthamus tinctorius* L. | Flower | Yes |
| Dilong | *Pheretima aspergillum* (E. Perrier) | Dried body | No |

%% Table Note BHD was treated as a seven-component Tongluo benchmark. Dilong had no TCMSP entry and was not imputed.

%% Table Caption **Supplementary Table S2.** Shared marker genes for deconvolution and spatial sensitivity

| Gene set | Count | Genes |
|---|---:|---|
| Bulk NNLS shared markers | 38 | ACTA2, AQP2, CD14, CD3E, COL1A1, COL3A1, CUBN, DCN, EGF, EGFL7, EMCN, FLT1, GNLY, GPX3, ITGA8, JCHAIN, KDR, KLRD1, KRT7, LRP2, LUM, LYZ, MS4A1, NKG7, NPHS1, NPHS2, PDGFRB, PECAM1, PLA2R1, PODXL, PTPRC, SCNN1G, SLC12A1, SLC12A3, SLC34A1, TAGLN, UMOD, WT1 |
| Spatial distance-aware signature | 32 | ACTA2, AQP2, COL1A1, COL3A1, CUBN, DCN, EGF, EGFL7, EMCN, FLT1, GPX3, ITGA8, KDR, KRT7, LRP2, LUM, LYZ, MS4A1, NPHS1, NPHS2, PDGFRB, PECAM1, PLA2R1, PODXL, PTPRC, SCNN1G, SLC12A1, SLC12A3, SLC34A1, TAGLN, UMOD, WT1 |
| Bulk markers absent from spatial signature | 6 | CD14, CD3E, GNLY, JCHAIN, KLRD1, NKG7 |

%% Table Note Gene symbols follow HGNC nomenclature. The bulk and spatial reference sets were fixed before sensitivity analysis.

%% Table Caption **Supplementary Table S3.** Donor-level directional indices

| Dataset | Donor | Group | VEGFA-KDR direction | VEGFA-FLT1 direction | EDN1-EDNRA direction | SEMA6A-PLXNA2 direction | GSE209781 VEGFA-KDR evaluable |
|----------------|----------------|----------------|----------------|----------------|----------------|----------------|----------------|
| GSE131882 (marker-only primary) | control.s1 | Control | 0.999 | 0.98 | -0.937 | 0.248 | Yes |
| GSE131882 (marker-only primary) | control.s2 | Control | 1 | 0.999 | 0 | -0.411 | Yes |
| GSE131882 (marker-only primary) | control.s3 | Control | 0.984 | 0.986 | -1 | -0.206 | Yes |
| GSE131882 (marker-only primary) | diabetes.s1 | DKD | 0.995 | 0.971 | -0.792 | 0.447 | Yes |
| GSE131882 (marker-only primary) | diabetes.s2 | DKD | 0.996 | 0.988 | -0.384 | 0.0326 | Yes |
| GSE131882 (marker-only primary) | diabetes.s3 | DKD | 1 | 0.988 | -0.965 | -0.351 | Yes |
| GSE131882 (podocyte-rescue sensitivity) | control.s1 | Control | 0.996 | 0.972 | -0.912 | 0.203 | Yes |
| GSE131882 (podocyte-rescue sensitivity) | control.s2 | Control | 1 | 0.999 | 0 | -0.387 | Yes |
| GSE131882 (podocyte-rescue sensitivity) | control.s3 | Control | 0.977 | 0.981 | -1 | -0.221 | Yes |
| GSE131882 (podocyte-rescue sensitivity) | diabetes.s1 | DKD | 0.987 | 0.963 | -0.767 | 0.413 | Yes |
| GSE131882 (podocyte-rescue sensitivity) | diabetes.s2 | DKD | 0.99 | 0.988 | -0.74 | 0.0273 | Yes |
| GSE131882 (podocyte-rescue sensitivity) | diabetes.s3 | DKD | 0.996 | 0.987 | -0.972 | -0.235 | Yes |
| GSE209781 | NM01 | Control | 0.99 | — | 1 | -0.648 | Yes |
| GSE209781 | NM02 | Control | 0.55 | — | 0 | 0 | Yes |
| GSE209781 | NM03 | Control | — | — | — | — | No - zero podocytes |
| GSE209781 | DKD01 | DKD | 1 | — | -0.528 | 0.133 | Yes |
| GSE209781 | DKD02 | DKD | 1 | — | 1 | -0.447 | Yes |
| GSE209781 | DKD03 | DKD | 1 | — | -0.399 | -0.541 | Yes |
| GSE195460 | Control6 | Control | 0.983 | 0.972 | -0.131 | -0.661 | Yes |
| GSE195460 | DN4 | DKD | 0.988 | 0.981 | -0.949 | -0.48 | Yes |
| GSE195460 | DN5 | DKD | 0.998 | 0.981 | -0.17 | -0.822 | Yes |



%% Table Note Direction indices compare sender-to-receiver with reverse-direction compatibility. GSE195460 contains one control and two DKD libraries.

%% Table Caption **Supplementary Table S4.** Complete exploratory plasma-protein MR estimates

| Exposure | Outcome | IVs | Method | Beta | CI low | CI high | P | BH q | I² |
|----------------|----------------|----------------|----------------|----------------|----------------|----------------|----------------|----------------|----------------|
| FGF1 | CKD | 2 | RE IVW (DL) | 0.0223 | -0.0584 | 0.103 | 0.589 | 0.736 | 0 |
| FGFR3 | CKD | 2 | RE IVW (DL) | 0.0437 | -0.0481 | 0.135 | 0.351 | 0.585 | 0 |
| KDR | CKD | 2 | RE IVW (DL) | 0.00102 | -0.065 | 0.067 | 0.976 | 0.976 | 0.775 |
| SEMA6A | CKD | 3 | RE IVW (DL) | 0.0501 | 0.00767 | 0.0925 | 0.021 | 0.103 | 0 |
| VEGFA | CKD | 1 | Wald ratio | -0.000953 | -0.0392 | 0.0373 | 0.961 | 0.976 | — |
| FGF1 | eGFR | 2 | RE IVW (DL) | -0.0019 | -0.00623 | 0.00244 | 0.392 | 0.587 | 0.346 |
| FGFR3 | eGFR | 1 | Wald ratio | -0.00345 | -0.00827 | 0.00138 | 0.162 | 0.456 | — |
| KDR | eGFR | 2 | RE IVW (DL) | -0.00161 | -0.00498 | 0.00176 | 0.349 | 0.585 | 0.883 |
| SEMA6A | eGFR | 2 | RE IVW (DL) | -0.00121 | -0.0051 | 0.00267 | 0.540 | 0.736 | 0.777 |
| VEGFA | eGFR | 1 | Wald ratio | 0.000714 | -0.000686 | 0.00211 | 0.317 | 0.585 | — |
| FGF1 | eGFR_diabetes | 1 | Wald ratio | -0.0171 | -0.0296 | -0.00452 | 0.008 | 0.057 | — |
| FGFR3 | eGFR_diabetes | 1 | Wald ratio | 0.00295 | -0.0115 | 0.0174 | 0.689 | 0.795 | — |
| KDR | eGFR_diabetes | 1 | Wald ratio | -0.00275 | -0.00612 | 0.000619 | 0.110 | 0.411 | — |
| SEMA6A | eGFR_diabetes | 2 | RE IVW (DL) | -0.00763 | -0.0127 | -0.00255 | 0.003 | 0.049 | 0 |
| VEGFA | eGFR_diabetes | 1 | Wald ratio | -0.00286 | -0.00706 | 0.00134 | 0.182 | 0.456 | — |



%% Table Note IVs, genetic instruments; IVW, inverse-variance weighting; DL, DerSimonian–Laird; CI, confidence interval. Two or more instruments use DL random-effects IVW, and single instruments use the Wald ratio. I² is not defined for one instrument. P values use three decimals except values below 0.001.

%% Table Caption **Supplementary Table S5.** Top 20 KDR formula components from the quick virtual screen

| MOL_ID | Compound | Vina best | Vina second | Herbs | OB | DL |
|----------------|----------------|----------------|----------------|----------------|----------------|----------------|
| MOL007016 | Paeoniflorigenone | -9.9 | -8.1 | 赤芍 | 65.3 | 0.367 |
| MOL002776 | Baicalin | -9.82 | -8.57 | 红花;赤芍 | 40.1 | 0.753 |
| MOL000006 | luteolin | -9.62 | -8.76 | 红花 | 36.2 | 0.246 |
| MOL000098 | quercetin | -9.5 | -7.76 | 红花;黄芪 | 46.4 | 0.275 |
| MOL000422 | kaempferol | -9.43 | -7.58 | 红花;黄芪 | 41.9 | 0.241 |
| MOL002714 | baicalein | -9.34 | -8.39 | 红花;赤芍 | 33.5 | 0.209 |
| MOL002719 | 6-Hydroxynaringenin | -9.31 | -8.22 | 红花 | 33.2 | 0.242 |
| MOL002721 | quercetagetin | -9.28 | -7.58 | 红花 | 45 | 0.31 |
| MOL000354 | isorhamnetin | -9.25 | -8.58 | 黄芪 | 49.6 | 0.306 |
| MOL002712 | 6-Hydroxykaempferol | -9.23 | -7.48 | 红花 | 62.1 | 0.273 |
| MOL001323 | Sitosterol alpha1 | -9.1 | -9 | 桃仁 | 43.3 | 0.784 |
| MOL005043 | campest-5-en-3beta-ol | -9.06 | -8.39 | 赤芍 | 37.6 | 0.715 |
| MOL002706 | Phytoene | -9.05 | -9.05 | 红花 | 39.6 | 0.505 |
| MOL000493 | campesterol | -9.04 | -8.52 | 桃仁 | 37.6 | 0.715 |
| MOL000449 | Stigmasterol | -9.03 | -8.08 | 当归;红花;赤芍 | 43.8 | 0.757 |
| MOL007025 | isobenzoylpaeoniflorin | -9.02 | -8.97 | 赤芍 | 31.1 | 0.542 |
| MOL000417 | Calycosin | -9.01 | -8.92 | 黄芪 | 47.8 | 0.243 |
| MOL000392 | formononetin | -9 | -8.9 | 黄芪 | 69.7 | 0.212 |
| MOL000033 | (3S,8S,9S,10R,13R,14S,17R)-10,13-dimethyl-17-[(2R,5S)-5-propan-2-yloctan-2-yl]-2,3,4,7,8,9,11,12,14,15,16,17-dodecahydro-1H-cyclopenta[a]phenanthren-3-ol | -8.94 | -7.89 | 黄芪 | 36.2 | 0.783 |
| MOL000439 | isomucronulatol-7,2'-di-O-glucosiole | -8.92 | -8.49 | 黄芪 | 49.3 | 0.621 |



%% Table Note Vina values are search scores in kcal/mol. OB, oral bioavailability; DL, drug-likeness.

%% Table Caption **Supplementary Table S6.** Compound tractability and assay-priority rule

| Compound | Vina mean | Seed SD | MW | TPSA | HBD | RotB | CYS917 polar | Assigned use |
|----------------|----------------|----------------|----------------|----------------|----------------|----------------|----------------|----------------|
| Paeoniflorigenone | -9.92 | 0.0198 | 318 | 82.1 | 1 | 3 | False | Distinct tetracyclic-scaffold comparator |
| Baicalin | -9.83 | 0.0101 | 446 | 187 | 6 | 4 | True | Glycoside and exposure comparator |
| luteolin | -9.6 | 0.0101 | 286 | 111 | 4 | 1 | True | Primary panel: B-ring 3',4'-dihydroxy flavone |
| quercetin | -9.52 | 0.00252 | 302 | 131 | 5 | 1 | True | Primary panel: 3-hydroxy flavonol |
| kaempferol | -9.43 | 0.00351 | 286 | 111 | 4 | 1 | True | Reserve close analogue of quercetin |
| baicalein | -9.35 | 0.00794 | 270 | 90.9 | 3 | 1 | True | Primary panel: flavone lacking B-ring hydroxyls |



%% Table Note MW, molecular weight; TPSA, topological polar surface area; HBD, hydrogen-bond donors; RotB, rotatable bonds. TPSA and rotatable-bond counts provide a provisional assay-tractability check.

%% Table Caption **Supplementary Table S7.** Three-database candidate-target consensus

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

%% Table Caption **Supplementary Table S8.** Paired bootstrap differences in external AUC

| Dataset | Comparison | ΔAUC | 95% CI low | 95% CI high | Bootstrap P |
|---|---|---:|---:|---:|---:|
| GSE30528 | Immune minus combined | −0.111 | −0.385 | 0.114 | 0.441 |
| GSE30528 | Vascular minus combined | 0.000 | −0.036 | 0.035 | 1.000 |
| GSE30528 | Vascular minus immune | 0.111 | −0.123 | 0.393 | 0.443 |
| GSE30529 | Immune minus combined | 0.083 | −0.140 | 0.316 | 0.506 |
| GSE30529 | Vascular minus combined | −0.208 | −0.397 | −0.071 | 0.002 |
| GSE30529 | Vascular minus immune | −0.292 | −0.590 | 0.017 | 0.068 |
| GSE96804 | Immune minus combined | −0.118 | −0.247 | −0.001 | 0.049 |
| GSE96804 | Vascular minus combined | 0.000 | −0.029 | 0.034 | 0.998 |
| GSE96804 | Vascular minus immune | 0.118 | −0.012 | 0.256 | 0.078 |

%% Table Note Differences use paired within-sample bootstrap resampling with 5,000 deterministic replicates. Positive differences favor the left model. The GSE96804 immune-versus-combined interval nearly touches zero and is treated as a boundary result.

%% Table Caption **Supplementary Table S9.** Stage-adjusted association with B/plasma

| Readout | Dataset | Spearman ρ | Partial ρ adjusted for stage or disease status |
|---|---|---:|---:|
| Five-feature | GSE142025 | 0.87 | 0.67 |
| Five-feature | GSE30528 | 0.50 | 0.16 |
| Five-feature | GSE30529 | 0.37 | −0.04 |
| Five-feature | GSE96804 | 0.67 | 0.59 |
| Leave B/plasma out | GSE142025 | 0.79 | 0.49 |
| Leave B/plasma out | GSE30528 | 0.47 | 0.10 |
| Leave B/plasma out | GSE30529 | 0.06 | −0.26 |
| Leave B/plasma out | GSE96804 | 0.61 | 0.51 |

%% Table Note Partial correlations residualize ranked readout and ranked B/plasma on ranked stage in GSE142025 or binary disease status in external cohorts.
