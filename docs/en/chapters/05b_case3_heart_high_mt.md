# Case 3: Adult Human Heart (High-Mitochondrial Parenchymal Normalization & Multi-Platform Chamber Resolution)

Metabolically active parenchymal organs rich in oxidative-phosphorylation mitochondria—such as heart, renal cortex, and liver—pose a general challenge for single-cell annotation: **physiological high mitochondrial RNA load** coupled with **abundant parenchymal ambient RNA soup**. Using the multi-platform human heart cohort (Tabula Sapiens Heart; `25,832` cells × `60,606` Ensembl features spanning `10x 3' v3` droplet and `Smart-seq2` full-length assays), this case study demonstrates how `scVerity` resolves high-mitochondrial parenchymal tissues end-to-end **using strictly dataset-agnostic bioinformatics principles with zero heart-specific favoritism**.

## 1. Three General Bioinformatics Mechanisms for High-MT Parenchymal Tissues

In this cohort, confirmed cardiomyocytes exhibit a median mitochondrial UMI fraction of **`10.8%`** (90th percentile **`23.2%`**, with **`15.2%`** exceeding the conventional `20%` MT cutoff), yet maintain a median nuclear complexity of **`2,690` detected nuclear genes** (higher than non-myocytes at `2,877` nuclear genes and `12.2%` median MT). Conventional pipelines fail in three ways that `scVerity` addresses universally:
1. **Intact-nuclear-complexity protection instead of rigid `MT < 20%` cutoffs**: hard `20%` MT filtering would discard `15.2%` of viable cardiomyocytes. Stage 1 & Stage 3 compare each high-MT population's nuclear detected-gene complexity against batch peers alongside endogenous parenchymal program retention—retaining `100%` of cells (`0` deleted) with zero magic gene-count thresholds.
2. **Nuclear-transcriptome (`non-MT`) depth normalization**: when mitochondrial RNA accounts for 50%–75% of total UMIs, total-UMI normalization compresses nuclear lineage transcript fractions 2–4× (causing total-UMI reference priors to collapse on many high-MT droplets, yielding `23.06%` initial directional accuracy). `scVerity` calibrates `SCTransform v2` depth covariates and CP10K markers on **nuclear (`non-MT`) UMI totals** and excludes `MT-*` from all `2,000` batch-aware HVGs (`mt_genes_in_hvg = 0`).
3. **Conserved chamber-specifying transcription factors + structural myosin dominance**: ventricular master transcription factors `IRX4` and `HEY2` (captured at 1–5 UMIs) specify ventricular chamber identity even in pre-isoform-switch cardiomyocytes expressing high basal `MYL7`/`MYL4` (> 100 UMIs). Combining chamber TF specificity (`IRX4`/`HEY2` vs. `NR2F2`/`PITX2`) with structural myosin ratios (`MYL2/MYL3/MYH7/FHL2` vs. `NPPA/MYL4/MYH6/MYL7`) and quantitative sarcomere-over-endothelial/stromal dominance separates atrial (`CL:0002129`) and ventricular (`CL:2000046`) myocytes while rejecting 1–3 UMI sarcomere soup in vascular droplets.

---

## 2. Unattended End-to-End Execution on Multi-Platform Ensembl `.h5ad`

Run `scverity annotate` directly on the blind Ensembl-indexed `.h5ad` without a preset `study.json`:

```bash
scverity annotate .scverity-runtime/data/cohorts/heart/input.h5ad \
  --reference .scverity-runtime/data/cohorts/heart/reference.tsv \
  --cluster-workers 16 \
  --output runs/heart
```

- **Stage 0 blind intake (`runs/heart/intake/study.json`)**: maps Ensembl IDs to canonical HGNC symbols and infers `tissue="heart"`, `anatomical_site="cardiac atrium, ventricle and myocardium"`, and `platform="Multi-platform scRNA-seq"`;
- **Cell conservation & nuclear HVG purity**: completes in **`2088.1 s` (`34.80 min`)**, retaining **`25,832 / 25,832`** cells (`deleted_cells = 0`, `dual_path_discrepancies = 0`, **`0`** `MT-*` genes in HVGs) and refining `16` initial clusters to `19` clusters.

```{figure} ../_static/figures/case3_heart_overview.png
:name: fig-en-case3-overview
:width: 100%
:align: center

Case 3 (human heart multi-platform cohort, 25,832 cells, `10x 3' v3` + `Smart-seq2`) end-to-end results: (left) Stage 3 final reviewed UMAP resolving atrial and ventricular cardiomyocytes, endocardial, coronary arterial, capillary, and venous endothelium, cardiac fibroblasts, pericytes, vascular smooth muscle, macrophages, and cardiac neurons; (center) measured mitochondrial UMI fraction vs. nuclear detected genes, illustrating intact high-MT cardiomyocytes above the conventional `20%` cutoff; (right) monotonic post-freeze `Cell Ontology` `is_a` stage progression (ACC rises from `23.06%` $\to$ `45.34%` $\to$ **`46.33%`**; Macro-F1 rises from `65.10%` $\to$ `66.98%` $\to$ **`70.10%`**).
```

Terminal cluster table (`scverity tui clusters --output runs/heart`) and major cell-type breakdown:

```text
========================================================================================
全部细胞簇演进总表 (共 19 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
1             9190  confirmed   cardiac endothelial cell (CL:0010008  A2M, F8, VWF, FABP5, TIMP3
2             7929  confirmed   regular atrial cardiac myocyte (CL:0  MYL6, MYL4, MIF, TNNI1, DYNLL1
5 split 2     2807  confirmed   pericyte (CL:0000669)                 RGS5, CD36, FRMD3, FABP4, ABCC9
11 split 2    1536  confirmed   fibroblast of cardiac tissue (CL:000  CDH19, CFD, NEGR1, FBLN2, FBLN5
7              790  confirmed   cardiac blood vessel endothelial cel  NPR3, SMOC1, PKHD1L1, CGNL1, PCDH7
8              727  confirmed   macrophage (CL:0000235)               CD163, CTSB, CST3, FMN1, NPC2
5 split 1      700  confirmed   vascular associated smooth muscle ce  PLA2G5, MYH11, CASQ2, EBF1, PDGFRB
10 split 2     460  confirmed   CD8-positive, alpha-beta cytotoxic T  CD2, BCL11B, CD44, TC2N, IL32
11 split 1     404  confirmed   fibroblast of cardiac tissue (CL:000  CDH19, NEGR1, CFD, COL15A1, GAS7
13             382  confirmed   ventricular cardiac muscle cell (CL:  S100A1, COX7A1, MYL2, DES, NRAP
4              198  confirmed   neutrophil (CL:0000775)               ADGRG3, G0S2, MCTP2, FCGR3B, AQP9
14             165  confirmed   erythroid lineage cell (CL:0000764)   HBA2, HBA1, HBB, ALAS2, SLC25A39
6              150  confirmed   mesothelial cell (CL:0000077)         PRG4, ITLN1, C3, PKHD1L1, MSLN
15              96  confirmed   regular atrial cardiac myocyte (CL:0  NPPA, MYL4, SLN, HAMP, MYBPHL
12              93  confirmed   cardiac neuron (CL:0010022)           NEGR1, LINC00486, CDH19, SCN7A, DST
0               64  confirmed   cardiac neuron (CL:0010022)           MTCO3P12, MTCO2P2, MTCO2P12, YWHAH, EIF4A2
9               56  confirmed   cardiac endothelial cell (CL:0010008  IGFBP2, CCDC144NL-AS1, IGF2BP1, HAPLN1, TSPAN13
10 split 1      50  confirmed   natural killer cell (CL:0000623)      KIR3DL2, ENSG00000229740, L3MBTL4, ENSG00000273112, LINGO2
3               35  confirmed   cardiac muscle cell (CL:0000746)      CADM2, PLP1, ATP8B4, NEGR1, CHL1
========================================================================================

Top reviewed cell types across 25,832 cells:
                                                n_cells  share_%
final_reviewed_label                                            
capillary endothelial cell                         4684    18.13
pericyte                                           2572     9.96
central memory CD4-positive, alpha-beta T cell     2564     9.93
endocardial cell                                   2447     9.47
endothelial cell of coronary artery                2105     8.15
fibroblast of cardiac tissue                       2029     7.85
vein endothelial cell                              1598     6.19
regular atrial cardiac myocyte                     1598     6.19
ventricular cardiac muscle cell                    1081     4.18
vascular associated smooth muscle cell              816     3.16
CD14-low, CD16-positive monocyte                    530     2.05
macrophage                                          466      1.8
class switched memory B cell                        452     1.75
meso-epithelial cell                                255     0.99
```

> **Note on orthogonal vascular axes in `Cell Ontology` (`cl.obo`)**: under `cardiac endothelial cell (CL:0010008)`, `cl.obo` currently defines endocardial (`CL:0002350`), coronary arterial (`CL:2000018`), and valve (`CL:4030033`) terms, **but defines no `cardiac capillary endothelial cell` or `cardiac vein endothelial cell` intersection term**. Consequently, when `scVerity` accurately identifies `CA4+/RGCC+/CD36+` `capillary endothelial cell (CL:0002144)` or `ACKR1+` `vein endothelial cell (CL:0002543)`, strict `equal_or_is_a_descendant` scoring against the organ-axis truth label `CL:0010008` counts those orthogonal vessel-bed calls as cross-branch mismatches. `scVerity` deliberately preserves true capillary/venous biology rather than introducing dataset-specific label overrides.

---

## 3. Three-Stage AI Judgment Basis (`judgment_basis`)

Verbatim Stage 1 cross-donor statistical summaries $\to$ Stage 2 tentative calls $\to$ Stage 3 Reviewer rationales and within-cluster member adjudications from `runs/heart/inspection.json`:

```text
=== Cluster 1 (9,190 cells across 6 donor(s)) ===
  [Stage 1 Evidence Summary] primary=endothelial cell | alt=endocardial cell
    interpretation: Do these cells represent generic vessel endothelium or endocardium? Strongest direct support for endothelial identity is donor-concordant RNA for vessel markers and higher VWF, CLDN5 and related genes within author-batch comparisons, plus five-donor higher end
  [Stage 2 Tentative Call  ] endothelial cell (CL:0000115) | status=Endothelial vessel RNA (PECAM1, VWF, EMCN): 9,152/9,190 assayed cells (detected in a majority). Cardiomyocyte sarcomere RNA (TNNT2, ACTC1, TTN): 4,277/9,190 assayed cells (detected in a minority). Exploratory author-batch pseudobulk, cluster 2 minus the remainder (5 donors; 9,018 cluster vs 16,401 remainder cells; physical capture unknown): 2,902 higher and 4,242 lower genes at 5% FDR. Higher in cluster 2: VWF (+3.5 log2FC, gene FDR 0.00287; 5/5 donors in that direction within author batch); Higher in cluster 2: CLDN5 (+3.92 log2FC, gene FDR 0.00315; 5/5 donors in that direction within author batch); Higher in the remainder: NCAM1 (-5.04 log2FC, gene FDR 0.000273; 5/5 donors in that direction within author batch); Higher in the remainder: GZMB (-8.77 log2FC, gene FDR 0.000439; 5/5 donors in that direction within author batch). ENSG00000226990 disagreed across RNA summaries: +3.88 log2FC versus -0.0372 donor-matched CP10k.
    rationale: Endothelial identity is supported by endothelial-vessel RNA in 9,152/9,190 cells and donor-concordant VWF and CLDN5 enrichment, whereas endocardial identity is not established by the largely endothelial and arterial/venous patterns and the atrial co-detection 
  [Stage 3 Final Judgment  ] cardiac endothelial cell (CL:0010008) | review_status=confirmed
    rationale: Endothelial-vessel RNA dominates (9,152/9,190) and donor-concordant VWF, CLDN5, PECAM1 and F8 mark the cluster, with endothelial markers on 8,746/8,746 KG positives. Arterial/venous and endocardial-like programs are heterogeneous child signatures; the atrial and mural co-detections are minority tails that do not overtu
    member_adjudication: target=CL:0002144 cells=1515 verdict=change | Capillary endothelial markers CA4, LPL, AQP1 and TCF15 are enriched in the disputed cells across 5/5 donors while opposing endocardial markers PLLP, ATP8A1, LINC02388 and THSD7A dr
    member_adjudication: target=CL:1000413 cells=189 verdict=change | Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors.

=== Cluster 2 (7,929 cells across 6 donor(s)) ===
  [Stage 1 Evidence Summary] primary=cardiac muscle cell | alt=lymphocyte
    interpretation: Is the same-barcode co-detection of atrial and keratin RNA a cardiomyocyte identity, or contamination of another lineage? Direct support for cardiac muscle comes from majority detection of atrial marker RNA and sarcomere RNA in the same cluster, donor-concorda
  [Stage 2 Tentative Call  ] cardiac muscle cell (CL:0000746) | status=Atrial cardiomyocyte RNA (NPPA, MYL7, MYL4): 7,850/7,929 assayed cells (detected in a majority). Cardiomyocyte sarcomere RNA (TNNT2, ACTC1, TTN): 7,828/7,929 assayed cells (detected in a majority). Cosine-specificity and detection-rate markers (7,929 cluster vs 17,903 remainder cells; 2 paired donors): TNNI1 (COSG 0.91, 99% vs 18% cells, log2FC +4.9, 2/2 donors), EEF1A2 (COSG 0.84, 90% vs 10% cells, log2FC +3.6, 2/2 donors), FBN2 (COSG 0.83, 83% vs 6% cells, log2FC +5.3, 2/2 donors), TNNT2 (COSG 0.82, 98% vs 36% cells, log2FC +3.4, 2/2 donors), PFKP (COSG 0.81, 89% vs 17% cells, log2FC +3.2, 2/2 donors), ENSG00000286600 (COSG 0.80, 88% vs 10% cells, log2FC +3.3, 2/2 donors). Versus closest neighbor cluster 12 (7,929 vs 35 cells; within cohort scope): PHPT1 (COSG 0.96, 97% vs 86% cells, log2FC +0.7), CYCS (COSG 0.95, 96% vs 86% cells, log2FC +0.8), CIRBP (COSG 0.95, 95% vs 83% cells, log2FC +0.4), ATP5PO (COSG 0.94, 95% vs 74% cells, log2FC +1.0).
    rationale: Cardiac-muscle identity outranks the lymphocyte alternative because 7,850/7,929 cells detect atrial cardiomyocyte RNA and donor-concordant TNNI1 and TNNT2 mark the cluster; the keratin co-detection is not a measured T-cell program.
  [Stage 3 Final Judgment  ] regular atrial cardiac myocyte (CL:0002129) | review_status=confirmed
    rationale: Atrial cardiomyocyte RNA (7,850/7,929) and sarcomere RNA (7,828/7,929) are dominant, supported by donor-concordant TNNI1, TNNT2 and NKX2-5 against the endothelial sibling comparator. The keratin co-detection and small adipose-like or lymphocyte-like tails are minority or ambient signals rather than a competing lineage.
    member_adjudication: target=CL:1000413 cells=189 verdict=change | Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors.
    member_adjudication: target=CL:2000046 cells=178 verdict=unresolved | Ventricular cardiac muscle cell versus class switched memory B cell is based on one donor with 146/178 rival-marker co-detections and a 0.47 library-size ratio, favoring an additiv

=== Cluster 5 split 2 (2,807 cells across 6 donor(s)) ===
  [Stage 1 Evidence Summary] primary=pericyte | alt=vascular associated smooth muscle cell
    interpretation: Are these mainly pericytes or contractile vascular smooth muscle? Strong support for pericyte identity is donor-concordant higher mural markers such as NOTCH3 and PDGFRB, broad mural-program detection, and higher RGS5/PDGFRB co-detection than the remainder. Co
  [Stage 2 Tentative Call  ] pericyte (CL:0000669) | status=Within the 3,496 jointly assayed cells with Vascular mural and smooth muscle RNA, Pericyte mural RNA alone in 1,748, Smooth muscle contractile RNA (LMOD1) alone in 49, both in 1,695. Cosine-specificity and detection-rate markers (3,507 cluster vs 22,325 remainder cells; 5 paired donors): CARMN (COSG 0.88, 91% vs 8% cells, log2FC +5.6, 5/5 donors), NOTCH3 (COSG 0.87, 92% vs 10% cells, log2FC +4.9, 5/5 donors), NDUFA4L2 (COSG 0.85, 93% vs 8% cells, log2FC +5.1, 5/5 donors), PDGFRB (COSG 0.85, 95% vs 9% cells, log2FC +4.6, 5/5 donors), EGFLAM (COSG 0.85, 82% vs 2% cells, log2FC +6.0, 5/5 donors), AGT (COSG 0.84, 89% vs 8% cells, log2FC +5.2, 5/5 donors).
    rationale: Pericyte identity is favored over a single contractile smooth-muscle identity by broad pericyte-mural RNA and donor-concordant NOTCH3 and PDGFRB, but the mural panel shows 1,748 pericyte-only, 49 smooth-muscle-only and 1,695 both calls, so the cluster is a mix
  [Stage 3 Final Judgment  ] pericyte (CL:0000669) | review_status=confirmed
    rationale: Pericyte identity is supported by RGS5/ABCC9/KCNJ8 and colocalization with PDGFRB/DLC1/NOTCH3 in most cells, exceeding vascular smooth muscle cell (MYH11/TAGLN) and the endothelial alternative. Minor endothelial/fibroblast co-detection and a small smooth-muscle subtype remain unresolved.
    member_adjudication: target=CL:1000413 cells=83 verdict=change | The disputed capillary-endothelial calls express artery-endothelial markers GJA5, HEY1, SEMA3G and ARGLU1 and lack capillary markers CA4, RGCC and CD36, with +85.8 pp advantage and
    member_adjudication: target=CL:0002350 cells=73 verdict=change | Disputed capillary-endothelial calls show endocardial markers NOTCH4, PRKCE, TRIO and IGF1R and lower CA4, BRK1, SAP18 and TUBB2A, with leave-one-donor-out advantage +30.9 pp and 4

=== Cluster 11 split 2 (1,536 cells across 5 donor(s)) ===
  [Stage 1 Evidence Summary] primary=Fibroblast of cardiac tissue | alt=Vascular associated smooth muscle cell
    interpretation: Is this a cardiac fibroblast population or a vascular mural/smooth muscle population? Fibroblast-specific ECM RNA alone is 1,017 of 1,940 versus cardiac muscle-only 72 and both 756; against matched cluster 2, fibroblast-only is higher (+59.2 pp, 4/4 donors) wh
  [Stage 2 Tentative Call  ] fibroblast of cardiac tissue (CL:0002548) | status=RNA patterns: cardiac muscle cell (TNNT2 or ACTC1 with TTN or RYR2) vs fibroblast (COL1A1 or COL1A2 with DCN or LUM). Within this cluster (1,940 barcodes jointly assayed): cardiac muscle cell only 72; fibroblast only 1,017; both 756; neither 95. Versus cluster 2 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: cardiac muscle cell only 72/1,931 vs 3,221/8,961, equal-donor -20.8 pp (of 4 donors: 0 higher, 4 lower, 0 tied); fibroblast only 1,010/1,931 vs 31/8,961, equal-donor +59.2 pp (of 4 donors: 4 higher, 0 lower, 0 tied); both 755/1,931 vs 35/8,961; neither 94/1,931 vs 5,674/8,961. Cosine-specificity and detection-rate markers (1,940 cluster vs 23,892 remainder cells; 5 paired donors): CFD (COSG 0.89, 93% vs 11% cells, log2FC +8.1, 5/5 donors), NEGR1 (COSG 0.88, 94% vs 4% cells, log2FC +6.2, 5/5 donors), CDH19 (COSG 0.88, 94% vs 2% cells, log2FC +5.7, 5/5 donors), PRELP (COSG 0.86, 95% vs 5% cells, log2FC +5.8, 5/5 donors), ABCA6 (COSG 0.86, 94% vs 5% cells, log2FC +5.5, 5/5 donors), ABCA8 (COSG 0.84, 98% vs 10% cells, log2FC +5.4, 5/5 donors).
    rationale: Fibroblast-only ECM RNA is 1,017 of 1,940 versus 72 cardiac-muscle-only and 756 both, and exceeds matched cluster 2 by +59.2 percentage points in 4/4 donors, with CFD, NEGR1, CDH19 and PRELP supporting cardiac fibroblast rather than a vascular mural or smooth-
  [Stage 3 Final Judgment  ] fibroblast of cardiac tissue (CL:0002548) | review_status=confirmed
    rationale: Fibroblast support is broad and donor-replicated: 1,504/1,536 ECM-fibroblast positives, 628/1,536 canonical fibroblast marker positives across 5/5 donors, 1,449/1,469 positives with lineage markers, and fibroblast-only RNA far exceeding cardiac-muscle-only RNA. Ventricular/atrial cardiomyocyte transcripts and endotheli
    member_adjudication: target=CL:0000669 cells=38 verdict=change | The disputed vascular-associated smooth-muscle calls show pericyte markers PLXDC1 and ISG15 with lower smooth-muscle ITGA8, PLN and CNN1, +67.5 pp advantage and 4/4 donors favoring
    member_adjudication: target=CL:0000057 cells=29 verdict=change | Fibroblast identity is favored by ACTA2/COL1A1/COL1A2/DCN in 3/3 donors (+62.0 pp cross-fitted, +45.8 pp unused-gene shift) over kidney interstitial fibroblast, whose markers KIAA1

=== Cluster 7 (790 cells across 6 donor(s)) ===
  [Stage 1 Evidence Summary] primary=endothelial cell | alt=endocardial cell
    interpretation: Is this a blood-vessel endothelial population or endocardium? Strongest support for an endothelial identity comes from broad vessel endothelial RNA, donor-concordant higher EMCN and PECAM1 within batch, and a blood-vessel versus lymphatic pattern in most PECAM
  [Stage 2 Tentative Call  ] blood vessel endothelial cell (CL:0000071) | status=RNA patterns: blood vessel endothelial cell (VWF with EMCN or PLVAP or KDR) vs lymphatic vessel endothelial cell (PROX1 with FLT4 or PDPN or CCL21). Within this cluster (785 PECAM1- or CDH5-expressing barcodes jointly assayed): blood vessel endothelial cell only 617; lymphatic vessel endothelial cell only 1; both 8; neither 159. Joint panel coverage: 790/790 cluster barcodes before conditioning. No matched RNA comparator reported. Exploratory author-batch pseudobulk, cluster 7 minus the remainder (3 donors; 771 cluster vs 12,573 remainder cells; physical capture unknown): 1,169 higher and 2,668 lower genes at 5% FDR. Higher in cluster 7: EMCN (+1.95 log2FC, gene FDR 0.000787; 3/3 donors in that direction within author batch); Higher in cluster 7: PECAM1 (+1.17 log2FC, gene FDR 0.00819; 3/3 donors in that direction within author batch); Higher in the remainder: S100A8 (-6.84 log2FC, gene FDR 4.18e-06; 3/3 donors in that direction within author batch); Higher in the remainder: NOTCH3 (-6.11 log2FC, gene FDR 4.18e-06; 3/3 donors in that direction within author batch).
    rationale: Blood-vessel endothelial identity is favored over endocardium by a blood-vessel endothelial pattern in 617 versus 1 lymphatic-only among 785 PECAM1- or CDH5-expressing cells and donor-concordant EMCN and PECAM1 enrichment, although the NPR3, PCDH15 and LEPR no
  [Stage 3 Final Judgment  ] cardiac blood vessel endothelial cell (CL:0010006) | review_status=confirmed
    rationale: Blood-vessel endothelial RNA predominates over lymphatic endothelial RNA (617 vs 1 of 785 PECAM1/CDH5-positive barcodes), with donor-concordant EMCN and PECAM1 enrichment. Endocardial and capillary markers are co-detected, and endothelial–mural co-detection leaves a technical or specialized-state tail unresolved.
    member_adjudication: target=CL:1000413 cells=540 verdict=change | Endothelial cell of artery markers HEY1, SEMA3G, IGFBP3, FBLN5 and SOX17 are enriched while endocardial CA4, RGS5 and PROX1 are lost, supported by 5/5 donors.
    member_adjudication: target=CL:0002543 cells=415 verdict=change | Vein endothelial markers ACKR1, PLAT, TGFBR3 and TFPI are strongly enriched while endocardial BTNL9, GPIHBP1, CD300LG and TNNT3 are lost across 5/5 donors.
```

---

## 4. Falsifiable Unresolved & Transitional Hypotheses (`unresolved-hypotheses.json`)

At Stage 3 freeze, `scVerity` surfaces **`16` falsifiable hypotheses covering `8,167` cells** across mural pericyte–VSMC continua, arterio-capillary-venous endothelial zonation, monocyte–macrophage transitions, and contested droplet members:

```text
Schema: SCVERITY_UNRESOLVED_HYPOTHESES_V1 | Total hypotheses: 16 | Unresolved cells covered: 8,167

* None [transitional_continuum] clusters=11 split 2,14,2,5 split 1,5 split 2 cells=2,065
  question: Transitional continuum between pericyte and vascular associated smooth muscle cell within mural cell?
    - : pericyte (CL:0000669) [commit_pole_a] markers=[RGS5, NOTCH3, KCNJ8, ABCC9, HIGD1B]
    - : vascular associated smooth muscle cell (CL:0000359) [commit_pole_b] markers=[MYH11, CNN1, PLN, ACTG2, LMOD1]
    - : mural cell (CL:0008034) [shared_parent_continuum] markers=[RGS5, NOTCH3, KCNJ8, ABCC9, MYH11]

* None [transitional_continuum] clusters=2,8 cells=318
  question: Transitional continuum between monocyte and macrophage within mononuclear phagocyte?
    - : monocyte (CL:0000576) [commit_pole_a] markers=[CD14, FCN1, S100A8, S100A9, S100A12]
    - : macrophage (CL:0000235) [commit_pole_b] markers=[C1QA, C1QB, C1QC, MRC1, CD163]
    - : mononuclear phagocyte (CL:0000113) [shared_parent_continuum] markers=[CD14, FCN1, S100A8, S100A9, C1QA]

* None [transitional_continuum] clusters=8 cells=48
  question: Transitional continuum between macrophage and conventional dendritic cell within mononuclear phagocyte?
    - : macrophage (CL:0000235) [commit_pole_a] markers=[C1QA, C1QB, C1QC, MRC1, CD163]
    - : conventional dendritic cell (CL:0000990) [commit_pole_b] markers=[CD1C, FCER1A, CLEC10A, CD1E, PKIB]
    - : mononuclear phagocyte (CL:0000113) [shared_parent_continuum] markers=[C1QA, C1QB, C1QC, MRC1, CD1C]

* None [transitional_continuum] clusters=1,14,2,4,5 split 2,7,9 cells=1,540
  question: Transitional continuum between endothelial cell of artery and capillary endothelial cell within blood vessel endothelial cell?
    - : endothelial cell of artery (CL:1000413) [commit_pole_a] markers=[GJA5, SEMA3G, BMX, DKK2, HEY1]
    - : capillary endothelial cell (CL:0002144) [commit_pole_b] markers=[CA4, RGCC, FCN3, BTNL9, CD36]
    - : blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] markers=[GJA5, SEMA3G, BMX, DKK2, CA4]

* None [transitional_continuum] clusters=1,2,5 split 2,7,9 cells=360
  question: Transitional continuum between vein endothelial cell and capillary endothelial cell within blood vessel endothelial cell?
    - : vein endothelial cell (CL:0002543) [commit_pole_a] markers=[ACKR1, SELE, VCAM1, NR2F2, CPE]
    - : capillary endothelial cell (CL:0002144) [commit_pole_b] markers=[CA4, RGCC, FCN3, BTNL9, CD36]
    - : blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] markers=[ACKR1, SELE, VCAM1, NR2F2, CA4]

* None [transitional_continuum] clusters=11 split 1,11 split 2,2,5 split 2 cells=451
  question: Transitional continuum between fibroblast and myofibroblast cell within connective tissue cell?
    - : fibroblast (CL:0000057) [commit_pole_a] markers=[DCN, LUM, PDGFRA, FBLN1, CFD]
    - : myofibroblast cell (CL:0000186) [commit_pole_b] markers=[ACTA2, TAGLN, POSTN, CTHRC1, COL11A1]
    - : connective tissue cell (CL:0002320) [shared_parent_continuum] markers=[DCN, LUM, PDGFRA, FBLN1, ACTA2]
```

---

## 5. Chronological Invocation Trajectory (`trajectory.json`)

Running `scverity tui trajectory --output runs/heart` prints the complete chronological trace across Stage 0 Ensembl intake, `scManifold` projection, nuclear-library `SCTransform v2`, Stage 1–3 bioinformatic measurements, `Split` trials, and every `HTTP 200` LLM request:

```text
Schema: SCVERITY_INVOCATION_TRAJECTORY_V1 | Total chronological steps: 125
LLM HTTP 200 requests: 54/54 (Stage 1=2, Stage 2=14, Stage 3=38) | Prompt tokens=401,208, Completion tokens=28,741, Total=429,949
Structural trials: Split=3 (accepted=3), Merge=0 (accepted=0), Rollbacks=0
------------------------------------------------------------------------------------------------
  #01 [Stage 0  ] Intake Agent             | Standardized 25832 cells × None features (counts=X, tissue=heart, platform=Multi-platform sc
  #02 [Stage 0  ] Admission Guard          | Projected working count matrix with author_labels_read=False and query-source-excluded Cell 
  #03 [Provider ] scManifold Provider V3   | Computed scverity-scmanifold-provider-v3 (epoch7-full39) posterior across 25832 cells × 203 
  #04 [Stage 1  ] Bioinformatics Engine    | Fitted nuclear-library SCTransform v2 (2000 HVGs, integration=auto), selected stable Leiden 
  #05 [Stage 1  ] Bioinformatics Engine    | Computed within-stratum 3-MAD QC, COSG specific markers, donor-paired edgeR-QLF/fgsea (estim
  #06 [Stage 1  ] Analyst LLM              | Synthesized biological evidence summary for scope=None (HTTP 200).
  #07 [Stage 1  ] Analyst LLM              | Synthesized biological evidence summary for scope=None (HTTP 200).
  #08 [Stage 2  ] Decision LLM             | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #09 [Stage 2  ] Decision LLM             | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #10 [Stage 2  ] Decision LLM             | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #11 [Stage 2  ] Decision LLM             | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #12 [Stage 2  ] Decision LLM             | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  ... (103 intermediate Stage 2/3 request & measurement steps omitted; full trace in trajectory.json) ...
  #116 [Stage 3  ] Stage 3 Bioinformatics E | event=direct measurement, scope=['11 split 2', '5 split 2']
  #117 [Stage 3  ] Stage 3 Bioinformatics E | event=direct measurement, scope=['11 split 1', '5 split 2']
  #118 [Stage 3  ] Reviewer LLM             | event=names, scope=['5 split 2'], HTTP 200
  #119 [Stage 3  ] Reviewer LLM             | event=names, scope=['11 split 2', '11 split 1'], HTTP 200
  #120 [Stage 3  ] Stage 3 Bioinformatics E | event=member-contrasts
  #121 [Stage 3  ] Stage 3 Bioinformatics E | event=member-contrasts
  #122 [Stage 3  ] Reviewer LLM             | event=members, scope=['10 split 2', '5 split 2'], HTTP 200
  #123 [Stage 3  ] Stage 3 Bioinformatics E | event=organ-compatibility-reconciliation
  #124 [Stage 3  ] Stage 3 Bioinformatics E | event=unresolved-phenotypes
  #125 [Stage 3  ] Hypothesis Distiller     | Emitted 16 falsifiable unresolved hypotheses covering 8167 cells ({'transitional_continuum':
```
