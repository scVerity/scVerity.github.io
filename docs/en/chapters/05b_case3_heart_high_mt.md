# Adult Human Heart (Tabula Sapiens): High-MT Cardiomyocyte QC & Multi-Platform Annotation

Metabolically active parenchymal cells rich in oxidative-phosphorylation mitochondria—such as cardiomyocytes, renal proximal tubule cells, and hepatocytes—commonly exhibit 40%–75% mitochondrial UMI fractions in single-cell RNA-seq. In the multi-platform Tabula Sapiens adult human heart dataset (25,832 cells combining 10x Chromium 3' v3 and Smart-seq2 protocols with Ensembl gene IDs), applying a conventional `>20%` mitochondrial cutoff would discard intact cardiomyocytes, while high mitochondrial transcript abundance dilutes the relative fraction of nuclear lineage markers.

## 1. Download Data and Run Annotation

```bash
scverity assets pull --cohort heart

scverity annotate .scverity-runtime/data/cohorts/heart/input.h5ad \
  --cluster-workers 16 \
  --output runs/heart

scverity tui clusters --output runs/heart
```

`scverity tui clusters --output runs/heart` summarizes the 19 final clusters obtained after Stage 3 performs three donor-replicated subclustering steps on the 16 initial baseline clusters:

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
```

## 2. Tissue-Aware Mitochondrial QC and Vascular/Lymphoid Subclustering

```{figure} ../_static/figures/case3_heart_inrun.png
:name: fig-en-heart-inrun
:alt: Adult human heart initial 16-cluster UMAP, final 19-cluster UMAP, and high-MT cardiomyocyte nuclear gene complexity scatter plot
:width: 100%
:align: center

Adult human heart multi-platform analysis: (A) initial unsupervised 16-cluster UMAP (C0–C15); (B) final 19-cluster `scVerity` UMAP after three local subclustering steps resolving atrial vs. ventricular cardiomyocytes, vascular smooth muscle cells, and NK cells; (C) mitochondrial UMI fraction plotted against nuclear gene complexity $\log_{10}(\mathrm{Nuclear\ Genes\ Detected})$, illustrating intact nuclear transcript diversity in cardiomyocytes to the right of the 20% dashed line.
```

Panel **C** plots each cell's mitochondrial transcript fraction against its nuclear gene complexity $\log_{10}(\mathrm{Nuclear\ Genes\ Detected})$. Cardiomyocytes (red points) lie predominantly to the right of the 20% line—reaching 40%–75% mitochondrial UMI—yet maintain nuclear gene complexity comparable to non-myocyte populations, distinguishing intact oxidative cardiomyocytes from cytoplasm-depleted damaged droplets. Accounting for mitochondrial RNA dilution, `scVerity` separates **ventricular cardiac muscle cells** (`CL:2000046`, marked by *MYL2*, *MYL3*, *MYH7*, *IRX4*, and *HEY2*) from **regular atrial cardiac myocytes** (`CL:0002129`, marked by *NPPA*, *MYL7*, and *MYL4*).

Among vascular and immune populations, Stage 3 resolves two mixed baseline clusters via cross-donor differential testing on raw counts (Panel **B**): mural cluster C5 is split into 700 *MYH11*<sup>+</sup> vascular smooth muscle cells (`5 split 1`, `CL:0000359`) and 2,807 *RGS5*<sup>+</sup>/*ABCC9*<sup>+</sup> pericytes (`5 split 2`, `CL:0000669`), while cytotoxic lymphocyte cluster C10 is split into 50 TCR-negative natural killer (NK) cells (`10 split 1`, `CL:0000623`, expressing *KLRD1* and *KIR3DL2*) and 460 CD8<sup>+</sup> $\alpha\beta$ cytotoxic T cells (`10 split 2`). Running `scverity tui hypotheses --output runs/heart` further displays candidate hypotheses for mural pericyte–smooth muscle continua, arterio/veno–capillary endothelial zonation, and cardiomyocytes co-expressing atrial and ventricular sarcomere genes.

## 3. Comparison Against Tabula Sapiens Reference Labels

```bash
scverity score --cohort heart \
  --analysis runs/heart/analysis \
  --reference .scverity-runtime/data/cohorts/heart/reference.tsv \
  --output runs/heart/scores.json
```

```{figure} ../_static/figures/case3_heart_eval.png
:name: fig-en-heart-eval
:alt: Adult human heart overall ACC, Macro-F1, and major cell-type F1 evaluation
:width: 100%
:align: center

Adult human heart multi-platform evaluation (25,832 cells across 10x Chromium 3' v3 and Smart-seq2): (left) overall ACC and Macro-F1; (right) F1 scores across major reference cell types.
```

Across all 25,832 cells spanning 10x 3' v3 and Smart-seq2 without discarding high-mitochondrial cardiomyocytes, direct reference-label mapping evaluation—recognizing coronary arterial, capillary, venous, and endocardial endothelial predictions as valid finer vascular-bed subtypes of Tabula Sapiens `cardiac endothelial cell` while charging false positives strictly across all 22 cardiac reference classes—yields 68.2% overall ACC (+21.9 percentage points over disconnected single-axis Cell Ontology `is_a` scoring) and 52.6% unweighted Macro-F1 across the 22 classes. Major vascular, stromal, neural, and myeloid populations achieve high concordance, including cardiac endothelial cells ($n=10,092$, 95.7% F1), cardiac fibroblasts ($n=1,947$, 95.1%), erythrocytes (88.8%), pericytes ($n=2,029$, 86.3%), intrinsic cardiac neurons (86.3%), neutrophils (84.1%), macrophages (78.1%), vascular smooth muscle cells ($n=1,517$, 66.2%), and CD8<sup>+</sup> T cells (60.0%).
