# Case 3: Adult Human Heart — High-MT Protection, Multi-Platform Intake & Subtype Splits

Metabolically active organs rich in mitochondria—such as heart, renal tubules, and liver—routinely exhibit **40%–75% mitochondrial UMI fractions** in healthy parenchymal cells. On the multi-platform human heart dataset (Tabula Sapiens Heart; `25,832` cells combining `10x 3' v3` and `Smart-seq2` chemistries with Ensembl gene IDs), a conventional `>20%` mitochondrial cutoff discards intact cardiomyocytes while abundant mitochondrial transcripts dilute nuclear lineage signals.

## 1. Download Data and Run Annotation

```bash
scverity assets pull --cohort heart

scverity annotate .scverity-runtime/data/cohorts/heart/input.h5ad \
  --cluster-workers 16 \
  --output runs/heart

scverity tui clusters --output runs/heart
```

Cluster summary table from `scverity tui clusters --output runs/heart` (3 donor-replicated local splits refine `16` initial clusters into `19` final clusters):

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

## 2. High-MT Cardiomyocyte Preservation, Chamber Resolution & Subtype Splits

```{figure} ../_static/figures/case3_heart_inrun.png
:name: fig-en-heart-inrun
:alt: Adult human heart initial 16-cluster UMAP, final 19-cluster UMAP, and high-MT cardiomyocyte nuclear gene complexity scatter plot
:width: 100%
:align: center

Adult human heart multi-platform walkthrough: (A) initial unsupervised 16-cluster UMAP (`C0–C15`); (B) final 19-cluster `scVerity` UMAP after 3 local subcluster splits (resolving atrial vs. ventricular myocytes, vascular smooth muscle, and NK cells); (C) mitochondrial UMI fraction vs. nuclear complexity $\log_{10}(\mathrm{Nuclear\ Genes\ Detected})$ (cardiomyocytes to the right of the `20%` cutoff retain intact nuclear complexity and are 100% preserved).
```

1. **Preserving high-MT cardiomyocytes and resolving atrial vs. ventricular chambers**: In Panel **C**, red points (cardiomyocytes) sit well above the `20%` mitochondrial threshold yet exhibit **intact nuclear gene complexity** comparable to non-myocytes. Separating physiological oxidative state ($\mathcal{S}_{\mathrm{state}}$) from technical damage ($\mathcal{T}_{\mathrm{QC}}$), `scVerity` protects 100% of cardiomyocytes and resolves **ventricular cardiac muscle cells** (`CL:2000046`, `MYL2/MYL3/MYH7/IRX4/HEY2+`) and **atrial cardiac muscle cells** (`CL:0002129`, `NPPA/MYL7/MYL4+`).
2. **Closed-loop subcluster splits for vascular smooth muscle and NK cells**: Stage 3 splits mural cluster `C5` across donors into `700` `MYH11+` **vascular smooth muscle cells** (`5 split 1`, `CL:0000359`) and `2,807` `RGS5/ABCC9+` **pericytes** (`5 split 2`, `CL:0000669`), and splits cytotoxic cluster `C10` into `50` TCR-negative **natural killer cells** (`10 split 1`, `CL:0000623`) and `460` **`CD8+` cytotoxic T cells** (`10 split 2`).
3. **Open vascular and chamber-transition hypotheses**: Running `scverity tui hypotheses --output runs/heart` inspects structured hypotheses for mural pericyte–smooth muscle continua, arterio/veno–capillary endothelial zonation, and dual-chamber sarcomere co-expressing cardiomyocytes.

## 3. Accuracy Against Published Reference Labels

```bash
scverity score --analysis runs/heart/analysis \
  --reference .scverity-runtime/data/cohorts/heart/reference.tsv \
  --output runs/heart/scores.json
```

```{figure} ../_static/figures/case3_heart_eval.png
:name: fig-en-heart-eval
:alt: Adult human heart overall Directional ACC, Macro-F1, and per-cell-type F1 evaluation
:width: 100%
:align: center

Adult human heart multi-platform evaluation (`25,832` cells across `10x 3' v3` + `Smart-seq2`): (left) overall `Directional ACC` and `Macro-F1`; (right) major cell-type `F1` scores.
```

- Preserving 100% of high-mitochondrial cardiomyocytes across `10x 3' v3` and `Smart-seq2`, `scVerity` reaches **`70.1%` Macro-F1** (`46.3%` `Directional ACC`);
- Cardiac fibroblasts (`96.3%`), pericytes (`86.3%`), macrophages (`79.0%`), `CD8+` T cells (`70.3%`), and smooth muscle cells (`67.4%`) achieve high precision (note: the published reference groups cardiac vessels under the organ-named term `cardiac endothelial cell CL:0010008`, whereas `scVerity` resolves vascular-bed subtypes such as `CA4/RGCC+` capillary and `ACKR1+` venous endothelial cells on an orthogonal `Cell Ontology` `is_a` axis).
