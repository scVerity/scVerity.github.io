# Case 1: Adult Pancreatic Islets — Ambient RNA Deconfounding & Ultra-Rare Cell Recall

Baron *et al.* adult human pancreatic islets (`8,569` cells across 4 donors and 12 `inDrop` libraries) illustrate two classic challenges in routine single-cell annotation: (1) high-abundance exocrine enzymes (`PRSS1/CTRB1`) and endocrine hormones (`INS/GCG`) bleed into ambient RNA across droplets; and (2) ultra-rare **Schwann cells** and **pancreatic $\varepsilon$ cells** (roughly a dozen cells in the entire dataset) sit embedded inside larger neighboring clusters where cluster-level majority voting erases them.

## 1. Download Data and Run Annotation

```bash
scverity assets pull --cohort baron

scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 16 \
  --output runs/baron

scverity tui clusters --output runs/baron
```

Cluster summary table from `scverity tui clusters --output runs/baron` (13 baseline clusters):

```text
========================================================================================
全部细胞簇演进总表 (共 13 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
6             1733  confirmed   pancreatic A cell (CL:0000171)        GCG, GC, CLU, IRX2, TMEM176B
1             1577  confirmed   type B pancreatic cell (CL:0000169)   IAPP, HADH, PCSK1, INS, TIMP2
0             1170  confirmed   pancreatic acinar cell (CL:0002064)   CTRB2, CTRB1, PRSS2, PRSS1, SPINK1
3              930  confirmed   type B pancreatic cell (CL:0000169)   IAPP, HADH, INS, ADCYAP1, IGF2
5              887  confirmed   pancreatic ductal cell (CL:0002079)   SERPINA1, TINAGL1, KRT19, PMEPA1, FLNA
2              600  confirmed   pancreatic D cell (CL:0000173)        RBP4, SST, PCSK1, LEPR, DHRS2
11             594  confirmed   pancreatic A cell (CL:0000171)        TM4SF4, GCG, SERPINA1, GC, CRYBA2
4              466  confirmed   pancreatic stellate cell (CL:0002410  COL6A2, IGFBP4, C11orf96, PDGFRB, SPARC
7              259  confirmed   pancreatic PP cell (CL:0002275)       PPY, DPYSL3, PRSS23, PLEKHB1, PPY2P
8              251  confirmed   blood vessel endothelial cell (CL:00  ENG, PLVAP, IFITM3, SPARC, PXDN
9               63  confirmed   macrophage (CL:0000235)               TYROBP, LCP1, CD53, ACP5, SPI1
10              27  confirmed   mast cell (CL:0000097)                TPSAB1, TPSB2, GATA2, CPA3, KIT
12              12  confirmed   pancreatic acinar cell (CL:0002064)   REG3A, FEV, PLVAP, MAFA, PCSK2
========================================================================================
```

## 2. UMAP Progression, Ultra-Rare Recall & Open Transitional Hypotheses

```{figure} ../_static/figures/case1_baron_inrun.png
:name: fig-en-baron-inrun
:alt: Baron adult pancreatic islets initial unsupervised clusters UMAP, final Cell Ontology annotation UMAP, and lineage marker dotplot
:width: 100%
:align: center

Baron adult pancreatic islets walkthrough: (A) initial unsupervised baseline clusters (`C0–C12`); (B) final `scVerity` `Cell Ontology` annotation UMAP (outlined points highlight single-cell recalled PP cells, $\varepsilon$ cells, and Schwann cells); (C) endocrine, exocrine, and ultra-rare glial (`SOX10/PLP1`) & $\varepsilon$-cell (`GHRL`) marker verification.
```

1. **Single-cell recall of ultra-rare populations inside larger clusters**: Stromal cluster `C4` (`466` cells) predominantly expresses `PDGFRB/COL6A2` and is annotated as **pancreatic stellate cell** (`CL:0002410`). Rather than painting the entire cluster uniformly, `scVerity` detects an embedded neural-crest glial subpopulation co-expressing `SOX10/PLP1/S100B/NGFR` across donors, recalling **12 Schwann cells** (`CL:0002573`) alongside **15 `GHRL+` pancreatic $\varepsilon$ cells** (`CL:0005019`).
2. **Ambient hormone and enzyme deconfounding**: Even though ambient `INS`, `GCG`, and exocrine transcripts appear across droplets (faint dots in columns 1–2 of Panel **C**), combining exclusive multi-gene lineage programs with `DecontX` contamination estimates cleanly separates $\alpha$, $\beta$, $\delta$, `PP` (`CL:0002275`), acinar (`CL:0002064`), and ductal (`CL:0002079`) populations.
3. **Preserving microvascular and stromal continua**: Running `scverity tui hypotheses --output runs/baron` prints 5 structured `transitional_continuum` hypotheses (209 clean singlets) spanning mural pericyte–smooth muscle, monocyte–macrophage, arterio/veno–capillary zonation, and fibroblast–myofibroblast axes:

```text
====================================================================================
[scVerity · Stage 3 Open Hypotheses] 共 5 项可证伪未决/过渡态假设 (覆盖 209 个细胞)
------------------------------------------------------------------------------------
  * HYP-001-mural_pericyte_vsmc_continuu [transitional_continuum] clusters=4 cells=5
    问题: Transitional continuum between pericyte and vascular associated smooth muscle cell within mural cell?
    证据: 5 clean singlets co-express multi-gene pericyte (CL:0000669) and vascular associated smooth muscle cell (CL:0000359) programs at balanced activity within single-cell UMI budget (shared parent mural cell, CL:0008034).
      - H1: pericyte (CL:0000669) [commit_pole_a] [markers: RGS5, NOTCH3, KCNJ8, ABCC9, HIGD1B]
      - H2: vascular associated smooth muscle cell (CL:0000359) [commit_pole_b] [markers: MYH11, CNN1, PLN, ACTG2, LMOD1]
      - H3: mural cell (CL:0008034) [shared_parent_continuum] [markers: RGS5, NOTCH3, KCNJ8, ABCC9, MYH11]
  * HYP-002-monocyte_macrophage_differen [transitional_continuum] clusters=9 cells=22
    问题: Transitional continuum between monocyte and macrophage within mononuclear phagocyte?
    证据: 22 clean singlets co-express multi-gene monocyte (CL:0000576) and macrophage (CL:0000235) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
      - H1: monocyte (CL:0000576) [commit_pole_a] [markers: CD14, FCN1, S100A8, S100A9, S100A12]
      - H2: macrophage (CL:0000235) [commit_pole_b] [markers: C1QA, C1QB, C1QC, MRC1, CD163]
      - H3: mononuclear phagocyte (CL:0000113) [shared_parent_continuum] [markers: CD14, FCN1, S100A8, S100A9, C1QA]
  * HYP-003-endothelial_arterio_capillar [transitional_continuum] clusters=8 cells=36
    问题: Transitional continuum between endothelial cell of artery and capillary endothelial cell within blood vessel endothelial cell?
    证据: 36 clean singlets co-express multi-gene endothelial cell of artery (CL:1000413) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
      - H1: endothelial cell of artery (CL:1000413) [commit_pole_a] [markers: GJA5, SEMA3G, BMX, DKK2, HEY1]
      - H2: capillary endothelial cell (CL:0002144) [commit_pole_b] [markers: CA4, RGCC, FCN3, BTNL9, CD36]
      - H3: blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] [markers: GJA5, SEMA3G, BMX, DKK2, CA4]
  * HYP-004-endothelial_veno_capillary_z [transitional_continuum] clusters=8 cells=6
    问题: Transitional continuum between vein endothelial cell and capillary endothelial cell within blood vessel endothelial cell?
    证据: 6 clean singlets co-express multi-gene vein endothelial cell (CL:0002543) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
      - H1: vein endothelial cell (CL:0002543) [commit_pole_a] [markers: ACKR1, SELE, VCAM1, NR2F2, CPE]
      - H2: capillary endothelial cell (CL:0002144) [commit_pole_b] [markers: CA4, RGCC, FCN3, BTNL9, CD36]
      - H3: blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] [markers: ACKR1, SELE, VCAM1, NR2F2, CA4]
  * HYP-005-fibroblast_myofibroblast_act [transitional_continuum] clusters=4,8 cells=140
    问题: Transitional continuum between fibroblast and myofibroblast cell within connective tissue cell?
    证据: 140 clean singlets co-express multi-gene fibroblast (CL:0000057) and myofibroblast cell (CL:0000186) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).
      - H1: fibroblast (CL:0000057) [commit_pole_a] [markers: DCN, LUM, PDGFRA, FBLN1, CFD]
      - H2: myofibroblast cell (CL:0000186) [commit_pole_b] [markers: ACTA2, TAGLN, POSTN, CTHRC1, COL11A1]
      - H3: connective tissue cell (CL:0002320) [shared_parent_continuum] [markers: DCN, LUM, PDGFRA, FBLN1, ACTA2]
------------------------------------------------------------------------------------
```

## 3. Accuracy Against Published Reference Labels

Score the exported annotations against the published reference labels along the `Cell Ontology` `is_a` hierarchy:

```bash
scverity score --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/scores.json
```

```{figure} ../_static/figures/case1_baron_eval.png
:name: fig-en-baron-eval
:alt: Baron adult pancreatic islets overall Directional ACC, Macro-F1, and per-cell-type F1 evaluation
:width: 100%
:align: center

Baron adult pancreatic islets evaluation (100% of 8,569 cells retained): (left) overall `Directional ACC` and `Macro-F1`; (right) per-cell-type `F1` across all 13 reference populations.
```

- Retaining 100% of all `8,569` cells, `scVerity` achieves **`95.2%` Directional ACC** and **`92.7%` Macro-F1**;
- Rare **Schwann cells** (`n=13`, F1 `96.0%`), **pancreatic PP cells** (`n=255`, F1 `97.1%`), and **pancreatic $\varepsilon$ cells** (`n=18`, F1 `84.8%`) are all recovered with high precision.

> **Next Step**: In [Downstream Analysis in Scanpy](../tutorials/06_custom_h5ad_and_scanpy.ipynb), we load `runs/baron/annotated.h5ad` directly into `Scanpy` for cell filtering and donor pseudobulk construction.
