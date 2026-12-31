# Adult Pancreatic Islets (Baron et al.): Ambient RNA Background & Within-Cluster Rare Subsets

The Baron *et al.* (*Cell Systems*, 2016) human pancreatic islet dataset profiles 8,569 cells across 4 donors and 12 inDrop libraries. It highlights two common challenges in secretory-tissue annotation: first, ultra-abundant endocrine hormones (*INS*, *GCG*, *SST*) and acinar digestive enzymes (*PRSS1*, *CTRB1*) contribute pervasive ambient RNA contamination across droplets; second, rare **Schwann cells** and **pancreatic $\varepsilon$ cells** (roughly a dozen cells each in the entire dataset) co-cluster within larger neighboring populations where standard cluster-level majority voting masks them.

## 1. Download Data and Run Annotation

Pull the dataset and run batch annotation:

```bash
scverity assets pull --cohort baron

scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 16 \
  --output runs/baron

scverity tui clusters --output runs/baron
```

`scverity tui clusters --output runs/baron` prints the summary table across the 13 baseline clusters (with the default bilingual table title line):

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

## 2. Endocrine/Exocrine Resolution, Within-Cluster Rare Subsets, and Vascular Continua

```{figure} ../_static/figures/case1_baron_inrun.png
:name: fig-en-baron-inrun
:alt: Baron adult pancreatic islets initial unsupervised clusters UMAP, final Cell Ontology annotation UMAP, and lineage marker dotplot
:width: 100%
:align: center

Baron adult pancreatic islets analysis: (A) initial unsupervised baseline clusters (C0–C12); (B) final `scVerity` Cell Ontology annotation UMAP (outlined points highlight pancreatic PP cells alongside within-cluster detected $\varepsilon$ cells and Schwann cells); (C) marker gene expression across endocrine, exocrine, glial (*SOX10*, *PLP1*), and $\varepsilon$-cell (*GHRL*) populations.
```

As shown in columns 1–2 of Panel **C**, low-level background detection of *INS*, *GCG*, and acinar protease transcripts is visible across non-endocrine clusters, consistent with ambient RNA release during islet dissociation. By combining multi-gene lineage signatures (*GCG* and *IRX2* in $\alpha$ cells; *INS*, *IAPP*, and *HADH* in $\beta$ cells; *SST* and *RBP4* in $\delta$ cells; *PPY* in cluster C7 PP cells; *PRSS1*, *CTRB1*, and *SPINK1* in acinar cells; *KRT19* in ductal epithelium) with DecontX cell-level contamination estimates, `scVerity` resolves all major endocrine and exocrine populations cleanly.

For low-frequency populations that do not form standalone baseline clusters, mesenchymal cluster C4 (466 cells, predominantly expressing *PDGFRB* and *COL6A2* as `pancreatic stellate cell`, `CL:0002410`) contains a small subset of cells co-expressing neural-crest glial markers (*SOX10*, *PLP1*, *S100B*, *NGFR*) across donors. Rather than assigning a single majority-vote label to the entire cluster, Stage 3 resolves these **12 Schwann cells** (`CL:0002573`) at single-cell resolution, and similarly identifies **15 *GHRL*<sup>+</sup> pancreatic $\varepsilon$ cells** (`CL:0005019`) along the endocrine cluster boundary (outlined points in Panel **B** and right columns of Panel **C**).

In parallel, running `scverity tui hypotheses --output runs/baron` lists 5 candidate `transitional_continuum` populations (209 QC-passing singlets) spanning vascular mural pericyte–smooth muscle transition (`HYP-001`), monocyte–macrophage differentiation (`HYP-002`), arterial/venous-to-capillary endothelial zonation (`HYP-003`, `HYP-004`), and fibroblast–myofibroblast activation (`HYP-005`):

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

## 3. Comparison Against Author Reference Labels

Evaluate the exported predictions against the published author annotations via the unified audited label-mapping table (`configs/benchmark/label_mapping.csv`, accepting exact biological matches and valid finer subtypes):

```bash
scverity score --cohort baron \
  --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/scores.json
```

```{figure} ../_static/figures/case1_baron_eval.png
:name: fig-en-baron-eval
:alt: Baron adult pancreatic islets overall ACC, Macro-F1, and per-cell-type F1 evaluation
:width: 100%
:align: center

Baron adult pancreatic islets evaluation across all 8,569 cells: (left) cohort-wide ACC and Macro-F1; (right) per-class F1 scores across all 13 reference cell populations.
```

Across all 8,569 profiled cells, `scVerity` reaches 95.2% ACC and 92.6% Macro-F1, recovering rare Schwann cells (reference $n=13$, F1 96.0%), pancreatic $\varepsilon$ cells ($n=18$, F1 84.8%), and pancreatic PP cells ($n=255$, F1 97.1%) in close agreement with the published annotations. In [Scanpy & Pseudobulk](../tutorials/06_custom_h5ad_and_scanpy.ipynb), we load `runs/baron/annotated.h5ad` directly into Scanpy to demonstrate QC-based subsetting and donor-level pseudobulk aggregation.
