# Articular Meniscus (Fu et al.): Dissociation Stress & Myeloid Subclustering

Dissociating dense fibrocartilage requires prolonged collagenase digestion. In the human knee articular meniscus atlas (Fu *et al.*, *eLife*, 2022; 34,962 cells), enzymatic digestion induces tissue-wide immediate-early and heat-shock gene expression (*FOS*, *JUN*, *HSPA1A*); moreover, articular chondrocytes are absent from blood- and viscus-centric reference datasets, while the tissue naturally harbors continuous vascular mural and mononuclear phagocyte gradients.

## 1. Download Data and Run Annotation

```bash
scverity assets pull --cohort meniscus

scverity annotate .scverity-runtime/data/cohorts/meniscus/input.h5ad \
  --cluster-workers 16 \
  --output runs/meniscus

scverity tui clusters --output runs/meniscus
```

`scverity tui clusters --output runs/meniscus` shows how Stage 3 refines the 10 initial baseline clusters into 11 clusters by subclustering mixed myeloid cluster C7 (`7 split 1` and `7 split 2`):

```text
========================================================================================
全部细胞簇演进总表 (共 11 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
0             8137  confirmed   chondrocyte (CL:0000138)              CHI3L1, C2orf40, GPX3, SERPINA1, CLU
3             6966  confirmed   fibroblast (CL:0000057)               COL1A1, COL3A1, COL5A1, COL6A3, COL5A2
4             5110  confirmed   vascular associated smooth muscle ce  ACTA2, TINAGL1, TAGLN, SPARCL1, C11orf96
5             3678  confirmed   blood vessel endothelial cell (CL:00  IFI27, GNG11, RAMP2, CD74, PECAM1
1             3234  confirmed   chondrocyte (CL:0000138)              DEFB1, SERPINA1, PRG4, CILP, PCOLCE2
2             2524  confirmed   chondrocyte (CL:0000138)              CILP, PCOLCE2, C2orf40, GPX3, FGFBP2
6             2378  confirmed   fibroblast (CL:0000057)               SERPINF1, CFD, CXCL12, SELENOP, MMP2
7 split 2     2154  confirmed   macrophage (CL:0000235)               C1QA, NPC2, RNASE1, C1QC, CTSB
8              372  confirmed   CD8-positive, alpha-beta T cell (CL:  CD52, IL32, CCL5, CD3D, TRAC
9              285  confirmed   fibroblast (CL:0000057)               ADAM12, CEP55, SAC3D1, HNRNPAB, ARL4A
7 split 1      124  confirmed   CD1c-positive myeloid dendritic cell  FCER1A, CD1C, IL1R2, CD1E, CLEC10A
========================================================================================
```

## 2. Chondrocyte Annotation Under Dissociation Stress and Myeloid Subclustering

```{figure} ../_static/figures/case2_meniscus_inrun.png
:name: fig-en-meniscus-inrun
:alt: Articular meniscus initial unsupervised clusters UMAP, final subclustered annotation UMAP, and matrix vs stress marker dotplot
:width: 100%
:align: center

Articular meniscus analysis: (A) initial unsupervised 10-cluster UMAP (C0–C9); (B) final `scVerity` Cell Ontology UMAP (annotating chondrocytes and fibroblasts, subclustering myeloid cluster C7 into CD1c<sup>+</sup> myeloid dendritic cells and macrophages, and marking the mural continuum as `unresolved`); (C) endogenous cartilage extracellular-matrix genes (*COMP*, *ACAN*, *PRG4*) and myeloid subclustering markers (*C1QA*, *CD1C*) amidst ubiquitous *FOS* and *HSPA1A* expression.
```

Columns 4–5 of Panel **C** show that *FOS* and *HSPA1A* are highly expressed across chondrocytes, fibroblasts, endothelial cells, and immune cells alike; filtering cells by a hard stress-score threshold would discard the majority of viable tissue cells. By controlling for acute dissociation-stress genes during kNN graph construction and differential testing—recording stress activity as a QC metric rather than letting it drive lineage calls—`scVerity` identifies three chondrocyte clusters (`chondrocyte`, `CL:0000138`) from their donor-replicated cartilage extracellular-matrix transcripts (*COMP*, *ACAN*, *PRG4*, *CILP*). Meanwhile, initial myeloid cluster C7 combines antigen-presenting dendritic cells with tissue macrophages; after verifying cross-donor separability on raw integer counts, Stage 3 splits C7 into 124 CD1c<sup>+</sup> myeloid dendritic cells (`7 split 1`, `CL:0002399`, expressing *CD1C*, *FCER1A*, *CLEC10A*) and 2,154 macrophages (`7 split 2`, `CL:0000235`, expressing *C1QA*, *C1QC*, *MRC1*).

Continuous microenvironmental gradients within the meniscus are likewise captured by `scverity tui hypotheses --output runs/meniscus`. The candidate hypotheses flagged for review—spanning the vascular mural pericyte–smooth muscle continuum (`HYP-001`), the infiltrating monocyte–macrophage continuum (`HYP-002`), the inner-to-outer zone fibroblast–chondrocyte spatial gradient (`HYP-006`), and *MKI67*<sup>+</sup>/*TOP2A*<sup>+</sup> mitotic leukocytes (`HYP-008`)—correspond directly to the composite or cell-cycle labels defined manually in Fu *et al.* (`PCL.1/2` pericyte-like mural cells, `Mac.Mo`, and `Cycling`).

## 3. Comparison Against Author Reference Labels

All 34,962 cells in the dataset are retained in `annotated.h5ad`. Among them, 27,953 cells carry unambiguous single-lineage reference labels in the original publication, whereas the remaining 7,009 cells carry composite cross-lineage (`PCL.1/2`, `Mac.Mo`) or cell-cycle-only (`Cycling`) author annotations that do not map to a single terminal Cell Ontology lineage:

```bash
scverity score --analysis runs/meniscus/analysis \
  --reference .scverity-runtime/data/cohorts/meniscus/reference.tsv \
  --output runs/meniscus/scores.json
```

```{figure} ../_static/figures/case2_meniscus_eval.png
:name: fig-en-meniscus-eval
:alt: Articular meniscus overall Directional ACC, Macro-F1, and per-cell-type F1 evaluation
:width: 100%
:align: center

Articular meniscus evaluation across 27,953 cells with single-lineage reference labels: (left) overall Directional ACC and Macro-F1; (right) per-class F1 scores.
```

Across the 27,953 single-lineage reference cells, `scVerity` achieves 86.7% Directional ACC and 74.4% Macro-F1, reaching 93.1% F1 on chondrocytes ($n=23,790$) and 92.0% F1 on subclustered dendritic cells, alongside high concordance on mast cells (100.0%), vascular endothelial cells (99.4%), and T cells (98.8%).
