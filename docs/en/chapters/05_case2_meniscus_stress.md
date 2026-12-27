# Case 2: Articular Meniscus — Dissociation Stress, Myeloid Split & Continua

Dense fibrocartilage requires prolonged collagenase digestion that triggers widespread **immediate-early and heat-shock stress** (`FOS/JUN/HSPA1A`) across the human knee articular meniscus dataset (Fu *et al.*, *eLife* 2022; `34,962` cells). At the same time, the tissue contains articular chondrocytes outside standard reference vocabularies alongside continuous mural (`PCL.1/2`) and mononuclear phagocyte (`Mac.Mo`) gradients.

## 1. Download Data and Run Annotation

```bash
scverity assets pull --cohort meniscus

scverity annotate .scverity-runtime/data/cohorts/meniscus/input.h5ad \
  --cluster-workers 16 \
  --output runs/meniscus

scverity tui clusters --output runs/meniscus
```

Cluster summary table from `scverity tui clusters --output runs/meniscus` (Stage 3 refines `10` initial clusters into `11` clusters by splitting a mixed myeloid cluster):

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

## 2. Stress Deconfounding, Myeloid Subcluster Split & Spatial Continua

```{figure} ../_static/figures/case2_meniscus_inrun.png
:name: fig-en-meniscus-inrun
:alt: Articular meniscus initial unsupervised clusters UMAP, final split annotation UMAP, and matrix under stress dotplot
:width: 100%
:align: center

Articular meniscus walkthrough: (A) initial unsupervised 10-cluster UMAP (`C0–C9`); (B) final `scVerity` `Cell Ontology` UMAP (identifying chondrocytes and fibroblasts, splitting myeloid cluster `C7` into `CD1c+ cDC2` and macrophages, and marking the mural continuum as `unresolved`); (C) endogenous cartilage matrix (`COMP/ACAN/PRG4`) and `C1QA`/`CD1C` split verification amidst ubiquitous `FOS/HSPA1A` stress.
```

1. **Orthogonal decoupling of dissociation stress from core chondrocyte identity**: As Panel **C** (columns 4–5) shows, `FOS` and `HSPA1A` are ubiquitous across cell types—hard stress filtering would discard most of the tissue. Decoupling the technical confounder vector $\mathcal{T}_{\mathrm{QC}}$ from the core lineage axis $\mathcal{L}_{\mathrm{CL}}$ allows `scVerity` to identify **chondrocytes** (`CL:0000138`) from intact `COMP/ACAN/PRG4` extracellular-matrix expression across donors.
2. **Closed-loop subcluster split separating `CD1c+` cDC2s from macrophages**: Initial cluster `C7` mixes antigen-presenting dendritic cells with tissue macrophages. Stage 3 verifies donor-replicated separability and splits `C7` into `124` **`CD1c+` myeloid dendritic cells** (`7 split 1`, `CL:0002399`, `CD1C/FCER1A/CLEC10A+`) and `2,154` **macrophages** (`7 split 2`, `CL:0000235`, `C1QA/C1QC/MRC1+`).
3. **Preserving continuous tissue gradients as open hypotheses**: Running `scverity tui hypotheses --output runs/meniscus` surfaces structured hypotheses matching the tissue's true continuous biology—including the pericyte $\leftrightarrow$ vascular smooth muscle mural continuum (`HYP-001`, corresponding to the authors' composite `PCL.1/2` label), the monocyte $\leftrightarrow$ macrophage continuum (`HYP-002`, matching `Mac.Mo`), the inner-to-outer zone fibroblast–chondrocyte gradient (`HYP-006`), and `MKI67/TOP2A+` mitotic leukocytes (`HYP-008`, matching `Cycling`).

## 3. Accuracy Against Published Reference Labels

All `34,962` working cells are retained in `annotated.h5ad`; `27,953` cells carry single-lineage reference labels (while the remaining `7,009` carry composite `PCL.1/2`, `Mac.Mo`, or `Cycling` author labels):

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

Articular meniscus evaluation (`27,953` single-lineage reference cells): (left) overall `Directional ACC` and `Macro-F1`; (right) per-cell-type `F1` scores.
```

- Retaining 100% of stressed cells, `scVerity` reaches **`86.7%` Directional ACC** and **`74.4%` Macro-F1**;
- **Chondrocytes** (`23,790` cells) achieve **`93.1%` F1** and split **dendritic cells** reach **`92.0%` F1**, alongside mast cells (`100.0%`), vascular endothelial cells (`99.4%`), and T cells (`98.8%`).
