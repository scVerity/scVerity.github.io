# Case 2: Articular Meniscus — Dissociation Stress, Myeloid Split & Continua

Dense fibrocartilage requires prolonged collagenase digestion that triggers **immediate-early (`FOS/JUN`) and heat-shock (`HSPA1A`) responses in >85% of cells**. In human articular meniscus (Fu *et al.*, *eLife* 2022; `34,962` cells), **`scManifold`** (`scVerity`'s built-in pretrained pan-organ human whole-transcriptome reference classifier) also lacks a native chondrocyte class among its `201` canonical `Cell Ontology` terms (`12.4%` initial prior accuracy), while thousands of vascular mural (`PCL.1/2`) and myeloid (`Mac.Mo`) cells span continuous biological transitions.

## 1. Download Data and Run Annotation

Reproduce the full 34,962-cell run (~9.6 minutes):

```bash
scverity assets pull --cohort meniscus

scverity annotate .scverity-runtime/data/cohorts/meniscus/input.h5ad \
  --cluster-workers 16 \
  --output runs/meniscus

scverity tui clusters --output runs/meniscus
```

Stage 3 automatically splits the mixed myeloid cluster, updating the partition from `10` initial clusters to `11` final clusters (`Status = confirmed` denotes verified single-lineage cluster identities, while individual cells spanning genuine transition continua or cycling states are marked `unresolved` in `adata.obs["annotation_status"]` and summarized as competing hypotheses below):

```text
========================================================================================
Final Cluster Summary Table (11 clusters)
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

## 2. Three-Stage Biological Walkthrough

```{figure} ../_static/figures/case2_meniscus_inrun.png
:name: fig-en-meniscus-inrun
:width: 100%
:align: center

Articular meniscus progression: (A) Stage 1 initial 10 clusters and `scManifold` reference prior UMAP (chondrocytes fall into fibroblast fallback priors; myeloid `C7` mixes cDC2 and macrophages); (B) Stage 3 final UMAP (chondrocytes restored, `C7` split into `CD1c+ cDC2` + macrophages, and mural continuum flagged `unresolved`); (C) `COMP/ACAN/PRG4` matrix retention under ubiquitous `FOS/HSPA1A` stress plus `C1QA`/`CD1C` split markers.
```

### Highlight 1: Recovering Reference-Uncovered Chondrocytes Under Heavy Dissociation Stress (`Clusters 0–2`)

As Panel **C** (columns 4–5) shows, `FOS` and `HSPA1A` are high across almost every population—filtering stressed cells would discard most of the tissue. By quantifying stress with `UCell` (rank-based gene-signature scoring) and masking stress genes from marker competition, `scVerity` detects intact `COMP/ACAN/PRELP/PRG4` chondrocyte matrix co-expression in `7,053 / 8,137` cells across 8/8 donors in cluster `0`, recovering **chondrocyte (`CL:0000138`)** while rejecting spurious `FOS`-driven sub-splits in Stage 3:

```text
Stage 1 (Evidence Summary) | chondrocyte vs. fibroblast
  Does the chondrocyte pattern or a fibroblast identity better explain cluster 1? The strongest direct evidence for chondrocyte is the same-barcode chondrocyte versus pericyte pattern: chondrocyte-only barcodes predominate (7,053 of 8,137), are higher than in cluster 5 in six of six donors, and 6,561 callable barcodes carry the exclusive chondrocyte pattern against the reference rival in eight donors. Counterevidence is the fibroblast program: extracellular-matrix fibroblast RNA is detected in nearly all cells, and the provider reference favors fibroblast of cardiac tissue. Local comparison with cluster 7 supports a matrix-producing target over a CFD/SERPINF1/CXCL12 neighbor program, but does not settle this lineage. The stress load is high, yet stress-disjoint lineage RNA persists in almost all cells, so it is a state rather than grounds for deleting them.

Stage 2 (Initial Call)     | chondrocyte (CL:0000138)
  The chondrocyte pattern is supported over fibroblast by exclusive chondrocyte detection in 7,053/8,137 barcodes and in 6,561/7,471 callable barcodes with 8/8 same-barcode donor wins (0 rival), whereas the fibroblast reference calls are not accompanied by a fibroblast-specific direct opponent after the chondrocyte pattern.

Stage 3 (Final Verdict)    | chondrocyte (CL:0000138)
  Exclusive chondrocyte-pattern RNA is present in 7,053/8,137 cells and exceeds pericytes 0/8,137; the chondrocyte marker pattern is detected in 7,018/8,137 across 8/8 donors, with regulatory and homeostatic chondrocyte programs also detected across 8/8 donors. Fibroblast-matrix RNA is a shared ECM state, while minor dual RNA and fibroblast reference calls remain mixed-capture or ambient ambiguity; finer chondrocyte subtype attribution is not resolved.
```

### Highlight 2: Closed-Loop Stage 3 Split Separating `CD1c+` cDC2s From Macrophages (`7 split 1` & `7 split 2`)

Initially grouped into one `2,278`-cell myeloid cluster (`Cluster 7`), Stage 3 detects a mutually exclusive `CD1C/FCER1A/CLEC10A` antigen-presenting subpopulation, validates a local `Split` across 5 donors, and cleanly separates `124` **`CD1c+` myeloid dendritic cells (`7 split 1`, `CL:0002399`)** from `2,154` **macrophages (`7 split 2`, `CL:0000235`)**:

:::{dropdown} View three-stage reasoning for subcluster 7 split 1 (CD1c+ dendritic cell)
```text
Stage 1 (Evidence Summary) | macrophage vs. monocyte
  Is the macrophage program dominant, or a monocyte state? The strongest direct evidence is the macrophage-only RNA pattern (C1QA or C1QC with MRC1 or APOE) present in 1,038 of 2,225 LST1/TYROBP-positive barcodes, monocyte-only RNA in 22, and the local majority program of C1QA, AIF1 and HLA-DRA beating an adjacent cluster-9 neighborhood in all five donors. Against that, a large monocyte-pattern-free fraction (neither in 1,163 cells) and 372 graph-neighbor lymphoid cells show that not all of cluster 8 is macrophage by RNA alone; the single-donor comparison constrains cluster 9 only. The 1,797-cell local population is massively separated from cluster 9 (AUC 0.98), so the 481-cell CXCL3/IL1B/CXCL1-high subpopulation is an activation state rather than an identity change. The same-prior comparison against displaced alveolar-macrophage neighbors was partial and available for only one to two donors for the revisable myeloid subtypes, so dendritic identity is not strongly supported. TNF–NF-κB rank and immediate-early RNA are activation, not lineage.

Stage 2 (Initial Call)     | macrophage (CL:0000235)
  Macrophage-associated MRC1 RNA dominates (1,516 macrophage-only and 229 both versus 57 monocyte-only), and C1QC/C1QA/C1QB co-detection exceeds the remainder in all seven donors, separating macrophage from monocyte.

Stage 3 (Final Verdict)    | CD1c-positive myeloid dendritic cell (CL:0002399)
  Direct same-cell FCER1A/CD1C and CD1E/CLEC10A programs strongly favor CD1c-positive conventional dendritic cells over macrophages, including against closest neighbor cluster 8; a coherent minority CD1C/FCER1A tail and the 29/124 co-detections with macrophage RNA remain mixed-capture versus ambient possibilities.
```
:::

### Highlight 3: Surfacing Pericyte–Vascular Smooth Muscle Cell (VSMC) and Myeloid Continua as Testable Hypotheses

Vascular mural cells in meniscus form a continuous `RGS5/NOTCH3` (pericyte) $\leftrightarrow$ `MYH11/ACTA2` (vascular smooth muscle cell, VSMC) gradient (labeled `PCL.1/2` pericyte-like by the original authors). After ruling out within-batch `3-MAD` (3 × Median Absolute Deviation) technical outliers, `DecontX` ambient soup, and `scDblFinder` doublets, `scVerity` flags these cells as `annotation_status = "unresolved"`. Running `scverity tui hypotheses --output runs/meniscus` displays the structured transitional and mitotic hypotheses ready for interactive review in `scVerity TUI`:

| Hypothesis ID | Cluster(s) | Cells | Competing Identities (Supporting Markers) |
| :--- | :---: | ---: | :--- |
| `HYP-001-mural_pericyte_vsmc_continuu` | `4, 6` | 1,882 | `pericyte` (CL:0000669: RGS5, NOTCH3, KCNJ8, ABCC9) vs. `vascular associated smooth muscle cell` (CL:0000359: MYH11, CNN1, PLN, ACTG2) |
| `HYP-002-monocyte_macrophage_differen` | `7 split 1, 7 split 2` | 832 | `monocyte` (CL:0000576: CD14, FCN1, S100A8, S100A9) vs. `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) |
| `HYP-003-macrophage_cdc2_mononuclear_` | `7 split 1, 7 split 2` | 18 | `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) vs. `conventional dendritic cell` (CL:0000990: CD1C, FCER1A, CLEC10A, CD1E) |
| `HYP-004-endothelial_arterio_capillar` | `5` | 62 | `endothelial cell of artery` (CL:1000413: GJA5, SEMA3G, BMX, DKK2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |

## 3. Accuracy Against Published Reference Labels

Among the `34,962` retained cells, `27,953` carry unambiguous single-lineage reference labels (the remaining `7,009` cells were annotated by the original authors as composite `PCL.1/2`, `Mac.Mo`, or `Cycling` states without a single `Cell Ontology` identity, matching the transitional hypotheses above). Evaluate `runs/meniscus` via `scverity score`:
- **Directional Accuracy (`Directional ACC`)**: Along the `Cell Ontology` `is_a` hierarchy, exact matches and valid finer `is_a` subtype descendants count as **correct**, while overly general ancestors or cross-branch calls count as **incorrect**.
- **`Macro-F1`**: Unweighted arithmetic mean of per-class F1 scores across all ground-truth `Cell Ontology` classes present in the dataset under the same `is_a` directional rule.

```bash
scverity score --analysis runs/meniscus/analysis \
  --reference .scverity-runtime/data/cohorts/meniscus/reference.tsv \
  --output runs/meniscus/scores.json
```

```{figure} ../_static/figures/case2_meniscus_eval.png
:name: fig-en-meniscus-eval
:width: 100%
:align: center

Articular meniscus benchmark evaluation across 27,953 single-lineage reference cells: (left) joint three-stage Directional ACC and Macro-F1 progression; (right) per-cell-type F1 comparison.
```

- Retaining 100% of stressed cells, `Directional ACC` jumps from `12.4%` to **`86.7%` (`+74.3` percentage points [`pp`])** and **`Macro-F1` reaches `74.4%`**;
- Chondrocyte F1 (`23,790` cells) recovers from **`0.0%` to `93.1%`**, and dendritic cell F1 reaches **`92.0%`**.
