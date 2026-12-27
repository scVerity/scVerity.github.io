# Case 1: Adult Pancreatic Islets — Ambient Soup & Ultra-Rare Cell Recall

The Baron *et al.* human pancreatic islet dataset (`8,569` cells across 4 donors and 12 `inDrop` libraries) combines two classic single-cell challenges: (1) abundant acinar (`PRSS1/CTRB1`) and $\beta$-cell (`INS`) ambient RNA bleeds across droplets; and (2) ultra-rare **Schwann cells** (~13 cells) and **islet $\varepsilon$ cells** (~18 cells) sit embedded inside larger stromal and endocrine clusters where standard cluster-wide voting erases them.

## 1. Download Data and Run Annotation

Reproduce this analysis end-to-end in ~4.5 minutes with three commands:

```bash
scverity assets pull --cohort baron

scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 8 \
  --output runs/baron

scverity tui clusters --output runs/baron
```

`scVerity` automatically detects human pancreatic tissue, the `inDrop` assay, and the 4-donor / 12-batch structure, producing the 13-cluster summary table below (`Status = confirmed` indicates a verified single `Cell Ontology` lineage, as opposed to `unresolved` for transitional continua or tied competing identities; `Top COSG Markers` lists cluster-specific markers ranked on raw counts by `COSG` cosine marker specificity scoring):

```text
========================================================================================
Final Cluster Summary Table (13 clusters)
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

## 2. Three-Stage Biological Walkthrough

In Panel **A** below, initial clusters are colored by the Stage 1 prior from **`scManifold`** (`scVerity`'s built-in pretrained pan-organ human whole-transcriptome reference classifier that assigns initial `Cell Ontology` prior probabilities):

```{figure} ../_static/figures/case1_baron_inrun.png
:name: fig-en-baron-inrun
:width: 100%
:align: center

Baron islet annotation progression: (A) Stage 1 initial clusters and `scManifold` reference prior UMAP (prior misses PP, ε, and Schwann cells); (B) Stage 3 final reviewed UMAP (outlined points mark recalled PP, ε, and Schwann cells); (C) canonical endocrine, exocrine, and Schwann (`SOX10/PLP1`) marker dotplot.
```

Inspecting individual clusters (`scverity tui cluster <id> --output runs/baron`) highlights how the three stages work together:

### Highlight 1: Rescuing 12 Ultra-Rare Schwann Cells Inside a Stromal Cluster (`Cluster 4`)

Cluster `4` (`466` cells, top pink cluster in Panel **A**) is dominated by `PDGFRB/COL6A2/BGN` across all 4 donors and confirmed as **pancreatic stellate cells (`CL:0002410`)**. Rather than assigning one label to all 466 cells, Stage 3's single-cell review detects a neural-crest subpopulation co-expressing `SOX10 (100% vs 0%)` and `S100B/PMP22 (88%)`, recalling **Schwann cells (`CL:0002573`)** at single-cell resolution (Panels **B–C**):

```text
Stage 1 (Evidence Summary) | pancreatic stellate cell vs. pericyte
  Is this an activated stellate/fibroblast state or a pericyte? Direct RNA is split: 91 barcodes are stellate-only, 94 pericyte-only, 35 both, and 246 neither, and no matched RNA comparator is reported. The extracellular-matrix fibroblast program is nevertheless detected in 368/466 and the stellate/PDGFRB/COL6A2/BGN/COL3A1 program is higher in 4/4 donors; the smooth-muscle alternative also recurs. Immediate-early RNA is common but 439/461 stressed cells retain stress-disjoint lineage RNA. Exploratory pseudobulk shows higher PDGFRB and LUM, lower PRSS1 and CTRB2, and higher EMT in 4/4 donors. Same-RNA reference calls 363 stellate and 56 pericyte; that agreement is not independent.

Stage 2 (Initial Call)     | pancreatic stellate cell (CL:0002410)
  PDGFRB, COL6A2, BGN, COL3A1, COL1A2 and CYGB are higher in 4/4 donors with an ECM-fibroblast program in 368/466 cells, while the stellate-only versus pericyte-only RNA split (91 vs 94) and shared PDGFRB prevent a fully exclusive call.

Stage 3 (Final Verdict)    | pancreatic stellate cell (CL:0002410)
  PDGFRB/COL6A2/BGN/COL3A1/COL1A2/CYGB are higher in 4/4 donors, the ECM-fibroblast program is in 368/466 cells, and the pancreatic stellate marker pattern (335/466) exceeds pericyte (87/466) and fibroblast (273/466). The 94 pericyte-only and 35 both/neither ambiguity, plus 248 fibroblast–vascular co-detections and DecontX loss, leaves a mural/pericyte subpopulation or ambient/mixed capture unresolved rather than challenging the stellate identity.

  Single-cell refinements within cluster:
    • 7 cells -> pancreatic stellate cell (CL:0002410): Pancreatic stellate cell is favored over kidney interstitial fibroblast by COL1A2 100% vs 2% and DCN 92% vs 0%, with 2/2 donors; pericyte is the weaker mural rival.
    • 6 cells -> Schwann cell (CL:0002573): Schwann cell is favored over melanocyte by SOX10 100% vs 0%, S100B and PMP22 at 88%, and NGFR 75% vs 1%, with 2/2 donors and pancreatic tissue compatibility.
```

### Highlight 2: Overriding a Misleading Reference Prior With Cross-Donor Raw Counts (`Cluster 7`)

Although `scManifold` initially labels most of cluster `7` (`259` cells) as $\alpha$ cells, Stage 1 measures `153` exclusive `PPY` barcodes versus `0` $\alpha$-only barcodes (`+59.4` percentage points [`pp`] across 4/4 donors). Stages 2 and 3 override the prior to recover **pancreatic PP cells (`CL:0002275`)** (while `GHRL+` **islet $\varepsilon$ cells** are similarly rescued from endocrine neighbors):

:::{dropdown} View three-stage reasoning for Cluster 7 (pancreatic PP cell)
```text
Stage 1 (Evidence Summary) | pancreatic PP cell vs. pancreatic alpha cell
  Is this PP-cell or alpha-cell identity? Direct RNA favors PP-only over alpha-only against cluster 7 in four donors (+59.4 vs −52.0 pp), and PPY is marker-level and higher in 4/4 donors. However, 106/259 barcodes meet both PP and alpha patterns, 74/259 co-detect alpha and beta RNA, and the PP program is detected in all 259; a same-RNA reference subgroup of 95 callable barcodes has exclusive PP patterns but was called alpha, so reference disagreement is substantial. Stress and low depth do not appear to erase lineage RNA, since 256/256 stressed cells retain stress-disjoint lineage RNA, though most cluster cells are shallow. Exploratory pseudobulk shows higher PPY and ARX but lower INS and IAPP; EMT is lower. Same-RNA reference mostly calls alpha (171) and D (46), not PP; this is not independent replication, and the PP subgroup remains a transcriptomic hypothesis.

Stage 2 (Initial Call)     | pancreatic PP cell (CL:0002275)
  PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors and the exclusive PP subgroup favors PP in 4 donors versus 0 for the rival, although reference labels mostly call alpha and 106/259 co-detect both patterns.

Stage 3 (Final Verdict)    | pancreatic PP cell (CL:0002275)
  PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors, and 243/259 cells show the PP-cell marker pattern despite reference labels favoring alpha. Alpha/beta co-detection in 74/259 barcodes and 15 donor-replicated unique genes leave rare transitional-state versus mixed-capture origin open, but pancreatic PP-cell identity is supported.

  Single-cell refinements within cluster:
    • 70 cells -> pancreatic PP cell (CL:0002275): Pancreatic PP cell is favored over pancreatic A cell by PPY 100% vs 29% and ETV1 37% vs 8%, with SLITRK6 support and 4/4 donor favor for the change; the earlier A-cell identity is the strongest rival.
```
:::

### Highlight 3: Resolving Acinar Identity Amidst Shared Keratin Co-Detection (`Cluster 0`)

Even though `784 / 1,170` droplets in cluster `0` co-detect ductal `KRT19`, `scVerity` contrasts exclusive acinar-enzyme expression (`1,034` acinar-only vs. `14` ductal-only, `+70.0 pp` in 4/4 donors) alongside low `DecontX` contamination to confirm acinar cells while reassigning 50 genuine `KRT19+/KRT7+/SOX9+` boundary cells to pancreatic ductal identity:

:::{dropdown} View three-stage reasoning for Cluster 0 (pancreatic acinar cell)
```text
Stage 1 (Evidence Summary) | pancreatic acinar cell vs. pancreatic ductal cell
  Is the dominant enzyme-RNA state acinar or ductal? Direct RNA favors acinar-only over ductal-only against cluster 6 in four donors (+70.0 vs −57.7 pp), supported by six acinar-specific markers in 4/4 donors; however, 116/1,170 barcodes meet both patterns, 784/1,170 detect ductal keratins, and acinar enzyme RNA co-detects with ductal RNA in 766/1,170, so the keratin state is not exclusive. Quality and stress do not explain the split: differential detection persists at UMI and gene cutoffs, and 1,149/1,149 stressed cells retain stress-disjoint lineage RNA. MYC transcription is higher, while beta-cell genes are lower in exploratory pseudobulk; these are state contrasts, not lineage. Same-RNA reference agrees for very few ductal calls but does not replicate the local RNA.

Stage 2 (Initial Call)     | pancreatic acinar cell (CL:0002064)
  Acinar-only RNA dominates ductal-only in all four donors (+70.0 pp) with six acinar-specific markers higher in 4/4 donors, whereas ductal keratin/co-detection is shared and does not support a ductal identity.

Stage 3 (Final Verdict)    | pancreatic acinar cell (CL:0002064)
  Acinar enzyme RNA dominates ductal RNA in every donor (1,034/1,170 acinar-only versus 14/1,170 ductal-only; +70.0 pp versus cluster 6), supported by six acinar-specific markers higher in 4/4 donors. Ductal RNA and the 86 dual-positive barcodes are mostly outside QC tails, but mixed capture versus ambient RNA versus a transient acinar-ductal state remains unresolved; minor PP/type B and non-acinar calls do not overturn the dominant acinar lineage.

  Single-cell refinements within cluster:
    • 50 cells -> pancreatic ductal cell (CL:0002079): Pancreatic ductal cell is favored over tracheal goblet cell by KRT19 100% vs 12%, KRT7 87% vs 10%, TACSTD2 and SOX9 enrichment, with 4/4 donors and 46/46 proposal controls.
```
:::

## 3. Accuracy Against Published Reference Labels

Evaluate `runs/baron` against the published reference labels along the `Cell Ontology` hierarchy using `scverity score`, which computes two primary metrics:
- **Directional Accuracy (`Directional ACC`)**: Evaluated along the `Cell Ontology` `is_a` hierarchy—a cell prediction counts as **correct** if it matches the ground-truth `Cell Ontology` term or a valid finer `is_a` subtype descendant, whereas an overly broad ancestor term or cross-branch call counts as **incorrect**.
- **`Macro-F1`**: The unweighted arithmetic mean of per-class F1 scores across all ground-truth `Cell Ontology` classes present in the dataset (under the same `is_a` directional hit criterion), giving ultra-rare populations equal weight alongside abundant lineages.

```bash
scverity score --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/scores.json
```

```{figure} ../_static/figures/case1_baron_eval.png
:name: fig-en-baron-eval
:width: 100%
:align: center

Baron adult islets benchmark evaluation: (left) joint three-stage Directional ACC and Macro-F1 progression; (right) per-cell-type F1 comparing Stage 1 prior (gray) vs. Stage 3 final calls (green).
```

- Overall `Directional ACC` rises from `90.4%` to **`95.2%`**, while **`Macro-F1` jumps from `68.7%` to `92.7%` (`+24.0 pp`)**;
- All three subsets completely missed (`0%`) by the initial prior—**PP cells (`97.1%`), Schwann cells (`96.0%`), and $\varepsilon$ cells (`84.8%`)**—are recovered with high precision.

> **Next**: In [Downstream Analysis in Scanpy](../tutorials/06_custom_h5ad_and_scanpy.ipynb), we load `runs/baron/annotated.h5ad` directly to filter cells and build donor pseudobulk matrices.
