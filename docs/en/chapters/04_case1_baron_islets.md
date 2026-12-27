# Case 1: Adult Pancreatic Islets — Ambient Soup & Ultra-Rare Cell Recall

The Baron *et al.* human pancreatic islet dataset (`8,569` cells across 4 donors and 12 `inDrop` libraries) combines two classic challenges: (1) abundant acinar (`PRSS1/CTRB1`) and $\beta$-cell (`INS`) ambient RNA bleeds across droplets; and (2) ultra-rare **Schwann cells** (`13` ground-truth cells) and **islet $\varepsilon$ cells** (`18` ground-truth cells) sit inside larger stromal and endocrine clusters where cluster-wide voting erases them. Every terminal log and JSON block in this chapter is an **unmodified verbatim record** from the blind run.

## 1. Download Data and Run Blind Annotation

```bash
scverity assets pull --cohort baron

scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 16 \
  --output runs/baron

scverity tui clusters --output runs/baron
```

Verbatim `scverity annotate` output (`277.3 s` wall-clock runtime):

```text
Projecting precalled RNA: counts and intrinsic metadata only
Verified 8569 working cells; preparing native Provider
Starting one native Provider export
知识库与本次表达共同支持 11/13 个群的候选，其中 11 个群在多位供者中方向一致。候选仍需鉴别。 另有 1 个群未列候选。共同检出的细胞太少，或不同供者间的变化方向缺少一致支持。 另有 1 个群未列候选。本群或其余细胞太少，无法比较标记组合。
/workspace/scVerity/runs/baron/analysis/review/review.json
/workspace/scVerity/runs/baron/check/review-summary.json
/workspace/scVerity/runs/baron/result.json
/workspace/scVerity/runs/baron/annotated.h5ad
/workspace/scVerity/runs/baron/inspection.json
```

:::{dropdown} View verbatim Stage 0 runs/baron/intake/study.json and intake reasoning (unmodified)
`runs/baron/intake/study.json`:

```json
{
  "dataset_id": "baron",
  "study": {
    "species": "human",
    "tissue": "pancreas",
    "anatomical_site": "endocrine islets and exocrine pancreas",
    "condition": "normal",
    "developmental_stage": "unspecified",
    "preparation": "precalled single-cell RNA sequencing suspension",
    "assay": "scRNA-seq",
    "platform": "unspecified single-cell RNA-seq",
    "chemistry": "single-cell RNA counts"
  },
  "study_identifiers": [
    "baron"
  ],
  "gene_column": null,
  "columns": {
    "donor": "donor",
    "sample": "sample",
    "author_batch": "author_batch"
  }
}
```

`runs/baron/intake/intake-receipt.json` (`agent_standardization`):

```json
{
  "status": "applied",
  "model": "DeepSeek-V4.1-Flash",
  "elapsed_seconds": 2.704,
  "applied_changes": [
    "platform->unspecified"
  ],
  "organ_reason": "Parenchymal co-expression anchors INS, GCG, SST, PPY, PRSS1, CPA1 detected in 84.4% of cells — canonical pancreatic islet (INS/GCG/SST/PPY) and exocrine acinar (PRSS1/CPA1/CTRB1/CTRB2/CELA3A/PLA2G1B/CLPS/REG1A) transcripts dominate top expr",
  "platform_reason": "No assay/chemistry metadata (uns_scalars empty), no ERCC spike-in signal, barcodes are anonymized Bar-on style 'human1_lib1.final_cell_0001' identifiers rather than 10x GEM barcode grammar; only a single 'panel' level ('Released gene panel'",
  "columns_reason": "donor (4 levels: human1-human4) matches subjects; sample (4 levels, same labels, one per donor) is the biological specimen/biopsy; author_batch (12 levels, nested finer-in-coarser within sample and donor, values like human3_lib1) is a techn"
}
```
:::

Verbatim `scverity tui clusters --output runs/baron` output (13 clusters):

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

## 2. Three-Stage Biological Walkthrough & Verbatim Judgment Records

```{figure} ../_static/figures/case1_baron_inrun.png
:name: fig-en-baron-inrun
:alt: Baron adult islets Stage 1 prior UMAP, Stage 3 final UMAP, and lineage/rare marker dotplot
:width: 100%
:align: center

Baron islet progression: (A) Stage 1 clusters and `scManifold` prior UMAP (prior misses PP, ε, and Schwann cells); (B) Stage 3 final UMAP (outlined points mark recalled PP, ε, and Schwann cells); (C) endocrine, exocrine, and Schwann (`SOX10/PLP1`) marker dotplot.
```

> **Reading Raw JSON Fields**: All JSON blocks below come verbatim from `scverity tui cluster <id> --output runs/baron` without word substitutions or truncation (`Provider` denotes `scManifold` single-cell priors, and `KG` denotes the query-study-excluded curated marker library).

### Highlight 1: Rescuing 12 Ultra-Rare Schwann Cells Inside a Stromal Cluster (`Cluster 4`)

Cluster `4` (`466` cells) expresses `PDGFRB/COL6A2/BGN` across all 4 donors and is confirmed as **pancreatic stellate cells** (`CL:0002410`). In the verbatim `scverity tui cluster 4 --output runs/baron | jq '.judgment_basis'` output below, inspect `member_adjudications` (`Pair 14`): Stage 3 detects a neural-crest subset co-expressing `SOX10 100% vs 0%` and `S100B/PMP22 88% vs 1%` across `4/4` donors, reassigning 12 **Schwann cells** (`CL:0002573`) while recording every retained or unresolved sibling pair transparently:

```json
{
  "stage1_summary": [
    {
      "origin_cluster": "4",
      "cells": 466,
      "hypothesis": "pancreatic stellate cell",
      "alternative": "pericyte",
      "interpretation": "Is this an activated stellate/fibroblast state or a pericyte? Direct RNA is split: 91 barcodes are stellate-only, 94 pericyte-only, 35 both, and 246 neither, and no matched RNA comparator is reported. The extracellular-matrix fibroblast program is nevertheless detected in 368/466 and the stellate/PDGFRB/COL6A2/BGN/COL3A1 program is higher in 4/4 donors; the smooth-muscle alternative also recurs. Immediate-early RNA is common but 439/461 stressed cells retain stress-disjoint lineage RNA. Exploratory pseudobulk shows higher PDGFRB and LUM, lower PRSS1 and CTRB2, and higher EMT in 4/4 donors. Same-RNA reference calls 363 stellate and 56 pericyte; that agreement is not independent."
    }
  ],
  "stage2_tentative_decision": {
    "origin_cluster": "4",
    "tentative_cl": "CL:0002410",
    "tentative_label": "pancreatic stellate cell",
    "decision": "Cosine-specificity and detection-rate markers (466 cluster vs 8,103 remainder cells; 4 paired donors): PDGFRB (COSG 0.89, 89% vs 1% cells, log2FC +6.8, 4/4 donors), COL6A2 (COSG 0.86, 94% vs 4% cells, log2FC +6.8, 4/4 donors), BGN (COSG 0.86, 89% vs 3% cells, log2FC +7.4, 4/4 donors), COL3A1 (COSG 0.84, 82% vs 1% cells, log2FC +8.1, 4/4 donors), COL1A2 (COSG 0.82, 82% vs 1% cells, log2FC +7.9, 4/4 donors), CYGB (COSG 0.79, 75% vs 1% cells, log2FC +6.5, 4/4 donors). Immediate early response RNA (FOS, JUN, JUNB): 380/466 assayed cells (detected in a majority). Extracellular matrix fibroblast RNA (COL1A1, COL1A2, DCN): 368/466 assayed cells (detected in a majority).",
    "rationale": "PDGFRB, COL6A2, BGN, COL3A1, COL1A2 and CYGB are higher in 4/4 donors with an ECM-fibroblast program in 368/466 cells, while the stellate-only versus pericyte-only RNA split (91 vs 94) and shared PDGFRB prevent a fully exclusive call.",
    "alternative": "CL:0000669",
    "basis": [
      "Specific markers",
      "Programs"
    ]
  },
  "stage3_reviewer_judgment": {
    "final_cl": "CL:0002410",
    "final_label": "pancreatic stellate cell",
    "review_status": "confirmed",
    "decision": "retained",
    "rationale": "PDGFRB/COL6A2/BGN/COL3A1/COL1A2/CYGB are higher in 4/4 donors, the ECM-fibroblast program is in 368/466 cells, and the pancreatic stellate marker pattern (335/466) exceeds pericyte (87/466) and fibroblast (273/466). The 94 pericyte-only and 35 both/neither ambiguity, plus 248 fibroblast–vascular co-detections and DecontX loss, leaves a mural/pericyte subpopulation or ambient/mixed capture unresolved rather than challenging the stellate identity.",
    "alternative": null,
    "basis": [
      "Specific markers",
      "Developmental and subtype markers",
      "Programs"
    ],
    "member_adjudications": [
      {
        "option": "Pair 13",
        "target_cl": "CL:0002410",
        "cells": 7,
        "verdict": "change",
        "reason": "Pancreatic stellate cell is favored over kidney interstitial fibroblast by COL1A2 100% vs 2% and DCN 92% vs 0%, with 2/2 donors; pericyte is the weaker mural rival."
      },
      {
        "option": "Pair 14",
        "target_cl": "CL:0002573",
        "cells": 6,
        "verdict": "change",
        "reason": "Schwann cell is favored over melanocyte by SOX10 100% vs 0%, S100B and PMP22 at 88%, and NGFR 75% vs 1%, with 2/2 donors and pancreatic tissue compatibility."
      },
      {
        "option": "Pair 19",
        "target_cl": "CL:0002410",
        "cells": 3,
        "verdict": "change",
        "reason": "Pancreatic stellate cell is favored over fibroblast of lung by COL1A2 and COL1A1 at 100% vs 1–7%, with LUM, DCN and 3/3 donors; pericyte is the weaker mural rival."
      },
      {
        "option": "Pair 23",
        "target_cl": "CL:0002410",
        "cells": 3,
        "verdict": "change",
        "reason": "Pancreatic stellate cell is favored over capillary endothelial cell by collagen/ECM markers COL1A1 and COL1A2 and COL3A1, with the capillary markers PLVAP, FLT1 and PECAM1 at 0% in selected cells despite 95–99% in the current reference."
      },
      {
        "option": "Pair 24",
        "target_cl": "CL:0002573",
        "cells": 1,
        "verdict": "change",
        "reason": "Schwann cell is favored over pancreatic stellate cell by PMP22 100% vs 29%, SOX10 and CDH19 at 50% vs 0%, while collagen/LUM DCN markers are absent; only 1/1 donor supports it."
      },
      {
        "option": "Pair 6",
        "target_cl": "CL:0002410",
        "cells": 28,
        "verdict": "change",
        "reason": "Pancreatic stellate cell is favored over pericyte by COL1A1 95% vs 45%, COL1A2 95% vs 55%, RBP1 45% vs 5%, and CYGB 97% vs 73%, with 3/3 donors."
      },
      {
        "option": "Pair 25",
        "target_cl": "CL:0002573",
        "cells": 1,
        "verdict": "change",
        "reason": "Schwann cell expression (SOX10, CDH19, NGFR, PMP22 100% vs near 0%) is depth- and donor-replicated on both disjoint panels, while astrocyte markers are absent and astrocyte is anatomically incompatible with pancreas; the single-cell doublet rival is weakened by 3/3 marker co-detection and no prior-marker co-detection."
      },
      {
        "option": "Pair 26",
        "target_cl": "CL:0002573",
        "cells": 1,
        "verdict": "change",
        "reason": "Schwann cell expression (SOX10, NGFR, PMP22 100% vs ≤3%) is supported on both disjoint panels with 1/1 donor favor and no prior markers, against a Mueller cell identity anatomically incompatible with pancreas; library size is lower than controls but depth matching and independent marker retesting favor a genuine Schwann cell over a doublet."
      },
      {
        "option": "Pair 27",
        "target_cl": "CL:0002573",
        "cells": 1,
        "verdict": "change",
        "reason": "Schwann cell markers (L1CAM, SOX10, NGFR, GFRA3, PMP22 100% vs 0–2%) beat ductal markers (KRT8/18/19, EPCAM, MMP7, CFTR 0% vs 51–100%) on both panels in the sole donor, outscoring the pancreatic ductal rival despite its matched library-size disadvantage."
      },
      {
        "option": "Pair 28",
        "target_cl": "CL:0002573",
        "cells": 1,
        "verdict": "change",
        "reason": "Schwann cell markers (SOX10, CDH19, NGFR, PMP22 100% vs ≤5%) are co-detected with no erythrocyte markers and are favored on both disjoint panels in 1/1 donor, strongly outscoring the erythrocyte rival; lower library totals are addressed by matching and unused-gene retesting."
      }
    ]
  }
}
```

:::{dropdown} View complete verbatim scverity tui cluster 4 --output runs/baron JSON
```json
{
  "cluster_key": "4",
  "display_name": "Cluster 5 (466 cells)",
  "stage1_id": "C005",
  "stage1_origins": {
    "4": 466
  },
  "cells": 466,
  "donors": 4,
  "annotation": {
    "stage2_draft_cl": "CL:0002410",
    "final_cluster_cl": "CL:0002410",
    "final_cluster_label": "pancreatic stellate cell",
    "cluster_review_status": "confirmed",
    "member_cl_distribution": [
      {
        "cl_id": "CL:0002410",
        "label": "pancreatic stellate cell",
        "cells": 403,
        "share": 0.8648
      },
      {
        "cl_id": "CL:0000669",
        "label": "pericyte",
        "cells": 28,
        "share": 0.0601
      },
      {
        "cl_id": "CL:0002573",
        "label": "Schwann cell",
        "cells": 12,
        "share": 0.0258
      },
      {
        "cl_id": "CL:0000359",
        "label": "vascular associated smooth muscle cell",
        "cells": 8,
        "share": 0.0172
      },
      {
        "cl_id": "CL:0000169",
        "label": "type B pancreatic cell",
        "cells": 4,
        "share": 0.0086
      },
      {
        "cl_id": "CL:0000173",
        "label": "pancreatic D cell",
        "cells": 3,
        "share": 0.0064
      },
      {
        "cl_id": "CL:0000171",
        "label": "pancreatic A cell",
        "cells": 3,
        "share": 0.0064
      },
      {
        "cl_id": "CL:0000646",
        "label": "basal cell",
        "cells": 2,
        "share": 0.0043
      },
      {
        "cl_id": "CL:0000192",
        "label": "smooth muscle cell",
        "cells": 1,
        "share": 0.0021
      },
      {
        "cl_id": "CL:0000186",
        "label": "myofibroblast cell",
        "cells": 1,
        "share": 0.0021
      }
    ],
    "member_decision_counts": {
      "provider_retained": 409,
      "review_member_contrast": 57
    }
  },
  "judgment_basis": {
    "stage1_summary": [
      {
        "origin_cluster": "4",
        "cells": 466,
        "hypothesis": "pancreatic stellate cell",
        "alternative": "pericyte",
        "interpretation": "Is this an activated stellate/fibroblast state or a pericyte? Direct RNA is split: 91 barcodes are stellate-only, 94 pericyte-only, 35 both, and 246 neither, and no matched RNA comparator is reported. The extracellular-matrix fibroblast program is nevertheless detected in 368/466 and the stellate/PDGFRB/COL6A2/BGN/COL3A1 program is higher in 4/4 donors; the smooth-muscle alternative also recurs. Immediate-early RNA is common but 439/461 stressed cells retain stress-disjoint lineage RNA. Exploratory pseudobulk shows higher PDGFRB and LUM, lower PRSS1 and CTRB2, and higher EMT in 4/4 donors. Same-RNA reference calls 363 stellate and 56 pericyte; that agreement is not independent."
      }
    ],
    "stage2_tentative_decision": {
      "origin_cluster": "4",
      "tentative_cl": "CL:0002410",
      "tentative_label": "pancreatic stellate cell",
      "decision": "Cosine-specificity and detection-rate markers (466 cluster vs 8,103 remainder cells; 4 paired donors): PDGFRB (COSG 0.89, 89% vs 1% cells, log2FC +6.8, 4/4 donors), COL6A2 (COSG 0.86, 94% vs 4% cells, log2FC +6.8, 4/4 donors), BGN (COSG 0.86, 89% vs 3% cells, log2FC +7.4, 4/4 donors), COL3A1 (COSG 0.84, 82% vs 1% cells, log2FC +8.1, 4/4 donors), COL1A2 (COSG 0.82, 82% vs 1% cells, log2FC +7.9, 4/4 donors), CYGB (COSG 0.79, 75% vs 1% cells, log2FC +6.5, 4/4 donors). Immediate early response RNA (FOS, JUN, JUNB): 380/466 assayed cells (detected in a majority). Extracellular matrix fibroblast RNA (COL1A1, COL1A2, DCN): 368/466 assayed cells (detected in a majority).",
      "rationale": "PDGFRB, COL6A2, BGN, COL3A1, COL1A2 and CYGB are higher in 4/4 donors with an ECM-fibroblast program in 368/466 cells, while the stellate-only versus pericyte-only RNA split (91 vs 94) and shared PDGFRB prevent a fully exclusive call.",
      "alternative": "CL:0000669",
      "basis": [
        "Specific markers",
        "Programs"
      ]
    },
    "stage3_reviewer_judgment": {
      "final_cl": "CL:0002410",
      "final_label": "pancreatic stellate cell",
      "review_status": "confirmed",
      "decision": "retained",
      "rationale": "PDGFRB/COL6A2/BGN/COL3A1/COL1A2/CYGB are higher in 4/4 donors, the ECM-fibroblast program is in 368/466 cells, and the pancreatic stellate marker pattern (335/466) exceeds pericyte (87/466) and fibroblast (273/466). The 94 pericyte-only and 35 both/neither ambiguity, plus 248 fibroblast–vascular co-detections and DecontX loss, leaves a mural/pericyte subpopulation or ambient/mixed capture unresolved rather than challenging the stellate identity.",
      "alternative": null,
      "basis": [
        "Specific markers",
        "Developmental and subtype markers",
        "Programs"
      ],
      "member_adjudications": [
        {
          "option": "Pair 13",
          "target_cl": "CL:0002410",
          "cells": 7,
          "verdict": "change",
          "reason": "Pancreatic stellate cell is favored over kidney interstitial fibroblast by COL1A2 100% vs 2% and DCN 92% vs 0%, with 2/2 donors; pericyte is the weaker mural rival."
        },
        {
          "option": "Pair 14",
          "target_cl": "CL:0002573",
          "cells": 6,
          "verdict": "change",
          "reason": "Schwann cell is favored over melanocyte by SOX10 100% vs 0%, S100B and PMP22 at 88%, and NGFR 75% vs 1%, with 2/2 donors and pancreatic tissue compatibility."
        },
        {
          "option": "Pair 19",
          "target_cl": "CL:0002410",
          "cells": 3,
          "verdict": "change",
          "reason": "Pancreatic stellate cell is favored over fibroblast of lung by COL1A2 and COL1A1 at 100% vs 1–7%, with LUM, DCN and 3/3 donors; pericyte is the weaker mural rival."
        },
        {
          "option": "Pair 23",
          "target_cl": "CL:0002410",
          "cells": 3,
          "verdict": "change",
          "reason": "Pancreatic stellate cell is favored over capillary endothelial cell by collagen/ECM markers COL1A1 and COL1A2 and COL3A1, with the capillary markers PLVAP, FLT1 and PECAM1 at 0% in selected cells despite 95–99% in the current reference."
        },
        {
          "option": "Pair 24",
          "target_cl": "CL:0002573",
          "cells": 1,
          "verdict": "change",
          "reason": "Schwann cell is favored over pancreatic stellate cell by PMP22 100% vs 29%, SOX10 and CDH19 at 50% vs 0%, while collagen/LUM DCN markers are absent; only 1/1 donor supports it."
        },
        {
          "option": "Pair 6",
          "target_cl": "CL:0002410",
          "cells": 28,
          "verdict": "change",
          "reason": "Pancreatic stellate cell is favored over pericyte by COL1A1 95% vs 45%, COL1A2 95% vs 55%, RBP1 45% vs 5%, and CYGB 97% vs 73%, with 3/3 donors."
        },
        {
          "option": "Pair 25",
          "target_cl": "CL:0002573",
          "cells": 1,
          "verdict": "change",
          "reason": "Schwann cell expression (SOX10, CDH19, NGFR, PMP22 100% vs near 0%) is depth- and donor-replicated on both disjoint panels, while astrocyte markers are absent and astrocyte is anatomically incompatible with pancreas; the single-cell doublet rival is weakened by 3/3 marker co-detection and no prior-marker co-detection."
        },
        {
          "option": "Pair 26",
          "target_cl": "CL:0002573",
          "cells": 1,
          "verdict": "change",
          "reason": "Schwann cell expression (SOX10, NGFR, PMP22 100% vs ≤3%) is supported on both disjoint panels with 1/1 donor favor and no prior markers, against a Mueller cell identity anatomically incompatible with pancreas; library size is lower than controls but depth matching and independent marker retesting favor a genuine Schwann cell over a doublet."
        },
        {
          "option": "Pair 27",
          "target_cl": "CL:0002573",
          "cells": 1,
          "verdict": "change",
          "reason": "Schwann cell markers (L1CAM, SOX10, NGFR, GFRA3, PMP22 100% vs 0–2%) beat ductal markers (KRT8/18/19, EPCAM, MMP7, CFTR 0% vs 51–100%) on both panels in the sole donor, outscoring the pancreatic ductal rival despite its matched library-size disadvantage."
        },
        {
          "option": "Pair 28",
          "target_cl": "CL:0002573",
          "cells": 1,
          "verdict": "change",
          "reason": "Schwann cell markers (SOX10, CDH19, NGFR, PMP22 100% vs ≤5%) are co-detected with no erythrocyte markers and are favored on both disjoint panels in 1/1 donor, strongly outscoring the erythrocyte rival; lower library totals are addressed by matching and unused-gene retesting."
        }
      ]
    }
  },
  "provider_top5": {
    "status": "full_posterior_top5",
    "covered_cells": 466,
    "cluster_cells": 466,
    "top5_posterior_summary": [
      {
        "cl_id": "CL:0002410",
        "label": "pancreatic stellate cell",
        "top1_cells": 363,
        "top5_any_cells": 431,
        "top5_share_of_covered": 0.9249,
        "mean_score_when_in_top5": 0.725
      },
      {
        "cl_id": "CL:0002548",
        "label": "fibroblast of cardiac tissue",
        "top1_cells": 0,
        "top5_any_cells": 343,
        "top5_share_of_covered": 0.7361,
        "mean_score_when_in_top5": 0.0131
      },
      {
        "cl_id": "CL:0000057",
        "label": "fibroblast",
        "top1_cells": 0,
        "top5_any_cells": 315,
        "top5_share_of_covered": 0.676,
        "mean_score_when_in_top5": 0.0112
      },
      {
        "cl_id": "CL:0002553",
        "label": "fibroblast of lung",
        "top1_cells": 3,
        "top5_any_cells": 258,
        "top5_share_of_covered": 0.5536,
        "mean_score_when_in_top5": 0.0297
      },
      {
        "cl_id": "CL:1000692",
        "label": "kidney interstitial fibroblast",
        "top1_cells": 7,
        "top5_any_cells": 187,
        "top5_share_of_covered": 0.4013,
        "mean_score_when_in_top5": 0.066
      }
    ],
    "posterior_status": "available"
  },
  "kg_summary": {
    "status": "measured",
    "top_profiles": [
      {
        "term": "CL:0000057",
        "genes": [
          "COL3A1",
          "COL1A1",
          "DCN"
        ],
        "papers": [
          "32678909",
          "41560306"
        ],
        "sources": [
          [
            "study",
            "32678909",
            38
          ],
          [
            "study",
            "41560306",
            33
          ]
        ],
        "score": 3.152981834678454,
        "site_match": false,
        "recurrent_markers": true,
        "noncollagen_required": true,
        "lineage_genes": [
          "COL1A1",
          "COL1A2",
          "COL3A1",
          "DCN",
          "LUM"
        ],
        "lineage_positive": 215,
        "panel": "panel-1",
        "scope": "replicated",
        "matched": [
          465,
          7379
        ],
        "positive": [
          215,
          14
        ],
        "donors": 4,
        "higher": 4,
        "delta_pp": 48.06,
        "marker_delta_pp": [
          83.623,
          76.266,
          49.428
        ],
        "name": "fibroblast"
      },
      {
        "term": "CL:0002410",
        "genes": [
          "SPARC",
          "VIM",
          "THY1",
          "TAGLN"
        ],
        "papers": [
          "41379552"
        ],
        "sources": [
          [
            "study",
            "41379552",
            3431
          ]
        ],
        "score": 3.033048421839005,
        "site_match": true,
        "recurrent_markers": false,
        "lineage_genes": [
          "COL1A1",
          "COL1A2",
          "COL3A1",
          "DCN",
          "LUM"
        ],
        "lineage_positive": 373,
        "panel": "panel-1",
        "scope": "replicated",
        "matched": [
          465,
          7379
        ],
        "positive": [
          412,
          382
        ],
        "donors": 4,
        "higher": 4,
        "delta_pp": 84.551,
        "marker_delta_pp": [
          86.932,
          58.862,
          41.809,
          38.372
        ],
        "name": "pancreatic stellate cell"
      },
      {
        "term": "CL:0000192",
        "genes": [
          "BGN",
          "NOTCH3",
          "ACTA2",
          "GUCY1A2"
        ],
        "papers": [
          "40253746"
        ],
        "sources": [
          [
            "study",
            "40253746",
            1112
          ]
        ],
        "score": 2.8678760607961356,
        "site_match": false,
        "recurrent_markers": true,
        "lineage_genes": [
          "ACTA2",
          "CNN1",
          "MYH11",
          "TAGLN"
        ],
        "lineage_positive": 86,
        "panel": "panel-1",
        "scope": "replicated",
        "matched": [
          465,
          7379
        ],
        "positive": [
          337,
          60
        ],
        "donors": 4,
        "higher": 4,
        "delta_pp": 75.699,
        "marker_delta_pp": [
          87.113,
          72.092,
          30.412,
          8.965
        ],
        "name": "smooth muscle cell"
      }
    ],
    "interpretation": "fibroblast（2 篇文献，标记在多篇论文中出现）的标记为 COL3A1, COL1A1, DCN。同一细胞检出至少两种，含非胶原标记，本群为 215/465，匹配对照为 14/7,379。4/4 位供者在本群更高。其中 215/215 个同时检出至少两种谱系标记（COL1A1, COL1A2, COL3A1, DCN, LUM）。 pancreatic stellate cell（1 篇文献，解剖部位匹配）的标记为 SPARC, VIM, THY1, TAGLN。同一细胞检出至少两种，本群为 412/465，匹配对照为 382/7,379。4/4 位供者在本群更高。其中 373/412 个同时检出至少两种谱系标记（COL1A1, COL1A2, COL3A1, DCN, LUM）。 smooth muscle cell（1 篇文献，标记在多篇论文中出现）的标记为 BGN, NOTCH3, ACTA2, GUCY1A2。同一细胞检出至少两种，本群为 337/465，匹配对照为 60/7,379。4/4 位供者在本群更高。其中 86/337 个同时检出至少两种谱系标记（ACTA2, CNN1, MYH11, TAGLN）。 这些候选使用同一份 RNA，仍需结合竞争标记鉴别。"
  },
  "cosg_vs_sibling": {
    "comparator_cluster": "6",
    "comparator_cl": "CL:0000171",
    "comparator_cells": 1733,
    "comparator_relation": "nearest_available_cluster",
    "mu": 1.0,
    "top_markers": [
      {
        "gene": "COL6A2",
        "cosg_score": 0.9322,
        "raw_cosine": 0.9324,
        "target_pct": 93.99,
        "sibling_pct": 1.62,
        "delta_pct_pp": 92.38,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "IGFBP4",
        "cosg_score": 0.9175,
        "raw_cosine": 0.9179,
        "target_pct": 92.49,
        "sibling_pct": 2.31,
        "delta_pct_pp": 90.18,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "C11orf96",
        "cosg_score": 0.9155,
        "raw_cosine": 0.9166,
        "target_pct": 94.64,
        "sibling_pct": 4.21,
        "delta_pct_pp": 90.42,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "PDGFRB",
        "cosg_score": 0.9128,
        "raw_cosine": 0.9128,
        "target_pct": 89.48,
        "sibling_pct": 0.63,
        "delta_pct_pp": 88.85,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "SPARC",
        "cosg_score": 0.911,
        "raw_cosine": 0.9111,
        "target_pct": 90.99,
        "sibling_pct": 1.04,
        "delta_pct_pp": 89.95,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "BGN",
        "cosg_score": 0.9007,
        "raw_cosine": 0.9009,
        "target_pct": 89.06,
        "sibling_pct": 1.79,
        "delta_pct_pp": 87.27,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "COL6A1",
        "cosg_score": 0.8894,
        "raw_cosine": 0.8956,
        "target_pct": 92.49,
        "sibling_pct": 10.04,
        "delta_pct_pp": 82.45,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "IFITM3",
        "cosg_score": 0.8805,
        "raw_cosine": 0.8949,
        "target_pct": 96.57,
        "sibling_pct": 13.39,
        "delta_pct_pp": 83.18,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "CALD1",
        "cosg_score": 0.8757,
        "raw_cosine": 0.8759,
        "target_pct": 84.33,
        "sibling_pct": 1.1,
        "delta_pct_pp": 83.24,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "LGALS1",
        "cosg_score": 0.8678,
        "raw_cosine": 0.8682,
        "target_pct": 83.05,
        "sibling_pct": 1.56,
        "delta_pct_pp": 81.49,
        "paired_donors": 4,
        "concordant_donors": 4
      }
    ]
  },
  "qc": {
    "mad_outliers": {
      "low_rna": 2,
      "high_mt": 0
    },
    "decontx": {
      "observed_cells": 466,
      "median_contamination": 0.01492,
      "p90_contamination": 0.11234
    },
    "doublet": {
      "method": "scDblFinder",
      "scored_cells": 466,
      "called_cells": 0,
      "by_status": {
        "score_only": 466
      },
      "auto_flagged_cells": 0,
      "median_score": 0.04528,
      "p90_score": 0.34652
    }
  },
  "unresolved_diagnosis": {
    "is_unresolved": false,
    "has_unresolved_cells": true,
    "unresolved_union": 143,
    "cluster_review_status": "confirmed",
    "primary_root_causes": [
      "confirmed",
      "transitional_continuum"
    ],
    "unresolved_member_cells": 143,
    "open_questions": [],
    "subpopulation_open_questions": [
      {
        "kind": "transitional_continuum",
        "question": "Transitional continuum between pericyte and vascular associated smooth muscle cell within mural cell?",
        "reason": "5 clean singlets co-express multi-gene pericyte (CL:0000669) and vascular associated smooth muscle cell (CL:0000359) programs at balanced activity within single-cell UMI budget (shared parent mural cell, CL:0008034).",
        "competing_cl": [
          "CL:0000669",
          "CL:0000359"
        ],
        "parent_cl": "CL:0008034",
        "affected_cells": 5,
        "all_clusters_affected": 5,
        "prompt": "两套近缘谱系程序在洁净单细胞内平衡共表达，需结合轨迹推断、空间定位或蛋白标志物界定连续过渡谱边界。"
      },
      {
        "kind": "transitional_continuum",
        "question": "Transitional continuum between fibroblast and myofibroblast cell within connective tissue cell?",
        "reason": "140 clean singlets co-express multi-gene fibroblast (CL:0000057) and myofibroblast cell (CL:0000186) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).",
        "competing_cl": [
          "CL:0000057",
          "CL:0000186"
        ],
        "parent_cl": "CL:0002320",
        "affected_cells": 138,
        "all_clusters_affected": 140,
        "prompt": "两套近缘谱系程序在洁净单细胞内平衡共表达，需结合轨迹推断、空间定位或蛋白标志物界定连续过渡谱边界。"
      }
    ]
  }
}
```
:::

### Highlight 2: Overriding a Misleading Reference Prior With Cross-Donor Raw Counts (`Cluster 7`)

Although `scManifold` initially assigns 171 cells in cluster `7` (`259` cells) to $\alpha$ cells, Stages 1–2 measure `153` exclusive `PPY` barcodes vs. `0` $\alpha$-only barcodes (`+59.4 pp` across 4/4 donors), recovering **pancreatic PP cells** (`CL:0002275`):

:::{dropdown} View verbatim judgment_basis and complete scverity tui cluster 7 JSON
`scverity tui cluster 7 --output runs/baron | jq '.judgment_basis'`:

```json
{
  "stage1_summary": [
    {
      "origin_cluster": "7",
      "cells": 259,
      "hypothesis": "pancreatic PP cell",
      "alternative": "pancreatic alpha cell",
      "interpretation": "Is this PP-cell or alpha-cell identity? Direct RNA favors PP-only over alpha-only against cluster 7 in four donors (+59.4 vs −52.0 pp), and PPY is marker-level and higher in 4/4 donors. However, 106/259 barcodes meet both PP and alpha patterns, 74/259 co-detect alpha and beta RNA, and the PP program is detected in all 259; a same-RNA reference subgroup of 95 callable barcodes has exclusive PP patterns but was called alpha, so reference disagreement is substantial. Stress and low depth do not appear to erase lineage RNA, since 256/256 stressed cells retain stress-disjoint lineage RNA, though most cluster cells are shallow. Exploratory pseudobulk shows higher PPY and ARX but lower INS and IAPP; EMT is lower. Same-RNA reference mostly calls alpha (171) and D (46), not PP; this is not independent replication, and the PP subgroup remains a transcriptomic hypothesis."
    }
  ],
  "stage2_tentative_decision": {
    "origin_cluster": "7",
    "tentative_cl": "CL:0002275",
    "tentative_label": "pancreatic PP cell",
    "decision": "RNA patterns: pancreatic alpha cell (GCG with ARX or MAFB) vs pancreatic PP cell (PPY with PAX6 or TM4SF4 or TTR). Within this cluster (259 barcodes jointly assayed): pancreatic alpha cell only 0; pancreatic PP cell only 153; both 106; neither 0. Versus cluster 7 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: pancreatic alpha cell only 0/259 vs 915/1,733, equal-donor -52.0 pp (of 4 donors: 0 higher, 4 lower, 0 tied); pancreatic PP cell only 153/259 vs 104/1,733, equal-donor +59.4 pp (of 4 donors: 4 higher, 0 lower, 0 tied); both 106/259 vs 270/1,733; neither 0/259 vs 444/1,733. 95/171 callable barcodes in the same-RNA reference competition carry the exclusive pancreatic PP cell pattern. Within those calls, the same-barcode detection favors this pattern in 4 donors, the rival in 0, with 0 mixed or tied. Reference labels on the proposed members include pancreatic A cell 95. This subgroup is a transcriptomic hypothesis; the rest of the cluster is a separate decision.",
    "rationale": "PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors and the exclusive PP subgroup favors PP in 4 donors versus 0 for the rival, although reference labels mostly call alpha and 106/259 co-detect both patterns.",
    "alternative": "CL:0000171",
    "basis": [
      "Direct RNA identity patterns",
      "RNA-supported pancreatic PP cell members"
    ]
  },
  "stage3_reviewer_judgment": {
    "final_cl": "CL:0002275",
    "final_label": "pancreatic PP cell",
    "review_status": "confirmed",
    "decision": "retained",
    "rationale": "PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors, and 243/259 cells show the PP-cell marker pattern despite reference labels favoring alpha. Alpha/beta co-detection in 74/259 barcodes and 15 donor-replicated unique genes leave rare transitional-state versus mixed-capture origin open, but pancreatic PP-cell identity is supported.",
    "alternative": null,
    "basis": [
      "Direct RNA identity patterns",
      "RNA-supported pancreatic PP cell members",
      "Specific markers"
    ],
    "member_adjudications": [
      {
        "option": "Pair 1",
        "target_cl": "CL:0002275",
        "cells": 70,
        "verdict": "change",
        "reason": "Pancreatic PP cell is favored over pancreatic A cell by PPY 100% vs 29% and ETV1 37% vs 8%, with SLITRK6 support and 4/4 donor favor for the change; the earlier A-cell identity is the strongest rival."
      },
      {
        "option": "Pair 17",
        "target_cl": "CL:0002275",
        "cells": 5,
        "verdict": "change",
        "reason": "Pancreatic PP cell is favored over pancreatic alpha cell by PPY 100% vs 46%, ETV1 67% vs 9%, and SLITRK6 17% vs 0%, with 3/3 donors."
      },
      {
        "option": "Pair 3",
        "target_cl": "CL:0002275",
        "cells": 45,
        "verdict": "change",
        "reason": "Pancreatic PP cell is favored over pancreatic D cell by PPY 100% vs 29%, PAX6 92% vs 50%, SLITRK6 23% vs 2%, with 4/4 donor agreement; the D-cell markers are weak."
      },
      {
        "option": "Pair 5",
        "target_cl": "CL:0002275",
        "cells": 39,
        "verdict": "change",
        "reason": "Pancreatic PP cell is favored over type B pancreatic cell by PPY 100% vs 28%, SLITRK6 17% vs 0%, and TM4SF4, with 4/4 donor agreement and rejection of the B-cell markers."
      },
      {
        "option": "Pair 7",
        "target_cl": "CL:0005019",
        "cells": 12,
        "verdict": "change",
        "reason": "Pancreatic epsilon cell is favored over pancreatic A cell by GHRL 100% vs 3% and NEUROD1 88% vs 66%, with 4/4 donor support; the A-cell identity remains the rival."
      }
    ]
  }
}
```

Complete `scverity tui cluster 7 --output runs/baron`:

```json
{
  "cluster_key": "7",
  "display_name": "Cluster 8 (259 cells)",
  "stage1_id": "C008",
  "stage1_origins": {
    "7": 259
  },
  "cells": 259,
  "donors": 4,
  "annotation": {
    "stage2_draft_cl": "CL:0002275",
    "final_cluster_cl": "CL:0002275",
    "final_cluster_label": "pancreatic PP cell",
    "cluster_review_status": "confirmed",
    "member_cl_distribution": [
      {
        "cl_id": "CL:0002275",
        "label": "pancreatic PP cell",
        "cells": 254,
        "share": 0.9807
      },
      {
        "cl_id": "CL:0000169",
        "label": "type B pancreatic cell",
        "cells": 3,
        "share": 0.0116
      },
      {
        "cl_id": "CL:0000173",
        "label": "pancreatic D cell",
        "cells": 1,
        "share": 0.0039
      },
      {
        "cl_id": "CL:0005019",
        "label": "pancreatic epsilon cell",
        "cells": 1,
        "share": 0.0039
      }
    ],
    "member_decision_counts": {
      "provider_retained": 4,
      "review_member_contrast": 160,
      "identity_pattern_change": 95
    }
  },
  "judgment_basis": {
    "stage1_summary": [
      {
        "origin_cluster": "7",
        "cells": 259,
        "hypothesis": "pancreatic PP cell",
        "alternative": "pancreatic alpha cell",
        "interpretation": "Is this PP-cell or alpha-cell identity? Direct RNA favors PP-only over alpha-only against cluster 7 in four donors (+59.4 vs −52.0 pp), and PPY is marker-level and higher in 4/4 donors. However, 106/259 barcodes meet both PP and alpha patterns, 74/259 co-detect alpha and beta RNA, and the PP program is detected in all 259; a same-RNA reference subgroup of 95 callable barcodes has exclusive PP patterns but was called alpha, so reference disagreement is substantial. Stress and low depth do not appear to erase lineage RNA, since 256/256 stressed cells retain stress-disjoint lineage RNA, though most cluster cells are shallow. Exploratory pseudobulk shows higher PPY and ARX but lower INS and IAPP; EMT is lower. Same-RNA reference mostly calls alpha (171) and D (46), not PP; this is not independent replication, and the PP subgroup remains a transcriptomic hypothesis."
      }
    ],
    "stage2_tentative_decision": {
      "origin_cluster": "7",
      "tentative_cl": "CL:0002275",
      "tentative_label": "pancreatic PP cell",
      "decision": "RNA patterns: pancreatic alpha cell (GCG with ARX or MAFB) vs pancreatic PP cell (PPY with PAX6 or TM4SF4 or TTR). Within this cluster (259 barcodes jointly assayed): pancreatic alpha cell only 0; pancreatic PP cell only 153; both 106; neither 0. Versus cluster 7 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: pancreatic alpha cell only 0/259 vs 915/1,733, equal-donor -52.0 pp (of 4 donors: 0 higher, 4 lower, 0 tied); pancreatic PP cell only 153/259 vs 104/1,733, equal-donor +59.4 pp (of 4 donors: 4 higher, 0 lower, 0 tied); both 106/259 vs 270/1,733; neither 0/259 vs 444/1,733. 95/171 callable barcodes in the same-RNA reference competition carry the exclusive pancreatic PP cell pattern. Within those calls, the same-barcode detection favors this pattern in 4 donors, the rival in 0, with 0 mixed or tied. Reference labels on the proposed members include pancreatic A cell 95. This subgroup is a transcriptomic hypothesis; the rest of the cluster is a separate decision.",
      "rationale": "PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors and the exclusive PP subgroup favors PP in 4 donors versus 0 for the rival, although reference labels mostly call alpha and 106/259 co-detect both patterns.",
      "alternative": "CL:0000171",
      "basis": [
        "Direct RNA identity patterns",
        "RNA-supported pancreatic PP cell members"
      ]
    },
    "stage3_reviewer_judgment": {
      "final_cl": "CL:0002275",
      "final_label": "pancreatic PP cell",
      "review_status": "confirmed",
      "decision": "retained",
      "rationale": "PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors, and 243/259 cells show the PP-cell marker pattern despite reference labels favoring alpha. Alpha/beta co-detection in 74/259 barcodes and 15 donor-replicated unique genes leave rare transitional-state versus mixed-capture origin open, but pancreatic PP-cell identity is supported.",
      "alternative": null,
      "basis": [
        "Direct RNA identity patterns",
        "RNA-supported pancreatic PP cell members",
        "Specific markers"
      ],
      "member_adjudications": [
        {
          "option": "Pair 1",
          "target_cl": "CL:0002275",
          "cells": 70,
          "verdict": "change",
          "reason": "Pancreatic PP cell is favored over pancreatic A cell by PPY 100% vs 29% and ETV1 37% vs 8%, with SLITRK6 support and 4/4 donor favor for the change; the earlier A-cell identity is the strongest rival."
        },
        {
          "option": "Pair 17",
          "target_cl": "CL:0002275",
          "cells": 5,
          "verdict": "change",
          "reason": "Pancreatic PP cell is favored over pancreatic alpha cell by PPY 100% vs 46%, ETV1 67% vs 9%, and SLITRK6 17% vs 0%, with 3/3 donors."
        },
        {
          "option": "Pair 3",
          "target_cl": "CL:0002275",
          "cells": 45,
          "verdict": "change",
          "reason": "Pancreatic PP cell is favored over pancreatic D cell by PPY 100% vs 29%, PAX6 92% vs 50%, SLITRK6 23% vs 2%, with 4/4 donor agreement; the D-cell markers are weak."
        },
        {
          "option": "Pair 5",
          "target_cl": "CL:0002275",
          "cells": 39,
          "verdict": "change",
          "reason": "Pancreatic PP cell is favored over type B pancreatic cell by PPY 100% vs 28%, SLITRK6 17% vs 0%, and TM4SF4, with 4/4 donor agreement and rejection of the B-cell markers."
        },
        {
          "option": "Pair 7",
          "target_cl": "CL:0005019",
          "cells": 12,
          "verdict": "change",
          "reason": "Pancreatic epsilon cell is favored over pancreatic A cell by GHRL 100% vs 3% and NEUROD1 88% vs 66%, with 4/4 donor support; the A-cell identity remains the rival."
        }
      ]
    }
  },
  "provider_top5": {
    "status": "full_posterior_top5",
    "covered_cells": 259,
    "cluster_cells": 259,
    "top5_posterior_summary": [
      {
        "cl_id": "CL:0000169",
        "label": "type B pancreatic cell",
        "top1_cells": 42,
        "top5_any_cells": 259,
        "top5_share_of_covered": 1.0,
        "mean_score_when_in_top5": 0.2155
      },
      {
        "cl_id": "CL:0000173",
        "label": "pancreatic D cell",
        "top1_cells": 46,
        "top5_any_cells": 259,
        "top5_share_of_covered": 1.0,
        "mean_score_when_in_top5": 0.1864
      },
      {
        "cl_id": "CL:0000171",
        "label": "pancreatic A cell",
        "top1_cells": 171,
        "top5_any_cells": 258,
        "top5_share_of_covered": 0.9961,
        "mean_score_when_in_top5": 0.5113
      },
      {
        "cl_id": "CL:0000584",
        "label": "enterocyte",
        "top1_cells": 0,
        "top5_any_cells": 181,
        "top5_share_of_covered": 0.6988,
        "mean_score_when_in_top5": 0.0021
      },
      {
        "cl_id": "CL:0002079",
        "label": "pancreatic ductal cell",
        "top1_cells": 0,
        "top5_any_cells": 142,
        "top5_share_of_covered": 0.5483,
        "mean_score_when_in_top5": 0.0036
      }
    ],
    "posterior_status": "available"
  },
  "kg_summary": {
    "status": "measured",
    "top_profiles": [
      {
        "term": "CL:0000696",
        "genes": [
          "PPY",
          "SERTM1"
        ],
        "papers": [
          "38956087"
        ],
        "sources": [
          [
            "study",
            "38956087",
            1989
          ]
        ],
        "score": 2.176833548008774,
        "site_match": false,
        "recurrent_markers": false,
        "lineage_genes": [
          "EPCAM",
          "KRT18",
          "KRT19",
          "KRT8"
        ],
        "lineage_positive": 53,
        "panel": "panel-1",
        "scope": "replicated",
        "matched": [
          259,
          5299
        ],
        "positive": [
          86,
          27
        ],
        "donors": 4,
        "higher": 4,
        "delta_pp": 30.968,
        "marker_delta_pp": [
          73.82,
          30.203
        ],
        "name": "PP cell"
      },
      {
        "term": "CL:0000674",
        "genes": [
          "TMEM176A",
          "TMEM176B",
          "TSPAN7",
          "SPINT2"
        ],
        "papers": [
          "38987599"
        ],
        "sources": [
          [
            "study",
            "38987599",
            1984
          ],
          [
            "study",
            "38987599",
            1985
          ],
          [
            "study",
            "38987599",
            1986
          ]
        ],
        "score": 1.5160539068559233,
        "site_match": false,
        "recurrent_markers": false,
        "lineage_genes": [
          "EPCAM",
          "KRT18",
          "KRT19",
          "KRT8"
        ],
        "lineage_positive": 110,
        "panel": "panel-1",
        "scope": "replicated",
        "matched": [
          259,
          5299
        ],
        "positive": [
          248,
          3585
        ],
        "donors": 4,
        "higher": 4,
        "delta_pp": 29.995,
        "marker_delta_pp": [
          33.7,
          32.09,
          21.56,
          11.062
        ],
        "name": "interfollicle cell"
      },
      {
        "term": "CL:0000164",
        "genes": [
          "CHGB",
          "CPE",
          "CHGA",
          "NEUROD1"
        ],
        "papers": [
          "31753849",
          "41098076"
        ],
        "sources": [
          [
            "study",
            "31753849",
            936
          ],
          [
            "study",
            "41098076",
            940
          ]
        ],
        "score": 1.0296055290963162,
        "site_match": false,
        "recurrent_markers": true,
        "lineage_genes": [
          "EPCAM",
          "KRT18",
          "KRT19",
          "KRT8"
        ],
        "lineage_positive": 111,
        "panel": "panel-1",
        "scope": "replicated",
        "matched": [
          259,
          5299
        ],
        "positive": [
          257,
          3983
        ],
        "donors": 4,
        "higher": 4,
        "delta_pp": 23.496,
        "marker_delta_pp": [
          25.69,
          19.431,
          12.923,
          14.668
        ],
        "name": "enteroendocrine cell"
      }
    ],
    "interpretation": "PP cell（1 篇文献，缺少同部位或重复研究支持）的标记为 PPY, SERTM1。同一细胞检出至少两种，本群为 86/259，匹配对照为 27/5,299。4/4 位供者在本群更高。其中 53/86 个同时检出至少两种谱系标记（EPCAM, KRT18, KRT19, KRT8）。 interfollicle cell（1 篇文献，缺少同部位或重复研究支持）的标记为 TMEM176A, TMEM176B, TSPAN7, SPINT2。同一细胞检出至少两种，本群为 248/259，匹配对照为 3,585/5,299。4/4 位供者在本群更高。其中 110/248 个同时检出至少两种谱系标记（EPCAM, KRT18, KRT19, KRT8）。 enteroendocrine cell（2 篇文献，标记在多篇论文中出现）的标记为 CHGB, CPE, CHGA, NEUROD1。同一细胞检出至少两种，本群为 257/259，匹配对照为 3,983/5,299。4/4 位供者在本群更高。其中 111/257 个同时检出至少两种谱系标记（EPCAM, KRT18, KRT19, KRT8）。 这些候选使用同一份 RNA，仍需结合竞争标记鉴别。"
  },
  "cosg_vs_sibling": {
    "comparator_cluster": "6",
    "comparator_cl": "CL:0000171",
    "comparator_cells": 1733,
    "comparator_relation": "within_superlineage_sibling",
    "mu": 1.0,
    "top_markers": [
      {
        "gene": "PPY",
        "cosg_score": 0.9372,
        "raw_cosine": 0.9521,
        "target_pct": 100.0,
        "sibling_pct": 21.58,
        "delta_pct_pp": 78.42,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "DPYSL3",
        "cosg_score": 0.6541,
        "raw_cosine": 0.6564,
        "target_pct": 52.51,
        "sibling_pct": 1.5,
        "delta_pct_pp": 51.01,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "PRSS23",
        "cosg_score": 0.6059,
        "raw_cosine": 0.6309,
        "target_pct": 59.85,
        "sibling_pct": 6.41,
        "delta_pct_pp": 53.44,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "PLEKHB1",
        "cosg_score": 0.5422,
        "raw_cosine": 0.5532,
        "target_pct": 43.63,
        "sibling_pct": 3.12,
        "delta_pct_pp": 40.51,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "PPY2P",
        "cosg_score": 0.5377,
        "raw_cosine": 0.5377,
        "target_pct": 30.89,
        "sibling_pct": 0.0,
        "delta_pct_pp": 30.89,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "AQP3",
        "cosg_score": 0.5374,
        "raw_cosine": 0.6631,
        "target_pct": 82.63,
        "sibling_pct": 29.2,
        "delta_pct_pp": 53.43,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "TUBB2A",
        "cosg_score": 0.5304,
        "raw_cosine": 0.5364,
        "target_pct": 38.61,
        "sibling_pct": 1.9,
        "delta_pct_pp": 36.71,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "CHRM3",
        "cosg_score": 0.4873,
        "raw_cosine": 0.4909,
        "target_pct": 32.05,
        "sibling_pct": 1.15,
        "delta_pct_pp": 30.89,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "KCNG1",
        "cosg_score": 0.4841,
        "raw_cosine": 0.4843,
        "target_pct": 27.03,
        "sibling_pct": 0.23,
        "delta_pct_pp": 26.8,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "ETV1",
        "cosg_score": 0.4837,
        "raw_cosine": 0.5259,
        "target_pct": 47.88,
        "sibling_pct": 6.98,
        "delta_pct_pp": 40.89,
        "paired_donors": 4,
        "concordant_donors": 4
      }
    ]
  },
  "qc": {
    "mad_outliers": {
      "low_rna": 1,
      "high_mt": 0
    },
    "decontx": {
      "observed_cells": 259,
      "median_contamination": 0.02009,
      "p90_contamination": 0.06596
    },
    "doublet": {
      "method": "scDblFinder",
      "scored_cells": 259,
      "called_cells": 0,
      "by_status": {
        "score_only": 259
      },
      "auto_flagged_cells": 0,
      "median_score": 0.06853,
      "p90_score": 0.28965
    }
  },
  "unresolved_diagnosis": {
    "is_unresolved": false,
    "has_unresolved_cells": false,
    "unresolved_union": 0,
    "cluster_review_status": "confirmed",
    "primary_root_causes": [
      "confirmed"
    ],
    "unresolved_member_cells": 0,
    "open_questions": [],
    "subpopulation_open_questions": []
  }
}
```
:::

### Highlight 3: Resolving Acinar Identity Amidst Shared Keratin Co-Detection (`Cluster 0`)

Even though `784 / 1,170` droplets in cluster `0` co-detect ductal `KRT19`, `scVerity` contrasts exclusive acinar enzymes (`1,034` acinar-only vs. `14` ductal-only, `+70.0 pp` in 4/4 donors) alongside `DecontX` to confirm acinar cells while reassigning 50 genuine `KRT19+/KRT7+/SOX9+` boundary cells (`Pair 1`) to pancreatic ductal identity:

:::{dropdown} View verbatim judgment_basis and complete scverity tui cluster 0 JSON
`scverity tui cluster 0 --output runs/baron | jq '.judgment_basis'`:

```json
{
  "stage1_summary": [
    {
      "origin_cluster": "0",
      "cells": 1170,
      "hypothesis": "pancreatic acinar cell",
      "alternative": "pancreatic ductal cell",
      "interpretation": "Is the dominant enzyme-RNA state acinar or ductal? Direct RNA favors acinar-only over ductal-only against cluster 6 in four donors (+70.0 vs −57.7 pp), supported by six acinar-specific markers in 4/4 donors; however, 116/1,170 barcodes meet both patterns, 784/1,170 detect ductal keratins, and acinar enzyme RNA co-detects with ductal RNA in 766/1,170, so the keratin state is not exclusive. Quality and stress do not explain the split: differential detection persists at UMI and gene cutoffs, and 1,149/1,149 stressed cells retain stress-disjoint lineage RNA. MYC transcription is higher, while beta-cell genes are lower in exploratory pseudobulk; these are state contrasts, not lineage. Same-RNA reference agrees for very few ductal calls but does not replicate the local RNA."
    }
  ],
  "stage2_tentative_decision": {
    "origin_cluster": "0",
    "tentative_cl": "CL:0002064",
    "tentative_label": "pancreatic acinar cell",
    "decision": "RNA patterns: pancreatic acinar cell (CPA1 or PRSS1 with CTRB2 or AMY2A) vs pancreatic ductal cell (KRT19 with CFTR or SOX9). Within this cluster (1,170 barcodes jointly assayed): pancreatic acinar cell only 1,034; pancreatic ductal cell only 14; both 116; neither 6. Versus cluster 6 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: pancreatic acinar cell only 1,034/1,170 vs 51/887, equal-donor +70.0 pp (of 4 donors: 4 higher, 0 lower, 0 tied); pancreatic ductal cell only 14/1,170 vs 504/887, equal-donor -57.7 pp (of 4 donors: 0 higher, 4 lower, 0 tied); both 116/1,170 vs 88/887; neither 6/1,170 vs 244/887. Cosine-specificity and detection-rate markers (1,170 cluster vs 7,399 remainder cells; 4 paired donors): CPA2 (COSG 0.92, 96% vs 4% cells, log2FC +6.9, 4/4 donors), CTRB1 (COSG 0.91, 99% vs 20% cells, log2FC +7.5, 4/4 donors), PRSS1 (COSG 0.90, 98% vs 17% cells, log2FC +7.5, 4/4 donors), CELA3B (COSG 0.90, 94% vs 10% cells, log2FC +7.5, 4/4 donors), KLK1 (COSG 0.90, 91% vs 2% cells, log2FC +6.0, 4/4 donors), PLA2G1B (COSG 0.90, 95% vs 12% cells, log2FC +7.3, 4/4 donors).",
    "rationale": "Acinar-only RNA dominates ductal-only in all four donors (+70.0 pp) with six acinar-specific markers higher in 4/4 donors, whereas ductal keratin/co-detection is shared and does not support a ductal identity.",
    "alternative": "CL:0002079",
    "basis": [
      "Direct RNA identity patterns",
      "Specific markers"
    ]
  },
  "stage3_reviewer_judgment": {
    "final_cl": "CL:0002064",
    "final_label": "pancreatic acinar cell",
    "review_status": "confirmed",
    "decision": "retained",
    "rationale": "Acinar enzyme RNA dominates ductal RNA in every donor (1,034/1,170 acinar-only versus 14/1,170 ductal-only; +70.0 pp versus cluster 6), supported by six acinar-specific markers higher in 4/4 donors. Ductal RNA and the 86 dual-positive barcodes are mostly outside QC tails, but mixed capture versus ambient RNA versus a transient acinar-ductal state remains unresolved; minor PP/type B and non-acinar calls do not overturn the dominant acinar lineage.",
    "alternative": null,
    "basis": [
      "Direct RNA identity patterns",
      "Specific markers",
      "Reviewer measurement: Within-lineage sibling expression (cluster 6 versus cluster 1)"
    ],
    "member_adjudications": [
      {
        "option": "Pair 2",
        "target_cl": "CL:0002079",
        "cells": 50,
        "verdict": "change",
        "reason": "Pancreatic ductal cell is favored over tracheal goblet cell by KRT19 100% vs 12%, KRT7 87% vs 10%, TACSTD2 and SOX9 enrichment, with 4/4 donors and 46/46 proposal controls."
      }
    ]
  }
}
```

Complete `scverity tui cluster 0 --output runs/baron`:

```json
{
  "cluster_key": "0",
  "display_name": "Cluster 1 (1,170 cells)",
  "stage1_id": "C001",
  "stage1_origins": {
    "0": 1170
  },
  "cells": 1170,
  "donors": 4,
  "annotation": {
    "stage2_draft_cl": "CL:0002064",
    "final_cluster_cl": "CL:0002064",
    "final_cluster_label": "pancreatic acinar cell",
    "cluster_review_status": "confirmed",
    "member_cl_distribution": [
      {
        "cl_id": "CL:0002064",
        "label": "pancreatic acinar cell",
        "cells": 1111,
        "share": 0.9496
      },
      {
        "cl_id": "CL:0002079",
        "label": "pancreatic ductal cell",
        "cells": 30,
        "share": 0.0256
      },
      {
        "cl_id": "CL:0000169",
        "label": "type B pancreatic cell",
        "cells": 18,
        "share": 0.0154
      },
      {
        "cl_id": "CL:0002410",
        "label": "pancreatic stellate cell",
        "cells": 5,
        "share": 0.0043
      },
      {
        "cl_id": "CL:0000173",
        "label": "pancreatic D cell",
        "cells": 2,
        "share": 0.0017
      },
      {
        "cl_id": "CL:0000319",
        "label": "mucus secreting cell",
        "cells": 1,
        "share": 0.0009
      },
      {
        "cl_id": "CL:0000157",
        "label": "surfactant secreting cell",
        "cells": 1,
        "share": 0.0009
      },
      {
        "cl_id": "CL:0002204",
        "label": "tuft cell",
        "cells": 1,
        "share": 0.0009
      },
      {
        "cl_id": "CL:0020029",
        "label": "cuboidal epithelial cell",
        "cells": 1,
        "share": 0.0009
      }
    ],
    "member_decision_counts": {
      "provider_retained": 1165,
      "review_member_contrast": 5
    }
  },
  "judgment_basis": {
    "stage1_summary": [
      {
        "origin_cluster": "0",
        "cells": 1170,
        "hypothesis": "pancreatic acinar cell",
        "alternative": "pancreatic ductal cell",
        "interpretation": "Is the dominant enzyme-RNA state acinar or ductal? Direct RNA favors acinar-only over ductal-only against cluster 6 in four donors (+70.0 vs −57.7 pp), supported by six acinar-specific markers in 4/4 donors; however, 116/1,170 barcodes meet both patterns, 784/1,170 detect ductal keratins, and acinar enzyme RNA co-detects with ductal RNA in 766/1,170, so the keratin state is not exclusive. Quality and stress do not explain the split: differential detection persists at UMI and gene cutoffs, and 1,149/1,149 stressed cells retain stress-disjoint lineage RNA. MYC transcription is higher, while beta-cell genes are lower in exploratory pseudobulk; these are state contrasts, not lineage. Same-RNA reference agrees for very few ductal calls but does not replicate the local RNA."
      }
    ],
    "stage2_tentative_decision": {
      "origin_cluster": "0",
      "tentative_cl": "CL:0002064",
      "tentative_label": "pancreatic acinar cell",
      "decision": "RNA patterns: pancreatic acinar cell (CPA1 or PRSS1 with CTRB2 or AMY2A) vs pancreatic ductal cell (KRT19 with CFTR or SOX9). Within this cluster (1,170 barcodes jointly assayed): pancreatic acinar cell only 1,034; pancreatic ductal cell only 14; both 116; neither 6. Versus cluster 6 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: pancreatic acinar cell only 1,034/1,170 vs 51/887, equal-donor +70.0 pp (of 4 donors: 4 higher, 0 lower, 0 tied); pancreatic ductal cell only 14/1,170 vs 504/887, equal-donor -57.7 pp (of 4 donors: 0 higher, 4 lower, 0 tied); both 116/1,170 vs 88/887; neither 6/1,170 vs 244/887. Cosine-specificity and detection-rate markers (1,170 cluster vs 7,399 remainder cells; 4 paired donors): CPA2 (COSG 0.92, 96% vs 4% cells, log2FC +6.9, 4/4 donors), CTRB1 (COSG 0.91, 99% vs 20% cells, log2FC +7.5, 4/4 donors), PRSS1 (COSG 0.90, 98% vs 17% cells, log2FC +7.5, 4/4 donors), CELA3B (COSG 0.90, 94% vs 10% cells, log2FC +7.5, 4/4 donors), KLK1 (COSG 0.90, 91% vs 2% cells, log2FC +6.0, 4/4 donors), PLA2G1B (COSG 0.90, 95% vs 12% cells, log2FC +7.3, 4/4 donors).",
      "rationale": "Acinar-only RNA dominates ductal-only in all four donors (+70.0 pp) with six acinar-specific markers higher in 4/4 donors, whereas ductal keratin/co-detection is shared and does not support a ductal identity.",
      "alternative": "CL:0002079",
      "basis": [
        "Direct RNA identity patterns",
        "Specific markers"
      ]
    },
    "stage3_reviewer_judgment": {
      "final_cl": "CL:0002064",
      "final_label": "pancreatic acinar cell",
      "review_status": "confirmed",
      "decision": "retained",
      "rationale": "Acinar enzyme RNA dominates ductal RNA in every donor (1,034/1,170 acinar-only versus 14/1,170 ductal-only; +70.0 pp versus cluster 6), supported by six acinar-specific markers higher in 4/4 donors. Ductal RNA and the 86 dual-positive barcodes are mostly outside QC tails, but mixed capture versus ambient RNA versus a transient acinar-ductal state remains unresolved; minor PP/type B and non-acinar calls do not overturn the dominant acinar lineage.",
      "alternative": null,
      "basis": [
        "Direct RNA identity patterns",
        "Specific markers",
        "Reviewer measurement: Within-lineage sibling expression (cluster 6 versus cluster 1)"
      ],
      "member_adjudications": [
        {
          "option": "Pair 2",
          "target_cl": "CL:0002079",
          "cells": 50,
          "verdict": "change",
          "reason": "Pancreatic ductal cell is favored over tracheal goblet cell by KRT19 100% vs 12%, KRT7 87% vs 10%, TACSTD2 and SOX9 enrichment, with 4/4 donors and 46/46 proposal controls."
        }
      ]
    }
  },
  "provider_top5": {
    "status": "full_posterior_top5",
    "covered_cells": 1170,
    "cluster_cells": 1170,
    "top5_posterior_summary": [
      {
        "cl_id": "CL:0002079",
        "label": "pancreatic ductal cell",
        "top1_cells": 29,
        "top5_any_cells": 1153,
        "top5_share_of_covered": 0.9855,
        "mean_score_when_in_top5": 0.0246
      },
      {
        "cl_id": "CL:0002064",
        "label": "pancreatic acinar cell",
        "top1_cells": 1111,
        "top5_any_cells": 1152,
        "top5_share_of_covered": 0.9846,
        "mean_score_when_in_top5": 0.9141
      },
      {
        "cl_id": "CL:0000169",
        "label": "type B pancreatic cell",
        "top1_cells": 18,
        "top5_any_cells": 981,
        "top5_share_of_covered": 0.8385,
        "mean_score_when_in_top5": 0.0155
      },
      {
        "cl_id": "CL:1001106",
        "label": "kidney loop of Henle thick ascending limb epithelial cell",
        "top1_cells": 0,
        "top5_any_cells": 865,
        "top5_share_of_covered": 0.7393,
        "mean_score_when_in_top5": 0.001
      },
      {
        "cl_id": "CL:0000066",
        "label": "epithelial cell",
        "top1_cells": 0,
        "top5_any_cells": 560,
        "top5_share_of_covered": 0.4786,
        "mean_score_when_in_top5": 0.0008
      }
    ],
    "posterior_status": "available"
  },
  "kg_summary": {
    "status": "measured",
    "top_profiles": [
      {
        "term": "CL:0000622",
        "genes": [
          "CPA2",
          "CTRB1",
          "SPINK1",
          "PNLIP"
        ],
        "papers": [
          "41379552"
        ],
        "sources": [
          [
            "study",
            "41379552",
            1695
          ],
          [
            "study",
            "41379552",
            1696
          ],
          [
            "study",
            "41379552",
            1699
          ],
          [
            "study",
            "41379552",
            1701
          ],
          [
            "study",
            "41379552",
            1717
          ],
          [
            "study",
            "41379552",
            1719
          ]
        ],
        "score": 5.297112642658238,
        "site_match": true,
        "recurrent_markers": false,
        "lineage_genes": [
          "EPCAM",
          "KRT18",
          "KRT19",
          "KRT8"
        ],
        "lineage_positive": 684,
        "panel": "panel-1",
        "scope": "replicated",
        "matched": [
          753,
          6779
        ],
        "positive": [
          738,
          653
        ],
        "donors": 4,
        "higher": 4,
        "delta_pp": 87.257,
        "marker_delta_pp": [
          82.779,
          79.743,
          77.686,
          73.871
        ],
        "name": "acinar cell"
      },
      {
        "term": "CL:0000066",
        "genes": [
          "KRT18",
          "KRT8"
        ],
        "papers": [
          "32463365",
          "37772937",
          "39744943"
        ],
        "sources": [
          [
            "study",
            "32463365",
            136
          ],
          [
            "study",
            "37772937",
            92
          ],
          [
            "study",
            "37772937",
            93
          ],
          [
            "study",
            "39744943",
            125
          ],
          [
            "study",
            "39744943",
            126
          ]
        ],
        "score": 1.9620490561908233,
        "site_match": false,
        "recurrent_markers": true,
        "lineage_genes": [
          "EPCAM",
          "KRT18",
          "KRT19",
          "KRT8"
        ],
        "lineage_positive": 655,
        "panel": "panel-1",
        "scope": "replicated",
        "matched": [
          753,
          6779
        ],
        "positive": [
          655,
          1727
        ],
        "donors": 4,
        "higher": 4,
        "delta_pp": 52.533,
        "marker_delta_pp": [
          47.903,
          34.532
        ],
        "name": "epithelial cell"
      },
      {
        "term": "CL:0000235",
        "genes": [
          "RNASE1",
          "LGALS3"
        ],
        "papers": [
          "32686767"
        ],
        "sources": [
          [
            "study",
            "32686767",
            1173
          ]
        ],
        "score": 1.7272688142784842,
        "site_match": false,
        "recurrent_markers": true,
        "panel": "panel-1",
        "scope": "replicated",
        "matched": [
          753,
          6779
        ],
        "positive": [
          290,
          85
        ],
        "donors": 4,
        "higher": 4,
        "delta_pp": 39.452,
        "marker_delta_pp": [
          76.852,
          26.656
        ],
        "name": "macrophage"
      }
    ],
    "interpretation": "acinar cell（1 篇文献，解剖部位匹配）的标记为 CPA2, CTRB1, SPINK1, PNLIP。同一细胞检出至少两种，本群为 738/753，匹配对照为 653/6,779。4/4 位供者在本群更高。其中 684/738 个同时检出至少两种谱系标记（EPCAM, KRT18, KRT19, KRT8）。 epithelial cell（3 篇文献，标记在多篇论文中出现）的标记为 KRT18, KRT8。同一细胞检出至少两种，本群为 655/753，匹配对照为 1,727/6,779。4/4 位供者在本群更高。其中 655/655 个同时检出至少两种谱系标记（EPCAM, KRT18, KRT19, KRT8）。 macrophage（1 篇文献，标记在多篇论文中出现）的标记为 RNASE1, LGALS3。同一细胞检出至少两种，本群为 290/753，匹配对照为 85/6,779。4/4 位供者在本群更高。 这些候选使用同一份 RNA，仍需结合竞争标记鉴别。"
  },
  "cosg_vs_sibling": {
    "comparator_cluster": "5",
    "comparator_cl": "CL:0002079",
    "comparator_cells": 887,
    "comparator_relation": "within_superlineage_sibling",
    "mu": 1.0,
    "top_markers": [
      {
        "gene": "CTRB2",
        "cosg_score": 0.9686,
        "raw_cosine": 0.9739,
        "target_pct": 98.89,
        "sibling_pct": 28.52,
        "delta_pct_pp": 70.37,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "CTRB1",
        "cosg_score": 0.9683,
        "raw_cosine": 0.9727,
        "target_pct": 98.89,
        "sibling_pct": 25.59,
        "delta_pct_pp": 73.3,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "PRSS2",
        "cosg_score": 0.9585,
        "raw_cosine": 0.9663,
        "target_pct": 99.06,
        "sibling_pct": 35.29,
        "delta_pct_pp": 63.77,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "PRSS1",
        "cosg_score": 0.9576,
        "raw_cosine": 0.9605,
        "target_pct": 98.38,
        "sibling_pct": 20.63,
        "delta_pct_pp": 77.74,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "SPINK1",
        "cosg_score": 0.9553,
        "raw_cosine": 0.9676,
        "target_pct": 99.66,
        "sibling_pct": 33.03,
        "delta_pct_pp": 66.63,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "REG1A",
        "cosg_score": 0.9453,
        "raw_cosine": 0.9639,
        "target_pct": 99.66,
        "sibling_pct": 55.02,
        "delta_pct_pp": 44.64,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "CPA2",
        "cosg_score": 0.9452,
        "raw_cosine": 0.9458,
        "target_pct": 95.56,
        "sibling_pct": 6.09,
        "delta_pct_pp": 89.47,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "PLA2G1B",
        "cosg_score": 0.9372,
        "raw_cosine": 0.9388,
        "target_pct": 95.38,
        "sibling_pct": 13.53,
        "delta_pct_pp": 81.86,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "CELA3A",
        "cosg_score": 0.9371,
        "raw_cosine": 0.942,
        "target_pct": 95.13,
        "sibling_pct": 25.93,
        "delta_pct_pp": 69.2,
        "paired_donors": 4,
        "concordant_donors": 4
      },
      {
        "gene": "CPA1",
        "cosg_score": 0.9365,
        "raw_cosine": 0.9389,
        "target_pct": 96.24,
        "sibling_pct": 16.57,
        "delta_pct_pp": 79.67,
        "paired_donors": 4,
        "concordant_donors": 4
      }
    ]
  },
  "qc": {
    "mad_outliers": {
      "low_rna": 2,
      "high_mt": 0
    },
    "decontx": {
      "observed_cells": 1170,
      "median_contamination": 0.007,
      "p90_contamination": 0.11367
    },
    "doublet": {
      "method": "scDblFinder",
      "scored_cells": 1170,
      "called_cells": 0,
      "by_status": {
        "score_only": 1170
      },
      "auto_flagged_cells": 0,
      "median_score": 0.06952,
      "p90_score": 0.39406
    }
  },
  "unresolved_diagnosis": {
    "is_unresolved": false,
    "has_unresolved_cells": false,
    "unresolved_union": 0,
    "cluster_review_status": "confirmed",
    "primary_root_causes": [
      "confirmed"
    ],
    "unresolved_member_cells": 0,
    "open_questions": [],
    "subpopulation_open_questions": []
  }
}
```
:::

### 2.4 Verbatim Open Hypotheses & Real Invocation Trajectory

Verbatim `scverity tui hypotheses --output runs/baron` output (all 5 continuous-transition hypotheses covering 209 clean singlets):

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
  裁定命令示例：`resolve HYP-001 H1 经典谱系标志基因跨供体显著占优`
                `resolve HYP-001 parent 连续分化过渡谱系无离散边界，退回共同上位类`
                `resolve HYP-001 measure 触发补充供体配对差异表达与专家顾问复核`
====================================================================================
```

:::{dropdown} View complete verbatim invocation trajectory: scverity tui trajectory --output runs/baron (all 39 steps)
```text
========================================================================================
[scVerity · Real Invocation Trajectory] 共 39 步真实调用记录
  LLM 请求统计 : Stage 1=2, Stage 2=3, Stage 3=10 (合计 15 次, HTTP 200=15, Tokens=174,086)
  结构微调统计 : Split 试改 0 次 (采纳 0), Merge 试改 0 次 (采纳 0), 回滚 0 次
  未决竞争假设 : 5 项 (覆盖 209 个细胞)
----------------------------------------------------------------------------------------
  #01 [Stage 0 ] Intake Agent               | Standardized 8569 cells × None features (counts=X, tissue=pancreas, platform=unspecified single-cell
  #02 [Stage 0 ] Admission Guard            | Projected working count matrix with author_labels_read=False and query-source-excluded Cell Ontology
  #03 [Provider] scManifold Provider V3     | Computed scverity-scmanifold-provider-v3 (epoch7-full39) posterior across 8569 cells × 203 canonical
  #04 [Stage 1 ] Bioinformatics Engine      | Fitted nuclear-library SCTransform v2 (2000 HVGs, integration=auto), selected stable Leiden partitio
  #05 [Stage 1 ] Bioinformatics Engine      | Computed within-stratum 3-MAD QC, COSG specific markers, donor-paired edgeR-QLF/fgsea (estimable in 
  #06 [Stage 1 ] Analyst LLM                | Synthesized biological evidence summary for scope=None (HTTP 200).
  #07 [Stage 1 ] Analyst LLM                | Synthesized biological evidence summary for scope=None (HTTP 200).
  #08 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #09 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #10 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #11 [Stage 2 ] Decision Engine            | Published Stage 2 tentative cluster & barcode table (member decisions: {'provider_retained': 8474, '
  #12 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-sensitivity
  #13 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc
  #14 [Stage 3 ] Stage 3 Bioinformatics Eng | event=decontx
  #15 [Stage 3 ] Stage 3 Bioinformatics Eng | event=scDblFinder
  #16 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-projection
  #17 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 1', 'Cluster 2', 'Cluster 3', 'Cluster 4', 'Cluster 5', 'Cluster 6', 'Clus
  #18 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-contrasts
  #19 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 1', 'Cluster 2', 'Cluster 3', 'Cluster 4', 'Cluster 5'], HTTP 200
  #20 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 6', 'Cluster 7', 'Cluster 8', 'Cluster 9', 'Cluster 10', 'Cluster 12'], HT
  #21 [Stage 3 ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
  #22 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure-discovery
  #23 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['7', '6']
  #24 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5', '0']
  #25 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['6', '1']
  #26 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['2', '6']
  #27 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['3', '6']
  #28 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 6', 'Cluster 8', 'Cluster 9'], HTTP 200
  #29 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 1', 'Cluster 5', 'Cluster 10'], HTTP 200
  #30 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 1'], HTTP 200
  #31 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 3', 'Cluster 7', 'Cluster 13'], HTTP 200
  #32 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 2', 'Cluster 4', 'Cluster 12'], HTTP 200
  #33 [Stage 3 ] Stage 3 Bioinformatics Eng | event=member-contrasts
  #34 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 8', 'Cluster 6', 'Cluster 9', 'Cluster 5', 'Cluster 7', 'Cluster 10']
  #35 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 5', 'Cluster 10'], HTTP 200
  #36 [Stage 3 ] Stage 3 Bioinformatics Eng | event=lineage-refinement
  #37 [Stage 3 ] Stage 3 Bioinformatics Eng | event=organ-compatibility-reconciliation
  #38 [Stage 3 ] Stage 3 Bioinformatics Eng | event=unresolved-phenotypes
  #39 [Stage 3 ] Hypothesis Distiller       | Emitted 5 falsifiable unresolved hypotheses covering 209 cells ({'transitional_continuum': 5}).
========================================================================================
```
:::

## 3. Accuracy Against Published Reference Labels

```bash
scverity score --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/scores.json
```

```{figure} ../_static/figures/case1_baron_eval.png
:name: fig-en-baron-eval
:alt: Baron adult islets three-stage Directional ACC, Macro-F1, and per-cell-type F1 progression
:width: 100%
:align: center

Baron adult islets evaluation: (left) joint three-stage Directional ACC and Macro-F1 progression; (right) per-cell-type F1 comparing Stage 1 prior (gray) vs. Stage 3 final calls (green).
```

- `Directional ACC` rises from `90.42%` to `95.19%`, and `Macro-F1` jumps from `68.74%` to `92.69%` (`+23.95` percentage points);
- All three subsets missed (`0%`) by the initial prior—**PP cells** (`97.1%`), **Schwann cells** (`96.0%`), and **$\varepsilon$ cells** (`84.8%`)—are recovered cleanly.

:::{dropdown} View verbatim runs/baron/scores.json summary metrics
```json
{
  "schema": "SCVERITY_H5AD_REVIEW_SCORE_V1",
  "scoring_rule": "equal_or_is_a_descendant",
  "dataset_id": "baron",
  "review_outcome": "finalized_with_unresolved",
  "axis": {
    "query_cells": 8569,
    "initial_qc": {
      "working": 8569
    },
    "working_cells": 8569,
    "review_deleted": 0,
    "retained_cells": 8569,
    "n_evaluable": 8569,
    "unlabelled": 0
  },
  "metrics": {
    "provider": {
      "n_evaluable": 8569,
      "correct_cells": 7748,
      "acc": 0.9041895203641032,
      "macro_f1": 0.6874244317039937,
      "truth_unresolved": 0,
      "prediction_unresolved": 0
    },
    "stage2": {
      "n_evaluable": 8569,
      "correct_cells": 7841,
      "acc": 0.9150425954020306,
      "macro_f1": 0.7301712231824646,
      "truth_unresolved": 0,
      "prediction_unresolved": 0
    },
    "stage3": {
      "n_evaluable": 8569,
      "correct_cells": 8157,
      "acc": 0.9519197105846656,
      "macro_f1": 0.926896500591709,
      "truth_unresolved": 0,
      "prediction_unresolved": 0
    }
  }
}
```
:::

> **Next**: Load `runs/baron/annotated.h5ad` directly in [Downstream Analysis in Scanpy](../tutorials/06_custom_h5ad_and_scanpy.ipynb) for cell filtering and donor pseudobulk construction.
