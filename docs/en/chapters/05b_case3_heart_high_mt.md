# Case 3: Adult Human Heart — High-MT Protection, Multi-Platform Intake & Subtype Splits

Metabolically active organs rich in mitochondria—such as heart, renal tubules, and liver—routinely exhibit **40%–75% mitochondrial UMI fractions** in healthy parenchymal cells. On the multi-platform human heart dataset (Tabula Sapiens Heart; `25,832` cells across `10x 3' v3` + `Smart-seq2` with `60,606` Ensembl gene IDs), a conventional `>20%` MT cutoff discards intact cardiomyocytes while abundant mitochondrial RNA dilutes nuclear lineage markers. All terminal logs and JSON blocks below are **unmodified verbatim records**.

## 1. Download Data and Run Blind Annotation

```bash
scverity assets pull --cohort heart

scverity annotate .scverity-runtime/data/cohorts/heart/input.h5ad \
  --cluster-workers 16 \
  --output runs/heart

scverity tui clusters --output runs/heart
```

Verbatim `scverity annotate` output (`2,088.1 s` runtime):

```text
Projecting precalled RNA: counts and intrinsic metadata only
Verified 25832 working cells; preparing native Provider
Starting one native Provider export
analysis 3 boundaries
知识库与本次表达共同支持 16/16 个群的候选，其中 12 个群在多位供者中方向一致。候选仍需鉴别。
/workspace/scVerity/runs/heart/analysis/review/review.json
/workspace/scVerity/runs/heart/check/review-summary.json
/workspace/scVerity/runs/heart/result.json
/workspace/scVerity/runs/heart/annotated.h5ad
/workspace/scVerity/runs/heart/inspection.json
```

:::{dropdown} View verbatim Stage 0 runs/heart/intake/study.json and intake reasoning (unmodified)
`runs/heart/intake/study.json`:

```json
{
  "dataset_id": "heart",
  "study": {
    "species": "human",
    "tissue": "heart",
    "anatomical_site": "cardiac atrium, ventricle and myocardium",
    "condition": "unspecified",
    "developmental_stage": "unspecified",
    "preparation": "precalled single-cell RNA sequencing suspension",
    "assay": "scRNA-seq",
    "platform": "Multi-platform scRNA-seq",
    "chemistry": "multiple count chemistries stratified by panel"
  },
  "study_identifiers": [
    "local-cohort-heart"
  ],
  "gene_column": null,
  "columns": {
    "donor": "donor",
    "panel": "panel",
    "author_batch": "author_batch"
  }
}
```

`runs/heart/intake/intake-receipt.json` (`agent_standardization`):

```json
{
  "status": "applied",
  "model": "DeepSeek-V4.1-Flash",
  "elapsed_seconds": 3.511,
  "applied_changes": [
    "platform->multi_platform"
  ],
  "organ_reason": "Parenchymal co-expression anchors show 34.1% of cells co-expressing >=3 canonical cardiomyocyte genes (TNNT2, MYH7, MYBPC3, NPPA, NPPB, RYR2), and top expressed genes include cardiac/vascular markers VWF, ACTC1, MYL7, MYL6, TPM1, CAV1; a sm",
  "platform_reason": "obs 'panel' has 2 complete levels explicitly naming chemistries: \"10x 3' v3\" and \"Smart-seq2\"; barcodes are anonymized 32-hex IDs with no single-chemistry grammar, so the cohort is a cross-platform integration (10x_3v3 + smart_seq2) -> mult",
  "columns_reason": "obs 'donor' has 6 levels (D01-D06) representing biological subjects -> donor. 'panel' has 2 levels, 0 missing cells, and explicitly encodes assay chemistry (10x 3' v3 vs Smart-seq2) -> panel. 'author_batch' is a 2-level technical processing"
}
```
:::

Verbatim `scverity tui clusters --output runs/heart` output (3 donor-replicated local Splits refine 16 initial clusters into 19 final clusters):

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

## 2. Three-Stage Biological Walkthrough & Verbatim Judgment Records

```{figure} ../_static/figures/case3_heart_inrun.png
:name: fig-en-heart-inrun
:alt: Adult human heart Stage 1 prior UMAP, Stage 3 final 19-cluster UMAP, and high-MT nuclear complexity scatter
:width: 100%
:align: center

Adult human heart progression: (A) Stage 1 initial 16 clusters and `scManifold` prior UMAP (cardiomyocytes collapse to generic cardiac muscle; mural `C5` and cytotoxic `C10` are mixed); (B) Stage 3 final 19-cluster UMAP after 3 local Splits and chamber resolution; (C) mitochondrial UMI fraction vs. nuclear detected-gene complexity (high-MT cardiomyocytes beyond the 20% dashed line retain intact nuclear complexity and are 100% preserved).
```

### Highlight 1: Protecting High-MT Cardiomyocytes and Resolving Ventricular vs. Atrial Chambers (`Cluster 13` & `Cluster 2`)

In Panel **C**, red points (cardiomyocytes) sit well above `20%` MT yet retain **intact nuclear gene complexity** (`1,000–5,000` nuclear genes). Decoupling physiological oxidative load ($\mathcal{S}_{\mathrm{state}}$) from technical cell damage ($\mathcal{T}_{\mathrm{QC}}$), `scVerity` protects high-MT parenchymal cells, normalizes by **nuclear UMI depth** (excluding `MT-*`), and combines conserved ventricular transcription factors `IRX4/HEY2` + myosin isoforms `MYL2/MYL3/MYH7/FHL2` vs. atrial `NPPA/MYL7/MYL4` to resolve **ventricular cardiac muscle cells** (`CL:2000046`) and **atrial cardiac muscle cells** (`CL:0002129`). Below is the unmodified `scverity tui cluster 13 --output runs/heart | jq '.judgment_basis'` JSON:

```json
{
  "stage1_summary": [
    {
      "origin_cluster": "13",
      "cells": 382,
      "hypothesis": "Ventricular cardiac muscle cell",
      "alternative": "Regular atrial cardiac myocyte",
      "interpretation": "Are these ventricular or atrial cardiomyocytes? Among 375 sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only, and versus matched cluster 16 the same pattern is 67/67 versus 0/86 (2/2 donors). MYH7/MYH6 are higher and VCAN/MYH11 lower in pseudobulk (3/3 donors), and specific markers ANKRD2, NRAP, S100A1 and oxidative phosphorylation GSEA favor the cluster. The 204/382 atrial-plus-ventricular co-detections are joint detection, not co-expression, and the minority endothelial vessel RNA (18/382) does not change the dominant program. Reference calls are cardiac muscle cell rather than atrial, and the muscle/slow/fast KG candidates are non-specific; QC is low UMI and 19.5% mitochondrial RNA, which raises ambient concern but does not exclude identity."
    }
  ],
  "stage2_tentative_decision": {
    "origin_cluster": "13",
    "tentative_cl": "CL:2000046",
    "tentative_label": "ventricular cardiac muscle cell",
    "decision": "RNA patterns: regular atrial cardiac myocyte (NPPA or MYL7 with MYL4 or MYH6) vs ventricular cardiac muscle cell (MYL2 or MYH7 with MYL3 or FHL2). Within this cluster (375 cardiomyocyte sarcomere-expressing barcodes jointly assayed): regular atrial cardiac myocyte only 0; ventricular cardiac muscle cell only 375; both 0; neither 0. Joint panel coverage: 382/382 cluster barcodes before conditioning. Versus cluster 16 (matched RNA rival; donor/panel matched; capture unverified; 2 matched donors), pooled counts here vs comparator and effects here minus comparator: regular atrial cardiac myocyte only 0/67 vs 86/86, equal-donor -100.0 pp (of 2 donors: 0 higher, 2 lower, 0 tied); ventricular cardiac muscle cell only 67/67 vs 0/86, equal-donor +100.0 pp (of 2 donors: 2 higher, 0 lower, 0 tied); both 0/67 vs 0/86; neither 0/67 vs 0/86. Cosine-specificity and detection-rate markers (382 cluster vs 25,450 remainder cells; 3 paired donors): ANKRD2 (COSG 0.78, 83% vs 2% cells, log2FC +5.9, 3/3 donors), NRAP (COSG 0.67, 86% vs 3% cells, log2FC +5.2, 3/3 donors), NPY6R (COSG 0.62, 75% vs 2% cells, log2FC +4.4, 3/3 donors), S100A1 (COSG 0.61, 100% vs 13% cells, log2FC +6.0, 3/3 donors), TRDN-AS1 (COSG 0.59, 82% vs 9% cells, log2FC +4.7, 3/3 donors), HRAT17 (COSG 0.58, 75% vs 3% cells, log2FC +4.4, 3/3 donors).",
    "rationale": "Among sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only pattern, and matched cluster 16 shows 67/67 ventricular-only versus 0/86 atrial-only in 2/2 donors, with ANKRD2, NRAP and S100A1 supporting ventricular cardiomyocyte rather than regular atrial myocyte.",
    "alternative": "CL:0002129",
    "basis": [
      "Direct RNA identity patterns",
      "Specific markers"
    ]
  },
  "stage3_reviewer_judgment": {
    "final_cl": "CL:2000046",
    "final_label": "ventricular cardiac muscle cell",
    "review_status": "confirmed",
    "decision": "retained",
    "rationale": "Ventricular cardiac muscle cell RNA (MYL2/MYL3/MYH7) dominates (375/375 classified cardiomyocyte barcodes), with 377/382 positive on subtype markers and MYH7/MYH6 enriched across donors. MYL7/atrial co-detection in 204/382 and low-RNA/high-mt tails are minority technical or state caveats.",
    "alternative": null,
    "basis": [
      "Direct RNA identity patterns",
      "Developmental and subtype markers",
      "RNA-supported ventricular cardiac muscle cell members"
    ],
    "member_adjudications": [
      {
        "option": "Pair 10",
        "target_cl": "CL:1000413",
        "cells": 189,
        "verdict": "change",
        "reason": "Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors."
      },
      {
        "option": "Pair 7",
        "target_cl": "CL:2000046",
        "cells": 375,
        "verdict": "change",
        "reason": "Ventricular markers IRX4, HEY2, MYH7, MYL2 and MYL3 favor ventricular over generic cardiac muscle cell, while atrial NPPA and MYL4 are depleted."
      }
    ]
  }
}
```

:::{dropdown} View complete verbatim scverity tui cluster 13 --output runs/heart JSON
```json
{
  "cluster_key": "13",
  "display_name": "Cluster 17 (382 cells)",
  "stage1_id": "C014",
  "stage1_origins": {
    "13": 382
  },
  "cells": 382,
  "donors": 4,
  "annotation": {
    "stage2_draft_cl": "CL:2000046",
    "final_cluster_cl": "CL:2000046",
    "final_cluster_label": "ventricular cardiac muscle cell",
    "cluster_review_status": "confirmed",
    "member_cl_distribution": [
      {
        "cl_id": "CL:2000046",
        "label": "ventricular cardiac muscle cell",
        "cells": 368,
        "share": 0.9634
      },
      {
        "cl_id": "CL:0002144",
        "label": "capillary endothelial cell",
        "cells": 6,
        "share": 0.0157
      },
      {
        "cl_id": "CL:2000018",
        "label": "endothelial cell of coronary artery",
        "cells": 4,
        "share": 0.0105
      },
      {
        "cl_id": "CL:0002543",
        "label": "vein endothelial cell",
        "cells": 2,
        "share": 0.0052
      },
      {
        "cl_id": "CL:0000669",
        "label": "pericyte",
        "cells": 2,
        "share": 0.0052
      }
    ],
    "member_decision_counts": {
      "identity_pattern_change": 360,
      "review_member_contrast": 12,
      "provider_retained": 10
    }
  },
  "judgment_basis": {
    "stage1_summary": [
      {
        "origin_cluster": "13",
        "cells": 382,
        "hypothesis": "Ventricular cardiac muscle cell",
        "alternative": "Regular atrial cardiac myocyte",
        "interpretation": "Are these ventricular or atrial cardiomyocytes? Among 375 sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only, and versus matched cluster 16 the same pattern is 67/67 versus 0/86 (2/2 donors). MYH7/MYH6 are higher and VCAN/MYH11 lower in pseudobulk (3/3 donors), and specific markers ANKRD2, NRAP, S100A1 and oxidative phosphorylation GSEA favor the cluster. The 204/382 atrial-plus-ventricular co-detections are joint detection, not co-expression, and the minority endothelial vessel RNA (18/382) does not change the dominant program. Reference calls are cardiac muscle cell rather than atrial, and the muscle/slow/fast KG candidates are non-specific; QC is low UMI and 19.5% mitochondrial RNA, which raises ambient concern but does not exclude identity."
      }
    ],
    "stage2_tentative_decision": {
      "origin_cluster": "13",
      "tentative_cl": "CL:2000046",
      "tentative_label": "ventricular cardiac muscle cell",
      "decision": "RNA patterns: regular atrial cardiac myocyte (NPPA or MYL7 with MYL4 or MYH6) vs ventricular cardiac muscle cell (MYL2 or MYH7 with MYL3 or FHL2). Within this cluster (375 cardiomyocyte sarcomere-expressing barcodes jointly assayed): regular atrial cardiac myocyte only 0; ventricular cardiac muscle cell only 375; both 0; neither 0. Joint panel coverage: 382/382 cluster barcodes before conditioning. Versus cluster 16 (matched RNA rival; donor/panel matched; capture unverified; 2 matched donors), pooled counts here vs comparator and effects here minus comparator: regular atrial cardiac myocyte only 0/67 vs 86/86, equal-donor -100.0 pp (of 2 donors: 0 higher, 2 lower, 0 tied); ventricular cardiac muscle cell only 67/67 vs 0/86, equal-donor +100.0 pp (of 2 donors: 2 higher, 0 lower, 0 tied); both 0/67 vs 0/86; neither 0/67 vs 0/86. Cosine-specificity and detection-rate markers (382 cluster vs 25,450 remainder cells; 3 paired donors): ANKRD2 (COSG 0.78, 83% vs 2% cells, log2FC +5.9, 3/3 donors), NRAP (COSG 0.67, 86% vs 3% cells, log2FC +5.2, 3/3 donors), NPY6R (COSG 0.62, 75% vs 2% cells, log2FC +4.4, 3/3 donors), S100A1 (COSG 0.61, 100% vs 13% cells, log2FC +6.0, 3/3 donors), TRDN-AS1 (COSG 0.59, 82% vs 9% cells, log2FC +4.7, 3/3 donors), HRAT17 (COSG 0.58, 75% vs 3% cells, log2FC +4.4, 3/3 donors).",
      "rationale": "Among sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only pattern, and matched cluster 16 shows 67/67 ventricular-only versus 0/86 atrial-only in 2/2 donors, with ANKRD2, NRAP and S100A1 supporting ventricular cardiomyocyte rather than regular atrial myocyte.",
      "alternative": "CL:0002129",
      "basis": [
        "Direct RNA identity patterns",
        "Specific markers"
      ]
    },
    "stage3_reviewer_judgment": {
      "final_cl": "CL:2000046",
      "final_label": "ventricular cardiac muscle cell",
      "review_status": "confirmed",
      "decision": "retained",
      "rationale": "Ventricular cardiac muscle cell RNA (MYL2/MYL3/MYH7) dominates (375/375 classified cardiomyocyte barcodes), with 377/382 positive on subtype markers and MYH7/MYH6 enriched across donors. MYL7/atrial co-detection in 204/382 and low-RNA/high-mt tails are minority technical or state caveats.",
      "alternative": null,
      "basis": [
        "Direct RNA identity patterns",
        "Developmental and subtype markers",
        "RNA-supported ventricular cardiac muscle cell members"
      ],
      "member_adjudications": [
        {
          "option": "Pair 10",
          "target_cl": "CL:1000413",
          "cells": 189,
          "verdict": "change",
          "reason": "Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors."
        },
        {
          "option": "Pair 7",
          "target_cl": "CL:2000046",
          "cells": 375,
          "verdict": "change",
          "reason": "Ventricular markers IRX4, HEY2, MYH7, MYL2 and MYL3 favor ventricular over generic cardiac muscle cell, while atrial NPPA and MYL4 are depleted."
        }
      ]
    }
  },
  "provider_top5": {
    "status": "full_posterior_top5",
    "covered_cells": 382,
    "cluster_cells": 382,
    "top5_posterior_summary": [
      {
        "cl_id": "CL:0000746",
        "label": "cardiac muscle cell",
        "top1_cells": 367,
        "top5_any_cells": 371,
        "top5_share_of_covered": 0.9712,
        "mean_score_when_in_top5": 0.9482
      },
      {
        "cl_id": "CL:0000669",
        "label": "pericyte",
        "top1_cells": 2,
        "top5_any_cells": 366,
        "top5_share_of_covered": 0.9581,
        "mean_score_when_in_top5": 0.006
      },
      {
        "cl_id": "CL:0000359",
        "label": "vascular associated smooth muscle cell",
        "top1_cells": 0,
        "top5_any_cells": 321,
        "top5_share_of_covered": 0.8403,
        "mean_score_when_in_top5": 0.002
      },
      {
        "cl_id": "CL:0000186",
        "label": "myofibroblast cell",
        "top1_cells": 0,
        "top5_any_cells": 302,
        "top5_share_of_covered": 0.7906,
        "mean_score_when_in_top5": 0.001
      },
      {
        "cl_id": "CL:0000189",
        "label": "slow muscle cell",
        "top1_cells": 1,
        "top5_any_cells": 294,
        "top5_share_of_covered": 0.7696,
        "mean_score_when_in_top5": 0.0072
      }
    ],
    "posterior_status": "available"
  },
  "kg_summary": {
    "status": "measured",
    "top_profiles": [
      {
        "term": "CL:0000187",
        "genes": [
          "MYH7",
          "ACTA1",
          "MYH6",
          "MYO18B"
        ],
        "papers": [],
        "sources": [
          [
            "profile",
            53,
            4
          ]
        ],
        "score": 3.2036691410465137,
        "site_match": false,
        "recurrent_markers": false,
        "panel": "panel-2",
        "scope": "replicated",
        "matched": [
          380,
          12194
        ],
        "positive": [
          347,
          1670
        ],
        "donors": 3,
        "higher": 3,
        "delta_pp": 85.422,
        "marker_delta_pp": [
          80.096,
          65.768,
          57.648,
          6.337
        ],
        "name": "muscle cell"
      },
      {
        "term": "CL:0000190",
        "genes": [
          "NEXN",
          "TTN",
          "PDLIM3",
          "SVIL"
        ],
        "papers": [],
        "sources": [
          [
            "profile",
            55,
            1
          ]
        ],
        "score": 3.0803840877821282,
        "site_match": false,
        "recurrent_markers": false,
        "panel": "panel-2",
        "scope": "replicated",
        "matched": [
          380,
          12194
        ],
        "positive": [
          364,
          4545
        ],
        "donors": 3,
        "higher": 3,
        "delta_pp": 70.94,
        "marker_delta_pp": [
          71.29,
          61.289,
          35.602,
          20.561
        ],
        "name": "fast muscle cell"
      },
      {
        "term": "CL:0000189",
        "genes": [
          "TCAP",
          "ACTA1",
          "TNNC1",
          "TTN"
        ],
        "papers": [],
        "sources": [
          [
            "profile",
            54,
            1
          ]
        ],
        "score": 2.9425023438449327,
        "site_match": false,
        "recurrent_markers": false,
        "panel": "panel-2",
        "scope": "replicated",
        "matched": [
          380,
          12194
        ],
        "positive": [
          380,
          6809
        ],
        "donors": 3,
        "higher": 3,
        "delta_pp": 55.912,
        "marker_delta_pp": [
          56.031,
          65.768,
          55.887,
          61.289
        ],
        "name": "slow muscle cell"
      }
    ],
    "interpretation": "muscle cell（整理过的参考标记，缺少同部位或重复研究支持）的标记为 MYH7, ACTA1, MYH6, MYO18B。同一细胞检出至少两种，本群为 347/380，匹配对照为 1,670/12,194。3/3 位供者在本群更高。 fast muscle cell（整理过的参考标记，缺少同部位或重复研究支持）的标记为 NEXN, TTN, PDLIM3, SVIL。同一细胞检出至少两种，本群为 364/380，匹配对照为 4,545/12,194。3/3 位供者在本群更高。 slow muscle cell（整理过的参考标记，缺少同部位或重复研究支持）的标记为 TCAP, ACTA1, TNNC1, TTN。同一细胞检出至少两种，本群为 380/380，匹配对照为 6,809/12,194。3/3 位供者在本群更高。 这些候选使用同一份 RNA，仍需结合竞争标记鉴别。"
  },
  "cosg_vs_sibling": {
    "comparator_cluster": "2",
    "comparator_cl": "CL:0002129",
    "comparator_cells": 7929,
    "comparator_relation": "within_superlineage_sibling",
    "mu": 1.0,
    "top_markers": [
      {
        "gene": "S100A1",
        "cosg_score": 0.9769,
        "raw_cosine": 0.9776,
        "target_pct": 100.0,
        "sibling_pct": 4.55,
        "delta_pct_pp": 95.45,
        "paired_donors": 0,
        "concordant_donors": 0
      },
      {
        "gene": "COX7A1",
        "cosg_score": 0.9708,
        "raw_cosine": 0.9731,
        "target_pct": 100.0,
        "sibling_pct": 7.95,
        "delta_pct_pp": 92.05,
        "paired_donors": 0,
        "concordant_donors": 0
      },
      {
        "gene": "MYL2",
        "cosg_score": 0.9621,
        "raw_cosine": 0.9677,
        "target_pct": 100.0,
        "sibling_pct": 15.95,
        "delta_pct_pp": 84.05,
        "paired_donors": 0,
        "concordant_donors": 0
      },
      {
        "gene": "DES",
        "cosg_score": 0.9513,
        "raw_cosine": 0.9544,
        "target_pct": 100.0,
        "sibling_pct": 8.06,
        "delta_pct_pp": 91.94,
        "paired_donors": 0,
        "concordant_donors": 0
      },
      {
        "gene": "NRAP",
        "cosg_score": 0.8837,
        "raw_cosine": 0.8838,
        "target_pct": 86.13,
        "sibling_pct": 0.34,
        "delta_pct_pp": 85.79,
        "paired_donors": 0,
        "concordant_donors": 0
      },
      {
        "gene": "ANKRD2",
        "cosg_score": 0.8666,
        "raw_cosine": 0.8667,
        "target_pct": 82.72,
        "sibling_pct": 0.33,
        "delta_pct_pp": 82.39,
        "paired_donors": 0,
        "concordant_donors": 0
      },
      {
        "gene": "CHCHD2",
        "cosg_score": 0.8396,
        "raw_cosine": 0.8466,
        "target_pct": 90.31,
        "sibling_pct": 5.86,
        "delta_pct_pp": 84.45,
        "paired_donors": 0,
        "concordant_donors": 0
      },
      {
        "gene": "HSPB6",
        "cosg_score": 0.8279,
        "raw_cosine": 0.8282,
        "target_pct": 79.84,
        "sibling_pct": 1.32,
        "delta_pct_pp": 78.52,
        "paired_donors": 0,
        "concordant_donors": 0
      },
      {
        "gene": "NPY6R",
        "cosg_score": 0.8232,
        "raw_cosine": 0.8233,
        "target_pct": 75.13,
        "sibling_pct": 0.82,
        "delta_pct_pp": 74.31,
        "paired_donors": 0,
        "concordant_donors": 0
      },
      {
        "gene": "HRAT17",
        "cosg_score": 0.7923,
        "raw_cosine": 0.7946,
        "target_pct": 75.13,
        "sibling_pct": 3.38,
        "delta_pct_pp": 71.75,
        "paired_donors": 0,
        "concordant_donors": 0
      }
    ]
  },
  "qc": {
    "mad_outliers": {
      "low_rna": 34,
      "high_mt": 39
    },
    "decontx": {
      "observed_cells": 0,
      "median_contamination": null,
      "p90_contamination": null
    },
    "doublet": {
      "method": "scDblFinder",
      "scored_cells": 382,
      "called_cells": 0,
      "by_status": {
        "score_only": 382
      },
      "auto_flagged_cells": 0,
      "median_score": 0.00034,
      "p90_score": 0.00081
    }
  },
  "unresolved_diagnosis": {
    "is_unresolved": false,
    "has_unresolved_cells": true,
    "unresolved_union": 150,
    "cluster_review_status": "confirmed",
    "primary_root_causes": [
      "confirmed",
      "transitional_continuum"
    ],
    "unresolved_member_cells": 150,
    "open_questions": [],
    "subpopulation_open_questions": [
      {
        "kind": "transitional_continuum",
        "question": "Transitional continuum between regular atrial cardiac myocyte and ventricular cardiac muscle cell within cardiac muscle cell?",
        "reason": "651 clean singlets co-express multi-gene regular atrial cardiac myocyte (CL:0002129) and ventricular cardiac muscle cell (CL:2000046) programs at balanced activity within single-cell UMI budget (shared parent cardiac muscle cell, CL:0000746).",
        "competing_cl": [
          "CL:0002129",
          "CL:2000046"
        ],
        "parent_cl": "CL:0000746",
        "affected_cells": 150,
        "all_clusters_affected": 651,
        "prompt": "两套近缘谱系程序在洁净单细胞内平衡共表达，需结合轨迹推断、空间定位或蛋白标志物界定连续过渡谱边界。"
      }
    ]
  }
}
```
:::

### Highlight 2: Splitting Vascular Smooth Muscle From Pericytes (`5 split 1` & `5 split 2`)

Inside mural `Cluster 5` (`3,507` cells), Stage 3 validates a local `Split` across 5 donors, separating `691/700` `MYH11+` **vascular smooth muscle cells** (`5 split 1`, `CL:0000359`) from `2,807` `RGS5/ABCC9/KCNJ8+` **pericytes** (`5 split 2`, `CL:0000669`):

:::{dropdown} View verbatim judgment_basis and complete scverity tui cluster "5 split 1" JSON
`scverity tui cluster "5 split 1" --output runs/heart | jq '.judgment_basis'`:

```json
{
  "stage1_summary": [
    {
      "origin_cluster": "5",
      "cells": 700,
      "hypothesis": "pericyte",
      "alternative": "vascular associated smooth muscle cell",
      "interpretation": "Are these mainly pericytes or contractile vascular smooth muscle? Strong support for pericyte identity is donor-concordant higher mural markers such as NOTCH3 and PDGFRB, broad mural-program detection, and higher RGS5/PDGFRB co-detection than the remainder. Counterevidence is substantial smooth-muscle contractile RNA, including LMOD1, and higher MYH11 within batch; therefore a mixed mural population cannot be resolved as a single refined cell type. The same-barcode mural readout showed pericyte-only, smooth-muscle-only and both. Local neighbor RNA separates contractile versus other mural subsets only within those members. Co-detected fibroblast and ventricular cardiomyocyte programs are minority findings that do not define the whole cluster. UV-response genes ranked higher than the remainder, whereas inflammatory-response genes ranked lower, indicating state rather than lineage. Identity is not explained by QC because lineage RNA persisted in stress-positive cells. Same-RNA reference labels disagree with mural RNA."
    }
  ],
  "stage2_tentative_decision": {
    "origin_cluster": "5",
    "tentative_cl": "CL:0000669",
    "tentative_label": "pericyte",
    "decision": "Within the 3,496 jointly assayed cells with Vascular mural and smooth muscle RNA, Pericyte mural RNA alone in 1,748, Smooth muscle contractile RNA (LMOD1) alone in 49, both in 1,695. Cosine-specificity and detection-rate markers (3,507 cluster vs 22,325 remainder cells; 5 paired donors): CARMN (COSG 0.88, 91% vs 8% cells, log2FC +5.6, 5/5 donors), NOTCH3 (COSG 0.87, 92% vs 10% cells, log2FC +4.9, 5/5 donors), NDUFA4L2 (COSG 0.85, 93% vs 8% cells, log2FC +5.1, 5/5 donors), PDGFRB (COSG 0.85, 95% vs 9% cells, log2FC +4.6, 5/5 donors), EGFLAM (COSG 0.85, 82% vs 2% cells, log2FC +6.0, 5/5 donors), AGT (COSG 0.84, 89% vs 8% cells, log2FC +5.2, 5/5 donors).",
    "rationale": "Pericyte identity is favored over a single contractile smooth-muscle identity by broad pericyte-mural RNA and donor-concordant NOTCH3 and PDGFRB, but the mural panel shows 1,748 pericyte-only, 49 smooth-muscle-only and 1,695 both calls, so the cluster is a mixed mural population.",
    "alternative": "CL:0000359",
    "basis": [
      "Identity",
      "Specific markers"
    ]
  },
  "stage3_reviewer_judgment": {
    "final_cl": "CL:0000359",
    "final_label": "vascular associated smooth muscle cell",
    "review_status": "confirmed",
    "decision": "retained",
    "rationale": "MYH11 is detected in 691/700 cells and the vascular smooth-muscle marker pattern in 267/700 across 5/5 donors; smooth-muscle contractile RNA exceeds cluster 5 by 59.5 pp in 4/4 donors while fibroblast ECM RNA is lower by 34.8 pp. A minor pericyte-like fraction, cardiomyocyte RNA co-detection and a 1.55x dual-load tail remain, but the cluster-wide identity is supported.",
    "alternative": null,
    "basis": [
      "Developmental and subtype markers",
      "Specific markers",
      "Boundary programs"
    ],
    "member_adjudications": [
      {
        "option": "Pair 44",
        "target_cl": "CL:0000669",
        "cells": 38,
        "verdict": "change",
        "reason": "The disputed vascular-associated smooth-muscle calls show pericyte markers PLXDC1 and ISG15 with lower smooth-muscle ITGA8, PLN and CNN1, +67.5 pp advantage and 4/4 donors favoring pericyte; the within-parent descriptive contrast and near-flat unused-gene pericyte shift (+13.1 pp) do not support the retained smooth-muscle identity, and local paired DEG was unavailable."
      },
      {
        "option": "Pair 70",
        "target_cl": "CL:0000359",
        "cells": 9,
        "verdict": "change",
        "reason": "Vascular associated smooth muscle cell markers CNN1/ITGA8/PLN/KAT14 are co-detected in all 9 calls (+58.6 pp, 4/4 donors, +38.7 pp unused-gene shift) with higher smooth muscle contractile RNA, while pericyte markers PLXDC1/CSPG4/ISG15 are absent; the pericyte prior is outscored."
      },
      {
        "option": "Pair 98",
        "target_cl": "CL:0008034",
        "cells": 3,
        "verdict": "change",
        "reason": "Mural cell is favored over smooth muscle cell of prostate by donor-replicated NOTCH3 and PDGFRB co-detection (100% vs 8% and 11%); pericyte and vascular associated smooth muscle cell remain the competing mural subtypes, but both still support the proposed mural cell refinement."
      }
    ]
  }
}
```

Complete `scverity tui cluster "5 split 1" --output runs/heart`:

```json
{
  "cluster_key": "5 split 1",
  "display_name": "5 split 1",
  "stage1_id": "Cluster-5 split 1",
  "stage1_origins": {
    "5": 700
  },
  "cells": 700,
  "donors": 5,
  "annotation": {
    "stage2_draft_cl": "CL:0000669",
    "final_cluster_cl": "CL:0000359",
    "final_cluster_label": "vascular associated smooth muscle cell",
    "cluster_review_status": "confirmed",
    "member_cl_distribution": [
      {
        "cl_id": "CL:0000359",
        "label": "vascular associated smooth muscle cell",
        "cells": 681,
        "share": 0.9729
      },
      {
        "cl_id": "CL:0000669",
        "label": "pericyte",
        "cells": 12,
        "share": 0.0171
      },
      {
        "cl_id": "CL:0002144",
        "label": "capillary endothelial cell",
        "cells": 4,
        "share": 0.0057
      },
      {
        "cl_id": "CL:0008034",
        "label": "mural cell",
        "cells": 3,
        "share": 0.0043
      }
    ],
    "member_decision_counts": {
      "provider_retained": 693,
      "review_member_contrast": 7
    }
  },
  "judgment_basis": {
    "stage1_summary": [
      {
        "origin_cluster": "5",
        "cells": 700,
        "hypothesis": "pericyte",
        "alternative": "vascular associated smooth muscle cell",
        "interpretation": "Are these mainly pericytes or contractile vascular smooth muscle? Strong support for pericyte identity is donor-concordant higher mural markers such as NOTCH3 and PDGFRB, broad mural-program detection, and higher RGS5/PDGFRB co-detection than the remainder. Counterevidence is substantial smooth-muscle contractile RNA, including LMOD1, and higher MYH11 within batch; therefore a mixed mural population cannot be resolved as a single refined cell type. The same-barcode mural readout showed pericyte-only, smooth-muscle-only and both. Local neighbor RNA separates contractile versus other mural subsets only within those members. Co-detected fibroblast and ventricular cardiomyocyte programs are minority findings that do not define the whole cluster. UV-response genes ranked higher than the remainder, whereas inflammatory-response genes ranked lower, indicating state rather than lineage. Identity is not explained by QC because lineage RNA persisted in stress-positive cells. Same-RNA reference labels disagree with mural RNA."
      }
    ],
    "stage2_tentative_decision": {
      "origin_cluster": "5",
      "tentative_cl": "CL:0000669",
      "tentative_label": "pericyte",
      "decision": "Within the 3,496 jointly assayed cells with Vascular mural and smooth muscle RNA, Pericyte mural RNA alone in 1,748, Smooth muscle contractile RNA (LMOD1) alone in 49, both in 1,695. Cosine-specificity and detection-rate markers (3,507 cluster vs 22,325 remainder cells; 5 paired donors): CARMN (COSG 0.88, 91% vs 8% cells, log2FC +5.6, 5/5 donors), NOTCH3 (COSG 0.87, 92% vs 10% cells, log2FC +4.9, 5/5 donors), NDUFA4L2 (COSG 0.85, 93% vs 8% cells, log2FC +5.1, 5/5 donors), PDGFRB (COSG 0.85, 95% vs 9% cells, log2FC +4.6, 5/5 donors), EGFLAM (COSG 0.85, 82% vs 2% cells, log2FC +6.0, 5/5 donors), AGT (COSG 0.84, 89% vs 8% cells, log2FC +5.2, 5/5 donors).",
      "rationale": "Pericyte identity is favored over a single contractile smooth-muscle identity by broad pericyte-mural RNA and donor-concordant NOTCH3 and PDGFRB, but the mural panel shows 1,748 pericyte-only, 49 smooth-muscle-only and 1,695 both calls, so the cluster is a mixed mural population.",
      "alternative": "CL:0000359",
      "basis": [
        "Identity",
        "Specific markers"
      ]
    },
    "stage3_reviewer_judgment": {
      "final_cl": "CL:0000359",
      "final_label": "vascular associated smooth muscle cell",
      "review_status": "confirmed",
      "decision": "retained",
      "rationale": "MYH11 is detected in 691/700 cells and the vascular smooth-muscle marker pattern in 267/700 across 5/5 donors; smooth-muscle contractile RNA exceeds cluster 5 by 59.5 pp in 4/4 donors while fibroblast ECM RNA is lower by 34.8 pp. A minor pericyte-like fraction, cardiomyocyte RNA co-detection and a 1.55x dual-load tail remain, but the cluster-wide identity is supported.",
      "alternative": null,
      "basis": [
        "Developmental and subtype markers",
        "Specific markers",
        "Boundary programs"
      ],
      "member_adjudications": [
        {
          "option": "Pair 44",
          "target_cl": "CL:0000669",
          "cells": 38,
          "verdict": "change",
          "reason": "The disputed vascular-associated smooth-muscle calls show pericyte markers PLXDC1 and ISG15 with lower smooth-muscle ITGA8, PLN and CNN1, +67.5 pp advantage and 4/4 donors favoring pericyte; the within-parent descriptive contrast and near-flat unused-gene pericyte shift (+13.1 pp) do not support the retained smooth-muscle identity, and local paired DEG was unavailable."
        },
        {
          "option": "Pair 70",
          "target_cl": "CL:0000359",
          "cells": 9,
          "verdict": "change",
          "reason": "Vascular associated smooth muscle cell markers CNN1/ITGA8/PLN/KAT14 are co-detected in all 9 calls (+58.6 pp, 4/4 donors, +38.7 pp unused-gene shift) with higher smooth muscle contractile RNA, while pericyte markers PLXDC1/CSPG4/ISG15 are absent; the pericyte prior is outscored."
        },
        {
          "option": "Pair 98",
          "target_cl": "CL:0008034",
          "cells": 3,
          "verdict": "change",
          "reason": "Mural cell is favored over smooth muscle cell of prostate by donor-replicated NOTCH3 and PDGFRB co-detection (100% vs 8% and 11%); pericyte and vascular associated smooth muscle cell remain the competing mural subtypes, but both still support the proposed mural cell refinement."
        }
      ]
    }
  },
  "provider_top5": {
    "status": "full_posterior_top5",
    "covered_cells": 700,
    "cluster_cells": 700,
    "top5_posterior_summary": [
      {
        "cl_id": "CL:0000669",
        "label": "pericyte",
        "top1_cells": 11,
        "top5_any_cells": 699,
        "top5_share_of_covered": 0.9986,
        "mean_score_when_in_top5": 0.0491
      },
      {
        "cl_id": "CL:0000359",
        "label": "vascular associated smooth muscle cell",
        "top1_cells": 681,
        "top5_any_cells": 698,
        "top5_share_of_covered": 0.9971,
        "mean_score_when_in_top5": 0.8891
      },
      {
        "cl_id": "CL:1000487",
        "label": "smooth muscle cell of prostate",
        "top1_cells": 4,
        "top5_any_cells": 692,
        "top5_share_of_covered": 0.9886,
        "mean_score_when_in_top5": 0.0142
      },
      {
        "cl_id": "CL:0002504",
        "label": "enteric smooth muscle cell",
        "top1_cells": 0,
        "top5_any_cells": 689,
        "top5_share_of_covered": 0.9843,
        "mean_score_when_in_top5": 0.0088
      },
      {
        "cl_id": "CL:0002598",
        "label": "bronchial smooth muscle cell",
        "top1_cells": 0,
        "top5_any_cells": 687,
        "top5_share_of_covered": 0.9814,
        "mean_score_when_in_top5": 0.0099
      }
    ],
    "posterior_status": "available"
  },
  "kg_summary": {
    "status": "measured",
    "top_profiles": [
      {
        "term": "CL:0008034",
        "genes": [
          "TBX2",
          "GUCY1A1",
          "NFASC",
          "EDNRA"
        ],
        "papers": [
          "39730001"
        ],
        "sources": [
          [
            "profile",
            294,
            5
          ],
          [
            "study",
            "39730001",
            3478
          ]
        ],
        "score": 5.4712105274283775,
        "site_match": true,
        "recurrent_markers": false,
        "lineage_genes": [
          "DLC1",
          "NOTCH3",
          "PDGFRB",
          "RGS5"
        ],
        "lineage_positive": 692,
        "panel": "panel-2",
        "scope": "replicated",
        "matched": [
          698,
          19971
        ],
        "positive": [
          694,
          4102
        ],
        "donors": 5,
        "higher": 5,
        "delta_pp": 80.099,
        "marker_delta_pp": [
          78.938,
          66.917,
          64.495,
          72.354
        ],
        "name": "mural cell"
      },
      {
        "term": "CL:0000192",
        "genes": [
          "MYH11",
          "ACTA2"
        ],
        "papers": [
          "38092362",
          "38729152",
          "40303328",
          "40707447",
          "41202319",
          "41456646"
        ],
        "sources": [
          [
            "profile",
            56,
            19
          ],
          [
            "study",
            "38092362",
            1060
          ],
          [
            "study",
            "38729152",
            1059
          ],
          [
            "study",
            "40303328",
            1030
          ],
          [
            "study",
            "40707447",
            1082
          ],
          [
            "study",
            "41202319",
            1033
          ],
          [
            "study",
            "41456646",
            1080
          ]
        ],
        "score": 4.183148270870212,
        "site_match": false,
        "recurrent_markers": true,
        "lineage_genes": [
          "ACTA2",
          "CNN1",
          "MYH11",
          "TAGLN"
        ],
        "lineage_positive": 685,
        "panel": "panel-2",
        "scope": "replicated",
        "matched": [
          698,
          19971
        ],
        "positive": [
          685,
          664
        ],
        "donors": 5,
        "higher": 5,
        "delta_pp": 92.417,
        "marker_delta_pp": [
          89.533,
          65.713
        ],
        "name": "smooth muscle cell"
      },
      {
        "term": "CL:0000359",
        "genes": [
          "MYH11",
          "PLN",
          "ACTG2"
        ],
        "papers": [
          "39430238"
        ],
        "sources": [
          [
            "study",
            "39430238",
            1433
          ],
          [
            "study",
            "39430238",
            1437
          ]
        ],
        "score": 3.9366405673285074,
        "site_match": true,
        "recurrent_markers": false,
        "lineage_genes": [
          "ACTA2",
          "CNN1",
          "MYH11",
          "TAGLN"
        ],
        "lineage_positive": 634,
        "panel": "panel-2",
        "scope": "replicated",
        "matched": [
          698,
          19971
        ],
        "positive": [
          634,
          662
        ],
        "donors": 5,
        "higher": 5,
        "delta_pp": 88.103,
        "marker_delta_pp": [
          89.533,
          58.774,
          21.557
        ],
        "name": "vascular associated smooth muscle cell"
      }
    ],
    "interpretation": "mural cell（1 篇文献，解剖部位匹配）的标记为 TBX2, GUCY1A1, NFASC, EDNRA。同一细胞检出至少两种，本群为 694/698，匹配对照为 4,102/19,971。5/5 位供者在本群更高。其中 692/694 个同时检出至少两种谱系标记（DLC1, NOTCH3, PDGFRB, RGS5）。 smooth muscle cell（6 篇文献，标记在多篇论文中出现）的标记为 MYH11, ACTA2。同一细胞检出至少两种，本群为 685/698，匹配对照为 664/19,971。5/5 位供者在本群更高。其中 685/685 个同时检出至少两种谱系标记（ACTA2, CNN1, MYH11, TAGLN）。 vascular associated smooth muscle cell（1 篇文献，解剖部位匹配）的标记为 MYH11, PLN, ACTG2。同一细胞检出至少两种，本群为 634/698，匹配对照为 662/19,971。5/5 位供者在本群更高。其中 634/634 个同时检出至少两种谱系标记（ACTA2, CNN1, MYH11, TAGLN）。 这些候选使用同一份 RNA，仍需结合竞争标记鉴别。"
  },
  "cosg_vs_sibling": {
    "comparator_cluster": "2",
    "comparator_cl": "CL:0002129",
    "comparator_cells": 7929,
    "comparator_relation": "within_superlineage_sibling",
    "mu": 1.0,
    "top_markers": [
      {
        "gene": "PLA2G5",
        "cosg_score": 0.9491,
        "raw_cosine": 0.9494,
        "target_pct": 99.14,
        "sibling_pct": 1.74,
        "delta_pct_pp": 97.4,
        "paired_donors": 1,
        "concordant_donors": 0
      },
      {
        "gene": "MYH11",
        "cosg_score": 0.9336,
        "raw_cosine": 0.938,
        "target_pct": 98.71,
        "sibling_pct": 11.91,
        "delta_pct_pp": 86.81,
        "paired_donors": 1,
        "concordant_donors": 0
      },
      {
        "gene": "CASQ2",
        "cosg_score": 0.9151,
        "raw_cosine": 0.9156,
        "target_pct": 93.71,
        "sibling_pct": 2.56,
        "delta_pct_pp": 91.15,
        "paired_donors": 1,
        "concordant_donors": 0
      },
      {
        "gene": "EBF1",
        "cosg_score": 0.9127,
        "raw_cosine": 0.9168,
        "target_pct": 97.0,
        "sibling_pct": 7.2,
        "delta_pct_pp": 89.8,
        "paired_donors": 1,
        "concordant_donors": 0
      },
      {
        "gene": "PDGFRB",
        "cosg_score": 0.908,
        "raw_cosine": 0.9086,
        "target_pct": 92.71,
        "sibling_pct": 2.76,
        "delta_pct_pp": 89.95,
        "paired_donors": 1,
        "concordant_donors": 0
      },
      {
        "gene": "NR2F2-AS1",
        "cosg_score": 0.8998,
        "raw_cosine": 0.9009,
        "target_pct": 92.0,
        "sibling_pct": 3.83,
        "delta_pct_pp": 88.17,
        "paired_donors": 1,
        "concordant_donors": 0
      },
      {
        "gene": "CLMN",
        "cosg_score": 0.8964,
        "raw_cosine": 0.8974,
        "target_pct": 91.0,
        "sibling_pct": 3.78,
        "delta_pct_pp": 87.22,
        "paired_donors": 1,
        "concordant_donors": 0
      },
      {
        "gene": "RGS6",
        "cosg_score": 0.8938,
        "raw_cosine": 0.8946,
        "target_pct": 91.14,
        "sibling_pct": 3.83,
        "delta_pct_pp": 87.31,
        "paired_donors": 1,
        "concordant_donors": 0
      },
      {
        "gene": "NIBAN1",
        "cosg_score": 0.8926,
        "raw_cosine": 0.8954,
        "target_pct": 93.57,
        "sibling_pct": 5.5,
        "delta_pct_pp": 88.07,
        "paired_donors": 1,
        "concordant_donors": 0
      },
      {
        "gene": "CARMN",
        "cosg_score": 0.8882,
        "raw_cosine": 0.8996,
        "target_pct": 95.71,
        "sibling_pct": 18.53,
        "delta_pct_pp": 77.19,
        "paired_donors": 1,
        "concordant_donors": 0
      }
    ]
  },
  "qc": {
    "mad_outliers": {
      "low_rna": 0,
      "high_mt": 16
    },
    "decontx": {
      "observed_cells": 0,
      "median_contamination": null,
      "p90_contamination": null
    },
    "doublet": {
      "method": "scDblFinder",
      "scored_cells": 700,
      "called_cells": 0,
      "by_status": {
        "score_only": 700
      },
      "auto_flagged_cells": 0,
      "median_score": 0.00075,
      "p90_score": 0.04378
    }
  },
  "unresolved_diagnosis": {
    "is_unresolved": false,
    "has_unresolved_cells": true,
    "unresolved_union": 496,
    "cluster_review_status": "confirmed",
    "primary_root_causes": [
      "confirmed",
      "transitional_continuum"
    ],
    "unresolved_member_cells": 496,
    "open_questions": [],
    "subpopulation_open_questions": [
      {
        "kind": "transitional_continuum",
        "question": "Transitional continuum between pericyte and vascular associated smooth muscle cell within mural cell?",
        "reason": "2065 clean singlets co-express multi-gene pericyte (CL:0000669) and vascular associated smooth muscle cell (CL:0000359) programs at balanced activity within single-cell UMI budget (shared parent mural cell, CL:0008034).",
        "competing_cl": [
          "CL:0000669",
          "CL:0000359"
        ],
        "parent_cl": "CL:0008034",
        "affected_cells": 496,
        "all_clusters_affected": 2065,
        "prompt": "两套近缘谱系程序在洁净单细胞内平衡共表达，需结合轨迹推断、空间定位或蛋白标志物界定连续过渡谱边界。"
      }
    ]
  }
}
```
:::

### Highlight 3: Splitting 50 NK Cells Out of a Shared Cytotoxic T-Cell Cluster (`10 split 1`)

Because `CD8+` T cells and NK cells share lytic granules (`GZMB/PRF1`), they co-cluster in `Cluster 10` (`510` cells). Stage 3 isolates a `KLRD1/NCR1/FCER1G+` TCR-negative subset, splitting out `50` **natural killer cells** (`10 split 1`, `CL:0000623`) from `460` `CD8+` T cells:

:::{dropdown} View verbatim judgment_basis and complete scverity tui cluster "10 split 1" JSON
`scverity tui cluster "10 split 1" --output runs/heart | jq '.judgment_basis'`:

```json
{
  "stage1_summary": [
    {
      "origin_cluster": "10",
      "cells": 50,
      "hypothesis": "CD8-positive, alpha-beta T cell with effector activity",
      "alternative": "Natural killer cell",
      "interpretation": "Are these CD8 T cells or NK cells? Within 505 jointly assayed barcodes, T-cell receptor complex RNA alone occurs in 181 versus NK-only in 116 (both 31, neither 177); within T-cell receptor-positive cells, CD8 coreceptor RNA alone is 136 versus CD4-associated alone 28. CD8 beta over CD4 constant-region RNA favors 3/4 donors, and CD3G/GZMB pseudobulk shifts and T-cell markers (SKAP1, CD247, ITK) favor T lineage. The 157 CD16/CD56-dim NK reference calls conflict, and 54 jointly show ventricular cardiomyocyte plus myeloid RNA, but that is joint detection rather than co-expression; NK vs T RNA overlaps in a minority. Effector/cytotoxic and terminal effector programs are activity states within the CD8 parent, not separate lineages: cytokine/lytic RNA is higher than matched peers in 2/2 donors with GZMB/PRF1 high and TCF7 lower, and FGFBP2/CX3CR1/KLRG1 members show GNLY/GZMH higher and IL7R lower in 2/2 donors. The local 61-cell comparison separates a THEMIS/INPP4B/CD3D-high program from an FCER1G/HSH2D/TYROBP-high neighbor program, with 49 target-only and 45 neighbor-only barcodes, and is limited to those members, not the whole parent. Reference labels for activated CD8, CD4 cytotoxic T and mature NK T cells lack a matched same-prior contrast. Immune activation GSEA is higher and EMT lower in the cluster versus remainder (pathway FDR); IL10 direction disagrees between summaries. Mitochondrial RNA is high and UMIs low relative to remainder, so QC does not establish identity."
    }
  ],
  "stage2_tentative_decision": {
    "origin_cluster": "10",
    "tentative_cl": "CL:0000625",
    "tentative_label": "CD8-positive, alpha-beta T cell",
    "decision": "RNA patterns: natural killer cell (KLRD1 with NCR1 or NCAM1 with FCER1G or TYROBP) vs T cell (CD3D or CD3E or CD3G with TRAC or TRDC). Within this cluster (505 barcodes jointly assayed): natural killer cell only 116; T cell only 181; both 31; neither 177. Joint panel coverage: 505/510 cluster barcodes. No matched RNA comparator reported. Within 505 jointly assayed cells in this cluster, CD8 beta and alpha-beta receptor constant-region RNA alone (66) was detected more often than CD4 and alpha-beta receptor constant-region RNA alone (28); 1 detected both and 410 detected neither. Eligible donors: 3/4 favored the first pattern alone, 1/4 the second, 0 tied. RNA candidate — CD4-positive, alpha-beta T cell. Coreceptor/receptor RNA favors this lineage; receptor pairing and surface expression are not measured. RNA candidate — CD8-positive, alpha-beta T cell. CD8 beta supports conventional CD8 over CD8 alpha alone; receptor pairing and surface expression are not measured.",
    "rationale": "T-cell receptor complex RNA alone exceeds natural-killer-only RNA (181 versus 116), and among receptor-positive cells CD8 coreceptor RNA alone greatly outnumbers CD4-associated RNA (136 versus 28) with CD8 beta favoring conventional CD8, so this is a CD8-positive alpha-beta T cell rather than an NK cell, while cytotoxic RNA indicates an effector state rather than establishing a separate subtype.",
    "alternative": "CL:0000623",
    "basis": [
      "Direct RNA identity patterns",
      "Identity"
    ]
  },
  "stage3_reviewer_judgment": {
    "final_cl": "CL:0000623",
    "final_label": "natural killer cell",
    "review_status": "confirmed",
    "decision": "retained",
    "rationale": "NK-only RNA dominates (37/50; 36/49 vs 61/372 in cluster 10, +57.5 pp) with NK-enriched RNA in 48/50 and cytotoxic granules in 50/50; T-cell-only RNA is 3/50. Gamma-delta TCR RNA is detected but below T-cell-complex expectation, supporting NK over gamma-delta T; the 6/50 myeloid/vascular dual-RNA tail remains compatible with ambient RNA or doublets.",
    "alternative": null,
    "basis": [
      "Direct RNA identity patterns",
      "Programs",
      "Neighbor"
    ],
    "member_adjudications": [
      {
        "option": "Pair 102",
        "target_cl": "CL:0000940",
        "cells": 2,
        "verdict": "change",
        "reason": "Mucosal-associated invariant T cell is favored over CD16-positive CD56-dim natural killer cell by SLC4A10, TRAC, GZMK, and KLRB1 co-detection, with only one donor supporting the unused-gene comparison and one CD3-related marker absent."
      }
    ]
  }
}
```

Complete `scverity tui cluster "10 split 1" --output runs/heart`:

```json
{
  "cluster_key": "10 split 1",
  "display_name": "10 split 1",
  "stage1_id": "Cluster-10 split 1",
  "stage1_origins": {
    "10": 50
  },
  "cells": 50,
  "donors": 3,
  "annotation": {
    "stage2_draft_cl": "CL:0000625",
    "final_cluster_cl": "CL:0000623",
    "final_cluster_label": "natural killer cell",
    "cluster_review_status": "confirmed",
    "member_cl_distribution": [
      {
        "cl_id": "CL:0000939",
        "label": "CD16-positive, CD56-dim natural killer cell, human",
        "cells": 43,
        "share": 0.86
      },
      {
        "cl_id": "CL:0000814",
        "label": "mature NK T cell",
        "cells": 5,
        "share": 0.1
      },
      {
        "cl_id": "CL:0000940",
        "label": "mucosal-associated invariant T cell",
        "cells": 1,
        "share": 0.02
      },
      {
        "cl_id": "CL:0001062",
        "label": "effector memory CD8-positive, alpha-beta T cell, terminally differentiated",
        "cells": 1,
        "share": 0.02
      }
    ],
    "member_decision_counts": {
      "provider_retained": 48,
      "review_member_contrast": 1,
      "replicated_rna_identity_change": 1
    }
  },
  "judgment_basis": {
    "stage1_summary": [
      {
        "origin_cluster": "10",
        "cells": 50,
        "hypothesis": "CD8-positive, alpha-beta T cell with effector activity",
        "alternative": "Natural killer cell",
        "interpretation": "Are these CD8 T cells or NK cells? Within 505 jointly assayed barcodes, T-cell receptor complex RNA alone occurs in 181 versus NK-only in 116 (both 31, neither 177); within T-cell receptor-positive cells, CD8 coreceptor RNA alone is 136 versus CD4-associated alone 28. CD8 beta over CD4 constant-region RNA favors 3/4 donors, and CD3G/GZMB pseudobulk shifts and T-cell markers (SKAP1, CD247, ITK) favor T lineage. The 157 CD16/CD56-dim NK reference calls conflict, and 54 jointly show ventricular cardiomyocyte plus myeloid RNA, but that is joint detection rather than co-expression; NK vs T RNA overlaps in a minority. Effector/cytotoxic and terminal effector programs are activity states within the CD8 parent, not separate lineages: cytokine/lytic RNA is higher than matched peers in 2/2 donors with GZMB/PRF1 high and TCF7 lower, and FGFBP2/CX3CR1/KLRG1 members show GNLY/GZMH higher and IL7R lower in 2/2 donors. The local 61-cell comparison separates a THEMIS/INPP4B/CD3D-high program from an FCER1G/HSH2D/TYROBP-high neighbor program, with 49 target-only and 45 neighbor-only barcodes, and is limited to those members, not the whole parent. Reference labels for activated CD8, CD4 cytotoxic T and mature NK T cells lack a matched same-prior contrast. Immune activation GSEA is higher and EMT lower in the cluster versus remainder (pathway FDR); IL10 direction disagrees between summaries. Mitochondrial RNA is high and UMIs low relative to remainder, so QC does not establish identity."
      }
    ],
    "stage2_tentative_decision": {
      "origin_cluster": "10",
      "tentative_cl": "CL:0000625",
      "tentative_label": "CD8-positive, alpha-beta T cell",
      "decision": "RNA patterns: natural killer cell (KLRD1 with NCR1 or NCAM1 with FCER1G or TYROBP) vs T cell (CD3D or CD3E or CD3G with TRAC or TRDC). Within this cluster (505 barcodes jointly assayed): natural killer cell only 116; T cell only 181; both 31; neither 177. Joint panel coverage: 505/510 cluster barcodes. No matched RNA comparator reported. Within 505 jointly assayed cells in this cluster, CD8 beta and alpha-beta receptor constant-region RNA alone (66) was detected more often than CD4 and alpha-beta receptor constant-region RNA alone (28); 1 detected both and 410 detected neither. Eligible donors: 3/4 favored the first pattern alone, 1/4 the second, 0 tied. RNA candidate — CD4-positive, alpha-beta T cell. Coreceptor/receptor RNA favors this lineage; receptor pairing and surface expression are not measured. RNA candidate — CD8-positive, alpha-beta T cell. CD8 beta supports conventional CD8 over CD8 alpha alone; receptor pairing and surface expression are not measured.",
      "rationale": "T-cell receptor complex RNA alone exceeds natural-killer-only RNA (181 versus 116), and among receptor-positive cells CD8 coreceptor RNA alone greatly outnumbers CD4-associated RNA (136 versus 28) with CD8 beta favoring conventional CD8, so this is a CD8-positive alpha-beta T cell rather than an NK cell, while cytotoxic RNA indicates an effector state rather than establishing a separate subtype.",
      "alternative": "CL:0000623",
      "basis": [
        "Direct RNA identity patterns",
        "Identity"
      ]
    },
    "stage3_reviewer_judgment": {
      "final_cl": "CL:0000623",
      "final_label": "natural killer cell",
      "review_status": "confirmed",
      "decision": "retained",
      "rationale": "NK-only RNA dominates (37/50; 36/49 vs 61/372 in cluster 10, +57.5 pp) with NK-enriched RNA in 48/50 and cytotoxic granules in 50/50; T-cell-only RNA is 3/50. Gamma-delta TCR RNA is detected but below T-cell-complex expectation, supporting NK over gamma-delta T; the 6/50 myeloid/vascular dual-RNA tail remains compatible with ambient RNA or doublets.",
      "alternative": null,
      "basis": [
        "Direct RNA identity patterns",
        "Programs",
        "Neighbor"
      ],
      "member_adjudications": [
        {
          "option": "Pair 102",
          "target_cl": "CL:0000940",
          "cells": 2,
          "verdict": "change",
          "reason": "Mucosal-associated invariant T cell is favored over CD16-positive CD56-dim natural killer cell by SLC4A10, TRAC, GZMK, and KLRB1 co-detection, with only one donor supporting the unused-gene comparison and one CD3-related marker absent."
        }
      ]
    }
  },
  "provider_top5": {
    "status": "full_posterior_top5",
    "covered_cells": 50,
    "cluster_cells": 50,
    "top5_posterior_summary": [
      {
        "cl_id": "CL:0000814",
        "label": "mature NK T cell",
        "top1_cells": 5,
        "top5_any_cells": 50,
        "top5_share_of_covered": 1.0,
        "mean_score_when_in_top5": 0.0737
      },
      {
        "cl_id": "CL:0000939",
        "label": "CD16-positive, CD56-dim natural killer cell, human",
        "top1_cells": 44,
        "top5_any_cells": 49,
        "top5_share_of_covered": 0.98,
        "mean_score_when_in_top5": 0.5279
      },
      {
        "cl_id": "CL:0000938",
        "label": "CD16-negative, CD56-bright natural killer cell, human",
        "top1_cells": 0,
        "top5_any_cells": 49,
        "top5_share_of_covered": 0.98,
        "mean_score_when_in_top5": 0.2723
      },
      {
        "cl_id": "CL:0000794",
        "label": "CD8-positive, alpha-beta cytotoxic T cell",
        "top1_cells": 1,
        "top5_any_cells": 45,
        "top5_share_of_covered": 0.9,
        "mean_score_when_in_top5": 0.0283
      },
      {
        "cl_id": "CL:0000623",
        "label": "natural killer cell",
        "top1_cells": 0,
        "top5_any_cells": 44,
        "top5_share_of_covered": 0.88,
        "mean_score_when_in_top5": 0.0267
      }
    ],
    "posterior_status": "available"
  },
  "kg_summary": {
    "status": "measured",
    "top_profiles": [
      {
        "term": "CL:0000623",
        "genes": [
          "NCR1",
          "KLRF1"
        ],
        "papers": [
          "39784532"
        ],
        "sources": [
          [
            "study",
            "39784532",
            1763
          ]
        ],
        "score": 3.7400907092113647,
        "site_match": false,
        "recurrent_markers": true,
        "lineage_genes": [
          "FCGR3A",
          "KLRF1",
          "NCAM1",
          "NCR1"
        ],
        "lineage_positive": 39,
        "panel": "panel-2",
        "scope": "replicated",
        "matched": [
          49,
          5287
        ],
        "positive": [
          39,
          25
        ],
        "donors": 2,
        "higher": 2,
        "delta_pp": 79.102,
        "marker_delta_pp": [
          78.788,
          94.076
        ],
        "name": "natural killer cell"
      },
      {
        "term": "CL:0000542",
        "genes": [
          "SKAP1",
          "CHST11",
          "IKZF1",
          "CD247"
        ],
        "papers": [],
        "sources": [
          [
            "profile",
            85,
            1
          ]
        ],
        "score": 3.6004208159120177,
        "site_match": false,
        "recurrent_markers": false,
        "panel": "panel-2",
        "scope": "replicated",
        "matched": [
          49,
          5287
        ],
        "positive": [
          49,
          365
        ],
        "donors": 2,
        "higher": 2,
        "delta_pp": 92.804,
        "marker_delta_pp": [
          96.592,
          65.727,
          88.853,
          96.879
        ],
        "name": "lymphocyte"
      },
      {
        "term": "CL:0000738",
        "genes": [
          "LCP1",
          "HCST",
          "PTPRC",
          "SRGN"
        ],
        "papers": [],
        "sources": [
          [
            "profile",
            116,
            7
          ]
        ],
        "score": 3.092295203850689,
        "site_match": false,
        "recurrent_markers": false,
        "panel": "panel-2",
        "scope": "replicated",
        "matched": [
          49,
          5287
        ],
        "positive": [
          49,
          467
        ],
        "donors": 2,
        "higher": 2,
        "delta_pp": 90.557,
        "marker_delta_pp": [
          90.974,
          89.843,
          90.98,
          39.794
        ],
        "name": "leukocyte"
      }
    ],
    "interpretation": "natural killer cell（1 篇文献，标记在多篇论文中出现）的标记为 NCR1, KLRF1。同一细胞检出至少两种，本群为 39/49，匹配对照为 25/5,287。2/2 位供者在本群更高。其中 39/39 个同时检出至少两种谱系标记（FCGR3A, KLRF1, NCAM1, NCR1）。 lymphocyte（整理过的参考标记，缺少同部位或重复研究支持）的标记为 SKAP1, CHST11, IKZF1, CD247。同一细胞检出至少两种，本群为 49/49，匹配对照为 365/5,287。2/2 位供者在本群更高。 leukocyte（整理过的参考标记，缺少同部位或重复研究支持）的标记为 LCP1, HCST, PTPRC, SRGN。同一细胞检出至少两种，本群为 49/49，匹配对照为 467/5,287。2/2 位供者在本群更高。 这些候选使用同一份 RNA，仍需结合竞争标记鉴别。"
  },
  "cosg_vs_sibling": {
    "comparator_cluster": "10 split 2",
    "comparator_cl": "CL:0000794",
    "comparator_cells": 460,
    "comparator_relation": "within_superlineage_sibling",
    "mu": 1.0,
    "top_markers": [
      {
        "gene": "KIR3DL2",
        "cosg_score": 0.3632,
        "raw_cosine": 0.4196,
        "target_pct": 42.0,
        "sibling_pct": 5.87,
        "delta_pct_pp": 36.13,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "ENSG00000229740",
        "cosg_score": 0.3363,
        "raw_cosine": 0.3363,
        "target_pct": 12.0,
        "sibling_pct": 0.0,
        "delta_pct_pp": 12.0,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "L3MBTL4",
        "cosg_score": 0.2973,
        "raw_cosine": 0.397,
        "target_pct": 48.0,
        "sibling_pct": 9.78,
        "delta_pct_pp": 38.22,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "ENSG00000273112",
        "cosg_score": 0.2909,
        "raw_cosine": 0.3864,
        "target_pct": 52.0,
        "sibling_pct": 8.04,
        "delta_pct_pp": 43.96,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "LINGO2",
        "cosg_score": 0.2825,
        "raw_cosine": 0.3906,
        "target_pct": 46.0,
        "sibling_pct": 10.65,
        "delta_pct_pp": 35.35,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "PPM1L",
        "cosg_score": 0.2789,
        "raw_cosine": 0.472,
        "target_pct": 80.0,
        "sibling_pct": 25.43,
        "delta_pct_pp": 54.57,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "MIR181A1HG",
        "cosg_score": 0.2657,
        "raw_cosine": 0.3901,
        "target_pct": 54.0,
        "sibling_pct": 12.83,
        "delta_pct_pp": 41.17,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "BNC2",
        "cosg_score": 0.2593,
        "raw_cosine": 0.4335,
        "target_pct": 76.0,
        "sibling_pct": 20.43,
        "delta_pct_pp": 55.57,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "ENSG00000229976",
        "cosg_score": 0.2568,
        "raw_cosine": 0.2579,
        "target_pct": 8.0,
        "sibling_pct": 0.22,
        "delta_pct_pp": 7.78,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "HAVCR2",
        "cosg_score": 0.256,
        "raw_cosine": 0.4456,
        "target_pct": 76.0,
        "sibling_pct": 24.35,
        "delta_pct_pp": 51.65,
        "paired_donors": 2,
        "concordant_donors": 2
      }
    ]
  },
  "qc": {
    "mad_outliers": {
      "low_rna": 0,
      "high_mt": 0
    },
    "decontx": {
      "observed_cells": 0,
      "median_contamination": null,
      "p90_contamination": null
    },
    "doublet": {
      "method": "scDblFinder",
      "scored_cells": 50,
      "called_cells": 0,
      "by_status": {
        "score_only": 50
      },
      "auto_flagged_cells": 0,
      "median_score": 0.00049,
      "p90_score": 0.00214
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

:::{dropdown} View complete verbatim hypotheses: scverity tui hypotheses --output runs/heart (all 15 items)
```text
====================================================================================
[scVerity · Stage 3 Open Hypotheses] 共 15 项可证伪未决/过渡态假设 (覆盖 8,107 个细胞)
------------------------------------------------------------------------------------
  * HYP-001-mural_pericyte_vsmc_continuu [transitional_continuum] clusters=11 split 2,14,2,5 split 1,5 split 2 cells=2,065
    问题: Transitional continuum between pericyte and vascular associated smooth muscle cell within mural cell?
    证据: 2065 clean singlets co-express multi-gene pericyte (CL:0000669) and vascular associated smooth muscle cell (CL:0000359) programs at balanced activity within single-cell UMI budget (shared parent mural cell, CL:0008034).
      - H1: pericyte (CL:0000669) [commit_pole_a] [markers: RGS5, NOTCH3, KCNJ8, ABCC9, HIGD1B]
      - H2: vascular associated smooth muscle cell (CL:0000359) [commit_pole_b] [markers: MYH11, CNN1, PLN, ACTG2, LMOD1]
      - H3: mural cell (CL:0008034) [shared_parent_continuum] [markers: RGS5, NOTCH3, KCNJ8, ABCC9, MYH11]
  * HYP-002-monocyte_macrophage_differen [transitional_continuum] clusters=2,8 cells=318
    问题: Transitional continuum between monocyte and macrophage within mononuclear phagocyte?
    证据: 318 clean singlets co-express multi-gene monocyte (CL:0000576) and macrophage (CL:0000235) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
      - H1: monocyte (CL:0000576) [commit_pole_a] [markers: CD14, FCN1, S100A8, S100A9, S100A12]
      - H2: macrophage (CL:0000235) [commit_pole_b] [markers: C1QA, C1QB, C1QC, MRC1, CD163]
      - H3: mononuclear phagocyte (CL:0000113) [shared_parent_continuum] [markers: CD14, FCN1, S100A8, S100A9, C1QA]
  * HYP-003-macrophage_cdc2_mononuclear_ [transitional_continuum] clusters=8 cells=48
    问题: Transitional continuum between macrophage and conventional dendritic cell within mononuclear phagocyte?
    证据: 48 clean singlets co-express multi-gene macrophage (CL:0000235) and conventional dendritic cell (CL:0000990) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
      - H1: macrophage (CL:0000235) [commit_pole_a] [markers: C1QA, C1QB, C1QC, MRC1, CD163]
      - H2: conventional dendritic cell (CL:0000990) [commit_pole_b] [markers: CD1C, FCER1A, CLEC10A, CD1E, PKIB]
      - H3: mononuclear phagocyte (CL:0000113) [shared_parent_continuum] [markers: C1QA, C1QB, C1QC, MRC1, CD1C]
  * HYP-004-endothelial_arterio_capillar [transitional_continuum] clusters=1,14,2,4,5 split 2,7,9 cells=1,540
    问题: Transitional continuum between endothelial cell of artery and capillary endothelial cell within blood vessel endothelial cell?
    证据: 1540 clean singlets co-express multi-gene endothelial cell of artery (CL:1000413) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
      - H1: endothelial cell of artery (CL:1000413) [commit_pole_a] [markers: GJA5, SEMA3G, BMX, DKK2, HEY1]
      - H2: capillary endothelial cell (CL:0002144) [commit_pole_b] [markers: CA4, RGCC, FCN3, BTNL9, CD36]
      - H3: blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] [markers: GJA5, SEMA3G, BMX, DKK2, CA4]
  * HYP-005-endothelial_veno_capillary_z [transitional_continuum] clusters=1,2,5 split 2,7,9 cells=360
    问题: Transitional continuum between vein endothelial cell and capillary endothelial cell within blood vessel endothelial cell?
    证据: 360 clean singlets co-express multi-gene vein endothelial cell (CL:0002543) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
      - H1: vein endothelial cell (CL:0002543) [commit_pole_a] [markers: ACKR1, SELE, VCAM1, NR2F2, CPE]
      - H2: capillary endothelial cell (CL:0002144) [commit_pole_b] [markers: CA4, RGCC, FCN3, BTNL9, CD36]
      - H3: blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] [markers: ACKR1, SELE, VCAM1, NR2F2, CA4]
  * HYP-006-fibroblast_myofibroblast_act [transitional_continuum] clusters=11 split 1,11 split 2,2,5 split 2 cells=451
    问题: Transitional continuum between fibroblast and myofibroblast cell within connective tissue cell?
    证据: 451 clean singlets co-express multi-gene fibroblast (CL:0000057) and myofibroblast cell (CL:0000186) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).
      - H1: fibroblast (CL:0000057) [commit_pole_a] [markers: DCN, LUM, PDGFRA, FBLN1, CFD]
      - H2: myofibroblast cell (CL:0000186) [commit_pole_b] [markers: ACTA2, TAGLN, POSTN, CTHRC1, COL11A1]
      - H3: connective tissue cell (CL:0002320) [shared_parent_continuum] [markers: DCN, LUM, PDGFRA, FBLN1, ACTA2]
  * HYP-007-cardiomyocyte_atrial_ventric [transitional_continuum] clusters=13,15,2,3 cells=651
    问题: Transitional continuum between regular atrial cardiac myocyte and ventricular cardiac muscle cell within cardiac muscle cell?
    证据: 651 clean singlets co-express multi-gene regular atrial cardiac myocyte (CL:0002129) and ventricular cardiac muscle cell (CL:2000046) programs at balanced activity within single-cell UMI budget (shared parent cardiac muscle cell, CL:0000746).
      - H1: regular atrial cardiac myocyte (CL:0002129) [commit_pole_a] [markers: NPPA, MYL7, MYL4, MYH6, NR2F2]
      - H2: ventricular cardiac muscle cell (CL:2000046) [commit_pole_b] [markers: MYL2, MYH7, MYL3, FHL2, HEY2]
      - H3: cardiac muscle cell (CL:0000746) [shared_parent_continuum] [markers: NPPA, MYL7, MYL4, MYH6, MYL2]
  * HYP-008-mitotic_cell_cycle_masked_fi [proliferation_state_masked] clusters=10 split 2,2,8 cells=25
    问题: Active mitotic cell-cycle program masking fine lineage subtype commitment?
    证据: 25 actively proliferating singlets express S/G2/M mitotic core transcripts while lacking unambiguous single-branch fine subtype markers across central memory CD4-positive, alpha-beta T cell, T follicular helper cell, CD4-positive, alpha-beta cytotoxic T cell.
      - H1: central memory CD4-positive, alpha-beta T cell (CL:0000904) [commit_fine_subtype]
      - H2: T follicular helper cell (CL:0002038) [commit_fine_subtype]
      - H3: CD4-positive, alpha-beta cytotoxic T cell (CL:0000934) [commit_fine_subtype]
      - H4: central nervous system macrophage (CL:0000878) [commit_fine_subtype]
      - H5: CD4-positive, alpha-beta T cell (CL:0000624) [state_masked_parent_lineage] [markers: MKI67, TOP2A, CDK1, UBE2C, BIRC5]
  * HYP-009-member_pair_12 [member_identity_dispute] clusters=2,8 cells=178
    问题: Resolve member dispute (CL:0000972 vs CL:2000046) in cluster 2?
    证据: Ventricular cardiac muscle cell versus class switched memory B cell is based on one donor with 146/178 rival-marker co-detections and a 0.47 library-size ratio, favoring an additive doublet over a single-cell state.
      - H1: class switched memory B cell (CL:0000972) [retain_current_provisional]
      - H2: ventricular cardiac muscle cell (CL:2000046) [adopt_challenger_subtype]
  * HYP-010-member_pair_14 [member_identity_dispute] clusters=2 cells=165
    问题: Resolve member dispute (CL:0002396 vs CL:2000046) in cluster 2?
    证据: Ventricular cardiomyocyte versus CD14-low CD16-positive monocyte uses one donor with all 165 cells co-detecting the prior monocyte panel and only modest ventricular marker gain, so mixed identity or doublet remains unresolved.
      - H1: CD14-low, CD16-positive monocyte (CL:0002396) [retain_current_provisional]
      - H2: ventricular cardiac muscle cell (CL:2000046) [adopt_challenger_subtype]
  * HYP-011-member_pair_15 [member_identity_dispute] clusters=2 cells=156
    问题: Resolve member dispute (CL:0000972 vs CL:0002129) in cluster 2?
    证据: Regular atrial cardiac myocyte versus class switched memory B cell is single-donor with 32/156 rival-marker co-detections and a weakly negative unused-gene shift, leaving identity unresolved.
      - H1: class switched memory B cell (CL:0000972) [retain_current_provisional]
      - H2: regular atrial cardiac myocyte (CL:0002129) [adopt_challenger_subtype]
  * HYP-012-member_pair_17 [member_identity_dispute] clusters=2,3 cells=146
    问题: Resolve member dispute (CL:0002396 vs CL:0002129) in cluster 2?
    证据: Regular atrial cardiac myocyte versus CD14-low CD16-positive monocyte is one-donor with 38/146 rival co-detections and an opposing negative unused-gene shift, so the split cannot be resolved.
      - H1: CD14-low, CD16-positive monocyte (CL:0002396) [retain_current_provisional]
      - H2: regular atrial cardiac myocyte (CL:0002129) [adopt_challenger_subtype]
  * HYP-013-member_pair_2 [member_identity_dispute] clusters=2,3 cells=1,040
    问题: Resolve member dispute (CL:0000904 vs CL:2000046) in cluster 2?
    证据: Ventricular cardiomyocyte versus central memory CD4 T cell rests on one donor with both rival and proposed sarcomere/IRX4 markers co-detected and a depressed 0.63 library-size ratio, so a mixed or additive doublet cannot be separated from a single-cell cardiac state.
      - H1: central memory CD4-positive, alpha-beta T cell (CL:0000904) [retain_current_provisional]
      - H2: ventricular cardiac muscle cell (CL:2000046) [adopt_challenger_subtype]
  * HYP-014-member_pair_22 [member_identity_dispute] clusters=2,3 cells=99
    问题: Resolve member dispute (CL:0002038 vs CL:0002129) in cluster 2?
    证据: Regular atrial cardiac myocyte versus T follicular helper cell rests on 13 matched cells in one donor with 19/99 rival co-detections and a negative unused-gene shift, so the identity is unresolved.
      - H1: T follicular helper cell (CL:0002038) [retain_current_provisional]
      - H2: regular atrial cardiac myocyte (CL:0002129) [adopt_challenger_subtype]
  * HYP-015-member_pair_3 [member_identity_dispute] clusters=2,3 cells=881
    问题: Resolve member dispute (CL:0000904 vs CL:0002129) in cluster 2?
    证据: Regular atrial cardiac myocyte versus central memory CD4 T cell uses one donor and co-detects both proposed MYL4/MYL7 and prior IRX4/HEY2 panels in 175/881 cells, with only modest unresolved marker shift and mixed-label composition.
      - H1: central memory CD4-positive, alpha-beta T cell (CL:0000904) [retain_current_provisional]
      - H2: regular atrial cardiac myocyte (CL:0002129) [adopt_challenger_subtype]
------------------------------------------------------------------------------------
  裁定命令示例：`resolve HYP-001 H1 经典谱系标志基因跨供体显著占优`
                `resolve HYP-001 parent 连续分化过渡谱系无离散边界，退回共同上位类`
                `resolve HYP-001 measure 触发补充供体配对差异表达与专家顾问复核`
====================================================================================
```
:::

:::{dropdown} View complete verbatim invocation trajectory: scverity tui trajectory --output runs/heart (all 125 steps)
```text
========================================================================================
[scVerity · Real Invocation Trajectory] 共 125 步真实调用记录
  LLM 请求统计 : Stage 1=2, Stage 2=14, Stage 3=38 (合计 54 次, HTTP 200=54, Tokens=429,949)
  结构微调统计 : Split 试改 3 次 (采纳 3), Merge 试改 0 次 (采纳 0), 回滚 0 次
  未决竞争假设 : 16 项 (覆盖 8,167 个细胞)
----------------------------------------------------------------------------------------
  #01 [Stage 0 ] Intake Agent               | Standardized 25832 cells × None features (counts=X, tissue=heart, platform=Multi-platform scRNA-seq,
  #02 [Stage 0 ] Admission Guard            | Projected working count matrix with author_labels_read=False and query-source-excluded Cell Ontology
  #03 [Provider] scManifold Provider V3     | Computed scverity-scmanifold-provider-v3 (epoch7-full39) posterior across 25832 cells × 203 canonica
  #04 [Stage 1 ] Bioinformatics Engine      | Fitted nuclear-library SCTransform v2 (2000 HVGs, integration=auto), selected stable Leiden partitio
  #05 [Stage 1 ] Bioinformatics Engine      | Computed within-stratum 3-MAD QC, COSG specific markers, donor-paired edgeR-QLF/fgsea (estimable in 
  #06 [Stage 1 ] Analyst LLM                | Synthesized biological evidence summary for scope=None (HTTP 200).
  #07 [Stage 1 ] Analyst LLM                | Synthesized biological evidence summary for scope=None (HTTP 200).
  #08 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #09 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #10 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #11 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #12 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #13 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #14 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #15 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #16 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #17 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #18 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #19 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #20 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #21 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #22 [Stage 2 ] Decision Engine            | Published Stage 2 tentative cluster & barcode table (member decisions: {'provider_retained': 18833, 
  #23 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-sensitivity
  #24 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc
  #25 [Stage 3 ] Stage 3 Bioinformatics Eng | event=decontx
  #26 [Stage 3 ] Stage 3 Bioinformatics Eng | event=scDblFinder
  #27 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-projection
  #28 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 2', 'Cluster 3', 'Cluster 4', 'Cluster 5', 'Cluster 6', 'Cluster 7', 'Clus
  #29 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-contrasts
  #30 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 2', 'Cluster 3', 'Cluster 4', 'Cluster 5', 'Cluster 6', 'Cluster 7'], HTTP
  #31 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 8', 'Cluster 9', 'Cluster 10', 'Cluster 11', 'Cluster 12', 'Cluster 13'], 
  #32 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 14', 'Cluster 15', 'Cluster 16'], HTTP 200
  #33 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-contrasts
  #34 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 14', 'Cluster 15', 'Cluster 16'], HTTP 200
  #35 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5']
  #36 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['10']
  #37 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['11']
  #38 [Stage 3 ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
  #39 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure-discovery
  #40 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['1', '7']
  #41 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5', '11']
  #42 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['13', '15']
  #43 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 2', 'Cluster 3', 'Cluster 5'], HTTP 200
  #44 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 7', 'Cluster 8', 'Cluster 10'], HTTP 200
  #45 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 1', 'Cluster 4', 'Cluster 9'], HTTP 200
  #46 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 12', 'Cluster 14', 'Cluster 15'], HTTP 200
  #47 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 11', 'Cluster 16'], HTTP 200
  #48 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 6', 'Cluster 13'], HTTP 200
  #49 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['1']
  #50 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['2']
  #51 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['7']
  #52 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['8']
  #53 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5']
  #54 [Stage 3 ] Stage 3 Bioinformatics Eng | event=member-contrasts
  #55 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 2', 'Cluster 3', 'Cluster 7', 'Cluster 8'], HTTP 200
  #56 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 2', 'Cluster 8', 'Cluster 3', 'Cluster 7', 'Cluster 5'], HTTP 200
  #57 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 3', 'Cluster 8', 'Cluster 10', 'Cluster 2', 'Cluster 1', 'Cluster 6',
  #58 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 3', 'Cluster 8', 'Cluster 7', 'Cluster 2', 'Cluster 4', 'Cluster 1', 
  #59 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 7', 'Cluster 5', 'Cluster 10', 'Cluster 11', 'Cluster 3', 'Cluster 2'
  #60 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 3'], HTTP 200
  #61 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 2', 'Cluster 7'], HTTP 200
  #62 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 2'], HTTP 200
  #63 [Stage 3 ] Stage 3 Bioinformatics Eng | event=lineage-refinement
  #64 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure
  #65 [Stage 3 ] Reviewer LLM               | event=structural, scope=['Cluster 5', 'Cluster 2'], HTTP 200
  #66 [Stage 3 ] Stage 3 Bioinformatics Eng | event=Split
  #67 [Stage 3 ] Stage 3 Bioinformatics Eng | event=recheck
  #68 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-projection
  #69 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-boundary
  #70 [Stage 3 ] Reviewer LLM               | event=recheck, scope=['Cluster 5', 'Cluster 12', 'Cluster 2'], HTTP 200
  #71 [Stage 3 ] Stage 3 Bioinformatics Eng | event=reuse QC
  #72 [Stage 3 ] Stage 3 Bioinformatics Eng | event=local update
  #73 [Stage 3 ] Stage 3 Bioinformatics Eng | event=Split
  #74 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 5', 'Cluster 12'], HTTP 200
  #75 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-contrasts
  #76 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 5', 'Cluster 12'], HTTP 200
  #77 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5 split 2']
  #78 [Stage 3 ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
  #79 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure-discovery
  #80 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5 split 2', '11']
  #81 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5 split 1', '13']
  #82 [Stage 3 ] Reviewer LLM               | event=names, scope=['5 split 2', 'Cluster 15'], HTTP 200
  #83 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 11', '5 split 1'], HTTP 200
  #84 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure
  #85 [Stage 3 ] Reviewer LLM               | event=structural, scope=['Cluster 10', 'Cluster 8'], HTTP 200
  #86 [Stage 3 ] Stage 3 Bioinformatics Eng | event=Split
  #87 [Stage 3 ] Stage 3 Bioinformatics Eng | event=recheck
  #88 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-projection
  #89 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-boundary
  #90 [Stage 3 ] Reviewer LLM               | event=recheck, scope=['Cluster 10', 'Cluster 15', 'Cluster 8'], HTTP 200
  #91 [Stage 3 ] Stage 3 Bioinformatics Eng | event=reuse QC
  #92 [Stage 3 ] Stage 3 Bioinformatics Eng | event=local update
  #93 [Stage 3 ] Stage 3 Bioinformatics Eng | event=Split
  #94 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 10', 'Cluster 15'], HTTP 200
  #95 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-contrasts
  #96 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 10', 'Cluster 15'], HTTP 200
  #97 [Stage 3 ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
  #98 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure-discovery
  #99 [Stage 3 ] Reviewer LLM               | event=names, scope=['10 split 2', '10 split 1'], HTTP 200
  #100 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure
  #101 [Stage 3 ] Reviewer LLM               | event=structural, scope=['Cluster 11', 'Cluster 12'], HTTP 200
  #102 [Stage 3 ] Stage 3 Bioinformatics Eng | event=Split
  #103 [Stage 3 ] Stage 3 Bioinformatics Eng | event=recheck
  #104 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-projection
  #105 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-boundary
  #106 [Stage 3 ] Reviewer LLM               | event=recheck, scope=['Cluster 11', 'Cluster 15', 'Cluster 12'], HTTP 200
  #107 [Stage 3 ] Stage 3 Bioinformatics Eng | event=reuse QC
  #108 [Stage 3 ] Stage 3 Bioinformatics Eng | event=local update
  #109 [Stage 3 ] Stage 3 Bioinformatics Eng | event=Split
  #110 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 11', 'Cluster 15'], HTTP 200
  #111 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-contrasts
  #112 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 11', 'Cluster 15'], HTTP 200
  #113 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 15'], HTTP 200
  #114 [Stage 3 ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
  #115 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure-discovery
  #116 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['11 split 2', '5 split 2']
  #117 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['11 split 1', '5 split 2']
  #118 [Stage 3 ] Reviewer LLM               | event=names, scope=['5 split 2'], HTTP 200
  #119 [Stage 3 ] Reviewer LLM               | event=names, scope=['11 split 2', '11 split 1'], HTTP 200
  #120 [Stage 3 ] Stage 3 Bioinformatics Eng | event=member-contrasts
  #121 [Stage 3 ] Stage 3 Bioinformatics Eng | event=member-contrasts
  #122 [Stage 3 ] Reviewer LLM               | event=members, scope=['10 split 2', '5 split 2'], HTTP 200
  #123 [Stage 3 ] Stage 3 Bioinformatics Eng | event=organ-compatibility-reconciliation
  #124 [Stage 3 ] Stage 3 Bioinformatics Eng | event=unresolved-phenotypes
  #125 [Stage 3 ] Hypothesis Distiller       | Emitted 16 falsifiable unresolved hypotheses covering 8167 cells ({'transitional_continuum': 7, 'pro
========================================================================================
```
:::

## 3. Accuracy Against Published Reference Labels

```bash
scverity score --analysis runs/heart/analysis \
  --reference .scverity-runtime/data/cohorts/heart/reference.tsv \
  --output runs/heart/scores.json
```

```{figure} ../_static/figures/case3_heart_eval.png
:name: fig-en-heart-eval
:alt: Adult human heart three-stage Directional ACC, Macro-F1, and per-cell-type F1 progression
:width: 100%
:align: center

Adult human heart evaluation: (left) joint monotonic three-stage Directional ACC and Macro-F1 progression; (right) per-cell-type F1 gains from Stage 1 prior to Stage 3 final calls.
```

- Across `10x 3' v3` and `Smart-seq2`, `Directional ACC` doubles (`23.06% → 46.33%`) while `Macro-F1` climbs monotonically to `70.10%`;
- **Atrial myocytes**, **ventricular myocytes**, and **cardiac endothelial cells** recover from near-zero priors alongside high F1 on cardiac fibroblasts (`96.3%`), pericytes (`86.3%`), macrophages (`79.0%`), and `CD8+` T cells (`70.3%`) (note: the published reference groups cardiac vessels under the organ-axis term `cardiac endothelial cell CL:0010008`, whereas `scVerity` resolves vascular-bed subtypes such as `CA4/RGCC+` capillary and `ACKR1+` venous endothelial cells on an orthogonal `is_a` axis).

:::{dropdown} View verbatim runs/heart/scores.json summary metrics
```json
{
  "schema": "SCVERITY_H5AD_REVIEW_SCORE_V1",
  "scoring_rule": "equal_or_is_a_descendant",
  "dataset_id": "heart",
  "review_outcome": "finalized_with_unresolved",
  "axis": {
    "query_cells": 25832,
    "initial_qc": {
      "working": 25832
    },
    "working_cells": 25832,
    "review_deleted": 0,
    "retained_cells": 25832,
    "n_evaluable": 25832,
    "unlabelled": 0
  },
  "metrics": {
    "provider": {
      "n_evaluable": 25832,
      "correct_cells": 5958,
      "acc": 0.23064416227934345,
      "macro_f1": 0.6510394658991155,
      "truth_unresolved": 0,
      "prediction_unresolved": 0
    },
    "stage2": {
      "n_evaluable": 25832,
      "correct_cells": 11711,
      "acc": 0.4533524310932177,
      "macro_f1": 0.6698268916495901,
      "truth_unresolved": 0,
      "prediction_unresolved": 0
    },
    "stage3": {
      "n_evaluable": 25832,
      "correct_cells": 11968,
      "acc": 0.4633013316816352,
      "macro_f1": 0.7010061923799008,
      "truth_unresolved": 0,
      "prediction_unresolved": 0
    }
  }
}
```
:::
