# Case 2: Articular Meniscus — Dissociation Stress, Myeloid Split & Continua

Dense fibrocartilage requires prolonged collagenase digestion that triggers **immediate-early and heat-shock stress** (`FOS/JUN/HSPA1A`) in `>85%` of cells. In human articular meniscus (Fu *et al.*, *eLife* 2022; `34,962` cells), `scManifold` also lacks a native chondrocyte class among its `201` canonical `Cell Ontology` terms (`12.45%` prior accuracy), while thousands of mural (`PCL.1/2`) and myeloid (`Mac.Mo`) cells span continuous transitions. All terminal logs and JSON blocks below are **unmodified verbatim records**.

## 1. Download Data and Run Blind Annotation

```bash
scverity assets pull --cohort meniscus

scverity annotate .scverity-runtime/data/cohorts/meniscus/input.h5ad \
  --cluster-workers 16 \
  --output runs/meniscus

scverity tui clusters --output runs/meniscus
```

Verbatim `scverity annotate` output (`578.7 s` runtime):

```text
Projecting precalled RNA: counts and intrinsic metadata only
Verified 34962 working cells; preparing native Provider
Starting one native Provider export
analysis 1 boundaries
知识库与本次表达共同支持 10/10 个群的候选，其中 10 个群在多位供者中方向一致。候选仍需鉴别。
/workspace/scVerity/runs/meniscus/analysis/review/review.json
/workspace/scVerity/runs/meniscus/check/review-summary.json
/workspace/scVerity/runs/meniscus/result.json
/workspace/scVerity/runs/meniscus/annotated.h5ad
/workspace/scVerity/runs/meniscus/inspection.json
```

:::{dropdown} View verbatim Stage 0 runs/meniscus/intake/study.json and intake reasoning (unmodified)
`runs/meniscus/intake/study.json`:

```json
{
  "dataset_id": "meniscus",
  "study": {
    "species": "human",
    "tissue": "cartilage tissue, fibrocartilage, synovial membrane",
    "anatomical_site": "articular cartilage, fibrocartilage, synovial membrane, cortical bone",
    "condition": "unspecified",
    "developmental_stage": "unspecified",
    "preparation": "precalled single-cell RNA sequencing suspension",
    "assay": "scRNA-seq",
    "platform": "unspecified single-cell RNA-seq",
    "chemistry": "single-cell RNA counts"
  },
  "study_identifiers": [
    "local-cohort-meniscus"
  ],
  "gene_column": null,
  "columns": {
    "donor": "donor_id",
    "sample": "sample_id"
  }
}
```

`runs/meniscus/intake/intake-receipt.json` (`agent_standardization`):

```json
{
  "status": "applied",
  "model": "DeepSeek-V4.1-Flash",
  "elapsed_seconds": 3.203,
  "applied_changes": [
    "platform->unspecified"
  ],
  "organ_reason": "Parenchymal co-expression anchors COL2A1, ACAN, COMP, PRG4, CHAD, FMOD (chondrocyte/cartilage matrix) in 46% of cells plus dominant fibroblast matrix transcripts COL1A1/COL1A2/COL3A1, DCN, LUM, FN1, SPARC, COMP, MGP — unambiguous articular ",
  "platform_reason": "Barcodes are generic anonymized IDs (r000000...), uns_scalars empty, no assay/chemistry column, and 13 MT genes with raw integer counts does not allow discriminating among droplet chemistries; no ERCC/chemistry metadata present.",
  "columns_reason": "donor_id (8 levels) is the biological subject and sample_id (12 levels) is the specimen nested within donor (finer sample_id in coarser donor_id); no physical capture/run column, no panel chemistry column, no separate author batch column, a"
}
```
:::

Verbatim `scverity tui clusters --output runs/meniscus` output (10 initial clusters refined to 11 final clusters after splitting the mixed myeloid population):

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

## 2. Three-Stage Biological Walkthrough & Verbatim Judgment Records

```{figure} ../_static/figures/case2_meniscus_inrun.png
:name: fig-en-meniscus-inrun
:alt: Articular meniscus Stage 1 prior UMAP, Stage 3 final UMAP, and stress-resilient matrix dotplot
:width: 100%
:align: center

Articular meniscus progression: (A) Stage 1 initial 10 clusters and `scManifold` prior UMAP (chondrocytes fall into fibroblast fallback priors; myeloid `C7` is mixed); (B) Stage 3 final UMAP (chondrocytes restored, `C7` split into `CD1c+ cDC2` + macrophages, and mural continuum flagged `unresolved`); (C) `COMP/ACAN/PRG4` matrix retention under ubiquitous `FOS/HSPA1A` stress plus `C1QA`/`CD1C` split markers.
```

### Highlight 1: Decoupling Dissociation Stress From Core Chondrocyte Lineage (`Cluster 0`)

As Panel **C** (columns 4–5) shows, `FOS` and `HSPA1A` are ubiquitous—filtering stressed cells would discard most of the tissue. By decoupling the dissociation-stress coordinate in $\mathcal{T}_{\mathrm{QC}}$ (`UCell` score) from the core lineage axis $\mathcal{L}_{\mathrm{CL}}$, `scVerity` reveals intact `COMP/ACAN/PRELP/PRG4` matrix co-expression in `7,053 / 8,137` cells across 8/8 donors in cluster `0`, recovering **chondrocyte** (`CL:0000138`). Below is the unmodified `scverity tui cluster 0 --output runs/meniscus | jq '.judgment_basis'` JSON:

```json
{
  "stage1_summary": [
    {
      "origin_cluster": "0",
      "cells": 8137,
      "hypothesis": "chondrocyte",
      "alternative": "fibroblast",
      "interpretation": "Does the chondrocyte pattern or a fibroblast identity better explain cluster 1? The strongest direct evidence for chondrocyte is the same-barcode chondrocyte versus pericyte pattern: chondrocyte-only barcodes predominate (7,053 of 8,137), are higher than in cluster 5 in six of six donors, and 6,561 callable barcodes carry the exclusive chondrocyte pattern against the reference rival in eight donors. Counterevidence is the fibroblast program: extracellular-matrix fibroblast RNA is detected in nearly all cells, and the provider reference favors fibroblast of cardiac tissue. Local comparison with cluster 7 supports a matrix-producing target over a CFD/SERPINF1/CXCL12 neighbor program, but does not settle this lineage. The stress load is high, yet stress-disjoint lineage RNA persists in almost all cells, so it is a state rather than grounds for deleting them."
    }
  ],
  "stage2_tentative_decision": {
    "origin_cluster": "0",
    "tentative_cl": "CL:0000138",
    "tentative_label": "chondrocyte",
    "decision": "RNA patterns: chondrocyte (COMP or ACAN or COL2A1 with FMOD or PRELP or CILP or PRG4 or CHAD or MATN3 or SOX9) vs pericyte (RGS5 or MYH11 with KCNJ8 or ABCC9 or CNN1 or ACTA2). Within this cluster (8,137 barcodes jointly assayed): chondrocyte only 7,053; pericyte only 0; both 5; neither 1,079. Versus cluster 5 (matched RNA rival; donor/panel matched; capture unverified; 6 matched donors), pooled counts here vs comparator and effects here minus comparator: chondrocyte only 5,128/5,831 vs 19/4,625, equal-donor +81.4 pp (of 6 donors: 6 higher, 0 lower, 0 tied); pericyte only 0/5,831 vs 3,068/4,625, equal-donor -61.4 pp (of 6 donors: 0 higher, 6 lower, 0 tied); both 5/5,831 vs 43/4,625; neither 698/5,831 vs 1,495/4,625. 6,561/7,471 callable barcodes in the same-RNA reference competition carry the exclusive chondrocyte pattern. Within those calls, the same-barcode detection favors this pattern in 8 donors, the rival in 0, with 0 mixed or tied. A separate 315/7,471 barcodes assigned outside this lineage by the reference carry the chondrocyte pattern together with extracellular matrix stromal/mesenchymal RNA. Their measured comparison is against PTPRC, PECAM1, EPCAM and paired non-stromal marker detection. The exclusive identity pattern leads in 2 donors, the rival in 0, with 0 mixed or tied. Reference labels on the proposed members include fibroblast of cardiac tissue 2,784; fibroblast of lung 1,863. This subgroup is a transcriptomic hypothesis; the rest of the cluster is a separate decision.",
    "rationale": "The chondrocyte pattern is supported over fibroblast by exclusive chondrocyte detection in 7,053/8,137 barcodes and in 6,561/7,471 callable barcodes with 8/8 same-barcode donor wins (0 rival), whereas the fibroblast reference calls are not accompanied by a fibroblast-specific direct opponent after the chondrocyte pattern.",
    "alternative": "CL:0000057",
    "basis": [
      "Direct RNA identity patterns",
      "RNA-supported chondrocyte members"
    ]
  },
  "stage3_reviewer_judgment": {
    "final_cl": "CL:0000138",
    "final_label": "chondrocyte",
    "review_status": "confirmed",
    "decision": "retained",
    "rationale": "Exclusive chondrocyte-pattern RNA is present in 7,053/8,137 cells and exceeds pericytes 0/8,137; the chondrocyte marker pattern is detected in 7,018/8,137 across 8/8 donors, with regulatory and homeostatic chondrocyte programs also detected across 8/8 donors. Fibroblast-matrix RNA is a shared ECM state, while minor dual RNA and fibroblast reference calls remain mixed-capture or ambient ambiguity; finer chondrocyte subtype attribution is not resolved.",
    "alternative": null,
    "basis": [
      "Direct RNA identity patterns",
      "Developmental and subtype markers",
      "RNA-supported chondrocyte members"
    ],
    "member_adjudications": [
      {
        "option": "Pair 1",
        "target_cl": "CL:0020019",
        "cells": 7973,
        "verdict": "retain",
        "reason": "Regulatory chondrocyte markers (MT1G/MT1E/MT1X/MT1H, strongest cross-fitted panel advantage) are discordant: canonical chondrocyte genes ACAN/SOX9/COL2A1 are only 6–14% vs 18–48%, so a stress/activity signature does not establish a regulatory chondrocyte identity."
      },
      {
        "option": "Pair 10",
        "target_cl": "CL:0000057",
        "cells": 202,
        "verdict": "change",
        "reason": "Fibroblast markers COL1A2 87% vs 49%, COL1A1 54% vs 30%, PDPN 26% vs 15% favor the change (+25.0 pp, 8/8 donors), while fibroblast of cardiac tissue markers EBF1, CDH19, ACSM3 and SCN7A are near zero."
      },
      {
        "option": "Pair 11",
        "target_cl": "CL:0000138",
        "cells": 161,
        "verdict": "change",
        "reason": "Chondrocyte markers COMP 93% vs 32%, ACAN 41% vs 10%, FNDC1 32% vs 8%, PRG4 20% favor the change (+46.2 pp, 7/7 donors), while lung fibroblast markers are essentially absent and its identity is anatomically incompatible with this tissue."
      },
      {
        "option": "Pair 2",
        "target_cl": "CL:0020020",
        "cells": 2400,
        "verdict": "retain",
        "reason": "Homeostatic chondrocyte gains only FOS (an immediate-early stress gene) with marginal panel advantage (+7.8 pp, 2/8 donors oppose); canonical chondrocyte genes COL2A1, SOX9, COMP, ACAN are retained, so chondrocyte identity and stress state are not separated."
      },
      {
        "option": "Pair 5",
        "target_cl": "CL:0000743",
        "cells": 469,
        "verdict": "change",
        "reason": "Hypertrophic chondrocyte is supported by BHLHE41 77% vs 13%, CRISPLD1 65% vs 17%, WWP2 69% vs 18% (+68.4 pp, 7/7 donors); generic chondrocyte markers ACAN/COL2A1 are depleted, consistent with the hypertrophic differentiation program."
      },
      {
        "option": "Pair 8",
        "target_cl": "CL:0000138",
        "cells": 202,
        "verdict": "change",
        "reason": "Chondrocyte markers COMP 94% vs 37%, PRELP 90% vs 40%, SOX9 29% vs 17% (+39.2 pp, 7/7 donors) favor the change with no melanocyte markers detected; melanocyte is absent from this tissue."
      },
      {
        "option": "Pair 13",
        "target_cl": "CL:0000057",
        "cells": 136,
        "verdict": "unresolved",
        "reason": "Fibroblast and kidney interstitial fibroblast both match the chondrocyte-free ECM RNA pattern; the fibroblast panel has a modest +7.0 pp advantage with 5/8 donors but the kidney interstitial fibroblast markers are detectable at low rates, so the alternatives are not clearly separated."
      },
      {
        "option": "Pair 14",
        "target_cl": "CL:0000138",
        "cells": 135,
        "verdict": "change",
        "reason": "Chondrocyte markers COMP 87% vs 28%, ACAN 44% vs 9%, and PRELP 65% vs 31% strongly favor chondrocyte over the anatomically incompatible cardiac fibroblast, although 8 cells still carry prior markers."
      },
      {
        "option": "Pair 16",
        "target_cl": "CL:0000138",
        "cells": 110,
        "verdict": "change",
        "reason": "Chondrocyte markers COMP 95% vs 26%, PRG4 59% vs 34%, and SOX9 39% vs 22% with +46.3 pp across 5/5 donors favor chondrocyte over the unsupported fibroblast prior."
      },
      {
        "option": "Pair 17",
        "target_cl": "CL:0000138",
        "cells": 103,
        "verdict": "change",
        "reason": "Chondrocyte markers COMP 82% vs 28%, ACAN 25% vs 8%, and PRG4 34% vs 14% with +42.1 pp across 7/7 donors favor chondrocyte over the anatomically incompatible kidney interstitial fibroblast."
      }
    ]
  }
}
```

:::{dropdown} View complete verbatim scverity tui cluster 0 --output runs/meniscus JSON
```json
{
  "cluster_key": "0",
  "display_name": "Cluster 1 (8,137 cells)",
  "stage1_id": "C001",
  "stage1_origins": {
    "0": 8137
  },
  "cells": 8137,
  "donors": 8,
  "annotation": {
    "stage2_draft_cl": "CL:0000138",
    "final_cluster_cl": "CL:0000138",
    "final_cluster_label": "chondrocyte",
    "cluster_review_status": "confirmed",
    "member_cl_distribution": [
      {
        "cl_id": "CL:0000138",
        "label": "chondrocyte",
        "cells": 7163,
        "share": 0.8803
      },
      {
        "cl_id": "CL:0020019",
        "label": "regulatory chondrocyte",
        "cells": 341,
        "share": 0.0419
      },
      {
        "cl_id": "CL:0000057",
        "label": "fibroblast",
        "cells": 230,
        "share": 0.0283
      },
      {
        "cl_id": "CL:4030031",
        "label": "interstitial cell",
        "cells": 167,
        "share": 0.0205
      },
      {
        "cl_id": "CL:0000743",
        "label": "hypertrophic chondrocyte",
        "cells": 123,
        "share": 0.0151
      },
      {
        "cl_id": "CL:0020023",
        "label": "effector chondrocyte",
        "cells": 26,
        "share": 0.0032
      },
      {
        "cl_id": "CL:0002076",
        "label": "endo-epithelial cell",
        "cells": 15,
        "share": 0.0018
      },
      {
        "cl_id": "CL:4072104",
        "label": "fibrochondrocyte",
        "cells": 8,
        "share": 0.001
      },
      {
        "cl_id": "CL:0000147",
        "label": "pigment cell",
        "cells": 6,
        "share": 0.0007
      },
      {
        "cl_id": "CL:0000186",
        "label": "myofibroblast cell",
        "cells": 5,
        "share": 0.0006
      }
    ],
    "member_decision_counts": {
      "review_member_contrast": 997,
      "identity_pattern_change": 6716,
      "replicated_rna_identity_change": 392,
      "provider_retained": 32
    }
  },
  "judgment_basis": {
    "stage1_summary": [
      {
        "origin_cluster": "0",
        "cells": 8137,
        "hypothesis": "chondrocyte",
        "alternative": "fibroblast",
        "interpretation": "Does the chondrocyte pattern or a fibroblast identity better explain cluster 1? The strongest direct evidence for chondrocyte is the same-barcode chondrocyte versus pericyte pattern: chondrocyte-only barcodes predominate (7,053 of 8,137), are higher than in cluster 5 in six of six donors, and 6,561 callable barcodes carry the exclusive chondrocyte pattern against the reference rival in eight donors. Counterevidence is the fibroblast program: extracellular-matrix fibroblast RNA is detected in nearly all cells, and the provider reference favors fibroblast of cardiac tissue. Local comparison with cluster 7 supports a matrix-producing target over a CFD/SERPINF1/CXCL12 neighbor program, but does not settle this lineage. The stress load is high, yet stress-disjoint lineage RNA persists in almost all cells, so it is a state rather than grounds for deleting them."
      }
    ],
    "stage2_tentative_decision": {
      "origin_cluster": "0",
      "tentative_cl": "CL:0000138",
      "tentative_label": "chondrocyte",
      "decision": "RNA patterns: chondrocyte (COMP or ACAN or COL2A1 with FMOD or PRELP or CILP or PRG4 or CHAD or MATN3 or SOX9) vs pericyte (RGS5 or MYH11 with KCNJ8 or ABCC9 or CNN1 or ACTA2). Within this cluster (8,137 barcodes jointly assayed): chondrocyte only 7,053; pericyte only 0; both 5; neither 1,079. Versus cluster 5 (matched RNA rival; donor/panel matched; capture unverified; 6 matched donors), pooled counts here vs comparator and effects here minus comparator: chondrocyte only 5,128/5,831 vs 19/4,625, equal-donor +81.4 pp (of 6 donors: 6 higher, 0 lower, 0 tied); pericyte only 0/5,831 vs 3,068/4,625, equal-donor -61.4 pp (of 6 donors: 0 higher, 6 lower, 0 tied); both 5/5,831 vs 43/4,625; neither 698/5,831 vs 1,495/4,625. 6,561/7,471 callable barcodes in the same-RNA reference competition carry the exclusive chondrocyte pattern. Within those calls, the same-barcode detection favors this pattern in 8 donors, the rival in 0, with 0 mixed or tied. A separate 315/7,471 barcodes assigned outside this lineage by the reference carry the chondrocyte pattern together with extracellular matrix stromal/mesenchymal RNA. Their measured comparison is against PTPRC, PECAM1, EPCAM and paired non-stromal marker detection. The exclusive identity pattern leads in 2 donors, the rival in 0, with 0 mixed or tied. Reference labels on the proposed members include fibroblast of cardiac tissue 2,784; fibroblast of lung 1,863. This subgroup is a transcriptomic hypothesis; the rest of the cluster is a separate decision.",
      "rationale": "The chondrocyte pattern is supported over fibroblast by exclusive chondrocyte detection in 7,053/8,137 barcodes and in 6,561/7,471 callable barcodes with 8/8 same-barcode donor wins (0 rival), whereas the fibroblast reference calls are not accompanied by a fibroblast-specific direct opponent after the chondrocyte pattern.",
      "alternative": "CL:0000057",
      "basis": [
        "Direct RNA identity patterns",
        "RNA-supported chondrocyte members"
      ]
    },
    "stage3_reviewer_judgment": {
      "final_cl": "CL:0000138",
      "final_label": "chondrocyte",
      "review_status": "confirmed",
      "decision": "retained",
      "rationale": "Exclusive chondrocyte-pattern RNA is present in 7,053/8,137 cells and exceeds pericytes 0/8,137; the chondrocyte marker pattern is detected in 7,018/8,137 across 8/8 donors, with regulatory and homeostatic chondrocyte programs also detected across 8/8 donors. Fibroblast-matrix RNA is a shared ECM state, while minor dual RNA and fibroblast reference calls remain mixed-capture or ambient ambiguity; finer chondrocyte subtype attribution is not resolved.",
      "alternative": null,
      "basis": [
        "Direct RNA identity patterns",
        "Developmental and subtype markers",
        "RNA-supported chondrocyte members"
      ],
      "member_adjudications": [
        {
          "option": "Pair 1",
          "target_cl": "CL:0020019",
          "cells": 7973,
          "verdict": "retain",
          "reason": "Regulatory chondrocyte markers (MT1G/MT1E/MT1X/MT1H, strongest cross-fitted panel advantage) are discordant: canonical chondrocyte genes ACAN/SOX9/COL2A1 are only 6–14% vs 18–48%, so a stress/activity signature does not establish a regulatory chondrocyte identity."
        },
        {
          "option": "Pair 10",
          "target_cl": "CL:0000057",
          "cells": 202,
          "verdict": "change",
          "reason": "Fibroblast markers COL1A2 87% vs 49%, COL1A1 54% vs 30%, PDPN 26% vs 15% favor the change (+25.0 pp, 8/8 donors), while fibroblast of cardiac tissue markers EBF1, CDH19, ACSM3 and SCN7A are near zero."
        },
        {
          "option": "Pair 11",
          "target_cl": "CL:0000138",
          "cells": 161,
          "verdict": "change",
          "reason": "Chondrocyte markers COMP 93% vs 32%, ACAN 41% vs 10%, FNDC1 32% vs 8%, PRG4 20% favor the change (+46.2 pp, 7/7 donors), while lung fibroblast markers are essentially absent and its identity is anatomically incompatible with this tissue."
        },
        {
          "option": "Pair 2",
          "target_cl": "CL:0020020",
          "cells": 2400,
          "verdict": "retain",
          "reason": "Homeostatic chondrocyte gains only FOS (an immediate-early stress gene) with marginal panel advantage (+7.8 pp, 2/8 donors oppose); canonical chondrocyte genes COL2A1, SOX9, COMP, ACAN are retained, so chondrocyte identity and stress state are not separated."
        },
        {
          "option": "Pair 5",
          "target_cl": "CL:0000743",
          "cells": 469,
          "verdict": "change",
          "reason": "Hypertrophic chondrocyte is supported by BHLHE41 77% vs 13%, CRISPLD1 65% vs 17%, WWP2 69% vs 18% (+68.4 pp, 7/7 donors); generic chondrocyte markers ACAN/COL2A1 are depleted, consistent with the hypertrophic differentiation program."
        },
        {
          "option": "Pair 8",
          "target_cl": "CL:0000138",
          "cells": 202,
          "verdict": "change",
          "reason": "Chondrocyte markers COMP 94% vs 37%, PRELP 90% vs 40%, SOX9 29% vs 17% (+39.2 pp, 7/7 donors) favor the change with no melanocyte markers detected; melanocyte is absent from this tissue."
        },
        {
          "option": "Pair 13",
          "target_cl": "CL:0000057",
          "cells": 136,
          "verdict": "unresolved",
          "reason": "Fibroblast and kidney interstitial fibroblast both match the chondrocyte-free ECM RNA pattern; the fibroblast panel has a modest +7.0 pp advantage with 5/8 donors but the kidney interstitial fibroblast markers are detectable at low rates, so the alternatives are not clearly separated."
        },
        {
          "option": "Pair 14",
          "target_cl": "CL:0000138",
          "cells": 135,
          "verdict": "change",
          "reason": "Chondrocyte markers COMP 87% vs 28%, ACAN 44% vs 9%, and PRELP 65% vs 31% strongly favor chondrocyte over the anatomically incompatible cardiac fibroblast, although 8 cells still carry prior markers."
        },
        {
          "option": "Pair 16",
          "target_cl": "CL:0000138",
          "cells": 110,
          "verdict": "change",
          "reason": "Chondrocyte markers COMP 95% vs 26%, PRG4 59% vs 34%, and SOX9 39% vs 22% with +46.3 pp across 5/5 donors favor chondrocyte over the unsupported fibroblast prior."
        },
        {
          "option": "Pair 17",
          "target_cl": "CL:0000138",
          "cells": 103,
          "verdict": "change",
          "reason": "Chondrocyte markers COMP 82% vs 28%, ACAN 25% vs 8%, and PRG4 34% vs 14% with +42.1 pp across 7/7 donors favor chondrocyte over the anatomically incompatible kidney interstitial fibroblast."
        }
      ]
    }
  },
  "provider_top5": {
    "status": "full_posterior_top5",
    "covered_cells": 8137,
    "cluster_cells": 8137,
    "top5_posterior_summary": [
      {
        "cl_id": "CL:0002548",
        "label": "fibroblast of cardiac tissue",
        "top1_cells": 3151,
        "top5_any_cells": 7874,
        "top5_share_of_covered": 0.9677,
        "mean_score_when_in_top5": 0.2474
      },
      {
        "cl_id": "CL:1000692",
        "label": "kidney interstitial fibroblast",
        "top1_cells": 1907,
        "top5_any_cells": 7677,
        "top5_share_of_covered": 0.9435,
        "mean_score_when_in_top5": 0.1969
      },
      {
        "cl_id": "CL:0002553",
        "label": "fibroblast of lung",
        "top1_cells": 2084,
        "top5_any_cells": 7609,
        "top5_share_of_covered": 0.9351,
        "mean_score_when_in_top5": 0.2239
      },
      {
        "cl_id": "CL:0000057",
        "label": "fibroblast",
        "top1_cells": 0,
        "top5_any_cells": 6834,
        "top5_share_of_covered": 0.8399,
        "mean_score_when_in_top5": 0.0764
      },
      {
        "cl_id": "CL:0002410",
        "label": "pancreatic stellate cell",
        "top1_cells": 326,
        "top5_any_cells": 3469,
        "top5_share_of_covered": 0.4263,
        "mean_score_when_in_top5": 0.0897
      }
    ],
    "posterior_status": "available"
  },
  "kg_summary": {
    "status": "measured",
    "top_profiles": [
      {
        "term": "CL:0020019",
        "genes": [
          "CHI3L1",
          "CHI3L2"
        ],
        "papers": [
          "36564153",
          "38403470",
          "41272390"
        ],
        "sources": [
          [
            "profile",
            320,
            1
          ],
          [
            "profile",
            320,
            2
          ],
          [
            "profile",
            320,
            3
          ],
          [
            "study",
            "36564153",
            3495
          ],
          [
            "study",
            "36564153",
            3496
          ],
          [
            "study",
            "38403470",
            3499
          ],
          [
            "study",
            "41272390",
            3497
          ],
          [
            "study",
            "41272390",
            3498
          ]
        ],
        "score": 2.3402944934963013,
        "site_match": true,
        "recurrent_markers": true,
        "lineage_genes": [
          "DCN",
          "LUM"
        ],
        "lineage_positive": 5777,
        "panel": "RNA",
        "scope": "replicated",
        "matched": [
          8011,
          24031
        ],
        "positive": [
          5979,
          2414
        ],
        "donors": 8,
        "higher": 8,
        "delta_pp": 28.158,
        "marker_delta_pp": [
          36.42,
          29.882
        ],
        "name": "regulatory chondrocyte"
      },
      {
        "term": "CL:0000057",
        "genes": [
          "DCN",
          "LUM"
        ],
        "papers": [
          "32060101",
          "40985182"
        ],
        "sources": [
          [
            "study",
            "32060101",
            58
          ],
          [
            "study",
            "40985182",
            69
          ]
        ],
        "score": 1.6604649246344367,
        "site_match": false,
        "recurrent_markers": true,
        "lineage_genes": [
          "COL1A1",
          "COL1A2",
          "COL3A1",
          "DCN",
          "LUM"
        ],
        "lineage_positive": 7630,
        "panel": "RNA",
        "scope": "replicated",
        "matched": [
          8011,
          24031
        ],
        "positive": [
          7630,
          13674
        ],
        "donors": 8,
        "higher": 8,
        "delta_pp": 37.685,
        "marker_delta_pp": [
          40.969,
          35.333
        ],
        "name": "fibroblast"
      },
      {
        "term": "CL:0000138",
        "genes": [
          "COMP",
          "ACAN",
          "SOX9"
        ],
        "papers": [
          "38855061"
        ],
        "sources": [
          [
            "study",
            "38855061",
            870
          ]
        ],
        "score": 1.3795428330657231,
        "site_match": true,
        "recurrent_markers": false,
        "lineage_genes": [
          "DCN",
          "LUM"
        ],
        "lineage_positive": 2751,
        "panel": "RNA",
        "scope": "replicated",
        "matched": [
          8011,
          24031
        ],
        "positive": [
          2834,
          7451
        ],
        "donors": 8,
        "higher": 6,
        "delta_pp": 11.242,
        "marker_delta_pp": [
          42.292,
          9.295,
          4.836
        ],
        "name": "chondrocyte"
      }
    ],
    "interpretation": "regulatory chondrocyte（3 篇文献，解剖部位匹配）的标记为 CHI3L1, CHI3L2。同一细胞检出至少两种，本群为 5,979/8,011，匹配对照为 2,414/24,031。8/8 位供者在本群更高。其中 5,777/5,979 个同时检出至少两种谱系标记（DCN, LUM）。 fibroblast（2 篇文献，标记在多篇论文中出现）的标记为 DCN, LUM。同一细胞检出至少两种，本群为 7,630/8,011，匹配对照为 13,674/24,031。8/8 位供者在本群更高。其中 7,630/7,630 个同时检出至少两种谱系标记（COL1A1, COL1A2, COL3A1, DCN, LUM）。 chondrocyte（1 篇文献，解剖部位匹配）的标记为 COMP, ACAN, SOX9。同一细胞检出至少两种，本群为 2,834/8,011，匹配对照为 7,451/24,031。6/8 位供者在本群更高。其中 2,751/2,834 个同时检出至少两种谱系标记（DCN, LUM）。 这些候选使用同一份 RNA，仍需结合竞争标记鉴别。"
  },
  "cosg_vs_sibling": {
    "comparator_cluster": "3",
    "comparator_cl": "CL:0000057",
    "comparator_cells": 6966,
    "comparator_relation": "within_superlineage_sibling",
    "mu": 1.0,
    "top_markers": [
      {
        "gene": "CHI3L1",
        "cosg_score": 0.8365,
        "raw_cosine": 0.8516,
        "target_pct": 84.02,
        "sibling_pct": 27.82,
        "delta_pct_pp": 56.2,
        "paired_donors": 6,
        "concordant_donors": 5
      },
      {
        "gene": "C2orf40",
        "cosg_score": 0.8138,
        "raw_cosine": 0.8317,
        "target_pct": 80.96,
        "sibling_pct": 32.3,
        "delta_pct_pp": 48.66,
        "paired_donors": 6,
        "concordant_donors": 6
      },
      {
        "gene": "GPX3",
        "cosg_score": 0.7379,
        "raw_cosine": 0.7943,
        "target_pct": 81.37,
        "sibling_pct": 44.92,
        "delta_pct_pp": 36.45,
        "paired_donors": 6,
        "concordant_donors": 6
      },
      {
        "gene": "SERPINA1",
        "cosg_score": 0.736,
        "raw_cosine": 0.7391,
        "target_pct": 65.53,
        "sibling_pct": 9.27,
        "delta_pct_pp": 56.25,
        "paired_donors": 6,
        "concordant_donors": 6
      },
      {
        "gene": "CLU",
        "cosg_score": 0.7309,
        "raw_cosine": 0.8651,
        "target_pct": 99.82,
        "sibling_pct": 71.82,
        "delta_pct_pp": 28.0,
        "paired_donors": 6,
        "concordant_donors": 5
      },
      {
        "gene": "CHI3L2",
        "cosg_score": 0.73,
        "raw_cosine": 0.8016,
        "target_pct": 83.24,
        "sibling_pct": 55.96,
        "delta_pct_pp": 27.28,
        "paired_donors": 6,
        "concordant_donors": 4
      },
      {
        "gene": "SOD3",
        "cosg_score": 0.6897,
        "raw_cosine": 0.8051,
        "target_pct": 85.76,
        "sibling_pct": 68.62,
        "delta_pct_pp": 17.14,
        "paired_donors": 6,
        "concordant_donors": 6
      },
      {
        "gene": "CEBPD",
        "cosg_score": 0.6796,
        "raw_cosine": 0.7234,
        "target_pct": 64.24,
        "sibling_pct": 40.98,
        "delta_pct_pp": 23.25,
        "paired_donors": 6,
        "concordant_donors": 4
      },
      {
        "gene": "CP",
        "cosg_score": 0.6484,
        "raw_cosine": 0.6486,
        "target_pct": 48.2,
        "sibling_pct": 2.48,
        "delta_pct_pp": 45.72,
        "paired_donors": 6,
        "concordant_donors": 6
      },
      {
        "gene": "FGFBP2",
        "cosg_score": 0.5919,
        "raw_cosine": 0.6226,
        "target_pct": 51.82,
        "sibling_pct": 19.45,
        "delta_pct_pp": 32.37,
        "paired_donors": 6,
        "concordant_donors": 5
      }
    ]
  },
  "qc": {
    "mad_outliers": {
      "low_rna": 5,
      "high_mt": 177
    },
    "decontx": {
      "observed_cells": 8137,
      "median_contamination": 0.03609,
      "p90_contamination": 0.28741
    },
    "doublet": {
      "method": "scDblFinder",
      "scored_cells": 8137,
      "called_cells": 0,
      "by_status": {
        "score_only": 8137
      },
      "auto_flagged_cells": 0,
      "median_score": 0.00855,
      "p90_score": 0.32187
    }
  },
  "unresolved_diagnosis": {
    "is_unresolved": false,
    "has_unresolved_cells": true,
    "unresolved_union": 2193,
    "cluster_review_status": "confirmed",
    "primary_root_causes": [
      "confirmed",
      "transitional_continuum"
    ],
    "unresolved_member_cells": 2193,
    "open_questions": [],
    "subpopulation_open_questions": [
      {
        "kind": "open_member_branch",
        "event": 35,
        "option": "Pair 13",
        "target_cl": "CL:0000057",
        "reason": "Fibroblast and kidney interstitial fibroblast both match the chondrocyte-free ECM RNA pattern; the fibroblast panel has a modest +7.0 pp advantage with 5/8 donors but the kidney interstitial fibroblast markers are detectable at low rates, so the alternatives are not clearly separated.",
        "count": 88
      },
      {
        "kind": "open_member_branch",
        "event": 35,
        "option": "Pair 23",
        "target_cl": "CL:0000138",
        "reason": "Chondrocyte markers COMP 51% vs 18% and PRELP 41% vs 24% give only +19.7 pp, while FMOD, ACAN, and COL2A1 are near reference and the prior kidney fibroblast markers are also low; fibroblast remains a competing explanation.",
        "count": 71
      },
      {
        "kind": "open_member_branch",
        "event": 35,
        "option": "Pair 24",
        "target_cl": "CL:0000138",
        "reason": "Chondrocyte markers PRELP 66% vs 20% and FMOD 48% vs 15% are supportive, but COMP 28% vs 17%, ACAN 5% vs 4%, and COL2A1 0% vs 3% are weak, with only 3/5 donors favoring the change; fibroblast remains a competing explanation.",
        "count": 69
      },
      {
        "kind": "open_member_branch",
        "event": 39,
        "option": "Pair 75",
        "target_cl": "CL:0000138",
        "reason": "Chondrocyte and kidney interstitial fibroblast cannot be distinguished in these cells: neither candidate nor current marker set reaches two markers in any cell, both panels are 0, and no depth-matched within-parent comparison is usable.",
        "count": 6
      },
      {
        "kind": "open_member_branch",
        "event": 39,
        "option": "Pair 95",
        "target_cl": "CL:0000138",
        "reason": "Chondrocyte and stromal cell of ovary cannot be distinguished: neither marker set reaches two markers in any cell, both panels are 0, and no depth-matched within-parent comparison is available.",
        "count": 5
      },
      {
        "kind": "open_member_branch",
        "event": 39,
        "option": "Pair 96",
        "target_cl": "CL:0000138",
        "reason": "Chondrocyte and capillary endothelial cell are mixed: the candidate panel CLU, DCN, LUM, COMP and MT1X is detected in all five cells, but capillary markers TMSB10, GNG11, SPARCL1 and HLA-B are also detected in several cells, and both full panels are incomplete, so the state versus identity remains nondiagnostic.",
        "count": 5
      },
      {
        "kind": "open_member_branch",
        "event": 40,
        "option": "Pair 106",
        "target_cl": "CL:0000138",
        "reason": "Neither myofibroblast nor chondrocyte reaches a ≥2-marker positive in any donor and both panels tie at zero, so the lineage signal is nondiagnostic.",
        "count": 1
      },
      {
        "kind": "subpopulation_contrast",
        "question": "kidney interstitial fibroblast → fibroblast?",
        "reason": "Fibroblast and kidney interstitial fibroblast both match the chondrocyte-free ECM RNA pattern; the fibroblast panel has a modest +7.0 pp advantage with 5/8 donors but the kidney interstitial fibroblast markers are detectable at low rates, so the alternatives are not clearly separated.",
        "affected_cells": 88,
        "all_clusters_affected": 136,
        "prompt": "kidney interstitial fibroblast → fibroblast?"
      },
      {
        "kind": "subpopulation_contrast",
        "question": "Parent hypothesis nominates only. Stable controls outside this parent. kidney interstitial fibroblast → chondrocyte?",
        "reason": "Chondrocyte markers COMP 51% vs 18% and PRELP 41% vs 24% give only +19.7 pp, while FMOD, ACAN, and COL2A1 are near reference and the prior kidney fibroblast markers are also low; fibroblast remains a competing explanation.",
        "affected_cells": 71,
        "all_clusters_affected": 71,
        "prompt": "Parent hypothesis nominates only. Stable controls outside this parent. kidney interstitial fibroblast → chondrocyte?"
      },
      {
        "kind": "subpopulation_contrast",
        "question": "Parent hypothesis nominates only. Stable controls outside this parent. fibroblast of lung → chondrocyte?",
        "reason": "Chondrocyte markers PRELP 66% vs 20% and FMOD 48% vs 15% are supportive, but COMP 28% vs 17%, ACAN 5% vs 4%, and COL2A1 0% vs 3% are weak, with only 3/5 donors favoring the change; fibroblast remains a competing explanation.",
        "affected_cells": 69,
        "all_clusters_affected": 69,
        "prompt": "Parent hypothesis nominates only. Stable controls outside this parent. fibroblast of lung → chondrocyte?"
      },
      {
        "kind": "subpopulation_contrast",
        "question": "Confirmed parent population: chondrocyte. Current identity: kidney interstitial fibroblast. Replace with chondrocyte?",
        "reason": "Chondrocyte and kidney interstitial fibroblast cannot be distinguished in these cells: neither candidate nor current marker set reaches two markers in any cell, both panels are 0, and no depth-matched within-parent comparison is usable.",
        "affected_cells": 6,
        "all_clusters_affected": 8,
        "prompt": "Confirmed parent population: chondrocyte. Current identity: kidney interstitial fibroblast. Replace with chondrocyte?"
      },
      {
        "kind": "subpopulation_contrast",
        "question": "Confirmed parent population: chondrocyte. Current identity: stromal cell of ovary. Replace with chondrocyte?",
        "reason": "Chondrocyte and stromal cell of ovary cannot be distinguished: neither marker set reaches two markers in any cell, both panels are 0, and no depth-matched within-parent comparison is available.",
        "affected_cells": 5,
        "all_clusters_affected": 5,
        "prompt": "Confirmed parent population: chondrocyte. Current identity: stromal cell of ovary. Replace with chondrocyte?"
      },
      {
        "kind": "subpopulation_contrast",
        "question": "Confirmed parent population: chondrocyte. Current identity: capillary endothelial cell. Replace with chondrocyte?",
        "reason": "Chondrocyte and capillary endothelial cell are mixed: the candidate panel CLU, DCN, LUM, COMP and MT1X is detected in all five cells, but capillary markers TMSB10, GNG11, SPARCL1 and HLA-B are also detected in several cells, and both full panels are incomplete, so the state versus identity remains nondiagnostic.",
        "affected_cells": 5,
        "all_clusters_affected": 5,
        "prompt": "Confirmed parent population: chondrocyte. Current identity: capillary endothelial cell. Replace with chondrocyte?"
      },
      {
        "kind": "subpopulation_contrast",
        "question": "Confirmed parent population: chondrocyte. Current identity: myofibroblast cell. Replace with chondrocyte?",
        "reason": "Neither myofibroblast nor chondrocyte reaches a ≥2-marker positive in any donor and both panels tie at zero, so the lineage signal is nondiagnostic.",
        "affected_cells": 1,
        "all_clusters_affected": 3,
        "prompt": "Confirmed parent population: chondrocyte. Current identity: myofibroblast cell. Replace with chondrocyte?"
      },
      {
        "kind": "transitional_continuum",
        "question": "Transitional continuum between fibroblast and chondrocyte within connective tissue cell?",
        "reason": "6194 clean singlets co-express multi-gene fibroblast (CL:0000057) and chondrocyte (CL:0000138) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).",
        "competing_cl": [
          "CL:0000057",
          "CL:0000138"
        ],
        "parent_cl": "CL:0002320",
        "affected_cells": 1846,
        "all_clusters_affected": 6194,
        "prompt": "两套近缘谱系程序在洁净单细胞内平衡共表达，需结合轨迹推断、空间定位或蛋白标志物界定连续过渡谱边界。"
      },
      {
        "kind": "transitional_continuum",
        "question": "Transitional continuum between fibroblast and myofibroblast cell within connective tissue cell?",
        "reason": "3137 clean singlets co-express multi-gene fibroblast (CL:0000057) and myofibroblast cell (CL:0000186) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).",
        "competing_cl": [
          "CL:0000057",
          "CL:0000186"
        ],
        "parent_cl": "CL:0002320",
        "affected_cells": 103,
        "all_clusters_affected": 3137,
        "prompt": "两套近缘谱系程序在洁净单细胞内平衡共表达，需结合轨迹推断、空间定位或蛋白标志物界定连续过渡谱边界。"
      }
    ]
  }
}
```
:::

### Highlight 2: Splitting `CD1c+` cDC2s From Macrophages (`7 split 1` & `7 split 2`)

Within myeloid `Cluster 7` (`2,278` cells), Stage 3 detects a mutually exclusive `CD1C/FCER1A/CLEC10A` antigen-presenting subset, validates a local `Split` across 5 donors, and separates `124` **CD1c+ myeloid dendritic cells** (`7 split 1`, `CL:0002399`) from `2,154` **macrophages** (`7 split 2`, `CL:0000235`):

:::{dropdown} View verbatim judgment_basis and complete scverity tui cluster "7 split 1" JSON
`scverity tui cluster "7 split 1" --output runs/meniscus | jq '.judgment_basis'`:

```json
{
  "stage1_summary": [
    {
      "origin_cluster": "7",
      "cells": 124,
      "hypothesis": "macrophage",
      "alternative": "monocyte",
      "interpretation": "Is the macrophage program dominant, or a monocyte state? The strongest direct evidence is the macrophage-only RNA pattern (C1QA or C1QC with MRC1 or APOE) present in 1,038 of 2,225 LST1/TYROBP-positive barcodes, monocyte-only RNA in 22, and the local majority program of C1QA, AIF1 and HLA-DRA beating an adjacent cluster-9 neighborhood in all five donors. Against that, a large monocyte-pattern-free fraction (neither in 1,163 cells) and 372 graph-neighbor lymphoid cells show that not all of cluster 8 is macrophage by RNA alone; the single-donor comparison constrains cluster 9 only. The 1,797-cell local population is massively separated from cluster 9 (AUC 0.98), so the 481-cell CXCL3/IL1B/CXCL1-high subpopulation is an activation state rather than an identity change. The same-prior comparison against displaced alveolar-macrophage neighbors was partial and available for only one to two donors for the revisable myeloid subtypes, so dendritic identity is not strongly supported. TNF–NF-κB rank and immediate-early RNA are activation, not lineage."
    }
  ],
  "stage2_tentative_decision": {
    "origin_cluster": "7",
    "tentative_cl": "CL:0000235",
    "tentative_label": "macrophage",
    "decision": "Within the 2,152 jointly assayed cells with Myeloid phagocyte RNA, Infiltrating monocyte RNA (CD14) alone in 57, Macrophage-associated RNA (MRC1) alone in 1,516, both in 229. Same-RNA hypotheses selected against the remainder. Consider “macrophage” (2 indexed papers, markers recur across papers). At least two of C1QC, C1QA, C1QB on the same cell in 2,002/2,275 vs 3/27,644 depth-matched cells from the remainder. Higher in 7/7 donors (mean +81.2 pp). Consider “non-classical monocyte” (curated profile, no site match or corroborating panel). At least two of TYROBP, CTSS, FCER1G, AIF1 on the same cell in 2,226/2,275 vs 29/27,644 depth-matched cells from the remainder. Higher in 6/7 donors (mean +84.0 pp). 281/2,226 positives detect ≥2 lineage markers from CD14, FCN1, S100A9, VCAN. Consider “dendritic cell, human” (curated profile, no site match or corroborating panel). At least two of TYROBP, FCER1G, HLA-DPB1, HLA-DPA1 on the same cell in 2,244/2,275 vs 606/27,644 depth-matched cells from the remainder. Higher in 7/7 donors (mean +91.0 pp). 76/2,244 positives detect ≥2 lineage markers from CD1C, CD1E, CLEC9A, FCER1A.",
    "rationale": "Macrophage-associated MRC1 RNA dominates (1,516 macrophage-only and 229 both versus 57 monocyte-only), and C1QC/C1QA/C1QB co-detection exceeds the remainder in all seven donors, separating macrophage from monocyte.",
    "alternative": "CL:0000576",
    "basis": [
      "Identity",
      "KG candidates"
    ]
  },
  "stage3_reviewer_judgment": {
    "final_cl": "CL:0002399",
    "final_label": "CD1c-positive myeloid dendritic cell",
    "review_status": "confirmed",
    "decision": "retained",
    "rationale": "Direct same-cell FCER1A/CD1C and CD1E/CLEC10A programs strongly favor CD1c-positive conventional dendritic cells over macrophages, including against closest neighbor cluster 8; a coherent minority CD1C/FCER1A tail and the 29/124 co-detections with macrophage RNA remain mixed-capture versus ambient possibilities.",
    "alternative": null,
    "basis": [
      "Specific markers",
      "KG candidates",
      "Neighbor"
    ],
    "member_adjudications": [
      {
        "option": "Pair 3",
        "target_cl": "CL:0000235",
        "cells": 1623,
        "verdict": "change",
        "reason": "Macrophage is supported by C1QC 78% vs 0%, C1QA 98% vs 1%, C1QB 68% vs 0%, CD163 49% vs 0%, CSF1R 40% vs 0% with +80.4 pp across 7/7 donors; alveolar macrophage markers are absent and its identity is anatomically incompatible with this tissue."
      },
      {
        "option": "Pair 7",
        "target_cl": "CL:0000235",
        "cells": 245,
        "verdict": "change",
        "reason": "Macrophage markers SELENOP 80% vs 30%, C1QA 97% vs 39%, C1QB 67% vs 21%, CD163 52% vs 17% with +74.4 pp across 5/5 donors and loss of CD1C/CD1C-type2 dendritic RNA favor macrophage over CD1c-positive myeloid dendritic cell."
      },
      {
        "option": "Pair 58",
        "target_cl": "CL:0002399",
        "cells": 12,
        "verdict": "change",
        "reason": "CD1c-positive myeloid dendritic cell markers HLA-DQB1 100% vs 8%, FCER1G 75% vs 6%, and IER3 66% vs 30% favor the proposed dendritic identity, while alveolar macrophage markers MARCO and MSR1 are not higher in selected cells."
      },
      {
        "option": "Pair 65",
        "target_cl": "CL:0002393",
        "cells": 11,
        "verdict": "change",
        "reason": "Intermediate monocyte markers CD14/LST1/FCGR3A/VCAN are enriched and the CD1c-positive dendritic marker CD1C is 0% versus 27%, with an unused-gene panel favoring intermediate monocyte; the prior CD1c dendritic call is the weaker rival."
      }
    ]
  }
}
```

Complete `scverity tui cluster "7 split 1" --output runs/meniscus`:

```json
{
  "cluster_key": "7 split 1",
  "display_name": "7 split 1",
  "stage1_id": "Cluster-7 split 1",
  "stage1_origins": {
    "7": 124
  },
  "cells": 124,
  "donors": 5,
  "annotation": {
    "stage2_draft_cl": "CL:0000235",
    "final_cluster_cl": "CL:0002399",
    "final_cluster_label": "CD1c-positive myeloid dendritic cell",
    "cluster_review_status": "confirmed",
    "member_cl_distribution": [
      {
        "cl_id": "CL:0002399",
        "label": "CD1c-positive myeloid dendritic cell",
        "cells": 106,
        "share": 0.8548
      },
      {
        "cl_id": "CL:0001057",
        "label": "myeloid dendritic cell, human",
        "cells": 6,
        "share": 0.0484
      },
      {
        "cl_id": "CL:0000235",
        "label": "macrophage",
        "cells": 5,
        "share": 0.0403
      },
      {
        "cl_id": "CL:0002393",
        "label": "intermediate monocyte",
        "cells": 4,
        "share": 0.0323
      },
      {
        "cl_id": "CL:0000860",
        "label": "classical monocyte",
        "cells": 2,
        "share": 0.0161
      },
      {
        "cl_id": "CL:0000878",
        "label": "central nervous system macrophage",
        "cells": 1,
        "share": 0.0081
      }
    ],
    "member_decision_counts": {
      "provider_retained": 91,
      "replicated_rna_identity_change": 22,
      "review_member_contrast": 11
    }
  },
  "judgment_basis": {
    "stage1_summary": [
      {
        "origin_cluster": "7",
        "cells": 124,
        "hypothesis": "macrophage",
        "alternative": "monocyte",
        "interpretation": "Is the macrophage program dominant, or a monocyte state? The strongest direct evidence is the macrophage-only RNA pattern (C1QA or C1QC with MRC1 or APOE) present in 1,038 of 2,225 LST1/TYROBP-positive barcodes, monocyte-only RNA in 22, and the local majority program of C1QA, AIF1 and HLA-DRA beating an adjacent cluster-9 neighborhood in all five donors. Against that, a large monocyte-pattern-free fraction (neither in 1,163 cells) and 372 graph-neighbor lymphoid cells show that not all of cluster 8 is macrophage by RNA alone; the single-donor comparison constrains cluster 9 only. The 1,797-cell local population is massively separated from cluster 9 (AUC 0.98), so the 481-cell CXCL3/IL1B/CXCL1-high subpopulation is an activation state rather than an identity change. The same-prior comparison against displaced alveolar-macrophage neighbors was partial and available for only one to two donors for the revisable myeloid subtypes, so dendritic identity is not strongly supported. TNF–NF-κB rank and immediate-early RNA are activation, not lineage."
      }
    ],
    "stage2_tentative_decision": {
      "origin_cluster": "7",
      "tentative_cl": "CL:0000235",
      "tentative_label": "macrophage",
      "decision": "Within the 2,152 jointly assayed cells with Myeloid phagocyte RNA, Infiltrating monocyte RNA (CD14) alone in 57, Macrophage-associated RNA (MRC1) alone in 1,516, both in 229. Same-RNA hypotheses selected against the remainder. Consider “macrophage” (2 indexed papers, markers recur across papers). At least two of C1QC, C1QA, C1QB on the same cell in 2,002/2,275 vs 3/27,644 depth-matched cells from the remainder. Higher in 7/7 donors (mean +81.2 pp). Consider “non-classical monocyte” (curated profile, no site match or corroborating panel). At least two of TYROBP, CTSS, FCER1G, AIF1 on the same cell in 2,226/2,275 vs 29/27,644 depth-matched cells from the remainder. Higher in 6/7 donors (mean +84.0 pp). 281/2,226 positives detect ≥2 lineage markers from CD14, FCN1, S100A9, VCAN. Consider “dendritic cell, human” (curated profile, no site match or corroborating panel). At least two of TYROBP, FCER1G, HLA-DPB1, HLA-DPA1 on the same cell in 2,244/2,275 vs 606/27,644 depth-matched cells from the remainder. Higher in 7/7 donors (mean +91.0 pp). 76/2,244 positives detect ≥2 lineage markers from CD1C, CD1E, CLEC9A, FCER1A.",
      "rationale": "Macrophage-associated MRC1 RNA dominates (1,516 macrophage-only and 229 both versus 57 monocyte-only), and C1QC/C1QA/C1QB co-detection exceeds the remainder in all seven donors, separating macrophage from monocyte.",
      "alternative": "CL:0000576",
      "basis": [
        "Identity",
        "KG candidates"
      ]
    },
    "stage3_reviewer_judgment": {
      "final_cl": "CL:0002399",
      "final_label": "CD1c-positive myeloid dendritic cell",
      "review_status": "confirmed",
      "decision": "retained",
      "rationale": "Direct same-cell FCER1A/CD1C and CD1E/CLEC10A programs strongly favor CD1c-positive conventional dendritic cells over macrophages, including against closest neighbor cluster 8; a coherent minority CD1C/FCER1A tail and the 29/124 co-detections with macrophage RNA remain mixed-capture versus ambient possibilities.",
      "alternative": null,
      "basis": [
        "Specific markers",
        "KG candidates",
        "Neighbor"
      ],
      "member_adjudications": [
        {
          "option": "Pair 3",
          "target_cl": "CL:0000235",
          "cells": 1623,
          "verdict": "change",
          "reason": "Macrophage is supported by C1QC 78% vs 0%, C1QA 98% vs 1%, C1QB 68% vs 0%, CD163 49% vs 0%, CSF1R 40% vs 0% with +80.4 pp across 7/7 donors; alveolar macrophage markers are absent and its identity is anatomically incompatible with this tissue."
        },
        {
          "option": "Pair 7",
          "target_cl": "CL:0000235",
          "cells": 245,
          "verdict": "change",
          "reason": "Macrophage markers SELENOP 80% vs 30%, C1QA 97% vs 39%, C1QB 67% vs 21%, CD163 52% vs 17% with +74.4 pp across 5/5 donors and loss of CD1C/CD1C-type2 dendritic RNA favor macrophage over CD1c-positive myeloid dendritic cell."
        },
        {
          "option": "Pair 58",
          "target_cl": "CL:0002399",
          "cells": 12,
          "verdict": "change",
          "reason": "CD1c-positive myeloid dendritic cell markers HLA-DQB1 100% vs 8%, FCER1G 75% vs 6%, and IER3 66% vs 30% favor the proposed dendritic identity, while alveolar macrophage markers MARCO and MSR1 are not higher in selected cells."
        },
        {
          "option": "Pair 65",
          "target_cl": "CL:0002393",
          "cells": 11,
          "verdict": "change",
          "reason": "Intermediate monocyte markers CD14/LST1/FCGR3A/VCAN are enriched and the CD1c-positive dendritic marker CD1C is 0% versus 27%, with an unused-gene panel favoring intermediate monocyte; the prior CD1c dendritic call is the weaker rival."
        }
      ]
    }
  },
  "provider_top5": {
    "status": "full_posterior_top5",
    "covered_cells": 124,
    "cluster_cells": 124,
    "top5_posterior_summary": [
      {
        "cl_id": "CL:0002399",
        "label": "CD1c-positive myeloid dendritic cell",
        "top1_cells": 88,
        "top5_any_cells": 122,
        "top5_share_of_covered": 0.9839,
        "mean_score_when_in_top5": 0.4763
      },
      {
        "cl_id": "CL:0000583",
        "label": "alveolar macrophage",
        "top1_cells": 10,
        "top5_any_cells": 113,
        "top5_share_of_covered": 0.9113,
        "mean_score_when_in_top5": 0.1016
      },
      {
        "cl_id": "CL:0001057",
        "label": "myeloid dendritic cell, human",
        "top1_cells": 21,
        "top5_any_cells": 112,
        "top5_share_of_covered": 0.9032,
        "mean_score_when_in_top5": 0.1731
      },
      {
        "cl_id": "CL:0000129",
        "label": "microglial cell",
        "top1_cells": 2,
        "top5_any_cells": 93,
        "top5_share_of_covered": 0.75,
        "mean_score_when_in_top5": 0.0776
      },
      {
        "cl_id": "CL:0000860",
        "label": "classical monocyte",
        "top1_cells": 2,
        "top5_any_cells": 74,
        "top5_share_of_covered": 0.5968,
        "mean_score_when_in_top5": 0.0532
      }
    ],
    "posterior_status": "available"
  },
  "kg_summary": {
    "status": "measured",
    "top_profiles": [
      {
        "term": "CL:0000990",
        "genes": [
          "FCER1A",
          "CD1C"
        ],
        "papers": [
          "36301137",
          "38453911",
          "40084746",
          "40482912",
          "40930749"
        ],
        "sources": [
          [
            "study",
            "36301137",
            3244
          ],
          [
            "study",
            "38453911",
            3222
          ],
          [
            "study",
            "38453911",
            3223
          ],
          [
            "study",
            "38453911",
            3224
          ],
          [
            "study",
            "40084746",
            3235
          ],
          [
            "study",
            "40482912",
            3245
          ],
          [
            "study",
            "40482912",
            3246
          ],
          [
            "study",
            "40930749",
            3233
          ]
        ],
        "score": 4.062808590393024,
        "site_match": false,
        "recurrent_markers": true,
        "lineage_genes": [
          "CD1C",
          "CD1E",
          "CLEC9A",
          "FCER1A"
        ],
        "lineage_positive": 62,
        "panel": "RNA",
        "scope": "replicated",
        "matched": [
          119,
          9308
        ],
        "positive": [
          62,
          2
        ],
        "donors": 3,
        "higher": 3,
        "delta_pp": 50.792,
        "marker_delta_pp": [
          82.168,
          55.137
        ],
        "name": "conventional dendritic cell"
      },
      {
        "term": "CL:0011031",
        "genes": [
          "FCER1A",
          "FCGR2B",
          "CLEC10A",
          "CD1C"
        ],
        "papers": [],
        "sources": [
          [
            "profile",
            313,
            6
          ]
        ],
        "score": 2.8862239980540796,
        "site_match": false,
        "recurrent_markers": false,
        "lineage_genes": [
          "CD1C",
          "CD1E",
          "CLEC9A",
          "FCER1A"
        ],
        "lineage_positive": 68,
        "panel": "RNA",
        "scope": "replicated",
        "matched": [
          119,
          9308
        ],
        "positive": [
          102,
          58
        ],
        "donors": 3,
        "higher": 3,
        "delta_pp": 77.839,
        "marker_delta_pp": [
          82.168,
          60.094,
          61.926,
          55.137
        ],
        "name": "monocyte-derived dendritic cell"
      },
      {
        "term": "CL:0001056",
        "genes": [
          "HLA-DQB1",
          "FCER1G",
          "TYROBP",
          "HLA-DPA1"
        ],
        "papers": [],
        "sources": [
          [
            "profile",
            225,
            1
          ]
        ],
        "score": 2.771223031336039,
        "site_match": false,
        "recurrent_markers": false,
        "lineage_genes": [
          "CD1C",
          "CD1E",
          "CLEC9A",
          "FCER1A"
        ],
        "lineage_positive": 69,
        "panel": "RNA",
        "scope": "replicated",
        "matched": [
          119,
          9308
        ],
        "positive": [
          119,
          1553
        ],
        "donors": 3,
        "higher": 3,
        "delta_pp": 86.125,
        "marker_delta_pp": [
          87.015,
          87.913,
          85.318,
          84.819
        ],
        "name": "dendritic cell, human"
      }
    ],
    "interpretation": "conventional dendritic cell（5 篇文献，标记在多篇论文中出现）的标记为 FCER1A, CD1C。同一细胞检出至少两种，本群为 62/119，匹配对照为 2/9,308。3/3 位供者在本群更高。其中 62/62 个同时检出至少两种谱系标记（CD1C, CD1E, CLEC9A, FCER1A）。 monocyte-derived dendritic cell（整理过的参考标记，缺少同部位或重复研究支持）的标记为 FCER1A, FCGR2B, CLEC10A, CD1C。同一细胞检出至少两种，本群为 102/119，匹配对照为 58/9,308。3/3 位供者在本群更高。其中 68/102 个同时检出至少两种谱系标记（CD1C, CD1E, CLEC9A, FCER1A）。 dendritic cell, human（整理过的参考标记，缺少同部位或重复研究支持）的标记为 HLA-DQB1, FCER1G, TYROBP, HLA-DPA1。同一细胞检出至少两种，本群为 119/119，匹配对照为 1,553/9,308。3/3 位供者在本群更高。其中 69/119 个同时检出至少两种谱系标记（CD1C, CD1E, CLEC9A, FCER1A）。 这些候选使用同一份 RNA，仍需结合竞争标记鉴别。"
  },
  "cosg_vs_sibling": {
    "comparator_cluster": "7 split 2",
    "comparator_cl": "CL:0000235",
    "comparator_cells": 2154,
    "comparator_relation": "within_superlineage_sibling",
    "mu": 1.0,
    "top_markers": [
      {
        "gene": "FCER1A",
        "cosg_score": 0.8208,
        "raw_cosine": 0.8232,
        "target_pct": 86.29,
        "sibling_pct": 1.9,
        "delta_pct_pp": 84.39,
        "paired_donors": 3,
        "concordant_donors": 3
      },
      {
        "gene": "CD1C",
        "cosg_score": 0.6603,
        "raw_cosine": 0.6611,
        "target_pct": 55.65,
        "sibling_pct": 0.65,
        "delta_pct_pp": 55.0,
        "paired_donors": 3,
        "concordant_donors": 3
      },
      {
        "gene": "IL1R2",
        "cosg_score": 0.5905,
        "raw_cosine": 0.6058,
        "target_pct": 61.29,
        "sibling_pct": 3.44,
        "delta_pct_pp": 57.85,
        "paired_donors": 3,
        "concordant_donors": 3
      },
      {
        "gene": "CD1E",
        "cosg_score": 0.5747,
        "raw_cosine": 0.5747,
        "target_pct": 40.32,
        "sibling_pct": 0.09,
        "delta_pct_pp": 40.23,
        "paired_donors": 3,
        "concordant_donors": 3
      },
      {
        "gene": "CLEC10A",
        "cosg_score": 0.5527,
        "raw_cosine": 0.596,
        "target_pct": 75.81,
        "sibling_pct": 6.45,
        "delta_pct_pp": 69.35,
        "paired_donors": 3,
        "concordant_donors": 3
      },
      {
        "gene": "JAML",
        "cosg_score": 0.3826,
        "raw_cosine": 0.4441,
        "target_pct": 55.65,
        "sibling_pct": 5.94,
        "delta_pct_pp": 49.7,
        "paired_donors": 3,
        "concordant_donors": 3
      },
      {
        "gene": "GPAT3",
        "cosg_score": 0.3765,
        "raw_cosine": 0.4034,
        "target_pct": 38.71,
        "sibling_pct": 2.55,
        "delta_pct_pp": 36.16,
        "paired_donors": 3,
        "concordant_donors": 3
      },
      {
        "gene": "CFP",
        "cosg_score": 0.357,
        "raw_cosine": 0.3705,
        "target_pct": 29.84,
        "sibling_pct": 1.21,
        "delta_pct_pp": 28.63,
        "paired_donors": 3,
        "concordant_donors": 3
      },
      {
        "gene": "LGALS2",
        "cosg_score": 0.3517,
        "raw_cosine": 0.3884,
        "target_pct": 39.52,
        "sibling_pct": 3.25,
        "delta_pct_pp": 36.27,
        "paired_donors": 3,
        "concordant_donors": 2
      },
      {
        "gene": "PKIB",
        "cosg_score": 0.3276,
        "raw_cosine": 0.3529,
        "target_pct": 31.45,
        "sibling_pct": 2.18,
        "delta_pct_pp": 29.27,
        "paired_donors": 3,
        "concordant_donors": 3
      }
    ]
  },
  "qc": {
    "mad_outliers": {
      "low_rna": 0,
      "high_mt": 8
    },
    "decontx": {
      "observed_cells": 124,
      "median_contamination": 0.00128,
      "p90_contamination": 0.03183
    },
    "doublet": {
      "method": "scDblFinder",
      "scored_cells": 124,
      "called_cells": 0,
      "by_status": {
        "score_only": 124
      },
      "auto_flagged_cells": 0,
      "median_score": 0.00272,
      "p90_score": 0.08955
    }
  },
  "unresolved_diagnosis": {
    "is_unresolved": false,
    "has_unresolved_cells": true,
    "unresolved_union": 24,
    "cluster_review_status": "confirmed",
    "primary_root_causes": [
      "confirmed",
      "transitional_continuum"
    ],
    "unresolved_member_cells": 24,
    "open_questions": [],
    "subpopulation_open_questions": [
      {
        "kind": "transitional_continuum",
        "question": "Transitional continuum between monocyte and macrophage within mononuclear phagocyte?",
        "reason": "832 clean singlets co-express multi-gene monocyte (CL:0000576) and macrophage (CL:0000235) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).",
        "competing_cl": [
          "CL:0000576",
          "CL:0000235"
        ],
        "parent_cl": "CL:0000113",
        "affected_cells": 11,
        "all_clusters_affected": 832,
        "prompt": "两套近缘谱系程序在洁净单细胞内平衡共表达，需结合轨迹推断、空间定位或蛋白标志物界定连续过渡谱边界。"
      },
      {
        "kind": "transitional_continuum",
        "question": "Transitional continuum between macrophage and conventional dendritic cell within mononuclear phagocyte?",
        "reason": "18 clean singlets co-express multi-gene macrophage (CL:0000235) and conventional dendritic cell (CL:0000990) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).",
        "competing_cl": [
          "CL:0000235",
          "CL:0000990"
        ],
        "parent_cl": "CL:0000113",
        "affected_cells": 13,
        "all_clusters_affected": 18,
        "prompt": "两套近缘谱系程序在洁净单细胞内平衡共表达，需结合轨迹推断、空间定位或蛋白标志物界定连续过渡谱边界。"
      }
    ]
  }
}
```
:::

### Highlight 3: Preserving Continuous Manifold Gradients as Verbatim Falsifiable Hypotheses

Mural cells (`RGS5/NOTCH3` pericyte $\leftrightarrow$ `MYH11/ACTA2` smooth muscle, labeled `PCL.1/2` by the authors), mononuclear phagocytes (monocyte $\leftrightarrow$ macrophage, `Mac.Mo`), fibroblast–chondrocyte spatial continua, and `MKI67+` cycling cells (`Cycling`) lack discrete transcriptional jumps. Rather than forcing artificial boundaries, `scVerity` outputs all **16 structured hypotheses** below (complete verbatim `scverity tui hypotheses --output runs/meniscus` output, zero row truncation):

:::{dropdown} View complete verbatim hypotheses: scverity tui hypotheses --output runs/meniscus (all 16 items)
:open:

```text
====================================================================================
[scVerity · Stage 3 Open Hypotheses] 共 16 项可证伪未决/过渡态假设 (覆盖 12,472 个细胞)
------------------------------------------------------------------------------------
  * HYP-001-mural_pericyte_vsmc_continuu [transitional_continuum] clusters=4,6 cells=1,882
    问题: Transitional continuum between pericyte and vascular associated smooth muscle cell within mural cell?
    证据: 1882 clean singlets co-express multi-gene pericyte (CL:0000669) and vascular associated smooth muscle cell (CL:0000359) programs at balanced activity within single-cell UMI budget (shared parent mural cell, CL:0008034).
      - H1: pericyte (CL:0000669) [commit_pole_a] [markers: RGS5, NOTCH3, KCNJ8, ABCC9, HIGD1B]
      - H2: vascular associated smooth muscle cell (CL:0000359) [commit_pole_b] [markers: MYH11, CNN1, PLN, ACTG2, LMOD1]
      - H3: mural cell (CL:0008034) [shared_parent_continuum] [markers: RGS5, NOTCH3, KCNJ8, ABCC9, MYH11]
  * HYP-002-monocyte_macrophage_differen [transitional_continuum] clusters=7 split 1,7 split 2 cells=832
    问题: Transitional continuum between monocyte and macrophage within mononuclear phagocyte?
    证据: 832 clean singlets co-express multi-gene monocyte (CL:0000576) and macrophage (CL:0000235) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
      - H1: monocyte (CL:0000576) [commit_pole_a] [markers: CD14, FCN1, S100A8, S100A9, S100A12]
      - H2: macrophage (CL:0000235) [commit_pole_b] [markers: C1QA, C1QB, C1QC, MRC1, CD163]
      - H3: mononuclear phagocyte (CL:0000113) [shared_parent_continuum] [markers: CD14, FCN1, S100A8, S100A9, C1QA]
  * HYP-003-macrophage_cdc2_mononuclear_ [transitional_continuum] clusters=7 split 1,7 split 2 cells=18
    问题: Transitional continuum between macrophage and conventional dendritic cell within mononuclear phagocyte?
    证据: 18 clean singlets co-express multi-gene macrophage (CL:0000235) and conventional dendritic cell (CL:0000990) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
      - H1: macrophage (CL:0000235) [commit_pole_a] [markers: C1QA, C1QB, C1QC, MRC1, CD163]
      - H2: conventional dendritic cell (CL:0000990) [commit_pole_b] [markers: CD1C, FCER1A, CLEC10A, CD1E, PKIB]
      - H3: mononuclear phagocyte (CL:0000113) [shared_parent_continuum] [markers: C1QA, C1QB, C1QC, MRC1, CD1C]
  * HYP-004-endothelial_arterio_capillar [transitional_continuum] clusters=5 cells=62
    问题: Transitional continuum between endothelial cell of artery and capillary endothelial cell within blood vessel endothelial cell?
    证据: 62 clean singlets co-express multi-gene endothelial cell of artery (CL:1000413) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
      - H1: endothelial cell of artery (CL:1000413) [commit_pole_a] [markers: GJA5, SEMA3G, BMX, DKK2, HEY1]
      - H2: capillary endothelial cell (CL:0002144) [commit_pole_b] [markers: CA4, RGCC, FCN3, BTNL9, CD36]
      - H3: blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] [markers: GJA5, SEMA3G, BMX, DKK2, CA4]
  * HYP-005-endothelial_veno_capillary_z [transitional_continuum] clusters=5 cells=25
    问题: Transitional continuum between vein endothelial cell and capillary endothelial cell within blood vessel endothelial cell?
    证据: 25 clean singlets co-express multi-gene vein endothelial cell (CL:0002543) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
      - H1: vein endothelial cell (CL:0002543) [commit_pole_a] [markers: ACKR1, SELE, VCAM1, NR2F2, CPE]
      - H2: capillary endothelial cell (CL:0002144) [commit_pole_b] [markers: CA4, RGCC, FCN3, BTNL9, CD36]
      - H3: blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] [markers: ACKR1, SELE, VCAM1, NR2F2, CA4]
  * HYP-006-mesenchymal_fibroblast_chond [transitional_continuum] clusters=0,1,2,3,4,6,9 cells=6,194
    问题: Transitional continuum between fibroblast and chondrocyte within connective tissue cell?
    证据: 6194 clean singlets co-express multi-gene fibroblast (CL:0000057) and chondrocyte (CL:0000138) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).
      - H1: fibroblast (CL:0000057) [commit_pole_a] [markers: COL1A1, COL3A1, DCN, LUM, PI16]
      - H2: chondrocyte (CL:0000138) [commit_pole_b] [markers: ACAN, COL2A1, CHAD, MATN3, CNMD]
      - H3: connective tissue cell (CL:0002320) [shared_parent_continuum] [markers: COL1A1, COL3A1, DCN, LUM, ACAN]
  * HYP-007-fibroblast_myofibroblast_act [transitional_continuum] clusters=0,1,2,3,4,6,9 cells=3,137
    问题: Transitional continuum between fibroblast and myofibroblast cell within connective tissue cell?
    证据: 3137 clean singlets co-express multi-gene fibroblast (CL:0000057) and myofibroblast cell (CL:0000186) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).
      - H1: fibroblast (CL:0000057) [commit_pole_a] [markers: DCN, LUM, PDGFRA, FBLN1, CFD]
      - H2: myofibroblast cell (CL:0000186) [commit_pole_b] [markers: ACTA2, TAGLN, POSTN, CTHRC1, COL11A1]
      - H3: connective tissue cell (CL:0002320) [shared_parent_continuum] [markers: DCN, LUM, PDGFRA, FBLN1, ACTA2]
  * HYP-008-mitotic_cell_cycle_masked_fi [proliferation_state_masked] clusters=1,7 split 2,8 cells=25
    问题: Active mitotic cell-cycle program masking fine lineage subtype commitment?
    证据: 25 actively proliferating singlets express S/G2/M mitotic core transcripts while lacking unambiguous single-branch fine subtype markers across macrophage, effector CD4-positive, alpha-beta T cell, intermediate monocyte.
      - H1: macrophage (CL:0000235) [commit_fine_subtype]
      - H2: effector CD4-positive, alpha-beta T cell (CL:0001044) [commit_fine_subtype]
      - H3: intermediate monocyte (CL:0002393) [commit_fine_subtype]
      - H4: activated CD4-positive, alpha-beta T cell (CL:0000896) [commit_fine_subtype]
      - H5: CD4-positive, alpha-beta T cell (CL:0000624) [state_masked_parent_lineage] [markers: MKI67, TOP2A, CDK1, UBE2C, BIRC5]
  * HYP-009-member_pair_13 [member_identity_dispute] clusters=0,1,2,3,4,6 cells=136
    问题: Resolve member dispute (CL:4030031 vs CL:0000057) in cluster 0?
    证据: Fibroblast and kidney interstitial fibroblast both match the chondrocyte-free ECM RNA pattern; the fibroblast panel has a modest +7.0 pp advantage with 5/8 donors but the kidney interstitial fibroblast markers are detectable at low rates, so the alternatives are not clearly separated.
      - H1: interstitial cell (CL:4030031) [retain_current_provisional]
      - H2: fibroblast (CL:0000057) [adopt_challenger_subtype]
  * HYP-010-member_pair_23 [member_identity_dispute] clusters=0 cells=71
    问题: Resolve member dispute (CL:4030031 vs CL:0000138) in cluster 0?
    证据: Chondrocyte markers COMP 51% vs 18% and PRELP 41% vs 24% give only +19.7 pp, while FMOD, ACAN, and COL2A1 are near reference and the prior kidney fibroblast markers are also low; fibroblast remains a competing explanation.
      - H1: interstitial cell (CL:4030031) [retain_current_provisional]
      - H2: chondrocyte (CL:0000138) [adopt_challenger_subtype]
  * HYP-011-member_pair_24 [member_identity_dispute] clusters=0 cells=69
    问题: Resolve member dispute (CL:0000138 vs CL:0000057) in cluster 0?
    证据: Chondrocyte markers PRELP 66% vs 20% and FMOD 48% vs 15% are supportive, but COMP 28% vs 17%, ACAN 5% vs 4%, and COL2A1 0% vs 3% are weak, with only 3/5 donors favoring the change; fibroblast remains a competing explanation.
      - H1: chondrocyte (CL:0000138) [retain_current_provisional]
      - H2: fibroblast (CL:0000057) [adopt_challenger_subtype]
  * HYP-012-member_pair_75 [member_identity_dispute] clusters=0,1 cells=8
    问题: Resolve member dispute (CL:4030031 vs CL:0000138) in cluster 0?
    证据: Chondrocyte and kidney interstitial fibroblast cannot be distinguished in these cells: neither candidate nor current marker set reaches two markers in any cell, both panels are 0, and no depth-matched within-parent comparison is usable.
      - H1: interstitial cell (CL:4030031) [retain_current_provisional]
      - H2: chondrocyte (CL:0000138) [adopt_challenger_subtype]
  * HYP-013-member_pair_95 [member_identity_dispute] clusters=0 cells=5
    问题: Resolve member dispute (CL:0000138 vs CL:0000499) in cluster 0?
    证据: Chondrocyte and stromal cell of ovary cannot be distinguished: neither marker set reaches two markers in any cell, both panels are 0, and no depth-matched within-parent comparison is available.
      - H1: chondrocyte (CL:0000138) [retain_current_provisional]
      - H2: stromal cell (CL:0000499) [adopt_challenger_subtype]
  * HYP-014-member_pair_96 [member_identity_dispute] clusters=0 cells=5
    问题: Resolve member dispute (CL:0002144 vs CL:0000138) in cluster 0?
    证据: Chondrocyte and capillary endothelial cell are mixed: the candidate panel CLU, DCN, LUM, COMP and MT1X is detected in all five cells, but capillary markers TMSB10, GNG11, SPARCL1 and HLA-B are also detected in several cells, and both full panels are incomplete, so the state versus identity remains nondiagnostic.
      - H1: capillary endothelial cell (CL:0002144) [retain_current_provisional]
      - H2: chondrocyte (CL:0000138) [adopt_challenger_subtype]
  * HYP-015-member_pair_106 [member_identity_dispute] clusters=0,2 cells=3
    问题: Resolve member dispute (CL:0000186 vs CL:0000138) in cluster 2?
    证据: Neither myofibroblast nor chondrocyte reaches a ≥2-marker positive in any donor and both panels tie at zero, so the lineage signal is nondiagnostic.
      - H1: myofibroblast cell (CL:0000186) [retain_current_provisional]
      - H2: chondrocyte (CL:0000138) [adopt_challenger_subtype]
  * HYP-016-member_pair_115 [member_identity_dispute] clusters=7 split 2 cells=1
    问题: Resolve member dispute (CL:0001057 vs CL:0000235) in cluster 7 split 2?
    证据: The single disputed cell co-detects macrophage markers CD68, CD163, and VCAN and prior dendritic markers, with only one donor and no depth-matched within-parent comparison; the conflicting markers do not clearly distinguish macrophage from myeloid dendritic cell.
      - H1: myeloid dendritic cell, human (CL:0001057) [retain_current_provisional]
      - H2: macrophage (CL:0000235) [adopt_challenger_subtype]
------------------------------------------------------------------------------------
  裁定命令示例：`resolve HYP-001 H1 经典谱系标志基因跨供体显著占优`
                `resolve HYP-001 parent 连续分化过渡谱系无离散边界，退回共同上位类`
                `resolve HYP-001 measure 触发补充供体配对差异表达与专家顾问复核`
====================================================================================
```
:::

:::{dropdown} View complete verbatim invocation trajectory: scverity tui trajectory --output runs/meniscus (all 88 steps)
```text
========================================================================================
[scVerity · Real Invocation Trajectory] 共 88 步真实调用记录
  LLM 请求统计 : Stage 1=2, Stage 2=15, Stage 3=21 (合计 38 次, HTTP 200=38, Tokens=299,475)
  结构微调统计 : Split 试改 1 次 (采纳 1), Merge 试改 0 次 (采纳 0), 回滚 0 次
  未决竞争假设 : 16 项 (覆盖 12,472 个细胞)
----------------------------------------------------------------------------------------
  #01 [Stage 0 ] Intake Agent               | Standardized 34962 cells × None features (counts=X, tissue=cartilage tissue, fibrocartilage, synovia
  #02 [Stage 0 ] Admission Guard            | Projected working count matrix with author_labels_read=False and query-source-excluded Cell Ontology
  #03 [Provider] scManifold Provider V3     | Computed scverity-scmanifold-provider-v3 (epoch7-full39) posterior across 34962 cells × 203 canonica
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
  #22 [Stage 2 ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
  #23 [Stage 2 ] Decision Engine            | Published Stage 2 tentative cluster & barcode table (member decisions: {'provider_retained': 13668, 
  #24 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-sensitivity
  #25 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc
  #26 [Stage 3 ] Stage 3 Bioinformatics Eng | event=decontx
  #27 [Stage 3 ] Stage 3 Bioinformatics Eng | event=scDblFinder
  #28 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-projection
  #29 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 1', 'Cluster 2', 'Cluster 3', 'Cluster 4', 'Cluster 5', 'Cluster 6', 'Clus
  #30 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-contrasts
  #31 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 1', 'Cluster 2', 'Cluster 3', 'Cluster 4'], HTTP 200
  #32 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 5', 'Cluster 6', 'Cluster 7', 'Cluster 9', 'Cluster 10'], HTTP 200
  #33 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['4']
  #34 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['6']
  #35 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['7']
  #36 [Stage 3 ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
  #37 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure-discovery
  #38 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['3', '0']
  #39 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['2', '0']
  #40 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['6', '0']
  #41 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['0', '1']
  #42 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['1', '3']
  #43 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 4', 'Cluster 5'], HTTP 200
  #44 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 3', 'Cluster 7', 'Cluster 8'], HTTP 200
  #45 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 1', 'Cluster 6'], HTTP 200
  #46 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 1', 'Cluster 6'], HTTP 200
  #47 [Stage 3 ] Reviewer LLM               | event=names, scope=['Cluster 2', 'Cluster 9', 'Cluster 10'], HTTP 200
  #48 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['0']
  #49 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['3']
  #50 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['7']
  #51 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['6']
  #52 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['4']
  #53 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5']
  #54 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['1']
  #55 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['9']
  #56 [Stage 3 ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['2']
  #57 [Stage 3 ] Stage 3 Bioinformatics Eng | event=member-contrasts
  #58 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 1', 'Cluster 4', 'Cluster 8', 'Cluster 7', 'Cluster 2', 'Cluster 5', 
  #59 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 1', 'Cluster 10', 'Cluster 4', 'Cluster 5', 'Cluster 3'], HTTP 200
  #60 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 1', 'Cluster 6', 'Cluster 8', 'Cluster 2', 'Cluster 5', 'Cluster 7'],
  #61 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 5', 'Cluster 1', 'Cluster 6', 'Cluster 8', 'Cluster 4'], HTTP 200
  #62 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 2', 'Cluster 1', 'Cluster 5', 'Cluster 8', 'Cluster 7', 'Cluster 4'],
  #63 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 5', 'Cluster 7', 'Cluster 1', 'Cluster 9', 'Cluster 6', 'Cluster 2', 
  #64 [Stage 3 ] Reviewer LLM               | event=members, scope=['Cluster 5', 'Cluster 6', 'Cluster 2', 'Cluster 4', 'Cluster 8', 'Cluster 3', 
  #65 [Stage 3 ] Stage 3 Bioinformatics Eng | event=lineage-refinement
  #66 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure
  #67 [Stage 3 ] Reviewer LLM               | event=structural, scope=['Cluster 8', 'Cluster 9'], HTTP 200
  #68 [Stage 3 ] Stage 3 Bioinformatics Eng | event=Split
  #69 [Stage 3 ] Stage 3 Bioinformatics Eng | event=recheck
  #70 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-projection
  #71 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-boundary
  #72 [Stage 3 ] Reviewer LLM               | event=recheck, scope=['Cluster 8', 'Cluster 11', 'Cluster 9'], HTTP 200
  #73 [Stage 3 ] Stage 3 Bioinformatics Eng | event=reuse QC
  #74 [Stage 3 ] Stage 3 Bioinformatics Eng | event=dependent reannotation, scope=['8']
  #75 [Stage 3 ] Stage 3 Bioinformatics Eng | event=local update
  #76 [Stage 3 ] Stage 3 Bioinformatics Eng | event=Split
  #77 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 11'], HTTP 200
  #78 [Stage 3 ] Stage 3 Bioinformatics Eng | event=qc-contrasts
  #79 [Stage 3 ] Reviewer LLM               | event=qc, scope=['Cluster 11'], HTTP 200
  #80 [Stage 3 ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
  #81 [Stage 3 ] Stage 3 Bioinformatics Eng | event=structure-discovery
  #82 [Stage 3 ] Reviewer LLM               | event=names, scope=['7 split 2', 'Cluster 9', '7 split 1'], HTTP 200
  #83 [Stage 3 ] Stage 3 Bioinformatics Eng | event=member-contrasts
  #84 [Stage 3 ] Stage 3 Bioinformatics Eng | event=member-contrasts
  #85 [Stage 3 ] Reviewer LLM               | event=members, scope=['7 split 2'], HTTP 200
  #86 [Stage 3 ] Stage 3 Bioinformatics Eng | event=organ-compatibility-reconciliation
  #87 [Stage 3 ] Stage 3 Bioinformatics Eng | event=unresolved-phenotypes
  #88 [Stage 3 ] Hypothesis Distiller       | Emitted 16 falsifiable unresolved hypotheses covering 12472 cells ({'transitional_continuum': 7, 'pr
========================================================================================
```
:::

## 3. Accuracy Against Published Reference Labels

Among the `34,962` retained cells, `27,953` carry single-lineage reference labels (the remaining `7,009` carry composite `PCL.1/2`, `Mac.Mo`, or `Cycling` author labels matching the transitional and mitotic hypotheses above):

```bash
scverity score --analysis runs/meniscus/analysis \
  --reference .scverity-runtime/data/cohorts/meniscus/reference.tsv \
  --output runs/meniscus/scores.json
```

```{figure} ../_static/figures/case2_meniscus_eval.png
:name: fig-en-meniscus-eval
:alt: Articular meniscus three-stage Directional ACC, Macro-F1, and per-cell-type F1 progression
:width: 100%
:align: center

Articular meniscus evaluation across 27,953 single-lineage reference cells: (left) joint three-stage Directional ACC and Macro-F1 progression; (right) per-cell-type F1 comparison.
```

- Retaining 100% of stressed cells, `Directional ACC` jumps from `12.45%` to `86.71%` (`+74.26` percentage points) and `Macro-F1` rises from `61.41%` to `74.36%`;
- **Chondrocyte** F1 (`23,790` cells) recovers from `0.0%` to `93.1%`, and **dendritic cell** F1 reaches `92.0%`.

:::{dropdown} View verbatim runs/meniscus/scores.json summary metrics
```json
{
  "schema": "SCVERITY_H5AD_REVIEW_SCORE_V1",
  "scoring_rule": "equal_or_is_a_descendant",
  "dataset_id": "meniscus",
  "review_outcome": "finalized_with_unresolved",
  "axis": {
    "query_cells": 34962,
    "initial_qc": {
      "working": 34962
    },
    "working_cells": 34962,
    "review_deleted": 0,
    "retained_cells": 34962,
    "n_evaluable": 27953,
    "unlabelled": 7009
  },
  "metrics": {
    "provider": {
      "n_evaluable": 27953,
      "correct_cells": 3479,
      "acc": 0.12445891317568776,
      "macro_f1": 0.6140844778009077,
      "truth_unresolved": 7009,
      "prediction_unresolved": 0
    },
    "stage2": {
      "n_evaluable": 27953,
      "correct_cells": 22916,
      "acc": 0.8198046721282152,
      "macro_f1": 0.7327697063638157,
      "truth_unresolved": 7009,
      "prediction_unresolved": 0
    },
    "stage3": {
      "n_evaluable": 27953,
      "correct_cells": 24238,
      "acc": 0.8670983436482668,
      "macro_f1": 0.743573840763301,
      "truth_unresolved": 7009,
      "prediction_unresolved": 0
    }
  }
}
```
:::
