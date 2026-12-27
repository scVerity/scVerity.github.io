# Batch CLI, `scVerity TUI` & Command Reference

`scVerity` provides two interfaces backed by the exact same three-stage annotation engine:

| Running Mode | Command | Best For |
| :--- | :--- | :--- |
| **Unattended Batch CLI** | `scverity annotate data.h5ad --output runs/out` | Automated server runs; executes end-to-end without prompts and writes `annotated.h5ad` + `decision-tree.html`. |
| **`scVerity TUI` Dialog** | `scverity tui data.h5ad --output runs/out`<br>(or `scverity annotate ... -i`) | **Split-pane Terminal User Interface** (`scVerity TUI`): pairs a live 4-agent stage progress board with a natural-language dialog box over SSH or locally. |

## 1. Authentic `scVerity TUI` Session Capture

Launch an interactive session:

```bash
scverity tui .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/bonemarrow-interactive
```

### Step 1: Checkpoint 1 Metadata Inspection & Natural-Language Override (Real PTY Frame)

Below is the unmodified `140×42` Linux pseudo-terminal (PTY) frame captured at **Checkpoint 1** (note: `scVerity TUI` renders bilingual Chinese/English labels in its terminal chrome; the left pane displays `Intake Agent`'s scanned `.h5ad` metadata card and bottom input box, while the right pane tracks all 4 stage agents and task IDs):

```text
 scVerity TUI · 交互式单细胞分析对话框  |  工作目录: bonemarrow-interactive  |  Ctrl+B 切换看板 · PgUp/PgDn 翻页 · /finish 完成
 ● Intake Agent                                                                     │scVerity TUI · 等待确认元数据 (Waiting for you)
   ============================================================================     │──────────────────────────────────────────────────────
   [scVerity · Checkpoint 1] 实验元数据与计数矩阵确认                               │Agents
   ============================================================================     │  Agent 1 · Intake: Waiting for you
     数据集标识 (dataset_id) : quickstart_cohort_b_ensembl                          │  Agent 2 · Analyst: Idle
     矩阵规模 & 计数层: 420 cells × 6,000 features  [counts=X]                      │  Agent 3 · Decision: Idle
     悬液类型 (suspension)   : scRNA-seq                                            │  Agent 4 · Reviewer: Idle
     物种 (species)          : human                                                │──────────────────────────────────────────────────────
     组织/器官 (tissue): bone marrow  (hematopoietic bone marrow)                   │Task queue (done 1 · active 0 · queued 0)
     测序平台 (platform)     : unspecified single-cell RNA-seq  [single-cell RNA co │  ✓ #ff9545 stage0:inspect_h5ad
   unts]                                                                            │──────────────────────────────────────────────────────
     生理/疾病状态(condition): unspecified                                          │Stage findings (1)
     发育阶段 & 制备         : unspecified | precalled single-cell RNA sequencing s │  [29c356] intake: Stage 0 proposal ready: tissue=bon…
   uspension                                                                        │
     基因符号轴 (gene_column): var_names (__index__)                                │
     实验设计列映射 (columns): donor(供者)=subject_no, sample(样本)=None, capture(  │
   物理捕获通道)=None, author_batch(实验批次)=None, panel(跨平台技术层)=None        │
     可选 obs 设计列         : subject_no, channel_no                               │
   ----------------------------------------------------------------------------     │
     操作提示：直接回车或输入 `confirm` 确认并开始分析；`set tissue="..." donor=... │
   ` 修改字段；                                                                     │
               或直接输入自然语言说明修改（如："这是人胰腺胰岛 10x 3v3 数据，供者列 │
   为 donor"）；                                                                    │
               `/obs` 查看全部样本列，`/quit` 保存当前进度退出。                    │
   ============================================================================     │
   请直接在下方对话框回复：                                                         │
     • 直接按 Enter（或输入“确认 / 开始”）启动三阶段单细胞注释；                    │
     • 或直接用自然语言修改元信息（例如：“这是成人心脏 10x 单细胞数据，供者列用 don │
┌─ Agent 对话框 (输入自然语言或指令，Enter 发送) ────────────────────────────────────────────────────────────────────────────────────────┐
```

Typing plain language (here setting `platform="10x 3' v3"` and confirming `donor="subject_no"`) updates the Stage 0 metadata card live; pressing `Enter` launches Stages 1–3 on a background worker thread so the dialog box remains responsive throughout execution:

:::{dropdown} View real PTY terminal frame immediately after natural-language metadata override
```text
 scVerity TUI · 交互式单细胞分析对话框  |  工作目录: bonemarrow-interactive  |  Ctrl+B 切换看板 · PgUp/PgDn 翻页 · /finish 完成
 ● Intake Agent                                                                     │scVerity TUI · 等待确认元数据 (Waiting for you)
   已根据你的说明更新元数据（{'tissue': 'bone marrow', 'platform': "10x 3' v3", 'ch │──────────────────────────────────────────────────────
   emistry': "10x 3' v3", 'donor': 'subject_no'}）：                                │Agents
   ============================================================================     │  Agent 1 · Intake: Done
   [scVerity · Checkpoint 1] 实验元数据与计数矩阵确认                               │  Agent 2 · Analyst: Idle
   ============================================================================     │  Agent 3 · Decision: Idle
     数据集标识 (dataset_id) : quickstart_cohort_b_ensembl                          │  Agent 4 · Reviewer: Idle
     矩阵规模 & 计数层       : 420 cells × 6,000 features  [counts=X]               │──────────────────────────────────────────────────────
     悬液类型 (suspension)   : scRNA-seq                                            │Task queue (done 1 · active 0 · queued 0)
     物种 (species)          : human                                                │  ✓ #ff9545 stage0:inspect_h5ad
     组织/器官 (tissue)      : bone marrow  (hematopoietic bone marrow)             │──────────────────────────────────────────────────────
     测序平台 (platform)     : 10x 3' v3  [10x 3' v3]                               │Stage findings (2)
     生理/疾病状态(condition): unspecified                                          │  [29c356] intake: Stage 0 proposal ready: tissue=bon…
     发育阶段 & 制备         : unspecified | precalled single-cell RNA sequencing s │  [3b381b] user: Updated Stage 0 metadata overrides: …
   uspension                                                                        │
     基因符号轴 (gene_column): var_names (__index__)                                │
     实验设计列映射 (columns): donor(供者)=subject_no, sample(样本)=None, capture(  │
   物理捕获通道)=None, author_batch(实验批次)=None, panel(跨平台技术层)=None        │
     可选 obs 设计列         : subject_no, channel_no                               │
   ----------------------------------------------------------------------------     │
     操作提示：直接回车或输入 `confirm` 确认并开始分析；`set tissue="..." donor=... │
   ` 修改字段；                                                                     │
               或直接输入自然语言说明修改（如："这是人胰腺胰岛 10x 3v3 数据，供者列 │
   为 donor"）；                                                                    │
               `/obs` 查看全部样本列，`/quit` 保存当前进度退出。                    │
   ============================================================================     │
   确认无误请直接按 Enter（或输入“确认”）开始分析。                                 │
┌─ Agent 对话框 (输入自然语言或指令，Enter 发送) ────────────────────────────────────────────────────────────────────────────────────────┐
```
:::

### Step 2: Checkpoint 2 Final Cluster Table & Thrown Biological Hypotheses (Verbatim Output)

Once Stage 3 finishes and exports `annotated.h5ad`, `scVerity` surfaces the final cluster summary table and all **falsifiable unresolved / transitional hypotheses** (verbatim `scverity tui clusters` and `scverity tui hypotheses` outputs from the session):

```text
========================================================================================
全部细胞簇演进总表 (共 12 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
6               51  confirmed   myeloid leukocyte (CL:0000766)        SLC2A3, NCF1, LITAF, SLC44A2, ZFP36L1
0               46  confirmed   classical monocyte (CL:0000860)       RNASE2, CSTA, LY86, RAB32, VAMP8
10              41  confirmed   precursor B cell (CL:0000817)         RPA3, RANBP1, PGAM1, IDH2, DNAJC9
2               41  confirmed   classical monocyte (CL:0000860)       CD52, CD68, PLP2, CTSH, CD14
8               41  confirmed   erythrocyte (CL:0000232)              GABARAP, ADIPOR1, ATP6V0C, TRIM58, GLUL
11              37  confirmed   B cell (CL:0000236)                   NFKBID, NUFIP2, CD81, KLF2, INTS6
4               37  confirmed   erythroblast (CL:0000765)             RAN, HSF1, EEF1D, ANP32E, NUCKS1
5               37  confirmed   precursor B cell (CL:0000817)         GABARAP, UQCRHL, ATP6V0C, ITGA4, MEF2C
1               33  confirmed   hematopoietic precursor cell (CL:000  ATP5MC2, ZFAS1, VAMP8, EEF1B2, ARHGDIB
9               29  confirmed   erythroid lineage cell (CL:0000764)   RAN, ATP5IF1, SUMO2, SRI, ERH
3               17  confirmed   tissue-resident macrophage (CL:00008  RGS10, CSF1R, PCBD1, CD68, MICOS10
7               10  confirmed   megakaryocyte (CL:0000556)            PDLIM1, SERPINB1, TGFB1, SRGN, CMTM6
========================================================================================
```

```text
====================================================================================
[scVerity · Stage 3 Open Hypotheses] 共 3 项可证伪未决/过渡态假设 (覆盖 38 个细胞)
------------------------------------------------------------------------------------
  * HYP-001-b_cell_plasmablast_different [transitional_continuum] clusters=10,11,5 cells=14
    问题: Transitional continuum between B cell and antibody secreting cell within lymphocyte of B lineage?
    证据: 14 clean singlets co-express multi-gene B cell (CL:0000236) and antibody secreting cell (CL:0000946) programs at balanced activity within single-cell UMI budget (shared parent lymphocyte of B lineage, CL:0000945).
      - H1: B cell (CL:0000236) [commit_pole_a] [markers: MS4A1, CD19, BANK1, CD79B]
      - H2: antibody secreting cell (CL:0000946) [commit_pole_b] [markers: MZB1, JCHAIN, SDC1, XBP1]
      - H3: lymphocyte of B lineage (CL:0000945) [shared_parent_continuum] [markers: MS4A1, CD19, BANK1, CD79B, MZB1]
  * HYP-002-mitotic_cell_cycle_masked_fi [proliferation_state_masked] clusters=0,1,3,6 cells=14
    问题: Active mitotic cell-cycle program masking fine lineage subtype commitment?
    证据: 14 actively proliferating singlets express S/G2/M mitotic core transcripts while lacking unambiguous single-branch fine subtype markers across classical monocyte, plasmacytoid dendritic cell, human, bone marrow macrophage.
      - H1: classical monocyte (CL:0000860) [commit_fine_subtype]
      - H2: plasmacytoid dendritic cell, human (CL:0001058) [commit_fine_subtype]
      - H3: bone marrow macrophage (CL:0002476) [commit_fine_subtype]
      - H4: CD141-positive myeloid dendritic cell (CL:0002394) [commit_fine_subtype]
      - H5: plasmacytoid dendritic cell (CL:0000784) [state_masked_parent_lineage] [markers: MKI67, TOP2A, CDK1, UBE2C, BIRC5]
  * HYP-003-member_pair_4 [member_identity_dispute] clusters=0,2,6 cells=12
    问题: Resolve member dispute (CL:0000860 vs CL:0000559) in cluster 0?
    证据: Promonocyte is favored by VCAN with retained MPO/AZU1, but classical monocytes can also co-express these genes and the within-parent neutrophil-granule comparison is too small and mixed to establish the precursor identity.
      - H1: classical monocyte (CL:0000860) [retain_current_provisional]
      - H2: promonocyte (CL:0000559) [adopt_challenger_subtype]
------------------------------------------------------------------------------------
  裁定命令示例：`resolve HYP-001 H1 经典谱系标志基因跨供体显著占优`
                `resolve HYP-001 parent 连续分化过渡谱系无离散边界，退回共同上位类`
                `resolve HYP-001 measure 触发补充供体配对差异表达与专家顾问复核`
====================================================================================
```

In this 420-cell bone-marrow dataset, `scVerity` surfaces three biologically distinct open hypotheses (each offering `>= 2` anatomically compatible `Cell Ontology` options):
- **`HYP-001` (`transitional_continuum`, 14 cells)**: Clean singlets co-expressing mature B-cell (`MS4A1/CD19/BANK1/CD79B`) and antibody-secreting plasmablast (`MZB1/JCHAIN/SDC1/XBP1`) programs within `lymphocyte of B lineage (CL:0000945)`;
- **`HYP-002` (`proliferation_state_masked`, 14 cells)**: Actively cycling S/G2/M singlets (`MKI67/TOP2A/CDK1/UBE2C/BIRC5`) whose mitotic state masks fine myeloid/dendritic subtype markers;
- **`HYP-003` (`member_identity_dispute`, 12 cells)**: Near-sibling dispute between `classical monocyte (CL:0000860)` and `promonocyte (CL:0000559)` in cluster `0`.

### Step 3: Evidence-Grounded Q&A and Untruncated Single-Cluster JSON

When queried via dialog or `scverity tui ask`, the agent answers strictly from measured `inspection.json` evidence—reporting unmeasured assays honestly (`observed_cells = 0 / 46` on this small 420-cell cohort) rather than fabricating low contamination numbers (note: matching the bilingual TUI chrome above, the built-in QA assistant emits Chinese-primary markdown interleaved with exact JSON metric keys):

:::{dropdown} View verbatim Q&A output: scverity tui ask --output ./runs/bonemarrow-interactive "簇 0 环境 RNA 污染高吗"
```text
## 结论：无法判定——簇 0 的环境 RNA 污染水平**未被测量**

**直接证据（簇 0 的 qc_summary）：**

| 指标 | 簇 0 观测值 |
|---|---|
| DecontX `observed_cells` | **0 / 46** |
| DecontX `median_contamination` | **null** |
| DecontX `p90_contamination` | **null** |
| scDblFinder `scored_cells` / `called_cells` | **0 / 0**（`by_status: unavailable = 46`） |
| 3-MAD 离群 | low_rna = 0，high_mt = **4** |

因此，**DecontX 在簇 0 上没有任何细胞被评估**，中位与 P90 污染率均为空值；不存在可支撑"高/低"判断的定量污染估计。全数据集 12 个簇的 DecontX `observed_cells` 均为 0，scDblFinder 亦全部 `unavailable`，说明这是**全局 QC 模块未运行**，而非簇 0 特异。

**可用的间接线索（仅为定性提示，不能替代 DecontX）：**

1. **高线粒体 3-MAD 离群 4/46（≈8.7%）**：提示部分细胞处于应激/低质量状态，但高 MT 与 ambient RNA 污染并非同一量纲，不能换算为污染率。
2. **Stage 3 审阅意见**明确将簇 0 的颗粒 RNA 与混合参考调用归因于"subtype heterogeneity or **ambient/co-detection**"，即审阅者本身把 ambient 列为**未决的可能解释**，而非已量化结论。
3. 簇 0 的 COSG 特异标志（RNASE2 0.95、CSTA 0.85、LY86 0.82、RAB32 0.82、VAMP8 0.81、HLA-DRB1 0.79；target% 73–100%，sibling% 0–29%，2/2 donor 一致）显示**谱系信号强且供体一致**，与"被 ambient 主导"的图景不符；但标志基因特异性不能反推污染比例。
4. 簇 0 存在 7 个 `review_member_contrast` 成员裁定（含 Pair 4 的 12 细胞 CL:0000860 vs CL:0000559 未决、Pair 9 的 8 细胞改判 promonocyte），提示**簇内亚型异质性**，这与 ambient 污染是两类不同问题，不应混淆。

**建议的下一步（需在簇 0 上实际运行）：**
- 运行 **DecontX** 获取逐细胞污染率，报告 median / P90，并与其余 11 簇做分布对比；
- 运行 **scDblFinder** 排除双细胞对"混合程序"的贡献（当前 46 细胞全部 unavailable）；
- 若 DecontX 显示高污染，再以去污染后计数复核 RNASE2/CSTA/LY86 等 COSG 标志的 target% vs sibling% 是否稳定。

在 DecontX 与 scDblFinder 于簇 0 产出实测值之前，**"簇 0 环境 RNA 污染高吗"应回答为：数据缺失，不可判定**。
```
:::

:::{dropdown} View verbatim single-cluster JSON: scverity tui cluster 0 --output ./runs/bonemarrow-interactive (untruncated)
```json
{
  "cluster_key": "0",
  "display_name": "Cluster 1 (46 cells)",
  "stage1_id": "C001",
  "stage1_origins": {
    "0": 46
  },
  "cells": 46,
  "donors": 8,
  "annotation": {
    "stage2_draft_cl": "CL:0000860",
    "final_cluster_cl": "CL:0000860",
    "final_cluster_label": "classical monocyte",
    "cluster_review_status": "confirmed",
    "member_cl_distribution": [
      {
        "cl_id": "CL:0000860",
        "label": "classical monocyte",
        "cells": 24,
        "share": 0.5217
      },
      {
        "cl_id": "CL:0000775",
        "label": "neutrophil",
        "cells": 8,
        "share": 0.1739
      },
      {
        "cl_id": "CL:0000559",
        "label": "promonocyte",
        "cells": 6,
        "share": 0.1304
      },
      {
        "cl_id": "CL:0001057",
        "label": "myeloid dendritic cell, human",
        "cells": 4,
        "share": 0.087
      },
      {
        "cl_id": "CL:0002396",
        "label": "CD14-low, CD16-positive monocyte",
        "cells": 3,
        "share": 0.0652
      },
      {
        "cl_id": "CL:0000037",
        "label": "hematopoietic stem cell",
        "cells": 1,
        "share": 0.0217
      }
    ],
    "member_decision_counts": {
      "review_member_contrast": 7,
      "provider_retained": 39
    }
  },
  "judgment_basis": {
    "stage1_summary": [
      {
        "origin_cluster": "0",
        "cells": 46,
        "hypothesis": "monocyte",
        "alternative": "neutrophil",
        "interpretation": "Can neutrophil granule RNA make these monocytes? No: the strongest direct evidence is that every assayed member shows infiltrating monocyte RNA alone and none shows macrophage-associated RNA, whereas neutrophil granule RNA is detected in most. Their markers include RNASE2, MPO, LYZ, CSTA, SPNS3 and S100A9/S100A6, and they exceed the closest neighbor, cluster 2, for ANXA2, MNDA, S100A9 and S100A6. Against a neutrophil identity, KP candidates show neutrophil-granule marker programs, but monocyte morphology, TYROBP/FCER1G and LYZ fit monocytes better; moreover, a monocyte activation state or high myeloid transcription could explain the mixed appearance. A comparison against the remainder is descriptive and is not a same-sample DEG or enrichment result. The provider label agrees with a monocyte state but is from the same RNA."
      }
    ],
    "stage2_tentative_decision": {
      "origin_cluster": "0",
      "tentative_cl": "CL:0000860",
      "tentative_label": "classical monocyte",
      "decision": "Myeloid phagocyte RNA (LYZ, LST1, FCER1G): 46/46 assayed cells (all detected). Neutrophil granule RNA (MPO, ELANE, AZU1): 36/46 assayed cells (detected in a majority). Cosine-specificity and detection-rate markers (46 cluster vs 374 remainder cells; 6 paired donors): RNASE2 (COSG 0.66, 98% vs 16% cells, log2FC +3.4, 6/6 donors), ENSG00000257764 (COSG 0.56, 83% vs 12% cells, log2FC +2.8, 6/6 donors), MPO (COSG 0.51, 83% vs 18% cells, log2FC +2.9, 6/6 donors), CSTA (COSG 0.50, 100% vs 20% cells, log2FC +2.4, 6/6 donors), LYZ (COSG 0.49, 100% vs 38% cells, log2FC +3.3, 6/6 donors), SPNS3 (COSG 0.47, 57% vs 9% cells, log2FC +2.6, 6/6 donors). Versus closest neighbor cluster 2 (46 vs 33 cells; 3 paired donors): ANXA2 (COSG 0.90, 93% vs 30% cells, log2FC +3.5, 3/3 donors), MNDA (COSG 0.88, 100% vs 39% cells, log2FC +2.9, 3/3 donors), S100A9 (COSG 0.88, 100% vs 52% cells, log2FC +3.5, 3/3 donors), S100A6 (COSG 0.88, 100% vs 70% cells, log2FC +3.3, 3/3 donors).",
      "rationale": "Classical monocyte is supported by RNASE2, CSTA, LYZ and S100A9/S100A6 expression across paired donors, while the rival neutrophil identity is weakened by absence of PRTN3, AZU1 and ELANE from the specific markers and by the predominance of infiltrating monocyte over neutrophil RNA.",
      "alternative": "CL:0000775",
      "basis": [
        "Programs",
        "Specific markers"
      ]
    },
    "stage3_reviewer_judgment": {
      "final_cl": "CL:0000860",
      "final_label": "classical monocyte",
      "review_status": "confirmed",
      "decision": "retained",
      "rationale": "Classical-monocyte markers (CD14/FCN1/S100A9/VCAN) and donor-concordant monocyte programs support the broad identity; the neutrophil rival is weakened by absent PRTN3/AZU1/ELANE and SMIM24/PRSS57 enrichment in C002. Granule RNA and mixed reference calls reflect subtype heterogeneity or ambient/co-detection, not a different dominant lineage.",
      "alternative": null,
      "basis": [
        "Specific markers",
        "KG candidates",
        "Reference predictions"
      ],
      "member_adjudications": [
        {
          "option": "Pair 4",
          "target_cl": "CL:0000559",
          "cells": 12,
          "verdict": "unresolved",
          "reason": "Promonocyte is favored by VCAN with retained MPO/AZU1, but classical monocytes can also co-express these genes and the within-parent neutrophil-granule comparison is too small and mixed to establish the precursor identity."
        },
        {
          "option": "Pair 5",
          "target_cl": "CL:0000860",
          "cells": 12,
          "verdict": "change",
          "reason": "Classical monocyte is favored by CD14 and S100A8/S100A9/FCN1 upregulation with lower nonclassical markers PSMB9/TNFSF10, although the negligible first-unused-gene shift and co-detection of prior markers make it a modest change."
        },
        {
          "option": "Pair 9",
          "target_cl": "CL:0000559",
          "cells": 8,
          "verdict": "change",
          "reason": "Promonocyte is favored by strong MPO and AZU1 expression plus MKI67, with loss of CD14-low CD16-positive monocyte markers; this is a specific immature myeloid precursor profile rather than a mature monocyte."
        }
      ]
    }
  },
  "provider_top5": {
    "status": "full_posterior_top5",
    "covered_cells": 46,
    "cluster_cells": 46,
    "top5_posterior_summary": [
      {
        "cl_id": "CL:0000860",
        "label": "classical monocyte",
        "top1_cells": 23,
        "top5_any_cells": 46,
        "top5_share_of_covered": 1.0,
        "mean_score_when_in_top5": 0.3176
      },
      {
        "cl_id": "CL:0002396",
        "label": "CD14-low, CD16-positive monocyte",
        "top1_cells": 10,
        "top5_any_cells": 45,
        "top5_share_of_covered": 0.9783,
        "mean_score_when_in_top5": 0.2362
      },
      {
        "cl_id": "CL:0000775",
        "label": "neutrophil",
        "top1_cells": 8,
        "top5_any_cells": 42,
        "top5_share_of_covered": 0.913,
        "mean_score_when_in_top5": 0.1725
      },
      {
        "cl_id": "CL:0002397",
        "label": "CD14-positive, CD16-positive monocyte",
        "top1_cells": 0,
        "top5_any_cells": 29,
        "top5_share_of_covered": 0.6304,
        "mean_score_when_in_top5": 0.0183
      },
      {
        "cl_id": "CL:0000576",
        "label": "monocyte",
        "top1_cells": 0,
        "top5_any_cells": 24,
        "top5_share_of_covered": 0.5217,
        "mean_score_when_in_top5": 0.0148
      }
    ],
    "posterior_status": "available"
  },
  "kg_summary": {
    "status": "measured",
    "top_profiles": [
      {
        "term": "CL:0000775",
        "genes": [
          "S100A9",
          "S100A8"
        ],
        "papers": [
          "38169566",
          "39151422",
          "40106551",
          "40215269",
          "40995750",
          "41194087",
          "41250997",
          "41282412",
          "41372583"
        ],
        "sources": [
          [
            "study",
            "38169566",
            2066
          ],
          [
            "study",
            "39151422",
            2067
          ],
          [
            "study",
            "40106551",
            2093
          ],
          [
            "study",
            "40215269",
            2146
          ],
          [
            "study",
            "40995750",
            2071
          ],
          [
            "study",
            "41194087",
            2072
          ],
          [
            "study",
            "41250997",
            2149
          ],
          [
            "study",
            "41282412",
            2074
          ],
          [
            "study",
            "41372583",
            2046
          ],
          [
            "study",
            "41372583",
            2058
          ],
          [
            "study",
            "41372583",
            2077
          ],
          [
            "study",
            "41372583",
            2083
          ],
          [
            "study",
            "41372583",
            2096
          ],
          [
            "study",
            "41372583",
            2124
          ],
          [
            "study",
            "41372583",
            2128
          ],
          [
            "study",
            "41372583",
            2129
          ],
          [
            "study",
            "41372583",
            2135
          ],
          [
            "study",
            "41372583",
            2140
          ],
          [
            "study",
            "41372583",
            2151
          ],
          [
            "study",
            "41372583",
            2155
          ]
        ],
        "score": 3.8947236172080046,
        "site_match": true,
        "recurrent_markers": true,
        "lineage_genes": [
          "AZU1",
          "ITGAM",
          "MPO",
          "PRTN3"
        ],
        "lineage_positive": 36,
        "panel": "RNA",
        "scope": "replicated",
        "matched": [
          42,
          140
        ],
        "positive": [
          42,
          55
        ],
        "donors": 7,
        "higher": 7,
        "delta_pp": 63.232,
        "marker_delta_pp": [
          58.618,
          57.408
        ],
        "name": "neutrophil"
      },
      {
        "term": "CL:0000860",
        "genes": [
          "S100A9",
          "S100A8",
          "VCAN",
          "LYZ"
        ],
        "papers": [
          "37690670",
          "38969631"
        ],
        "sources": [
          [
            "profile",
            165,
            3
          ],
          [
            "study",
            "37690670",
            2891
          ],
          [
            "study",
            "38969631",
            2871
          ],
          [
            "study",
            "38969631",
            2882
          ],
          [
            "study",
            "38969631",
            2884
          ],
          [
            "study",
            "38969631",
            2885
          ],
          [
            "study",
            "38969631",
            2892
          ],
          [
            "study",
            "38969631",
            2893
          ],
          [
            "study",
            "38969631",
            2894
          ],
          [
            "study",
            "38969631",
            2896
          ],
          [
            "study",
            "38969631",
            2897
          ],
          [
            "study",
            "38969631",
            2898
          ],
          [
            "study",
            "38969631",
            2899
          ],
          [
            "study",
            "38969631",
            2900
          ],
          [
            "study",
            "38969631",
            2901
          ],
          [
            "study",
            "38969631",
            2902
          ],
          [
            "study",
            "38969631",
            2903
          ],
          [
            "study",
            "38969631",
            2904
          ],
          [
            "study",
            "38969631",
            2908
          ]
        ],
        "score": 3.11979160136585,
        "site_match": true,
        "recurrent_markers": true,
        "lineage_genes": [
          "CD14",
          "FCN1",
          "S100A9",
          "VCAN"
        ],
        "lineage_positive": 37,
        "panel": "RNA",
        "scope": "replicated",
        "matched": [
          42,
          140
        ],
        "positive": [
          42,
          65
        ],
        "donors": 7,
        "higher": 7,
        "delta_pp": 55.649,
        "marker_delta_pp": [
          58.618,
          57.408,
          40.199,
          49.779
        ],
        "name": "classical monocyte"
      },
      {
        "term": "CL:0000235",
        "genes": [
          "CSF1R",
          "CD68"
        ],
        "papers": [
          "36871615",
          "40277454",
          "41270149"
        ],
        "sources": [
          [
            "profile",
            63,
            11
          ],
          [
            "profile",
            63,
            17
          ],
          [
            "study",
            "36871615",
            1216
          ],
          [
            "study",
            "40277454",
            1188
          ],
          [
            "study",
            "41270149",
            1181
          ]
        ],
        "score": 2.9799189389138054,
        "site_match": false,
        "recurrent_markers": true,
        "panel": "RNA",
        "scope": "replicated",
        "matched": [
          42,
          140
        ],
        "positive": [
          23,
          20
        ],
        "donors": 7,
        "higher": 7,
        "delta_pp": 43.784,
        "marker_delta_pp": [
          57.477,
          49.945
        ],
        "name": "macrophage"
      }
    ],
    "interpretation": "neutrophil（9 篇文献，解剖部位匹配）的标记为 S100A9, S100A8。同一细胞检出至少两种，本群为 42/42，匹配对照为 55/140。7/7 位供者在本群更高。其中 36/42 个同时检出至少两种谱系标记（AZU1, ITGAM, MPO, PRTN3）。 classical monocyte（2 篇文献，解剖部位匹配）的标记为 S100A9, S100A8, VCAN, LYZ。同一细胞检出至少两种，本群为 42/42，匹配对照为 65/140。7/7 位供者在本群更高。其中 37/42 个同时检出至少两种谱系标记（CD14, FCN1, S100A9, VCAN）。 macrophage（3 篇文献，标记在多篇论文中出现）的标记为 CSF1R, CD68。同一细胞检出至少两种，本群为 23/42，匹配对照为 20/140。7/7 位供者在本群更高。 这些候选使用同一份 RNA，仍需结合竞争标记鉴别。"
  },
  "cosg_vs_sibling": {
    "comparator_cluster": "6",
    "comparator_cl": "CL:0000766",
    "comparator_cells": 51,
    "comparator_relation": "within_superlineage_sibling",
    "mu": 1.0,
    "top_markers": [
      {
        "gene": "RNASE2",
        "cosg_score": 0.9536,
        "raw_cosine": 0.9536,
        "target_pct": 97.83,
        "sibling_pct": 0.0,
        "delta_pct_pp": 97.83,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "CSTA",
        "cosg_score": 0.8525,
        "raw_cosine": 0.8841,
        "target_pct": 100.0,
        "sibling_pct": 17.65,
        "delta_pct_pp": 82.35,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "LY86",
        "cosg_score": 0.818,
        "raw_cosine": 0.818,
        "target_pct": 73.91,
        "sibling_pct": 0.0,
        "delta_pct_pp": 73.91,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "RAB32",
        "cosg_score": 0.8179,
        "raw_cosine": 0.8282,
        "target_pct": 86.96,
        "sibling_pct": 9.8,
        "delta_pct_pp": 77.15,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "VAMP8",
        "cosg_score": 0.8104,
        "raw_cosine": 0.8601,
        "target_pct": 93.48,
        "sibling_pct": 29.41,
        "delta_pct_pp": 64.07,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "HLA-DRB1",
        "cosg_score": 0.7873,
        "raw_cosine": 0.8107,
        "target_pct": 86.96,
        "sibling_pct": 13.73,
        "delta_pct_pp": 73.23,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "MPO",
        "cosg_score": 0.7718,
        "raw_cosine": 0.7891,
        "target_pct": 82.61,
        "sibling_pct": 15.69,
        "delta_pct_pp": 66.92,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "AIF1",
        "cosg_score": 0.7704,
        "raw_cosine": 0.8527,
        "target_pct": 100.0,
        "sibling_pct": 35.29,
        "delta_pct_pp": 64.71,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "SNRPF",
        "cosg_score": 0.7691,
        "raw_cosine": 0.8273,
        "target_pct": 91.3,
        "sibling_pct": 29.41,
        "delta_pct_pp": 61.89,
        "paired_donors": 2,
        "concordant_donors": 2
      },
      {
        "gene": "CST3",
        "cosg_score": 0.7668,
        "raw_cosine": 0.8457,
        "target_pct": 100.0,
        "sibling_pct": 35.29,
        "delta_pct_pp": 64.71,
        "paired_donors": 2,
        "concordant_donors": 2
      }
    ]
  },
  "qc": {
    "mad_outliers": {
      "low_rna": 0,
      "high_mt": 4
    },
    "decontx": {
      "observed_cells": 0,
      "median_contamination": null,
      "p90_contamination": null
    },
    "doublet": {
      "method": "scDblFinder",
      "scored_cells": 0,
      "called_cells": 0,
      "by_status": {
        "unavailable": 46
      },
      "auto_flagged_cells": 0,
      "median_score": null,
      "p90_score": null
    }
  },
  "unresolved_diagnosis": {
    "is_unresolved": false,
    "has_unresolved_cells": true,
    "unresolved_union": 8,
    "cluster_review_status": "confirmed",
    "primary_root_causes": [
      "confirmed",
      "proliferation_state_masked"
    ],
    "unresolved_member_cells": 8,
    "open_questions": [],
    "subpopulation_open_questions": [
      {
        "kind": "open_member_branch",
        "event": 14,
        "option": "Pair 4",
        "target_cl": "CL:0000559",
        "reason": "Promonocyte is favored by VCAN with retained MPO/AZU1, but classical monocytes can also co-express these genes and the within-parent neutrophil-granule comparison is too small and mixed to establish the precursor identity.",
        "count": 7
      },
      {
        "kind": "subpopulation_contrast",
        "question": "classical monocyte → promonocyte?",
        "reason": "Promonocyte is favored by VCAN with retained MPO/AZU1, but classical monocytes can also co-express these genes and the within-parent neutrophil-granule comparison is too small and mixed to establish the precursor identity.",
        "affected_cells": 7,
        "all_clusters_affected": 12,
        "prompt": "classical monocyte → promonocyte?"
      },
      {
        "kind": "proliferation_state_masked",
        "question": "Active mitotic cell-cycle program masking fine lineage subtype commitment?",
        "reason": "14 actively proliferating singlets express S/G2/M mitotic core transcripts while lacking unambiguous single-branch fine subtype markers across classical monocyte, plasmacytoid dendritic cell, human, bone marrow macrophage.",
        "competing_cl": [
          "CL:0000860",
          "CL:0001058",
          "CL:0002476",
          "CL:0002394"
        ],
        "parent_cl": "CL:0000784",
        "affected_cells": 3,
        "all_clusters_affected": 14,
        "prompt": "活跃有丝分裂细胞周期程序掩蔽了细分亚型转录标志物，回归细胞周期效应后能否进一步确定精确亚群身份？"
      }
    ]
  }
}
```
:::

## 2. CLI Quick Reference

| Command | Description |
| :--- | :--- |
| `scverity annotate <input.h5ad> --output <dir>` | Run unattended three-stage annotation and export `annotated.h5ad` + `decision-tree.html` (add `-i` for `scVerity TUI`). |
| `scverity tui [<input.h5ad>] --output <dir>` | Launch the `scVerity TUI` split-pane dialog (pass `--output <dir>` alone to resume after SSH disconnect). |
| `scverity tui clusters \| cluster <id> \| hypotheses \| trajectory` | Print verbatim cluster tables, full single-cluster JSON, open hypotheses, or chronological invocation trajectories. |
| `scverity tui ask --output <dir> "<question>"` | Ask natural-language questions grounded strictly on a completed run's `inspection.json` and open hypotheses. |
| `scverity init-config -i` / `doctor --strict` / `assets pull` | Save API configuration, verify Python/R environments and assets, or download benchmark cohorts (e.g., `--cohort baron`). |
| `scverity pseudobulk` / `score` | Aggregate `donor × cell-type` raw integer pseudobulk matrices, or score predictions against an external `--reference`. |
