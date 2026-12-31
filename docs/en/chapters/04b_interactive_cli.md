# Batch CLI & Interactive TUI

`scVerity` exposes both an unattended command-line runner and an interactive terminal interface backed by the same three-stage annotation workflow and output schema:

| Interface | Command | Typical Use Case |
| :--- | :--- | :--- |
| **Batch CLI** | `scverity annotate data.h5ad --output runs/out` | Unattended server or cluster jobs; runs end-to-end without prompts and writes `annotated.h5ad` and `decision-tree.html`. |
| **Interactive `scVerity TUI`** | `scverity tui data.h5ad --output runs/out`<br>(or `scverity annotate ... -i`) | Split-pane Terminal User Interface pairing a live stage progress board with a multi-turn streaming Agent dialog box for confirming study metadata, inspecting cluster evidence cards, and reviewing transitional cell populations. |

## 1. Interactive `scVerity TUI` Walkthrough

Start an interactive session on the bundled bone-marrow dataset:

```bash
scverity tui .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/bonemarrow-interactive
```

```{figure} ../_static/figures/tutorial_tui_screencast_en.webp
:name: fig-en-tui-screencast
:alt: Live terminal screencast of scVerity TUI showing Stage 0 intake inspection, conversational Q&A and metadata overrides, Stage 3 zero-truncation cluster tables, single-cluster evidence cards, and multi-turn cross-cluster differential marker Q&A
:width: 98%
:align: center

Live `scVerity TUI` terminal recording: Stage 0 count-layer and Ensembl-to-HGNC inspection, conversational `.obs` column Q&A and natural-language metadata override, Stage 3 cohort summary and `Ctrl+B` full-width cluster table, `cluster 0` quantitative evidence card, and multi-turn cross-cluster comparison across myeloid subpopulations (*RNASE2*/*MPO* vs. *VCAN*/*FPR1*).
```

### Step 1: Review and Override Study Metadata (Checkpoint 1)

At startup, `scVerity` inspects the `.h5ad` count layers, gene identifier namespace, UMI/gene quantiles, and `adata.obs` candidate columns, pausing at **Checkpoint 1** to display the detected study metadata and parenchymal co-expression rationale (the TUI chrome displays bilingual labels while accepting `set key=value` commands or English/Chinese natural-language questions and overrides):

```text
 scVerity TUI  |  bonemarrow-interactive  |  焦点:对话区 · 滚轮/↑↓/PgUp翻页 · Tab切焦点 · Ctrl+B看板 · /help · /finish
 * Intake Agent                                                                             │scVerity TUI · 等待确认元数据 (Waiting for
   ====================================================================================     │you)
   [scVerity · Checkpoint 1] 实验元数据与计数矩阵确认                                       │---------------------------------------------
   ====================================================================================     │Agents
     数据集标识 (dataset_id) : quickstart_cohort_b_ensembl                                  │  Agent 1 · Intake: Waiting for you
     矩阵规模 & 选定计数层   : 420 cells × 6,000 features  [counts=X]                       │  Agent 2 · Analyst: Idle
     表达矩阵质控摘要        : 候选层: X (raw_integer_counts) | 中位 UMI=6,230 | 中位检出   │  Agent 3 · Decision: Idle
     基因=1,554 | MT基因=13                                                                 │  Agent 4 · Reviewer: Idle
     悬液类型 (suspension)   : scRNA-seq                                                    │---------------------------------------------
     物种 (species)          : human                                                        │Task queue (done 1 · active 0 · queued 0)
     组织/器官 (tissue)      : bone marrow  (hematopoietic bone marrow)                     │  [ok] #1b1aea stage0:inspect_h5ad [附件]
     测序平台 (platform)     : unspecified single-cell RNA-seq  [single-cell RNA counts]    │---------------------------------------------
     生理/疾病状态(condition): unspecified                                                  │Stage findings (1)
     发育阶段 & 制备         : unspecified | precalled single-cell RNA sequencing           │  - [a8abe1] intake [附件]: Stage 0 proposal
     suspension                                                                             │    ready: tissue=bone marrow,
     基因符号轴 (gene_column): var_names (__index__)  [检测到 6,000 个 Ensembl ID → 自动对  │    platform=unspecified single-cell RNA-seq,
     齐 5,993 个 HGNC 基因符号]                                                             │    counts=X, columns={'donor': 'subject_no'}
     实验设计列映射 (columns):                                                              │
       • donor(供者)=subject_no  |  sample(样本)=None  |  author_batch(批次)=None           │
       • capture(物理捕获通道)=None  |  panel(跨平台技术层)=None                            │
     可选 obs 设计列详情 (共 2 列):                                                         │
       - subject_no (9 类取值 · 示例: SUBJ_08, SUBJ_09, SUBJ_07)                            │
       - channel_no (4 类取值 · 示例: CH_3, CH_1, CH_2)                                     │
   ====================================================================================     │
┌─ Agent 对话框 (支持多轮自然对话或指令，Enter 发送 · 空框时 ↑↓ 翻页) ───────────────────────────────────────────────────────────────────┐
```

You can ask conversational questions about `.obs` columns or matrix layers directly in the input box without mutating metadata, or update fields via natural language or `set platform="10x 3' v3" donor=subject_no`. Pressing `Enter` (or typing `confirm`) then launches Stages 1–3 asynchronously in the background while keeping the dialog live for status queries:

:::{dropdown} View terminal frame after updating metadata
```text
   ====================================================================================
   [scVerity · Checkpoint 1] 实验元数据与计数矩阵确认
   ====================================================================================
     数据集标识 (dataset_id) : quickstart_cohort_b_ensembl
     矩阵规模 & 选定计数层   : 420 cells × 6,000 features  [counts=X]
     表达矩阵质控摘要        : 候选层: X (raw_integer_counts) | 中位 UMI=6,230 | 中位检出基因=1,554 | MT基因=13
     悬液类型 (suspension)   : scRNA-seq
     物种 (species)          : human
     组织/器官 (tissue)      : bone marrow  (hematopoietic bone marrow)
     测序平台 (platform)     : 10x  [3v3]
     基因符号轴 (gene_column): var_names (__index__)  [检测到 6,000 个 Ensembl ID → 自动对齐 5,993 个 HGNC 基因符号]
     实验设计列映射 (columns):
       • donor(供者)=subject_no  |  sample(样本)=None  |  author_batch(批次)=None
       • capture(物理捕获通道)=None  |  panel(跨平台技术层)=None
     已应用人工修订          : {"platform_id": "10x_3v3", "columns": {"donor": "subject_no"}}
   ====================================================================================
   确认无误可直接按 Enter（或说“确认开始”）启动分析。
```
:::

### Step 2: Inspect Final Cluster Annotations and Candidate Hypotheses (Checkpoint 2)

After Stage 3 finishes and writes `annotated.h5ad`, the viewport anchors to the top of the cohort cell-accounting summary and complete cluster table (scrollable via mouse wheel, `↑ / ↓` when the input box is empty, or `PgUp / PgDn`; press `Ctrl+B` to toggle the full-width aligned table), followed by candidate hypotheses flagged for interactive review:

```text
========================================================================================================
全部细胞簇演进总表 (共 12 簇)
--------------------------------------------------------------------------------------------------------
Cluster    Cells  Donors  Status      Final Identity (CL ID)                      Top COSG Markers
--------------------------------------------------------------------------------------------------------
6             51       9  confirmed   myeloid leukocyte (CL:0000766)              SLC2A3, NCF1, LITAF, SLC44A2, ZFP36L1
0             46       8  confirmed   classical monocyte (CL:0000860)             RNASE2, CSTA, LY86, RAB32, VAMP8
10            41       7  confirmed   precursor B cell (CL:0000817)               RPA3, RANBP1, PGAM1, IDH2, DNAJC9
2             41       6  confirmed   classical monocyte (CL:0000860)             CD52, CD68, PLP2, CTSH, CD14
8             41       8  confirmed   erythrocyte (CL:0000232)                    GABARAP, ADIPOR1, ATP6V0C, TRIM58, GLUL
11            37       7  confirmed   B cell (CL:0000236)                         NFKBID, NUFIP2, CD81, KLF2, INTS6
4             37       7  confirmed   erythroblast (CL:0000765)                   RAN, HSF1, EEF1D, ANP32E, NUCKS1
5             37       7  confirmed   precursor B cell (CL:0000817)               GABARAP, UQCRHL, ATP6V0C, ITGA4, MEF2C
1             33       8  confirmed   hematopoietic precursor cell (CL:0008001)   ATP5MC2, ZFAS1, VAMP8, EEF1B2, ARHGDIB
9             29       6  confirmed   erythroid lineage cell (CL:0000764)         RAN, ATP5IF1, SUMO2, SRI, ERH
3             17       5  confirmed   tissue-resident macrophage (CL:0000864)     RGS10, CSF1R, PCBD1, CD68, MICOS10
7             10       4  confirmed   megakaryocyte (CL:0000556)                  PDLIM1, SERPINB1, TGFB1, SRGN, CMTM6
========================================================================================================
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

These three items illustrate recurring sources of biological ambiguity in single-cell datasets:
- **Transitional differentiation continuum** (`HYP-001`, `transitional_continuum`): QC-passing singlets within `lymphocyte of B lineage` (`CL:0000945`) co-expressing mature B-cell transcripts (*MS4A1*, *CD19*, *BANK1*, *CD79B*) and plasmablast antibody-secretion transcripts (*MZB1*, *JCHAIN*, *SDC1*, *XBP1*) at balanced levels;
- **Cell-cycle state masking** (`HYP-002`, `proliferation_state_masked`): Actively cycling S/G2/M cells (*MKI67*, *TOP2A*, *CDK1*, *UBE2C*, *BIRC5*) lacking definitive fine myeloid subtype receptors;
- **Sibling precursor boundary** (`HYP-003`, `member_identity_dispute`): Boundary cells in cluster 0 spanning `classical monocyte` (`CL:0000860`) and `promonocyte` (`CL:0000559`).

### Step 3: Single-Cluster Evidence Cards, Multi-Turn Q&A, and Hypothesis Resolution

Inside `scVerity TUI`, type `cluster 0` to open the structured single-cluster quantitative card (lineage trajectory, within-superlineage sibling COSG contrast, `scManifold` reference posterior, and 3-MAD / DecontX / `scDblFinder` QC), ask multi-turn follow-up questions in natural language (the Agent retains persistent conversation context and computes direct head-to-head cluster contrasts on demand), or invoke the same queries from scripts:

```bash
# Display the structured quantitative evidence card for cluster 0
scverity tui cluster 0 --output ./runs/bonemarrow-interactive

# Multi-turn evidence-grounded Q&A backed by persistent session memory
scverity tui ask --output ./runs/bonemarrow-interactive "What are the top markers and QC metrics of cluster 0?"
scverity tui ask --output ./runs/bonemarrow-interactive "Why was it not merged with cluster 2, and which genes separate them?"

# Resolve a transitional continuum to its shared parent lineage and export an updated h5ad inside TUI:
# resolve HYP-001 parent Continuous differentiation trajectory without discrete boundary; retain shared parent lineage
# apply
```

## 2. CLI Subcommand Reference

| Command | Description |
| :--- | :--- |
| `scverity annotate <input.h5ad> --output <dir>` | Run the three-stage annotation workflow in batch mode and export `annotated.h5ad` and `decision-tree.html` (add `-i` to launch `scVerity TUI`). |
| `scverity tui [<input.h5ad>] --output <dir>` | Launch the split-pane `scVerity TUI` interface; pass `--output <dir>` alone to resume an existing session and its chat history after an SSH disconnect. |
| `scverity tui clusters \| cluster <id> \| hypotheses` | Print the cluster annotation table, a structured single-cluster evidence card, or candidate hypotheses directly in a standard terminal. |
| `scverity tui ask --output <dir> "<question>"` | Query measured differential expression, cross-cluster contrasts, and QC evidence with persistent multi-turn context. |
| `scverity init-config -i` / `doctor --strict` / `assets pull` | Configure LLM API credentials, check Python/R runtime and reference assets, or download public datasets (e.g., `--cohort baron`). |
| `scverity pseudobulk` / `score` | Aggregate `donor × cell-type` raw integer pseudobulk matrices, or pass `--cohort <id>` to evaluate predictions against `--reference` via the audited mapping table (`configs/benchmark/label_mapping.csv`). |
