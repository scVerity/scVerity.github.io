# Interactive CLI: Metadata Review, Cluster Q&A & Hypothesis Resolution

The previous tutorial ran the one-command batch workflow (`scverity annotate`). In exploratory single-cell studies, however, incoming `.h5ad` files often use custom `.obs` column names, Ensembl gene IDs, or non-standard count layers—and after Stage 3 completes, researchers often want to query marker evidence for specific clusters or adjudicate **continuous transitional states** and **proliferation-masked precursors**.

`scVerity` provides an **interactive CLI (`scverity delm`)** backed by an embedded `DeLM SharedContext` SQLite workspace.

## 1. Choosing Between Non-Interactive and Interactive Modes

| Mode | Command | Best For | Behavior |
| :--- | :--- | :--- | :--- |
| **Non-Interactive Batch CLI** | `scverity annotate <input.h5ad> --output <dir>`<br>(or `scverity delm <input.h5ad> --auto --output <dir>`) | Automated cluster jobs, multi-cohort pipelines | Runs unattended from `.h5ad` standardization and batch-integration guard through Stage 3 audit and `annotated.h5ad` export. |
| **Interactive Two-Checkpoint CLI** | `scverity delm <input.h5ad> --output <dir>`<br>(or `scverity annotate <input.h5ad> --output <dir> -i`) | Exploratory analysis, custom `.h5ad` schema verification, expert review | Pauses at **Stage 0 (metadata confirmation)** and **Stage 3 (cluster Q&A and hypothesis adjudication)**; prompts interactively if API credentials are unset. |

---

## 2. Checkpoint 1 (Stage 0): Inspecting and Editing Non-Standard `.h5ad` Metadata

Here we launch an interactive session on the bundled non-standard human bone-marrow dataset `quickstart_cohort_B_ensembl.h5ad` (420 cells × 6,000 Ensembl gene IDs with custom `.obs` columns `subject_no` and `channel_no`):

```bash
scverity delm .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --cluster-workers 8 \
  --output ./runs/bonemarrow-delm
```

`scVerity` inspects the count matrix, maps Ensembl IDs to canonical HGNC gene symbols, infers tissue identity from multi-gene parenchymal co-expression, and pauses at **Checkpoint 1**:

```text
============================================================================
[DeLM · Checkpoint 1] Stage 0 .h5ad 元信息标准化与盲态准入确认
============================================================================
  数据集标识 (dataset_id) : quickstart_cohort_b_ensembl
  矩阵规模 & 计数层       : 420 cells × 6,000 features  [counts=X]
  悬液类型 (suspension)   : scRNA-seq
  物种 (species)          : human
  组织/器官 (tissue)      : bone marrow  (hematopoietic bone marrow)
  测序平台 (platform)     : unspecified single-cell RNA-seq  [single-cell RNA counts]
  生理/疾病状态(condition): unspecified
  发育阶段 & 制备         : unspecified | precalled single-cell RNA sequencing suspension
  基因符号轴 (gene_column): var_names (__index__)
  实验设计列映射 (columns): donor=subject_no, sample=None, capture=None, author_batch=channel_no, panel=None
  可选 obs 设计列         : subject_no, channel_no
============================================================================
```

At the `[DeLM · Stage 0] >` prompt, you can inspect `.obs` columns (`/obs`), apply structured overrides (`set platform_id=10x_3v3 donor=subject_no`), or type **plain natural-language instructions** (any attempt to map a ground-truth/annotation column into experimental design metadata is automatically blocked to prevent label leakage):

```text
[DeLM · Stage 0] > /obs
  - subject_no               levels=    9
  - channel_no               levels=    4

[DeLM · Stage 0] > This is human bone marrow 10x 3' v3 scRNA-seq data
  ...
  组织/器官 (tissue)      : bone marrow  (hematopoietic bone marrow)
  测序平台 (platform)     : 10x  [3v3]
  实验设计列映射 (columns): donor=subject_no, sample=None, capture=None, author_batch=channel_no, panel=None

[DeLM · Stage 0] > confirm
```

Entering `confirm` (or pressing Enter) executes blind barcode projection, `scManifold` reference inference, and Stages 1–3 while recording every stage task and measured fact in `<output>/delm/context.sqlite`.

---

## 3. Checkpoint 2 (Stage 3): Cluster Evidence Q&A and Hypothesis Adjudication

Once Stage 3 converges, the session pauses at **Checkpoint 2**, displaying the final cluster table alongside falsifiable biological hypotheses for transitional continua, proliferation-masked precursors, or closely contested subtypes:

```text
========================================================================================
全部细胞簇演进总表 (共 8 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
4               76  confirmed   precursor B cell (CL:0000817)         YBX3, ZEB2, CD37, TAF1D, SNHG7
0               74  confirmed   hematopoietic precursor cell (CL:000  SRGN, TSPO, RNASE2, LYZ, S100A4
2               68  confirmed   monocyte (CL:0000576)                 CYBA, VIM, S100A11, SH3BGRL3, TYROBP
3               56  confirmed   erythroid lineage cell (CL:0000764)   DEK, RAN, SUMO2, EEF1D, HMGN2
6               51  confirmed   erythrocyte (CL:0000232)              TRIM58, PHOSPHO1, RNF10, DCAF12, ARL4A
1               46  confirmed   monocyte (CL:0000576)                 S100A4, S100A6, TYROBP, S100A11, S100A9
7               39  confirmed   precursor B cell (CL:0000817)         CCDC167, PHGDH, RANBP1, SAE1, ASF1B
5               10  confirmed   megakaryocyte (CL:0000556)            ARPC2, ATP5MC2, TAGLN2, LDHB, SRGN
========================================================================================

[DeLM · Stage 3 Open Hypotheses] 共 3 项可证伪未决/过渡态假设 (覆盖 37 个细胞)
  * HYP-001-b_cell_plasmablast_different [transitional_continuum] clusters=4,7 cells=14
    Question: Transitional continuum between B cell and antibody secreting cell within lymphocyte of B lineage?
      - H1: B cell (CL:0000236) [markers: MS4A1, CD19, BANK1, CD79B]
      - H2: antibody secreting cell (CL:0000946) [markers: MZB1, JCHAIN, SDC1, XBP1]
      - H3: lymphocyte of B lineage (CL:0000945) [shared_parent_continuum]
  * HYP-002-mitotic_cell_cycle_masked_fi [proliferation_state_masked] clusters=0,2 cells=14
  * HYP-003-member_pair_6 [member_identity_dispute] clusters=1 cells=9
```

At `[DeLM · Stage 3] >`, you can:

1. **Inspect cluster details and shared context**: run `cluster 0` for full per-cluster `COSG` markers, donor-paired `edgeR` statistics, and QC metrics, or `board` / `expand <id>` to inspect recorded artifacts.
2. **Ask grounded bioinformatics questions in natural language**: type any question directly (for example, `Summarize the COSG markers and QC metrics across all 8 clusters` or `Why are 14 cells in clusters 4 and 7 flagged as a B-to-plasmablast continuum?`); answers are grounded strictly on the dataset's measured statistics.
3. **Adjudicate hypotheses and publish an immutable Stage 3 iteration**:
   - Commit to a competing subtype: `resolve HYP-003 H2 CD14 and VCAN are consistently enriched across donors`
   - Coarsen a continuous transitional spectrum to its shared parent lineage: `resolve HYP-001 parent Continuous B-to-plasmablast transition without discrete boundary`
   - Trigger targeted re-measurement: `resolve HYP-003 measure Run depth-matched within-cluster contrast`
   - Run `apply` to publish `review-iter1/` and `annotated-iter1.h5ad`, or `finish` to finalize and exit (sessions can be resumed anytime via `scverity delm --output ./runs/bonemarrow-delm`).

---

## 4. Atomic Subcommands for Scripts and Multi-Agent Workflows

Every interactive step is also exposed as an atomic CLI subcommand for shell scripting or coding agents (`Codex` / `Claude Code`):

```bash
# 1. Initialize workspace and inspect Stage 0 metadata proposal
scverity delm init ./custom.h5ad --output ./runs/session1

# 2. Update Stage 0 metadata via key-value pairs or natural language, then confirm
scverity delm meta --output ./runs/session1 \
  --ask "Human bone marrow 10x 3v3 scRNA-seq" \
  --set donor=subject_no \
  --confirm

# 3. Execute Stages 1–3
scverity delm continue --output ./runs/session1

# 4. Query board state, cluster tables, open hypotheses, or grounded Q&A
scverity delm board --output ./runs/session1
scverity delm clusters --output ./runs/session1
scverity delm cluster 0 --output ./runs/session1
scverity delm hypotheses --output ./runs/session1
scverity delm ask "Compare exclusionary markers between the monocyte and precursor clusters" --output ./runs/session1

# 5. Apply an expert verdict into a new immutable Stage 3 iteration
scverity delm resolve --output ./runs/session1 \
  --verdict "HYP-001=parent:Coarsen continuous B-to-plasmablast transition to CL:0000945"
```
