# Interactive Analysis Guide

The previous chapter demonstrated the automated batch command `scverity annotate`. When exploring a new dataset, however, `.h5ad` files often carry custom `.obs` column names, Ensembl gene IDs, or non-standard count layers—and once annotation completes, researchers often want to inspect per-cluster marker evidence directly in the terminal, ask questions about quality-control metrics, or decide how to label **continuous transitional states** and **actively proliferating precursors**.

`scVerity` provides an interactive terminal mode via **`scverity delm`** (session progress is saved automatically in the output directory, so interrupted SSH sessions can be resumed at any time).

## 1. Automated Batch Mode vs. Interactive Mode

| Mode | Command | Best For | What Happens |
| :--- | :--- | :--- | :--- |
| **Automated Batch Mode** | `scverity annotate <input.h5ad> --output <dir>` | Background server jobs, multi-cohort pipelines | Runs input validation, batch-effect checks, three-stage annotation, and `annotated.h5ad` export unattended. |
| **Interactive Mode** | `scverity delm <input.h5ad> --output <dir>`<br>(or `scverity annotate <input.h5ad> --output <dir> -i`) | New datasets, custom `.h5ad` column confirmation, reviewing transitional populations | **Before running**: displays detected tissue, platform, and donor/batch columns for confirmation or editing. **After running**: prints the cluster summary table and supports per-cluster queries, Q&A, and transitional-state resolution. |

---

## 2. Step 1: Reviewing and Editing `.h5ad` Sample Metadata

Here we start an interactive session on the bundled human bone-marrow dataset `quickstart_cohort_B_ensembl.h5ad` (420 cells × 6,000 Ensembl gene IDs with custom `.obs` columns `subject_no` and `channel_no`):

```bash
# If you installed with --target /path/to/scverity-runtime, replace .scverity-runtime with that path
scverity delm .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --cluster-workers 8 \
  --output ./runs/bonemarrow-interactive
```

`scVerity` locates the raw integer count matrix, converts Ensembl IDs to HGNC gene symbols, infers tissue origin (`bone marrow`) from parenchymal transcripts, and displays the metadata summary for confirmation:

```text
============================================================================
[scVerity · Checkpoint 1] 实验元数据与计数矩阵确认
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

At the prompt, you can inspect `.obs` columns (`/obs`), edit fields explicitly (`set platform_id=10x_3v3 donor=subject_no`), or type **natural-language instructions** (any pre-existing cell-type label columns in `.h5ad` are automatically excluded from inference so prior labels cannot bias re-annotation):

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

Entering `confirm` (or pressing Enter) runs `scManifold` reference projection, Stage 1 neighborhood graph construction and donor-paired differential expression, Stage 2 initial annotation, and Stage 3 targeted QC and subtype refinement.

---

## 3. Step 2: Querying Cluster Markers, QC Metrics, and Transitional Populations

When Stage 3 finishes, the terminal displays the cluster annotation table together with open biological hypotheses for transitional continua, proliferation-masked precursors, or closely contested subtypes:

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

Three biological cases typical of hematopoietic differentiation are surfaced explicitly rather than forced into arbitrary hard calls:
- **`HYP-001` (Transitional continuum)**: 14 singlets co-express mature B-cell markers (`MS4A1`, `CD19`, `CD79B`) and antibody-secreting plasmablast markers (`MZB1`, `JCHAIN`, `XBP1`) at balanced levels;
- **`HYP-002` (Proliferation-masked precursors)**: 14 actively dividing myeloid cells (`MKI67`, `TOP2A`, `CDK1`) whose S/G2/M mitotic program dominates fine branch markers;
- **`HYP-003` (Closely contested subtype boundary)**: 9 monocytes in cluster 1 where classical (`CL:0002057`) vs. non-classical (`CL:0002396`) marker differences are modest.

From this prompt you can:

1. **Inspect detailed evidence for any cluster**: run `cluster 0` to view full `COSG` specificity scores, donor consistency, and QC statistics for cluster 0.
2. **Ask bioinformatics questions in plain language**: type any question directly (e.g., `Summarize the COSG markers and QC metrics across all 8 clusters` or `How do monocyte clusters 1 and 2 differ in marker expression?`); answers are grounded strictly on the dataset's measured statistics.
3. **Adjudicate transitional or contested populations and export an updated `.h5ad`**:
   - Select a specific competing subtype: `resolve HYP-003 H2 CD14 and VCAN are enriched across donors`
   - Assign a continuous transition to its shared parent lineage: `resolve HYP-001 parent Continuous B-to-plasmablast differentiation; assign to lymphocyte of B lineage (CL:0000945)`
   - Schedule a follow-up paired contrast: `resolve HYP-003 measure Run depth-matched within-cluster contrast`
   - Type `apply` to write `annotated-iter1.h5ad` (preserving the initial `annotated.h5ad` alongside it), or `finish` to exit. You can reopen any saved run later with `scverity delm --output ./runs/bonemarrow-interactive`.

---

## 4. Querying Completed Runs Directly from a Server Terminal or Script

You can also inspect clusters, ask questions, or resolve hypotheses on any completed run directory (including runs created by `scverity annotate`) via direct one-line commands:

```bash
# Print the cluster summary table or detailed evidence for a specific cluster
scverity delm clusters --output ./runs/bonemarrow-interactive
scverity delm cluster 0 --output ./runs/bonemarrow-interactive

# List open transitional/subtype hypotheses or ask a grounded question
scverity delm hypotheses --output ./runs/bonemarrow-interactive
scverity delm ask "Compare exclusionary markers between the monocyte and precursor clusters" --output ./runs/bonemarrow-interactive

# Apply a resolution and write annotated-iter1.h5ad
scverity delm resolve --output ./runs/bonemarrow-interactive \
  --verdict "HYP-001=parent:Assign continuous B-to-plasmablast transition to CL:0000945"
```
