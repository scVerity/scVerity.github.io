# 7. CLI Reference & Multi-Cohort Benchmarks

```{figure} ../_static/figures/tutorial_main8_benchmark.png
:name: fig-en-ch07-benchmark
:width: 100%
:align: center

**Figure 7.1 · Zero-Preset Benchmarks Across 8 Human Cohorts (862,119 Cells)**: (A) Per-cohort frozen `Cell Ontology` Macro-F1 progression from `P0 Provider V3` → `Stage 2` → `Stage 3`; (B) Equal-weighted summary across all 8 cohorts (`scVerity` Stage 3 reaches `73.2% ACC / 66.2% Macro-F1` vs `61.1% / 53.6%` for a 9.19-hour script-writing Agent baseline using the same LLM).
```

## 7.1 Core CLI Subcommands

| Subcommand | Description |
| :--- | :--- |
| `scverity annotate` | **Default end-to-end pipeline**: blind `.h5ad` standardization → guarded integration → `Provider V3` → Stages 1–3 → dual-path audit & `annotated.h5ad` export (optional post-freeze `--reference` scoring). |
| `scverity parse-h5ad` / `normalize-h5ad` | Step-by-step metadata detection and human override into standardized `study.json`. |
| `scverity h5ad` | Run Stages 1–3 using an explicit confirmed `--study study.json`. |
| `scverity qc` / `decontx` / `doublet` / `contrast` | Standalone MAD outlier screen, `--mode stress` (`UCell` stress), `DecontX`, `scDblFinder`, or pairwise raw-count contrasts. |
| `scverity inspect` / `check` / `trace` / `score` | Offline cluster evidence query, cell-conservation verification, `decision-tree.html` rebuild, and `Cell Ontology` `is_a` scoring. |
| `scverity export-h5ad` / `pseudobulk` | Export 16 annotation/QC columns to `.h5ad`, or aggregate raw integer UMI pseudobulk profiles by donor and reviewed lineage. |
| `scverity doctor` / `assets` / `init-config` | Environment checks, Hugging Face asset management (`status/link/pull`), and LLM config initialization. |

## 7.2 Exported `annotated.h5ad` `.obs` Columns (16 Columns)

| Group | Columns | Definition |
| :--- | :--- | :--- |
| **Multi-Scale Partitions (3)** | `scverity_leiden_coarser` / `selected` / `finer` | Coarse, stability-selected anchor, and fine Leiden cluster IDs from Stage 1. |
| **Identity Trajectory (5)** | `provider_top1_cl`, `stage2_tentative_cl`, `final_reviewed_cl`, `final_reviewed_label`, `annotation_status` | Manifold top-1 `CL`, Stage 2 tentative `CL`, Stage 3 reviewed `CL` & label, and status (`confirmed` / `unresolved`). |
| **Technical QC (8)** | `qc_outlier_3mad`, `qc_decontx_contamination`, `qc_doublet_score` / `percentile` / `call` / `status` / `scope`, `qc_technical_class` | Within-batch `3-MAD` flag, `DecontX` ambient fraction, `scDblFinder` metrics (`score_only` without capture lane IDs), and composite QC class. |

## 7.3 Benchmark Summary Across 8 Human Cohorts

Predictions matching ground truth (`EXACT`) or refining along `Cell Ontology` `is_a` edges (`REFINEMENT`) count as correct; ancestor generalizations (`OVER_GENERAL`) and wrong branches (`WRONG`) count as errors. All 8 cohorts ran with the identical zero-preset command (`dual_path_discrepancies = 0` on 8/8):

| Cohort | Inferred Organ | Cells | Clusters (`S1→S3`) | `Provider` ACC / Macro-F1 | `Stage 2` ACC / Macro-F1 | `Stage 3` ACC / Macro-F1 |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: |
| `baron` (Pancreatic Islets) | `pancreas` | 8,569 | `14 → 14` | 90.94% / 70.31% | 92.24% / 74.51% | **95.15% / 93.37%** |
| `gse249684_thymus` (Thymus) | `thymus` | 37,369 | `13 → 15` | 7.47% / 18.14% | 7.45% / 17.99% | **63.83% / 49.30%** |
| `lung` (Lung Atlas) | `lung` | 65,847 | `16 → 17` | 79.07% / 61.49% | 75.70% / 59.53% | **81.56% / 67.61%** |
| `prostate_apostolov_2024` (Prostate) | `prostate gland` | 68,233 | `9 → 11` | 63.86% / 64.99% | 64.19% / 63.98% | **71.02% / 74.23%** |
| `small_intestine` (Small Intestine) | `small intestine` | 89,849 | `25 → 24` | 68.81% / 71.93% | 70.39% / 74.74% | **70.98% / 75.88%** |
| `spleen` (Spleen) | `spleen` | 105,038 | `31 → 32` | 64.61% / 65.15% | 64.73% / 65.10% | **71.24% / 71.12%** |
| `gse179994` (NSCLC T Cells) | `human primary tissue` | 118,362 | `11 → 13` | 68.91% / 40.15% | 69.22% / 38.27% | **69.54% / 43.47%** |
| `gse156728` (Pan-Cancer T Cells) | `multi-organ` | 368,852 | `34 → 43` | 62.75% / 44.73% | 61.56% / 46.36% | **62.32% / 54.97%** |
| **Main8 Equal-Weighted Mean** | — | **862,119** | — | **63.30% / 54.61%** | **63.19% / 55.06%** | **73.20% / 66.24%** |
