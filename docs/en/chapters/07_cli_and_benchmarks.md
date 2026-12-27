# CLI Quick Reference & 9-Dataset Benchmark

## 1. Common Commands

| Command | Description |
| :--- | :--- |
| `scverity annotate <input.h5ad> --output <dir>` | Run end-to-end three-stage cell-type annotation and export `annotated.h5ad` + `decision-tree.html` (pass `-i` for interactive TUI). |
| `scverity tui [<input.h5ad>] --output <dir>` | Launch the split-pane live progress board + Agent dialog; supports `clusters / cluster <id> / hypotheses / trajectory` queries. |
| `scverity init-config -i` / `doctor --strict` / `assets` | Save persistent API settings, check Python/R dependencies, and download or link Hugging Face models and datasets. |
| `scverity qc` / `decontx` / `doublet` / `contrast` | Run standalone `3-MAD`, `--mode stress` (`UCell`), `DecontX` ambient RNA, `scDblFinder`, or pairwise raw-count contrasts. |
| `scverity check` / `score` / `pseudobulk` | Verify post-run cell conservation, evaluate against external `Cell Ontology` truth tables, or build `donor × cell-type` pseudobulk matrices. |

## 2. Added `.obs` Columns in `annotated.h5ad`

| Group | Columns | Meaning |
| :--- | :--- | :--- |
| **Multi-scale clusters** | `scverity_leiden_{coarser,selected,finer}` | Coarse, stability-selected baseline, and fine Leiden cluster IDs from Stage 1. |
| **Three-stage calls** | `provider_top1_cl`, `stage2_tentative_cl`, `final_reviewed_cl`, `final_reviewed_label`, `annotation_status` | Reference prior `CL`, Stage 2 initial `CL`, Stage 3 final `CL` and label, plus `confirmed` / `unresolved` status. |
| **QC metrics** | `qc_outlier_3mad`, `qc_decontx_contamination`, `qc_doublet_{score,percentile,call,status,scope}`, `qc_technical_class` | Within-batch `3-MAD` flag, `DecontX` ambient RNA fraction, `scDblFinder` scores, and summary technical QC class. |

---

## 3. Benchmark Across 9 Public Human Single-Cell Datasets vs. 7 Baseline Tools (897,081 Cells)

We evaluated unattended `scVerity` across **9 public human single-cell cohorts** spanning tumor-infiltrating T-cell atlases, lymphoid organs, mucosal epithelia, developing thymus, and dissociation-stressed articular meniscus (**`897,081`** working cells; **`890,072`** cells with single-lineage `Cell Ontology` truth; hosted on [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets)) against **7 representative baseline methods**:

- **Same-LLM Bioinformatics Agent**: `DSH` (`DeepSeek-V4.1-Flash` + open-source single-cell annotation skill; `scVerity` completes the 8-cohort suite in `3.21 h` vs. `9.19 h` for `DSH`—a **`2.87×` speedup**);
- **Reference Mapping, Supervised & Foundation Models**: `SingleR (official)`, `SingleR (shared)`, `CellTypist (shared)`, `SCimilarity (v1.1)`;
- **Multi-Agent & Multi-LLM Consensus Tools**: `CASSIA (v1.4.0)`, `mLLMCelltype (v2.0.8)`.

All methods are scored along the `cl.obo` `is_a` hierarchy (exact matches and valid `is_a` refinements count as correct; overly general ancestors and cross-branch calls count as errors; cells formatted as **`Directional ACC (%) / Appearing-Class Macro-F1 (%)`**):

```{figure} ../_static/figures/tutorial_nine_cohorts_baselines.png
:name: fig-en-ch07-nine-baselines
:width: 100%
:align: center

Multi-baseline `Cell Ontology` comparison across 9 public human single-cell cohorts (897,081 cells): (left) per-dataset `Macro-F1 (%)`; (right) 9-dataset equal-weighted mean directional `ACC (%)` and `Macro-F1 (%)`.
```

| Dataset | Tissue | Working (Evaluable) | `scVerity` Stage 1 | `scVerity` Stage 2 | **`scVerity` Stage 3** | `DSH` (V4.1-Flash) | `SingleR` (official) | `SingleR` (shared) | `CellTypist` | `SCimilarity` v1.1 | `CASSIA` v1.4.0 | `mLLMCelltype` v2.0.8 |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `gse156728` | Pan-cancer T cells | 368,852 | 62.97 / 44.48 | 64.08 / 47.62 | **65.02 / 58.16** | 42.48 / 32.77 | 32.29 / 29.61 | 21.89 / 21.22 | 19.22 / 13.88 | 10.84 / 15.89 | 19.47 / 11.16 | 16.89 / 12.45 |
| `gse179994` | NSCLC T cells | 118,362 | 69.36 / 40.41 | 72.68 / 45.83 | **75.94 / 62.67** | 67.00 / 43.16 | 52.43 / 30.51 | 43.94 / 23.85 | 44.75 / 21.59 | 33.53 / 17.02 | 49.63 / 22.00 | 43.30 / 24.10 |
| `spleen` | Adult spleen | 105,038 | 64.27 / 65.57 | 63.50 / 66.35 | **70.74 / 71.38** | 62.28 / 56.80 | 38.31 / 37.45 | 36.72 / 51.35 | 26.00 / 36.40 | 65.04 / 65.91 | 30.31 / 28.14 | 17.67 / 19.01 |
| `small_intestine` | Small intestine | 89,849 | 69.06 / 72.51 | 70.31 / 74.93 | **70.56 / 75.96** | 59.61 / 64.52 | 54.78 / 53.68 | 45.26 / 49.73 | 60.81 / 61.90 | 56.28 / 50.69 | 61.83 / 46.80 | 61.27 / 38.49 |
| `prostate_apostolov_2024` | Prostate | 68,233 | 63.54 / 64.59 | 65.55 / 65.07 | **74.20 / 77.98** | 62.83 / 62.93 | 45.84 / 33.44 | 35.18 / 42.73 | 47.01 / 53.69 | 37.09 / 45.56 | 34.16 / 35.54 | 37.19 / 35.04 |
| `lung` | Adult lung | 65,847 | 79.39 / 63.06 | 79.46 / 62.54 | **82.44 / 69.11** | 68.00 / 37.37 | 75.98 / 48.67 | 69.55 / 52.44 | 71.49 / 37.87 | 69.88 / 48.84 | 70.08 / 33.86 | 66.09 / 32.01 |
| `gse249684_thymus` | Thymus development | 37,369 | 7.24 / 17.91 | 7.35 / 18.18 | **57.40 / 48.73** | 29.57 / 34.33 | 7.74 / 13.02 | 4.11 / 13.03 | 3.85 / 12.79 | 5.22 / 4.91 | 7.11 / 16.73 | 7.11 / 16.73 |
| `baron` | Pancreatic islets | 8,569 | 90.42 / 68.74 | 91.50 / 73.00 | 95.05 / 92.55 | **96.67 / 96.57** | 90.77 / 72.85 | 85.46 / 62.88 | 91.35 / 56.12 | 75.43 / 56.95 | 86.98 / 60.92 | 47.42 / 43.57 |
| `meniscus` | Articular meniscus | 34,962 (27,953) | 12.45 / 61.41 | 83.56 / 73.50 | **87.21 / 74.64** | 81.40 / 48.91 | 41.75 / 27.04 | 9.10 / 43.36 | 13.19 / 46.50 | 2.63 / 37.35 | 73.39 / 35.36 | 51.87 / 21.33 |
| **All-9 Equal Mean** | **All-9 Equal-Weighted Mean** | **897,081 (890,072)** | 57.63 / 55.41 | 66.44 / 58.56 | **75.40 / 70.13** | 63.32 / 53.04 | 48.88 / 38.47 | 39.02 / 40.07 | 41.96 / 37.86 | 39.55 / 38.13 | 48.11 / 32.28 | 38.75 / 26.97 |
| **All-9 Cell-Weighted Mean** | **All-9 Cell-Weighted Mean** | **897,081 (890,072)** | 62.18 / 51.82 | 65.53 / 54.61 | **70.37 / 64.90** | 54.46 / 44.03 | 42.05 / 34.43 | 32.94 / 32.71 | 33.47 / 28.62 | 31.35 / 30.78 | 35.73 / 23.22 | 31.15 / 21.34 |
| **Main8 Equal Mean** | **8-Cohort Equal-Weighted Mean** | **862,119** | 63.28 / 54.66 | 64.31 / 56.69 | **73.92 / 69.57** | 61.06 / 53.56 | 49.77 / 39.90 | 42.76 / 39.65 | 45.56 / 36.78 | 44.17 / 38.22 | 44.94 / 31.89 | 37.11 / 27.67 |
| **Main8 Cell-Weighted Mean** | **8-Cohort Cell-Weighted Mean** | **862,119** | 63.80 / 51.51 | 64.95 / 54.00 | **69.82 / 64.58** | 53.58 / 43.87 | 42.06 / 34.67 | 33.71 / 32.37 | 34.13 / 28.04 | 32.28 / 30.56 | 34.51 / 22.83 | 30.48 / 21.34 |

- **Overall Performance**: Across all 9 datasets, `scVerity` Stage 3 achieves **`75.40%` equal-weighted ACC / `70.13%` equal-weighted Macro-F1** (cell-weighted `70.37% / 64.90%`), outperforming `DSH` (`63.32% / 53.04%`) by **`+12.08 pp` ACC and `+17.09 pp` Macro-F1** and surpassing the other 6 baselines by **`+26.52` to `+36.65 pp` ACC** and **`+30.06` to `+43.16 pp` Macro-F1**, ranking first on `8 / 9` cohorts.
- **Three Case-Tutorial Progression Summary** (including the multi-platform high-MT adult heart cohort):

```{figure} ../_static/figures/tutorial_three_cases_comparison.png
:name: fig-en-ch07-three-cases
:width: 100%
:align: center

Three-stage ACC and Macro-F1 progression across the three case tutorials (`Baron`, `Meniscus`, and `Heart`).
```
