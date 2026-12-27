# 9-Dataset Multi-Baseline Benchmark & CLI Cheat-Sheet

## 1. Benchmark Across 9 Public Human Single-Cell Datasets vs. 7 Baselines (897,081 Cells)

We benchmarked unattended `scVerity` (whose Stage 1 reference prior is produced by **`scManifold`**, `scVerity`'s pretrained pan-organ human whole-transcriptome reference classifier) across **9 public human single-cell datasets** spanning pan-cancer and NSCLC tumor-infiltrating T-cell atlases, spleen, small intestine, prostate, lung, developing thymus, pancreatic islets, and articular meniscus (**`897,081`** total cells, of which **`890,072`** carry unambiguous single-lineage reference labels while `7,009` meniscus cells carry composite/cycling author labels; hosted on [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets)) against **7 representative single-cell annotation methods**, defined as follows:

1. **Open-Source Skill Agent (Same LLM)**: A general-purpose autonomous coding agent powered by the exact same underlying LLM (`DeepSeek-V4.1-Flash`) equipped with open-source single-cell bioinformatics skills (`Scanpy` preprocessing, clustering, marker annotation, and `Cell Ontology` term resolution); **across all 9 datasets, `scVerity` finishes in `3.30 h` vs. `10.03 h` for the Open-Source Skill Agent (`3.04×` faster)**.
2. **`SingleR` (Standard Reference)**: Non-parametric Spearman correlation reference-mapping tool evaluated with its standard built-in `celldex` human reference transcriptomes.
3. **`SingleR` (Pan-Organ Atlas)**: To control for reference-data coverage, `SingleR` evaluated on reference profiles constructed from the exact same pan-organ human single-cell training corpus (39 studies, 8.72M cells) used to train `scManifold`.
4. **`CellTypist` (Pan-Organ Atlas)**: L2-regularized logistic-regression classifier with Leiden majority voting trained on the exact same pan-organ human single-cell training corpus used by `scManifold`.
5. **`SCimilarity` (`v1.1`)**: Pretrained pan-human single-cell foundation embedding model (`>22M` human cells) performing kNN cell-type retrieval onto `Cell Ontology` terms.
6. **`CASSIA` (`v1.4.0`)**: Multi-agent LLM annotation framework that assigns cell identities from cluster top differentially expressed marker lists via iterative reasoning and quality scoring.
7. **`mLLMCelltype` (`v2.0.8`)**: Multi-LLM discussion and consensus cell-type annotation tool operating on cluster-level top differentially expressed marker genes.

### Evaluation Metrics

Every method is scored uniformly on the `Cell Ontology` (`CL`) hierarchy (table cells formatted as **`Directional ACC (%) / Macro-F1 (%)`**):
- **Directional Accuracy (`Directional ACC`)**: Evaluated along the `Cell Ontology` `is_a` hierarchy—exact matches and valid finer `is_a` subtype descendants count as **correct**, whereas overly general ancestor terms, cross-branch predictions, or missing calls count as **incorrect**.
- **`Macro-F1`**: The unweighted arithmetic mean of per-class F1 scores across all ground-truth `Cell Ontology` classes present in each dataset (under the same `is_a` directional hit criterion), giving rare cell types equal weight alongside abundant populations.

```{figure} ../_static/figures/tutorial_nine_cohorts_baselines.png
:name: fig-en-ch07-nine-baselines
:width: 100%
:align: center

Joint `Directional ACC` and `Macro-F1` benchmark across 9 public human single-cell datasets (897,081 cells): (left) per-dataset `Macro-F1 (%)` (solid bars) and `Directional ACC (%)` (◆ / ○ markers) plotted together across all 9 datasets; (right) 9-dataset equal-weighted mean `Directional ACC (%)` and `Macro-F1 (%)`.
```

| Dataset | Tissue | Cells (Evaluable) | `scVerity` Stage 1 (Prior) | `scVerity` Stage 2 (Initial) | **`scVerity` Stage 3 (Final)** | Open-Source Skill Agent (Same LLM) | `SingleR` (Standard Reference) | `SingleR` (Pan-Organ Atlas) | `CellTypist` (Pan-Organ Atlas) | `SCimilarity` v1.1 | `CASSIA` v1.4.0 | `mLLMCelltype` v2.0.8 |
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
| **9-Dataset Equal-Weighted Mean** | **Unweighted Mean Across 9 Datasets** | **897,081 (890,072)** | 57.63 / 55.41 | 66.44 / 58.56 | **75.40 / 70.13** | 63.32 / 53.04 | 48.88 / 38.47 | 39.02 / 40.07 | 41.96 / 37.86 | 39.55 / 38.13 | 48.11 / 32.28 | 38.75 / 26.97 |
| **9-Dataset Cell-Weighted Mean** | **Cell-Count-Weighted Mean** | **897,081 (890,072)** | 62.18 / 51.82 | 65.53 / 54.61 | **70.37 / 64.90** | 54.46 / 44.03 | 42.05 / 34.43 | 32.94 / 32.71 | 33.47 / 28.62 | 31.35 / 30.78 | 35.73 / 23.22 | 31.15 / 21.34 |

- **Consistent Lead Across All 9 Datasets**: `scVerity` Stage 3 achieves **`75.40%` 9-dataset equal-weighted `Directional ACC` / `70.13%` equal-weighted `Macro-F1`** (cell-weighted mean `70.37% / 64.90%`), **ranking #1 on `8 / 9` datasets**, outperforming the same-LLM Open-Source Skill Agent by **`+12.08` percentage points (`pp`) `Directional ACC` and `+17.09 pp` `Macro-F1`** (while running **`3.04×` faster**), and surpassing the other 6 baselines by **`+26.52` to `+36.65 pp` `Directional ACC`** and **`+30.06` to `+43.16 pp` `Macro-F1`**.

```{figure} ../_static/figures/tutorial_three_cases_comparison.png
:name: fig-en-ch07-three-cases
:width: 96%
:align: center

Joint three-stage `Directional ACC (%)` and `Macro-F1 (%)` progression across the three representative case tutorials (`Baron Islets`, `Articular Meniscus`, and `Adult Heart`).
```

---

## 2. CLI & `.obs` Quick Reference

| Command | Description |
| :--- | :--- |
| `scverity annotate <input.h5ad> --output <dir>` | Run end-to-end three-stage annotation and export `annotated.h5ad` + `decision-tree.html` (pass `-i` for the interactive `scVerity TUI`). |
| `scverity tui [<input.h5ad>] --output <dir>` | Open the split-pane Terminal User Interface (`scVerity TUI`: live progress board + Agent dialog); supports `clusters / cluster <id> / hypotheses / ask`. |
| `scverity init-config -i` / `doctor --strict` / `assets pull` | Save API config, check runtime health, and download benchmark datasets (e.g., `--cohort baron`). |
| `scverity pseudobulk` / `score` | Aggregate `donor × cell-type` raw integer pseudobulk counts, or score against an external `reference.tsv` (`Directional ACC` & `Macro-F1`). |

Key `adata.obs` columns written to `annotated.h5ad`:
- **Cell identity & status**: `final_reviewed_cl` (canonical `CL` ID), `final_reviewed_label` (canonical name), `annotation_status` (`confirmed` = verified single `Cell Ontology` lineage; `unresolved` = genuine transitional continuum, mitotic-masked state, or tied competing identity), plus `provider_top1_cl` (top-1 initial `Cell Ontology` prior predicted by the pretrained `scManifold` reference classifier) and `stage2_tentative_cl` (Stage 2 initial call);
- **Multi-resolution clusters & QC**: `scverity_leiden_coarser`, `scverity_leiden_selected`, and `scverity_leiden_finer`, alongside `qc_outlier_3mad` (within-batch `3-MAD`, i.e., 3 × Median Absolute Deviation outlier flag), `qc_decontx_contamination` (`DecontX` ambient RNA fraction), and `qc_doublet_score` (`scDblFinder` doublet score).
