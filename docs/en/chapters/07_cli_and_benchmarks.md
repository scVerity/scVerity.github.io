# CLI Reference & Multi-Dataset Evaluation

## Subcommand Summary

| Subcommand | Description |
| :--- | :--- |
| `scverity annotate` | Standard end-to-end workflow: metadata standardization, neighborhood graph construction, three-stage annotation, and export of `annotated.h5ad` and `decision-tree.html`. |
| `scverity parse-h5ad` / `normalize-h5ad` | Inspect non-standard `.h5ad` count layers, gene IDs, and `.obs` columns, and apply human edits to write a standardized `study.json`. |
| `scverity h5ad` | Run the three-stage workflow using an explicit `--study study.json`. |
| `scverity qc` / `decontx` / `doublet` / `contrast` | Standalone MAD outlier screen, `--mode stress` (`UCell` dissociation stress), `DecontX` ambient RNA, `scDblFinder`, or pairwise raw-count contrasts. |
| `scverity inspect` / `check` / `trace` / `score` | Offline cluster evidence query, cell-count verification, `decision-tree.html` generation, and `Cell Ontology` scoring against a reference table. |
| `scverity export-h5ad` / `pseudobulk` | Write annotation and QC columns into an `.h5ad` copy, or aggregate `donor × cell-type` raw integer pseudobulk counts. |
| `scverity doctor` / `assets` / `init-config` | Check software dependencies, manage reference files (`status/link/pull`), and initialize model endpoint configs. |

## Exported `.obs` Columns in `annotated.h5ad`

`scVerity` leaves the original count matrix unchanged and appends 16 columns to `adata.obs`:

| Category | `.obs` Column Names | Description |
| :--- | :--- | :--- |
| **Multi-resolution clusters** | `scverity_leiden_coarser` / `selected` / `finer` | Coarse, stability-selected baseline, and fine Leiden cluster assignments from Stage 1. |
| **Cell-type annotations** | `provider_top1_cl`, `stage2_tentative_cl`, `final_reviewed_cl`, `final_reviewed_label`, `annotation_status` | Top-1 `Cell Ontology` ID from the manifold reference prior, Stage 2 initial `CL` ID, Stage 3 refined `CL` ID and cell-type name, and confirmation status (`confirmed` / `unresolved`). |
| **Quality-control metrics** | `qc_outlier_3mad`, `qc_decontx_contamination`, `qc_doublet_score` / `percentile` / `call` / `status` / `scope`, `qc_technical_class` | Within-batch `3-MAD` outlier flag, `DecontX` ambient RNA estimate, `scDblFinder` doublet metrics, and summary QC category. |

## Evaluation Across 8 Human Single-Cell Datasets

To evaluate performance across diverse tissues and dataset scales, we ran the default `scverity annotate` command on 8 public human single-cell datasets (862,119 cells total) and scored predictions offline along the `Cell Ontology` `is_a` hierarchy (exact matches and valid `is_a` subtype refinements count as correct; overly general ancestors and wrong branches count as errors):

```{figure} ../_static/figures/tutorial_main8_benchmark.png
:name: fig-en-ch07-benchmark
:width: 100%
:align: center

`Cell Ontology` evaluation across 8 human single-cell datasets (862,119 cells): (left) Macro-F1 across the manifold reference prior, Stage 2 initial annotation, and Stage 3 refinement; (right) equal-weighted mean directional accuracy and Macro-F1 across all 8 datasets.
```

| Dataset | Tissue | Cells | Clusters (`S1→S3`) | Manifold Prior ACC / Macro-F1 | Stage 2 ACC / Macro-F1 | Stage 3 ACC / Macro-F1 |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: |
| `baron` | Pancreatic islets | 8,569 | `14 → 14` | 90.94% / 70.31% | 92.24% / 74.51% | **95.15% / 93.37%** |
| `gse249684_thymus` | Thymus | 37,369 | `13 → 15` | 7.47% / 18.14% | 7.45% / 17.99% | **63.83% / 49.30%** |
| `lung` | Lung | 65,847 | `16 → 17` | 79.07% / 61.49% | 75.70% / 59.53% | **81.56% / 67.61%** |
| `prostate_apostolov_2024` | Prostate | 68,233 | `9 → 11` | 63.86% / 64.99% | 64.19% / 63.98% | **71.02% / 74.23%** |
| `small_intestine` | Small intestine | 89,849 | `25 → 24` | 68.81% / 71.93% | 70.39% / 74.74% | **70.98% / 75.88%** |
| `spleen` | Spleen | 105,038 | `31 → 32` | 64.61% / 65.15% | 64.73% / 65.10% | **71.24% / 71.12%** |
| `gse179994` | NSCLC T cells | 118,362 | `11 → 13` | 68.91% / 40.15% | 69.22% / 38.27% | **69.54% / 43.47%** |
| `gse156728` | Pan-cancer T cells | 368,852 | `34 → 43` | 62.75% / 44.73% | 61.56% / 46.36% | **62.32% / 54.97%** |
| **Mean across 8 datasets** | — | **862,119** | — | **63.30% / 54.61%** | **63.19% / 55.06%** | **73.20% / 66.24%** |
