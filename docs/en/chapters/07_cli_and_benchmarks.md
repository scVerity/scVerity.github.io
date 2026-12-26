# CLI Reference & Multi-Dataset Evaluation

## Subcommand Summary

| Subcommand | Description |
| :--- | :--- |
| `scverity annotate` | **Automated batch workflow**: validates `.h5ad` counts and metadata, evaluates batch integration, computes `scManifold` reference priors, runs three-stage iterative annotation, and exports `annotated.h5ad` and `decision-tree.html` (pass `-i` / `--interactive` for interactive mode). |
| `scverity delm` | **Interactive analysis and post-run queries**: confirms or edits sample metadata before running, queries per-cluster markers and QC metrics afterward, and resolves transitional populations; also provides one-line subcommands `clusters / cluster / hypotheses / ask / resolve`. |
| `scverity parse-h5ad` / `normalize-h5ad` | Inspect `.h5ad` count layers, gene IDs, and `.obs` columns, and write a standardized `study.json` with explicit tissue or donor/batch overrides. |
| `scverity h5ad` | Run the three-stage workflow using an explicit `--study study.json`. |
| `scverity hypotheses` | Export Stage 3 transitional or contested subtype hypotheses (`export`) or apply expert decisions to write an updated annotation directory (`resolve`). |
| `scverity qc` / `decontx` / `doublet` / `contrast` | Standalone within-batch `3-MAD` outlier screen, `--mode stress` (`UCell` dissociation stress), `DecontX` ambient RNA, `scDblFinder` doublet scoring, or pairwise raw-count contrasts. |
| `scverity inspect` / `check` / `trace` / `score` | Offline cluster evidence query, cell-count verification, `decision-tree.html` generation, and `Cell Ontology` `is_a` scoring against an independent reference table. |
| `scverity export-h5ad` / `pseudobulk` | Write annotation and QC columns into an `.h5ad` copy without altering raw counts, or aggregate `donor × cell-type` raw integer pseudobulk matrices. |
| `scverity doctor` / `assets` / `init-config` | Check Python/R dependencies, download or link Hugging Face weights and datasets (`status / link / pull`), and save model API configuration (`-i` for interactive setup). |

## Exported `.obs` Columns in `annotated.h5ad`

`scVerity` leaves the original count matrix and user metadata unchanged and appends 16 columns to `adata.obs`:

| Category | `.obs` Column Names | Description |
| :--- | :--- | :--- |
| **Multi-resolution clusters** | `scverity_leiden_coarser` / `selected` / `finer` | Coarse, stability-selected baseline, and fine Leiden cluster assignments from Stage 1. |
| **Cell-type annotations** | `provider_top1_cl`, `stage2_tentative_cl`, `final_reviewed_cl`, `final_reviewed_label`, `annotation_status` | Top-1 `Cell Ontology` ID from `scManifold`, Stage 2 initial `CL` ID, Stage 3 refined `CL` ID and cell-type name, and confirmation status (`confirmed` / `unresolved`). |
| **Quality-control metrics** | `qc_outlier_3mad`, `qc_decontx_contamination`, `qc_doublet_score` / `percentile` / `call` / `status` / `scope`, `qc_technical_class` | Within-batch `3-MAD` outlier flag, `DecontX` ambient RNA estimate, `scDblFinder` doublet metrics, and summary technical QC category. |

## Evaluation Across 9 Public Human Single-Cell Datasets (897,081 Cells)

We evaluated `scVerity` across **9 public human single-cell datasets** spanning diverse organs, sequencing platforms, high enzymatic dissociation stress, and large T-cell cohorts (897,081 cells total; 890,072 evaluable cells with single-lineage `Cell Ontology` ground truth; all hosted on Hugging Face at [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets)). Every dataset was run with default settings and no dataset-specific rules, then scored offline along the `Cell Ontology` `is_a` hierarchy (exact matches and valid `is_a` subtype refinements count as correct; overly general ancestors and wrong branches count as errors):

```{figure} ../_static/figures/tutorial_main8_benchmark.png
:name: fig-en-ch07-benchmark
:width: 100%
:align: center

`Cell Ontology` evaluation across 9 public human single-cell datasets (897,081 cells): (left) per-dataset appearing-class Macro-F1 across the `scManifold` reference prior, Stage 2 initial annotation, and Stage 3 refinement; (right) equal-weighted mean directional accuracy (ACC) and Macro-F1 across all 9 datasets.
```

| Dataset | Tissue | Total Cells (Evaluable) | Clusters (`S1→S3`) | Runtime | `scManifold` Prior ACC / Macro-F1 | Stage 2 ACC / Macro-F1 | Stage 3 ACC / Macro-F1 |
| :--- | :--- | ---: | :---: | ---: | :---: | :---: | :---: |
| `baron` | Pancreatic islets | 8,569 | `14 → 14` | 3.8 min | 90.42% / 68.74% | 91.50% / 73.00% | **95.05% / 92.55%** |
| `meniscus` | Articular meniscus (high dissociation stress) | 34,962 (27,953) | `9 → 9` | 5.3 min | 12.45% / 61.41% | 83.56% / 73.50% | **87.21% / 74.64%** |
| `gse249684_thymus` | Thymus | 37,369 | `13 → 14` | 9.3 min | 7.24% / 17.91% | 7.35% / 18.18% | **57.40% / 48.73%** |
| `lung` | Lung | 65,847 | `16 → 19` | 20.4 min | 79.39% / 63.06% | 79.46% / 62.54% | **82.44% / 69.11%** |
| `prostate_apostolov_2024` | Prostate | 68,233 | `9 → 13` | 20.6 min | 63.54% / 64.59% | 65.55% / 65.07% | **74.20% / 77.98%** |
| `small_intestine` | Small intestine | 89,849 | `29 → 30` | 14.1 min | 69.06% / 72.51% | 70.31% / 74.93% | **70.56% / 75.96%** |
| `spleen` | Spleen | 105,038 | `32 → 34` | 24.4 min | 64.27% / 65.57% | 63.50% / 66.35% | **70.74% / 71.38%** |
| `gse179994` | NSCLC T cells | 118,362 | `15 → 15` | 15.0 min | 69.36% / 40.41% | 72.68% / 45.83% | **75.94% / 62.67%** |
| `gse156728` | Pan-cancer T cells | 368,852 | `25 → 34` | 84.8 min | 62.97% / 44.48% | 64.08% / 47.62% | **65.02% / 58.16%** |
| **8-dataset mean** | — | **862,119** | — | — | **63.28% / 54.66%** | **64.31% / 56.69%** | **73.92% / 69.57%** |
| **9-dataset equal-weighted mean** | — | **897,081 (890,072)** | — | — | **57.63% / 55.41%** | **66.44% / 58.56%** | **75.40% / 70.13%** |

> Note: On `meniscus` (Fu *et al.*, *eLife* 2022), all 34,962 cells are retained and annotated; 7,009 cells carrying composite or state-only author labels (`PCL.1/2` pericyte-like mural mixtures, `Mac.Mo` macrophage/monocyte mixtures, and lineage-unspecified `Cycling` leukocytes) cannot map uniquely to a single target-granularity `CL` term and are surfaced as transitional or proliferation-state hypotheses rather than forced into arbitrary truth denominators.

## Generalization Across 6 Independent External Human Datasets (145,881 Cells)

To evaluate generalization on unseen tissues and clinical cohorts without any parameter tuning, we tested `scVerity` on **6 independent human single-cell datasets** (145,881 cells across `10x 3' v3`, `10x 5'`, and `Smart-seq2`) having **no source or donor overlap** with the 39 `scManifold` training studies (1,421 donors), the curated marker database, or the 9 benchmark datasets above, with no pre-specified `study.json` metadata:

| External Dataset | Tissue & Assay Design | Cells | Clusters (`S1→S3`) | Runtime | `scManifold` Prior ACC / Macro-F1 | Stage 3 ACC / Macro-F1 | Change vs. Prior (`ΔACC / ΔF1`) |
| :--- | :--- | ---: | :---: | ---: | :---: | :---: | :---: |
| `ext_holdout_01` | Adult skin (`10x 3' v3` + `Smart-seq2`, 25 classes) | 17,786 | `16 → 18` | 9.3 min | 70.59% / 57.83% | **74.40% / 54.13%** | `+3.81 / -3.70 pp` |
| `ext_holdout_02` | Adult liver (`10x 3' v3` + `Smart-seq2`, 24 classes) | 22,214 | `15 → 16` | 7.9 min | 69.33% / 62.24% | **73.93% / 65.46%** | `+4.60 / +3.22 pp` |
| `ext_holdout_03` | Adult heart (`10x 3' v3` + `Smart-seq2`, 32.6% chamber-specific cardiomyocyte subtypes absent from reference) | 25,832 | `14 → 15` | 8.5 min | 23.06% / 65.10% | **19.53% / 57.79%** | `-3.53 / -7.31 pp` |
| `ext_holdout_04` | Adult colon (`10x 3' v3` + `Smart-seq2`, 37.1% colonic epithelial subtypes absent from reference) | 30,084 | `19 → 19` | 8.0 min | 42.55% / 35.66% | **47.11% / 41.36%** | `+4.56 / +5.71 pp` |
| `ext_holdout_05` | CVID twins activated PBMC (`10x 5'`, 15 classes) | 16,901 | `22 → 25` | 7.7 min | 43.39% / 58.05% | **46.38% / 60.79%** | `+2.98 / +2.74 pp` |
| `ext_holdout_06` | Adult stomach (`10x 3' v3` + `Smart-seq2`, 20 classes) | 33,064 | `18 → 18` | 8.5 min | 88.65% / 76.54% | **89.31% / 76.86%** | `+0.66 / +0.32 pp` |

All 6 independent datasets finished in **under 10 minutes** (mean `8.3 min`) with zero cells dropped. Directional accuracy improved over the reference prior on 5 of 6 cohorts (net `+2,882` improved cell annotations across 145,881 cells, including recovering `13.1%` colonic epithelial subtypes absent from the pretrained classifier vocabulary on `ext_holdout_04`), while `ext_holdout_03` illustrates the boundary where atrial vs. ventricular chamber-specific cardiomyocyte terms are absent from the reference vocabulary when anatomical sampling region is unspecified, surfacing structured hypotheses for domain-expert review.
