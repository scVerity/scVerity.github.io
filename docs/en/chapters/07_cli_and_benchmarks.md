# Public Dataset Benchmarks

## 1. Datasets and Baseline Methods (897,081 Cells)

We benchmarked unattended `scVerity` (configured with **DeepSeek-V4.1-Flash**) across 9 public human single-cell transcriptomic datasets spanning pan-cancer and NSCLC tumor-infiltrating T-cell atlases, adult spleen, small intestine, prostate, lung, developing thymus, pancreatic islets, and articular meniscus (897,081 total cells, of which 890,072 carry single-lineage reference annotations while 7,009 meniscus cells carry composite or cell-cycle author labels; hosted at [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets)) against 7 representative annotation methods:

1. **DSH (DeepSeek Harness + DeepSeek-V4.1-Flash + Open-Source Single-Cell Skills)**: Official [`deepseek-ai/deepseek-harness`](https://github.com/deepseek-ai/deepseek-harness) (`@deepseek-ai/dsh` `v0.3.0-rc.4`) coding-agent harness driven by the same **DeepSeek-V4.1-Flash** model and mounted with six unmodified open-source single-cell bioinformatics skills (`bio-single-cell-preprocessing`, `bio-single-cell-clustering`, `bio-single-cell-markers-annotation`, and `bio-single-cell-cell-annotation` from [`GPTomics/bioSkills`](https://github.com/GPTomics/bioSkills), together with `scanpy` and `ontology-term-resolution` from [`K-Dense-AI/scientific-agent-skills`](https://github.com/K-Dense-AI/scientific-agent-skills)), writing and executing analysis scripts autonomously in an offline zero-leakage workspace. Completing all 9 datasets took 10.03 h for DSH compared with 3.30 h for `scVerity` (a 3.04× speedup).
2. **SingleR (Standard Reference)**: Non-parametric Spearman rank-correlation reference mapping using the standard `celldex` human reference panels.
3. **SingleR (Pan-Organ Reference)**: To control for reference coverage differences, SingleR run on reference profiles constructed from the same human pan-organ single-cell corpus used to pretrain `scManifold`.
4. **CellTypist (Pan-Organ Reference)**: L2-regularized logistic-regression classifier with Leiden majority-voting smoothing trained on the same human pan-organ reference corpus.
5. **SCimilarity (v1.1)**: Pretrained pan-human single-cell foundation model performing embedding kNN retrieval onto Cell Ontology terms.
6. **CASSIA (v1.4.0)**: Multi-agent LLM cell-type annotation framework operating on cluster-level top differentially expressed marker genes with quality scoring.
7. **mLLMCelltype (v2.0.8)**: Multi-round LLM discussion and consensus annotation tool operating on cluster-level differentially expressed marker genes.

## 2. Evaluation Metrics and 9-Dataset Results

All methods are evaluated on the same frozen Cell Ontology (CL) directed acyclic graph (table entries report `Directional ACC (%) / Macro-F1 (%)`):
- **Directional Accuracy (Directional ACC)**: A prediction counts as correct if it equals the reference Cell Ontology term or is a valid finer `is_a` descendant subtype; overly broad ancestor terms, cross-branch predictions, or missing labels count as incorrect.
- **Macro-F1**: Unweighted arithmetic mean of per-class F1 scores across all ground-truth Cell Ontology classes present in a dataset under the same `is_a` directional rule, weighting rare populations equally with abundant cell types.

```{figure} ../_static/figures/tutorial_nine_cohorts_baselines.png
:name: fig-en-ch07-nine-baselines
:alt: Joint Directional ACC and Macro-F1 benchmark across 9 human datasets and 8 methods
:width: 100%
:align: center

Joint Directional ACC and Macro-F1 comparison across 9 public human single-cell datasets (897,081 cells): (left) per-dataset Macro-F1 (solid bars) and Directional ACC (◆ / ○ markers) for each method; (right) 9-dataset unweighted mean Directional ACC and Macro-F1.
```

| Dataset | Tissue | Cells (Evaluable) | **scVerity** | DSH (DeepSeek-V4.1-Flash + bioSkills) | SingleR (Standard Ref) | SingleR (Pan-Organ) | CellTypist (Pan-Organ) | SCimilarity v1.1 | CASSIA v1.4.0 | mLLMCelltype v2.0.8 |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `gse156728` | Pan-cancer T cells | 368,852 | **65.02 / 58.16** | 42.48 / 32.77 | 32.29 / 29.61 | 21.89 / 21.22 | 19.22 / 13.88 | 10.84 / 15.89 | 19.47 / 11.16 | 16.89 / 12.45 |
| `gse179994` | NSCLC T cells | 118,362 | **75.94 / 62.67** | 67.00 / 43.16 | 52.43 / 30.51 | 43.94 / 23.85 | 44.75 / 21.59 | 33.53 / 17.02 | 49.63 / 22.00 | 43.30 / 24.10 |
| `spleen` | Adult spleen | 105,038 | **70.74 / 71.38** | 62.28 / 56.80 | 38.31 / 37.45 | 36.72 / 51.35 | 26.00 / 36.40 | 65.04 / 65.91 | 30.31 / 28.14 | 17.67 / 19.01 |
| `small_intestine` | Adult small intestine | 89,849 | **70.56 / 75.96** | 59.61 / 64.52 | 54.78 / 53.68 | 45.26 / 49.73 | 60.81 / 61.90 | 56.28 / 50.69 | 61.83 / 46.80 | 61.27 / 38.49 |
| `prostate_apostolov_2024` | Adult prostate | 68,233 | **74.20 / 77.98** | 62.83 / 62.93 | 45.84 / 33.44 | 35.18 / 42.73 | 47.01 / 53.69 | 37.09 / 45.56 | 34.16 / 35.54 | 37.19 / 35.04 |
| `lung` | Adult lung | 65,847 | **82.44 / 69.11** | 68.00 / 37.37 | 75.98 / 48.67 | 69.55 / 52.44 | 71.49 / 37.87 | 69.88 / 48.84 | 70.08 / 33.86 | 66.09 / 32.01 |
| `gse249684_thymus` | Developing thymus | 37,369 | **57.40 / 48.73** | 29.57 / 34.33 | 7.74 / 13.02 | 4.11 / 13.03 | 3.85 / 12.79 | 5.22 / 4.91 | 7.11 / 16.73 | 7.11 / 16.73 |
| `baron` | Pancreatic islets | 8,569 | 95.05 / 92.55 | **96.67 / 96.57** | 90.77 / 72.85 | 85.46 / 62.88 | 91.35 / 56.12 | 75.43 / 56.95 | 86.98 / 60.92 | 47.42 / 43.57 |
| `meniscus` | Articular meniscus | 34,962 (27,953) | **87.21 / 74.64** | 81.40 / 48.91 | 41.75 / 27.04 | 9.10 / 43.36 | 13.19 / 46.50 | 2.63 / 37.35 | 73.39 / 35.36 | 51.87 / 21.33 |
| **9-Dataset Unweighted Mean** | **Arithmetic mean across cohorts** | **897,081** (890,072) | **75.40 / 70.13** | 63.32 / 53.04 | 48.88 / 38.47 | 39.02 / 40.07 | 41.96 / 37.86 | 39.55 / 38.13 | 48.11 / 32.28 | 38.75 / 26.97 |
| **9-Dataset Cell-Weighted Mean** | **Weighted by evaluable cells** | **897,081** (890,072) | **70.37 / 64.90** | 54.46 / 44.03 | 42.05 / 34.43 | 32.94 / 32.71 | 33.47 / 28.62 | 31.35 / 30.78 | 35.73 / 23.22 | 31.15 / 21.34 |

Across the 9 datasets, `scVerity` attains an unweighted mean Directional ACC of 75.40% and Macro-F1 of 70.13% (70.37% and 64.90% when weighted by evaluable cell count), improving both cross-cohort accuracy and runtime efficiency over the same-model DSH baseline equipped with `GPTomics/bioSkills` and `K-Dense-AI/scientific-agent-skills` (unweighted 63.32% / 53.04%; cell-weighted 54.46% / 44.03%). Gains over single-pass static reference transfer (SingleR, CellTypist, SCimilarity) and cluster top-gene LLM prompting (CASSIA, mLLMCelltype) are largest on cohorts requiring fine sibling-subtype discrimination or confounder control—such as tumor-infiltrating T-cell atlases (`gse156728`, `gse179994`), developing thymus (`gse249684_thymus`), and dissociation-stressed articular meniscus containing out-of-reference chondrocytes (`meniscus`).

*Note: Values in the table above come from the unified frozen benchmark batch; single-cohort walkthrough runs in the preceding chapters (e.g., `baron` 95.2% / 92.7% vs. 95.05% / 92.55%, `meniscus` 86.7% / 74.4% vs. 87.21% / 74.64%) reflect `<0.6` percentage points of normal LLM sampling variance across independent live runs. See [Batch CLI & Interactive TUI](04b_interactive_cli.md) for CLI flags and [Workflow & Data Schema](02_components.md) for exported `adata.obs` definitions.*
