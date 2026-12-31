# Multi-Baseline Benchmark Evaluation

## 1. Datasets and Baseline Methods (897,081 Cells)

We compared batch `scVerity` (configured with **DeepSeek-V4.1-Flash**) against 7 representative single-cell annotation methods across 9 public human transcriptomic datasets spanning pan-cancer and NSCLC tumor-infiltrating T-cell atlases, adult spleen, small intestine, prostate, lung, developing thymus, pancreatic islets, and articular meniscus (897,081 cells in total, of which 890,072 carry single-lineage reference annotations in the original publications; hosted at [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets)):

1. **DSH (DeepSeek Harness + DeepSeek-V4.1-Flash + Open-Source Single-Cell Skills)**: [`deepseek-ai/deepseek-harness`](https://github.com/deepseek-ai/deepseek-harness) (`@deepseek-ai/dsh` `v0.3.0-rc.4`) driven by the same **DeepSeek-V4.1-Flash** model and mounted with six open-source single-cell skills (preprocessing, clustering, marker detection, and cell annotation from [`GPTomics/bioSkills`](https://github.com/GPTomics/bioSkills), plus `scanpy` and `ontology-term-resolution` from [`K-Dense-AI/scientific-agent-skills`](https://github.com/K-Dense-AI/scientific-agent-skills)), autonomously writing and executing analysis scripts locally offline. Completing all 9 datasets took 10.03 h for DSH versus 3.30 h for `scVerity` (a 3.04× speedup).
2. **SingleR (Standard Reference)**: Non-parametric Spearman rank-correlation reference mapping using the standard `celldex` human reference panels.
3. **SingleR (Pan-Organ Reference)**: To control for reference coverage differences, SingleR run on reference profiles constructed from the same human pan-organ single-cell corpus used to pretrain `scManifold`.
4. **CellTypist (Pan-Organ Reference)**: L2-regularized logistic-regression classifier with Leiden majority-voting smoothing trained on the same human pan-organ reference corpus.
5. **SCimilarity (v1.1)**: Pretrained pan-human single-cell foundation model performing embedding kNN retrieval onto Cell Ontology terms.
6. **CASSIA (v1.4.0)**: Multi-agent LLM cell-type annotation and quality-scoring toolkit driven by cluster top differential marker genes.
7. **mLLMCelltype (v2.0.8)**: Multi-LLM iterative discussion and consensus annotation toolkit driven by cluster marker gene lists.

## 2. Evaluation Metrics and 9-Dataset Comparison

Predictions from all methods are evaluated uniformly against the published author reference cell classes (176 reference classes across the 9 datasets; table entries report `ACC (%) / Macro-F1 (%)`):
- **Accuracy (ACC)**: A prediction counts as correct when it matches the published reference cell identity or resolves a valid finer biological subtype of that class; overly broad parent categories, incorrect lineages, and unannotated cells count as incorrect.
- **Macro-F1**: Unweighted arithmetic mean of per-class F1 scores across all reference cell classes present in each dataset under the same matching rule, weighting rare and abundant cell populations equally.

```{figure} ../_static/figures/tutorial_nine_cohorts_baselines.png
:name: fig-en-ch07-nine-baselines
:alt: Joint ACC and Macro-F1 benchmark across 9 human datasets and 8 methods
:width: 100%
:align: center

Joint ACC and Macro-F1 comparison across 9 public human single-cell datasets (897,081 cells): (left) per-dataset Macro-F1 (solid bars) and ACC (◆ / ○ markers) for each method; (right) 9-dataset unweighted mean ACC and Macro-F1.
```

| Dataset | Tissue | Cells (Evaluable) | **scVerity** | DSH (DeepSeek-V4.1-Flash + bioSkills) | SingleR (Standard Ref) | SingleR (Pan-Organ) | CellTypist (Pan-Organ) | SCimilarity v1.1 | CASSIA v1.4.0 | mLLMCelltype v2.0.8 |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `gse156728` | Pan-cancer T cells | 368,852 | **52.61 / 32.43** | 38.26 / 19.94 | 30.83 / 21.04 | 25.30 / 19.64 | 21.42 / 12.08 | 15.28 / 10.80 | 27.79 / 14.56 | 18.31 / 10.10 |
| `gse179994` | NSCLC T cells | 118,362 | 59.84 / **30.86** | 61.68 / 25.29 | 46.72 / 17.71 | 49.54 / 16.29 | 47.00 / 14.51 | 24.28 / 10.23 | **64.30** / 28.34 | 46.80 / 21.74 |
| `spleen` | Adult spleen | 105,038 | **70.72 / 69.83** | 68.29 / 59.20 | 45.30 / 39.88 | 39.44 / 47.36 | 31.02 / 37.67 | 65.32 / 64.43 | 35.85 / 24.24 | 25.78 / 21.40 |
| `small_intestine` | Adult small intestine | 89,849 | **69.88 / 71.41** | 59.98 / 66.15 | 47.69 / 48.49 | 45.08 / 46.17 | 61.19 / 62.33 | 56.61 / 51.22 | 61.83 / 43.18 | 61.01 / 37.75 |
| `prostate_apostolov_2024` | Adult prostate | 68,233 | **78.45 / 77.15** | 74.13 / 65.49 | 49.47 / 37.46 | 41.72 / 46.38 | 51.85 / 57.84 | 43.34 / 50.54 | 70.53 / 51.86 | 71.19 / 48.66 |
| `lung` | Adult lung | 65,847 | **81.82 / 62.66** | 70.01 / 35.82 | 77.78 / 54.09 | 69.94 / 49.48 | 73.55 / 42.98 | 71.77 / 51.83 | 74.53 / 36.23 | 67.91 / 34.78 |
| `gse249684_thymus` | Developing thymus | 37,369 | 60.22 / **48.20** | 55.08 / 44.87 | 61.53 / 40.78 | 36.52 / 34.97 | 31.34 / 33.37 | 31.27 / 23.20 | **62.57** / 45.58 | 61.03 / 45.34 |
| `baron` | Pancreatic islets | 8,569 | 95.04 / 92.39 | **96.67 / 96.57** | 93.59 / 80.04 | 85.37 / 56.03 | 91.35 / 56.12 | 75.45 / 56.96 | 95.81 / 64.62 | 94.38 / 65.02 |
| `meniscus` | Articular meniscus | 34,962 (27,953) | **86.08 / 71.98** | 81.40 / 42.45 | 38.09 / 18.25 | 5.34 / 39.78 | 9.50 / 45.52 | 2.45 / 36.03 | 68.90 / 27.02 | 51.87 / 18.96 |
| **9-Dataset Unweighted Mean** | **Arithmetic mean across cohorts** | **897,081** (890,072) | **72.74 / 61.88** | 67.28 / 50.64 | 54.56 / 39.75 | 44.25 / 39.57 | 46.47 / 40.27 | 42.86 / 39.47 | 62.46 / 37.29 | 55.36 / 33.75 |
| **9-Dataset Cell-Weighted Mean** | **Weighted by evaluable cells** | **897,081** (890,072) | **63.37 / 48.71** | 54.83 / 37.11 | 43.37 / 30.61 | 37.17 / 31.03 | 36.88 / 28.66 | 33.73 / 28.97 | 47.17 / 27.06 | 38.60 / 22.84 |

Across the 9 datasets, `scVerity` achieves an unweighted mean ACC of 72.74% and Macro-F1 of 61.88% (63.37% and 48.71% cell-weighted), outperforming the same-model DSH baseline (unweighted 67.28% / 50.64%) by +11.24 percentage points in Macro-F1 while reducing total runtime from 10.03 h to 3.30 h. Gains in Macro-F1 and cross-tissue consistency are most pronounced on tumor-infiltrating T-cell atlases with fine functional states (`gse156728`, `gse179994`), mucosal and parenchymal tissues containing low-frequency subsets (`small_intestine`, `lung`), and enzymatically stressed fibrocartilage (`meniscus`).
