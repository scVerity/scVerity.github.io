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
| `gse156728` | Pan-cancer T cells | 368,852 | **55.05 / 43.87** | 41.32 / 24.87 | 32.99 / 26.97 | 27.87 / 24.85 | 23.79 / 17.19 | 18.35 / 16.92 | 31.01 / 21.83 | 24.10 / 18.89 |
| `gse179994` | NSCLC T cells | 118,362 | 68.92 / **53.80** | 69.58 / 39.52 | 58.19 / 39.94 | 56.08 / 32.20 | 54.92 / 34.72 | 45.69 / 26.95 | **69.60** / 41.57 | 49.73 / 31.18 |
| `spleen` | Adult spleen | 105,038 | **70.69 / 66.56** | 67.94 / 54.35 | 45.32 / 39.94 | 39.11 / 48.54 | 30.99 / 36.88 | 65.30 / 62.57 | 34.40 / 20.07 | 25.06 / 18.09 |
| `small_intestine` | Adult small intestine | 89,849 | **70.69 / 74.51** | 60.55 / 66.45 | 47.69 / 48.49 | 45.09 / 46.14 | 61.19 / 62.33 | 56.64 / 51.22 | 61.83 / 43.18 | 61.27 / 37.78 |
| `prostate_apostolov_2024` | Adult prostate | 68,233 | **78.64 / 77.58** | 74.37 / 68.09 | 49.47 / 37.45 | 43.83 / 46.08 | 53.24 / 56.33 | 45.62 / 51.33 | 70.53 / 51.86 | 71.19 / 48.66 |
| `lung` | Adult lung | 65,847 | **82.98 / 65.21** | 70.01 / 35.82 | 78.54 / 57.85 | 69.99 / 49.95 | 73.55 / 42.98 | 71.79 / 51.85 | 76.10 / 39.33 | 67.91 / 34.78 |
| `gse249684_thymus` | Developing thymus | 37,369 | 60.22 / **48.20** | 55.08 / 44.87 | 61.53 / 40.78 | 36.53 / 35.03 | 31.34 / 33.37 | 31.29 / 23.33 | **62.57** / 45.58 | 61.03 / 45.34 |
| `baron` | Pancreatic islets | 8,569 | 95.04 / 92.39 | **96.67 / 96.57** | 93.59 / 80.04 | 85.37 / 56.03 | 91.35 / 56.12 | 75.45 / 56.96 | 95.81 / 64.62 | 94.38 / 65.02 |
| `meniscus` | Articular meniscus | 34,962 (27,953) | **86.08 / 71.97** | 81.60 / 42.46 | 38.09 / 18.25 | 5.34 / 39.78 | 9.50 / 45.52 | 2.47 / 36.12 | 68.90 / 27.02 | 51.87 / 18.96 |
| **9-Dataset Unweighted Mean** | **Arithmetic mean across cohorts** | **897,081** (890,072) | **74.26 / 66.01** | 68.57 / 52.55 | 56.16 / 43.30 | 45.47 / 42.06 | 47.76 / 42.83 | 45.84 / 41.92 | 63.42 / 39.45 | 56.28 / 35.41 |
| **9-Dataset Cell-Weighted Mean** | **Weighted by evaluable cells** | **897,081** (890,072) | **65.77 / 56.65** | 57.19 / 40.70 | 45.86 / 36.30 | 39.24 / 35.45 | 39.01 / 33.25 | 38.03 / 33.59 | 49.16 / 31.57 | 41.32 / 27.35 |

Across the 9 datasets, `scVerity` achieves an unweighted mean ACC of 74.26% and Macro-F1 of 66.01% (65.77% and 56.65% cell-weighted), outperforming the same-model DSH baseline (unweighted 68.57% / 52.55%) by +13.46 percentage points in Macro-F1 while reducing total runtime from 10.03 h to 3.30 h. Gains in Macro-F1 and cross-tissue consistency are most pronounced on tumor-infiltrating T-cell atlases with fine functional states (`gse156728`, `gse179994`), mucosal and parenchymal tissues containing low-frequency subsets (`small_intestine`, `lung`), and enzymatically stressed fibrocartilage (`meniscus`).
