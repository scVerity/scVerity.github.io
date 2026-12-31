# Multi-Baseline Benchmark Evaluation

## 1. Datasets and Baseline Methods (897,081 Cells)

We benchmarked unattended `scVerity` (configured with **DeepSeek-V4.1-Flash**) across 9 public human single-cell transcriptomic datasets spanning pan-cancer and NSCLC tumor-infiltrating T-cell atlases, adult spleen, small intestine, prostate, lung, developing thymus, pancreatic islets, and articular meniscus (897,081 total cells, of which 890,072 carry single-lineage reference annotations while 7,009 meniscus cells carry composite or cell-cycle author labels; hosted at [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets)) against 7 representative annotation methods:

1. **DSH (DeepSeek Harness + DeepSeek-V4.1-Flash + Open-Source Single-Cell Skills)**: Official [`deepseek-ai/deepseek-harness`](https://github.com/deepseek-ai/deepseek-harness) (`@deepseek-ai/dsh` `v0.3.0-rc.4`) coding-agent harness driven by the same **DeepSeek-V4.1-Flash** model and mounted with six unmodified open-source single-cell bioinformatics skills (`bio-single-cell-preprocessing`, `bio-single-cell-clustering`, `bio-single-cell-markers-annotation`, and `bio-single-cell-cell-annotation` from [`GPTomics/bioSkills`](https://github.com/GPTomics/bioSkills), together with `scanpy` and `ontology-term-resolution` from [`K-Dense-AI/scientific-agent-skills`](https://github.com/K-Dense-AI/scientific-agent-skills)), writing and executing analysis scripts autonomously in an offline zero-leakage workspace. Completing all 9 datasets took 10.03 h for DSH compared with 3.30 h for `scVerity` (a 3.04× speedup).
2. **SingleR (Standard Reference)**: Non-parametric Spearman rank-correlation reference mapping using the standard `celldex` human reference panels.
3. **SingleR (Pan-Organ Reference)**: To control for reference coverage differences, SingleR run on reference profiles constructed from the same human pan-organ single-cell corpus used to pretrain `scManifold`.
4. **CellTypist (Pan-Organ Reference)**: L2-regularized logistic-regression classifier with Leiden majority-voting smoothing trained on the same human pan-organ reference corpus.
5. **SCimilarity (v1.1)**: Pretrained pan-human single-cell foundation model performing embedding kNN retrieval onto Cell Ontology terms.
6. **CASSIA (v1.4.0)**: Multi-agent LLM cell-type annotation and quality-scoring toolkit driven by cluster top differential marker genes.
7. **mLLMCelltype (v2.0.8)**: Multi-LLM iterative discussion and consensus annotation toolkit driven by cluster marker gene lists.

## 2. Evaluation Metrics and 9-Dataset Comparison

To eliminate vocabulary conversion penalties between tools outputting Cell Ontology identifiers and tools outputting free-text biological names, all raw predicted labels are evaluated directly against the original author reference annotations (preserving 176 fine-grained reference cell classes across the 9 datasets) through a human-audited predicted-to-reference label mapping table (table entries report `ACC (%) / Macro-F1 (%)`):
- **Accuracy (ACC)**: A predicted label counts as correct if it matches the biological identity of the author reference label or resolves a valid finer subtype of that reference class; overly broad parent labels, wrong or foreign-organ lineages, and unannotated cells count as incorrect.
- **Macro-F1**: Unweighted arithmetic mean of per-class F1 scores across all evaluable author reference classes present in each dataset under the same exact-or-finer rule, weighting rare populations equally with abundant cell types.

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

Across the 9 datasets, `scVerity` attains an unweighted mean ACC of 74.26% and Macro-F1 of 66.01% (65.77% and 56.65% when weighted by evaluable cell count), outperforming the same-model DSH baseline equipped with `GPTomics/bioSkills` and `K-Dense-AI/scientific-agent-skills` (unweighted 68.57% / 52.55%; cell-weighted 57.19% / 40.70%) by +13.46 percentage points in Macro-F1 alongside a 3.04× runtime speedup. Direct mapping against original author reference labels substantially recovers the overall accuracy (ACC) of natural-language LLM baselines (CASSIA and mLLMCelltype) on pancreatic islets, prostate, and developing thymus; meanwhile, `scVerity` maintains substantially higher Macro-F1 across cohorts requiring rare-population recall, tissue-resident or exhausted T-cell subtype discrimination (`gse156728`, `gse179994`), and dissociation-stress control (`meniscus`) (when the 6,973 composite `PCL.1/2` mural and `Mac.Mo` myeloid cells in `meniscus` are additionally evaluated across 897,045 cells, `scVerity` reaches 87.99% / 74.45% on `meniscus` and 74.47% / 66.29% unweighted mean across all 9 datasets).

*Note: Both the single-cohort walkthroughs (`scverity score --cohort <id>`) and the 9-dataset multi-baseline benchmark above use the same audited single-table reference mapping (`configs/benchmark/label_mapping.csv`); minor differences between single-case walkthrough runs (e.g., `baron` 95.2% / 92.6%, `meniscus` 86.8% / 73.7%) and the frozen benchmark batch reflect normal online LLM sampling variance and bundled `meniscus/reference.tsv` vascular endothelial grouping. See [Batch CLI & Interactive TUI](04b_interactive_cli.md) for CLI flags and [Workflow & Data Schema](02_components.md) for exported `adata.obs` definitions.*
