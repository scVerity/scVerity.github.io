# scVerity

`scVerity` is a closed-loop cell-type identification and biological QC system for **human pan-organ single-cell and single-nucleus transcriptomics (scRNA-seq / snRNA-seq)**. Starting from a cell-called `.h5ad` file with raw integer counts, it maps cells onto the standardized **`Cell Ontology` (`CL`)** hierarchy—combining **`scManifold`** (`scVerity`'s pretrained pan-organ human whole-transcriptome reference classifier that supplies initial `Cell Ontology` prior probabilities), cross-donor differential statistics, and four-axis non-destructive QC to separate true cell identity from ambient RNA, doublets, dissociation stress, and high mitochondrial dilution—outperforming 7 mainstream annotation methods across 897,081 cells from 9 public human datasets.

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 92%
:align: center

The `scVerity` three-stage closed-loop workflow: Stage 1 computes cross-donor marker statistics and biological summaries; Stage 2 assigns anatomy-compatible initial `Cell Ontology` identities and flags contested boundaries; Stage 3 verifies technical confounders, refines subclusters, and exports `annotated.h5ad` plus an interactive HTML report.
```

## Scope, Input & Output at a Glance

| Dimension | Bioinformatics Specification |
| :--- | :--- |
| **Species & Tissues** | **Human (*Homo sapiens*) across 15 organ systems (57 `UBERON` anatomical ontology tissues)**—healthy homeostasis, fetal/pediatric development, tumor/inflammatory clinical cohorts, and organoids (auto-extracts human cells from patient-derived xenograft `PDX` human–mouse samples; resolves both `201` canonical `scManifold` `CL` terms and reference-uncovered tissue-specific lineages). |
| **Modalities & Platforms** | **scRNA-seq** and **snRNA-seq** (including auto-extracted RNA gene-expression matrices from `10x Multiome` / `CITE-seq`); supports **25 platforms across 5 chemistry families** (droplet, microwell, combinatorial split-pool, plate full-length `Smart-seq2/3`, and multi-platform cohorts). |
| **Input** | One cell-called `.h5ad` (`>= 50` single cells, transcriptome-wide gene axis) with **untransformed non-negative integer UMI / read counts** (`X`, `raw.X`, or `layers/*`) and human **HGNC symbols or Ensembl IDs (`ENSG...`)**, plus optional donor, biological specimen, microfluidic capture lane, assay platform/chemistry, and processing batch columns (existing column names are auto-detected; no prior normalization or clustering required). |
| **Output** | **Lossless `annotated.h5ad` retaining raw counts and 100% of input cells** (appending 16 `adata.obs` columns—`Cell Ontology` IDs/labels, multi-scale Leiden clusters, within-batch `3-MAD` [3 × Median Absolute Deviation] outlier flags, `DecontX` ambient contamination, `scDblFinder` doublet metrics, and `confirmed` [verified single lineage] vs. `unresolved` [transitional continuum or tied identity] status—plus `adata.uns["scverity_export"]`) + **interactive `decision-tree.html`** + **per-cluster rationales & transitional hypotheses**. |

## Getting Started

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 1. One-Command Installation
:link: chapters/03_installation
:link-type: doc

Install isolated Python/R environments and pretrained weights with one script (auto-detects GPU or CPU) and run a 2-minute quickstart.
:::

:::{grid-item-card} 2. Batch CLI & Interactive TUI
:link: chapters/04b_interactive_cli
:link-type: doc

Run unattended batch jobs with `scverity annotate` or chat directly with agents inside the split-pane terminal interface `scVerity TUI`.
:::

:::{grid-item-card} 3. Three End-to-End Case Tutorials
:link: chapters/04_case1_baron_islets
:link-type: doc

Reproduce real analyses on pancreatic islets (ultra-rare recall), articular meniscus (dissociation stress), and adult heart (high mitochondrial load).
:::

:::{grid-item-card} 4. Scanpy Handoff & 9-Dataset Benchmark
:link: tutorials/06_custom_h5ad_and_scanpy
:link-type: doc

Load `annotated.h5ad` in `Scanpy` for cell filtering and donor pseudobulk aggregation, and explore joint ACC & Macro-F1 benchmarks across 9 datasets.
:::

::::

```{toctree}
:maxdepth: 2
:hidden:
:caption: Background, Scope & I/O

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Setup & Modes

chapters/03_installation
chapters/04b_interactive_cli
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Case Tutorials

chapters/04_case1_baron_islets
chapters/05_case2_meniscus_stress
chapters/05b_case3_heart_high_mt
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Downstream Analysis

tutorials/06_custom_h5ad_and_scanpy
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Benchmarks & CLI

chapters/07_cli_and_benchmarks
```
