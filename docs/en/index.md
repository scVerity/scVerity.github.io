# scVerity

`scVerity` is a closed-loop cell-type annotation tool for human single-cell and single-nucleus RNA-seq data. Starting directly from any raw-count `.h5ad` file, it integrates the `scManifold` reference prior, cross-donor differential statistics, and non-destructive biological QC to resolve rare subtypes and complex tissues—outperforming 7 mainstream annotation tools across 897,081 cells from 9 public cohorts.

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 92%
:align: center

The `scVerity` three-stage closed-loop workflow: Stage 1 computes cross-donor marker statistics and biological summaries; Stage 2 assigns initial `Cell Ontology` identities and flags contested boundaries; Stage 3 verifies technical confounders, refines subclusters, and exports `annotated.h5ad` plus an interactive HTML report.
```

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

Run unattended batch jobs with `scverity annotate` or chat directly with agents inside the split-pane `scVerity TUI`.
:::

:::{grid-item-card} 3. Three End-to-End Case Tutorials
:link: chapters/04_case1_baron_islets
:link-type: doc

Reproduce real analyses on pancreatic islets (ultra-rare recall), articular meniscus (dissociation stress), and adult heart (high mitochondrial load).
:::

:::{grid-item-card} 4. Scanpy Handoff & 9-Cohort Benchmark
:link: tutorials/06_custom_h5ad_and_scanpy
:link-type: doc

Load `annotated.h5ad` in `Scanpy` for cell filtering and donor pseudobulk aggregation, and explore benchmarks against 7 baseline methods.
:::

::::

```{toctree}
:maxdepth: 2
:hidden:
:caption: Overview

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
