# scVerity Tutorial & Documentation

`scVerity` is a closed-loop cell-type annotation tool for human single-cell and single-nucleus RNA-seq data. Given an `.h5ad` file with raw integer UMI counts, `scVerity` combines the `scManifold` reference model, the `Cell Ontology` hierarchy, and cross-donor differential statistics across three stages to separate cell identity from ambient RNA, doublets, dissociation stress, and high mitochondrial load—producing an `annotated.h5ad` file alongside clear biological rationales for every cluster.

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 92%
:align: center

The `scVerity` three-stage workflow: Stage 1 computes cross-donor marker and QC statistics to build cluster summaries; Stage 2 assigns initial `Cell Ontology` calls and flags contested boundaries; Stage 3 verifies technical confounders, tests local Split/Merge refinements, and exports final calls plus transitional hypotheses.
```

## Quick Navigation

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 1. Installation & Setup
:link: chapters/03_installation
:link-type: doc

Step-by-step setup for Windows 10/11 (WSL2), CPU-only laptops/servers, macOS, and headless Linux clusters without `sudo`.
:::

:::{grid-item-card} 2. Batch CLI & Interactive TUI
:link: chapters/04b_interactive_cli
:link-type: doc

Run unattended batch jobs with `scverity annotate` or chat directly with agents inside the split-pane `scVerity TUI`.
:::

:::{grid-item-card} 3. Three Step-by-Step Case Tutorials
:link: chapters/04_case1_baron_islets
:link-type: doc

Follow real runs on pancreatic islets (ultra-rare recall), articular meniscus (dissociation stress), and adult heart (high mitochondrial load).
:::

:::{grid-item-card} 4. Scanpy Handoff & 9-Cohort Benchmark
:link: tutorials/06_custom_h5ad_and_scanpy
:link-type: doc

Filter cells and build donor pseudobulk matrices in `Scanpy`, and explore benchmarks across 897,081 cells against 7 baseline tools.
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
:caption: Reference & Benchmarks

chapters/07_cli_and_benchmarks
```
