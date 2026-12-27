# scVerity

`scVerity` is a three-stage closed-loop cell-type identification and QC system for **human pan-organ single-cell and single-nucleus transcriptomics** (scRNA-seq / snRNA-seq). Starting from a cell-called `.h5ad` file with raw integer counts, it combines `scManifold` (`scVerity`'s pretrained pan-organ human whole-transcriptome reference classifier covering `201` canonical `Cell Ontology` terms), cross-donor raw-count statistics, and four-axis non-destructive QC to anchor cells onto the standardized `Cell Ontology` (`CL`) hierarchy—outperforming 7 mainstream annotation methods across `897,081` cells from 9 public human datasets.

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 92%
:align: center

`scVerity` three-stage closed-loop workflow: Stage 1 computes cross-donor statistical summaries; Stage 2 assigns anatomy-compatible initial `Cell Ontology` terms; Stage 3 verifies technical confounders, refines subclusters, and exports lossless `annotated.h5ad` plus an interactive report.
```

## At a Glance

| Dimension | Core Specification |
| :--- | :--- |
| **Species & Tissues** | Human (*Homo sapiens*) across 15 organ systems and 57 `UBERON` anatomical tissues (auto-extracts human cells from `PDX` human–mouse chimeras; see [Background & Scope](chapters/01_motivation.md)). |
| **Modalities & Assays** | scRNA-seq and snRNA-seq (including pure RNA matrices extracted from `10x Multiome` / `CITE-seq`) across 25 chemistries in 5 platform families. |
| **Input** | Single `.h5ad` (`>= 50` cells) containing untransformed non-negative integer counts and human HGNC symbols or Ensembl IDs—no prior normalization or clustering required. |
| **Output** | Lossless `annotated.h5ad` retaining 100% of raw counts and cells (adding 16 standardized identity and QC columns) + `decision-tree.html` + per-cluster rationales & transitional hypotheses (see [Workflow & I/O Specification](chapters/02_components.md)). |

## Quick Navigation

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 1. Installation & Quickstart
:link: chapters/03_installation
:link-type: doc

Install isolated Python/R environments and pretrained weights with one script (auto-detects GPU or CPU) and run a 2-minute quickstart.
:::

:::{grid-item-card} 2. Batch CLI & Interactive TUI
:link: chapters/04b_interactive_cli
:link-type: doc

Run unattended batch jobs via `scverity annotate` or chat directly with agents inside the split-pane terminal interface `scVerity TUI`.
:::

:::{grid-item-card} 3. Three End-to-End Case Tutorials
:link: chapters/04_case1_baron_islets
:link-type: doc

Reproduce real runs on pancreatic islets (ultra-rare recall), articular meniscus (dissociation stress), and adult heart (high mitochondrial load).
:::

:::{grid-item-card} 4. Scanpy Handoff & 9-Dataset Benchmark
:link: tutorials/06_custom_h5ad_and_scanpy
:link-type: doc

Load `annotated.h5ad` in `Scanpy` for cell filtering and donor pseudobulk aggregation, and explore the 9-dataset × 7-baseline benchmark.
:::

::::

```{toctree}
:maxdepth: 2
:hidden:
:caption: Background, Workflow & I/O

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Setup & Running Modes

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
:caption: Benchmark

chapters/07_cli_and_benchmarks
```
