# scVerity

`scVerity` is a cell-type annotation and cell-level quality-control (QC) toolkit for human single-cell and single-nucleus transcriptomics (scRNA-seq and snRNA-seq). It pairs local expression neighborhood graphs with cross-donor marker specificity testing on raw integer counts, maps cells onto the Cell Ontology (CL) hierarchy, and records cell identity, multi-resolution clusters, and cell-level QC flags separately in `annotated.h5ad` without discarding input cells.

```bash
scverity annotate query.h5ad --output runs/query
scverity tui clusters --output runs/query
```

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:alt: scVerity three-stage cell-type annotation and cluster refinement workflow
:width: 92%
:align: center

`scVerity` three-stage workflow: Stage 1 builds a deconfounded neighborhood graph and computes cross-donor marker statistics on raw integer counts; Stage 2 assigns anatomy-compatible initial Cell Ontology terms; Stage 3 evaluates cell-level QC confounders, resolves sibling and rare subpopulations, and verifies local subclustering or merging on raw counts.
```

## Input and Output Overview

- **Species and anatomical coverage**: Human (*Homo sapiens*) datasets across 15 organ systems and 57 UBERON anatomical tissues, including automatic extraction of human cells from patient-derived xenograft (PDX) human–mouse chimeras (see [Design Principles & Scope](chapters/01_motivation.md)).
- **Modalities and assay platforms**: Whole-cell scRNA-seq and single-nucleus snRNA-seq (automatically isolating the RNA count matrix from 10x Multiome or CITE-seq files) across droplet, microwell, split-pool combinatorial, and plate-based protocols such as Smart-seq2/3.
- **Input requirements**: A single cell-called `.h5ad` file (at least 50 cells) storing untransformed non-negative integer UMI or read counts with human HGNC gene symbols or Ensembl IDs; no prior normalization, batch integration, or clustering is required.
- **Primary outputs**: `annotated.h5ad` preserving raw counts and all input cells (appending 16 standardized Cell Ontology, multi-scale Leiden, and cell-level QC columns to `adata.obs`), a standalone `decision-tree.html` report, and structured candidate hypotheses for transitional cell continua (see [Workflow & Data Specification](chapters/02_components.md)).

## Documentation Guide

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Installation & Quickstart
:link: chapters/03_installation
:link-type: doc

Set up isolated Python/R environments and pretrained reference weights with `scripts/install.sh`, then run a first annotation on the bundled bone-marrow dataset.
:::

:::{grid-item-card} Batch CLI & Interactive TUI
:link: chapters/04b_interactive_cli
:link-type: doc

Run unattended server jobs or launch the split-pane `scVerity TUI` terminal interface to confirm study metadata, query cluster markers, and review transitional subsets.
:::

:::{grid-item-card} Case Tutorials
:link: chapters/04_case1_baron_islets
:link-type: doc

Reproduce end-to-end analyses on pancreatic islets, articular meniscus, and multi-platform adult heart covering ambient RNA, enzymatic dissociation stress, and high-mitochondrial cardiomyocytes.
:::

:::{grid-item-card} Scanpy Integration & Benchmarks
:link: tutorials/06_custom_h5ad_and_scanpy
:link-type: doc

Filter cells by QC flags and aggregate donor-level pseudobulk count matrices in Scanpy, and inspect results across 9 public human datasets and 7 baseline methods.
:::

::::

## Code Repository & Citation

- **GitHub Source Repository**: [`HorizonGazer/scVerity`](https://github.com/HorizonGazer/scVerity) — hosts the `scverity` CLI and `scVerity TUI` source code, cross-platform environment installer (`scripts/install.sh`), local `scManifold` inference and cell-level QC modules, and the audited benchmark label-mapping table (`configs/benchmark/label_mapping.csv`).
- **Pretrained Reference Weights & Public Datasets (Hugging Face)**: [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets) — hosts the pretrained `scManifold` checkpoint, compiled Cell Ontology resources, and public human `.h5ad` datasets used across the walkthroughs and benchmarks.

If you use `scVerity` in single-cell transcriptomic analyses or benchmarking studies, please cite the GitHub repository:

```bibtex
@software{scverity2026,
  title  = {scVerity: Three-Stage Cell-Type Annotation and Cell-Level Quality Control for Human Single-Cell Transcriptomics},
  author = {{scVerity Contributors}},
  year   = {2026},
  url    = {https://github.com/HorizonGazer/scVerity},
  note   = {GitHub repository: https://github.com/HorizonGazer/scVerity; Documentation: https://scverity.github.io/en/}
}
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Getting Started

Installation & Quickstart <chapters/03_installation>
Batch CLI & Interactive TUI <chapters/04b_interactive_cli>
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Tutorials

Pancreatic Islets (Baron) <chapters/04_case1_baron_islets>
Articular Meniscus (Fu) <chapters/05_case2_meniscus_stress>
Adult Heart (Tabula Sapiens) <chapters/05b_case3_heart_high_mt>
Scanpy & Pseudobulk <tutorials/06_custom_h5ad_and_scanpy>
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: User Guide

Design Principles & Scope <chapters/01_motivation>
Workflow & Data Schema <chapters/02_components>
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Benchmarks

Public Dataset Benchmarks <chapters/07_cli_and_benchmarks>
```
