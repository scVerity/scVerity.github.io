# scVerity Documentation

`scVerity` is a cell-type annotation tool for human single-cell and single-nucleus RNA-seq data. Starting from raw integer UMI count matrices, it combines a pretrained manifold reference prior, `Cell Ontology` knowledge, and cross-donor differential expression statistics across a three-stage iterative workflow, producing an annotated `.h5ad` file and an interactive decision-tree report.

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 94%
:align: center

Overview of the `scVerity` workflow: cross-donor differential expression is first quantified on initial clusters (Stage 1) to assign initial cell-type labels (Stage 2), followed by iterative checks for ambient RNA, dissociation stress, sibling subtypes, and local cluster boundary adjustments (Stage 3).
```

## Basic Usage

```bash
# Verify Python / R dependencies and reference files
scverity doctor --strict

# Run the full annotation workflow on an input .h5ad
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort
```

The exported `annotated.h5ad` can be loaded directly in `Scanpy`, while `analysis/review/decision-tree.html` records the marker evidence and quality-control checks for every population.

## Contents

- **Overview**
  - [Biological Motivation](chapters/01_motivation.md) — Continuous manifold representations, combinatorial biological attributes, and comparison with existing annotation tools.
  - [Three-Stage Workflow](chapters/02_components.md) — Metadata standardization, donor-paired differential expression, initial annotation, and iterative Stage 3 refinement.
- **Getting Started**
  - [Installation & Reference Files](chapters/03_installation.md) — Setting up the Python / R environments and downloading pretrained manifold weights and ontology files.
  - [Annotating Human Pancreatic Islets](tutorials/04_pancreas_quickstart.ipynb) — Running the complete workflow end-to-end from `.h5ad` input to UMAP visualization, marker dotplots, and ontology evaluation.
- **Further Analysis**
  - [Custom Metadata & Quality Control](tutorials/05_stage3_qc_and_boundaries.ipynb) — Handling non-standard `.h5ad` schemas, inspecting ambient RNA and dissociation stress, and examining sibling subtypes.
  - [Downstream Scanpy & Pseudobulk Analysis](tutorials/06_custom_h5ad_and_scanpy.ipynb) — Filtering cells by QC metrics and aggregating donor-level raw-count pseudobulk matrices.
- **Reference**
  - [CLI Reference & Multi-Dataset Evaluation](chapters/07_cli_and_benchmarks.md) — Command-line options, exported `.obs` columns, and evaluation across 8 human single-cell datasets.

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
:caption: Getting Started

chapters/03_installation
tutorials/04_pancreas_quickstart
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Further Analysis

tutorials/05_stage3_qc_and_boundaries
tutorials/06_custom_h5ad_and_scanpy
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Reference

chapters/07_cli_and_benchmarks
```
