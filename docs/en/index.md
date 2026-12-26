# scVerity Documentation

`scVerity` is a cell-type annotation tool for human single-cell and single-nucleus RNA-seq data. Starting from raw integer UMI count matrices, it combines the pretrained `scManifold` reference prior, `Cell Ontology` knowledge, and cross-donor differential expression statistics across a three-stage iterative workflow, producing an annotated `.h5ad` file and an interactive decision-tree report.

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 94%
:align: center

Overview of the `scVerity` workflow: cross-donor differential expression is first quantified on initial clusters (Stage 1) to assign initial cell-type labels (Stage 2), followed by iterative checks for ambient RNA, dissociation stress, sibling subtypes, and local cluster boundary adjustments (Stage 3).
```

## Basic Usage: Non-Interactive and Interactive CLI

```bash
# 1. Verify Python / R dependencies and Hugging Face reference assets
scverity doctor --strict

# 2A. Non-interactive CLI (one-command automated batch workflow)
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort

# 2B. Interactive CLI (Stage 0 metadata confirmation + Stage 3 cluster Q&A and hypothesis adjudication)
scverity delm ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort-delm
```

The exported `annotated.h5ad` can be loaded directly in `Scanpy`, while `analysis/review/decision-tree.html` records the marker evidence and quality-control checks for every population.

## Contents

- **Overview**
  - [Biological Motivation](chapters/01_motivation.md) — Continuous manifold representations, combinatorial biological attributes, and comparison with existing annotation tools.
  - [Three-Stage Workflow](chapters/02_components.md) — Metadata standardization, donor-paired differential expression, initial annotation, and iterative Stage 3 refinement.
- **Getting Started**
  - [Installation & Reference Files](chapters/03_installation.md) — Deploying Python / R environments via `gh` and downloading pretrained manifold weights and ontology files from Hugging Face.
  - [Annotating Human Pancreatic Islets (Non-Interactive CLI)](tutorials/04_pancreas_quickstart.ipynb) — Running `scverity annotate` end-to-end from `.h5ad` input to UMAP visualization, marker dotplots, and ontology evaluation.
  - [Interactive CLI: Metadata Review, Cluster Q&A & Hypothesis Resolution](chapters/04b_interactive_cli.md) — Using `scverity delm` to inspect and edit non-standard `.h5ad` metadata, query per-cluster markers and QC metrics, and resolve transitional hypotheses.
- **Further Analysis**
  - [Custom Metadata & Quality Control](tutorials/05_stage3_qc_and_boundaries.ipynb) — Stepwise metadata specification for non-standard `.h5ad` schemas, ambient RNA and dissociation stress diagnostics, and sibling subtype inspection.
  - [Downstream Scanpy & Pseudobulk Analysis](tutorials/06_custom_h5ad_and_scanpy.ipynb) — Filtering cells by QC metrics and aggregating donor-level raw-count pseudobulk matrices.
- **Reference**
  - [CLI Reference & Multi-Dataset Evaluation](chapters/07_cli_and_benchmarks.md) — Non-interactive and interactive subcommands, exported `.obs` columns, 9-dataset benchmark results, and 6-cohort blind external generalization.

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
chapters/04b_interactive_cli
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
