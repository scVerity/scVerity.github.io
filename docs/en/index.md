# scVerity Documentation

`scVerity` is a cell-type annotation tool for human single-cell and single-nucleus RNA-seq data. Starting from raw integer UMI count `.h5ad` files, it combines the pretrained `scManifold` reference model, `Cell Ontology` hierarchy, and cross-donor differential expression statistics across three iterative stages to separate core cell lineage from physiological state and technical artifacts (ambient RNA, doublets, and enzymatic dissociation stress), outputting `annotated.h5ad` and a standalone decision-tree report.

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 94%
:align: center

Overview of the `scVerity` workflow: cross-donor differential expression is first quantified on initial clusters (Stage 1) to assign initial cell-type labels (Stage 2), followed by iterative checks for ambient RNA, dissociation stress, sibling subtypes, and local cluster boundary adjustments (Stage 3).
```

## Basic Usage

After completing the [step-by-step installation and one-time API configuration](chapters/03_installation.md), run either mode directly on a Linux server or local workstation:

```bash
# 1. Verify Python / R environments, API configuration, and reference files
scverity doctor --strict

# 2A. Automated batch mode (runs end-to-end and exports annotated.h5ad)
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort

# 2B. Interactive mode (review or edit sample metadata before running; query cluster markers, QC, and transitional states afterward)
scverity delm ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort-interactive
```

The exported `annotated.h5ad` loads directly in `Scanpy`. On a headless Linux server, run `scverity delm clusters --output ./runs/cohort` to view the full cluster summary table directly in the terminal, or download `analysis/review/decision-tree.html` to browse per-cluster marker evidence and QC decisions in any browser.

## Contents

- **Overview**
  - [Biological Motivation](chapters/01_motivation.md) — Continuous manifold representations, combinatorial biological attributes, and comparison with existing annotation tools.
  - [Three-Stage Workflow](chapters/02_components.md) — Input validation, donor-paired differential expression, initial annotation, and iterative Stage 3 refinement.
- **Getting Started**
  - [Step-by-Step Installation & Setup](chapters/03_installation.md) — Installing `conda` / `gh` without root on a Linux server or macOS, building Python/R environments, pulling Hugging Face reference files, and saving your API configuration once.
  - [Annotating Human Pancreatic Islets](tutorials/04_pancreas_quickstart.ipynb) — Running `scverity annotate` end-to-end from `.h5ad` input to UMAP visualization, marker dotplots, and ontology evaluation.
  - [Interactive Analysis Guide](chapters/04b_interactive_cli.md) — Using `scverity delm` to verify or edit `.h5ad` metadata, query per-cluster markers and QC metrics in the terminal, and review transitional cell states.
- **Further Analysis**
  - [Custom Metadata & Quality Control](tutorials/05_stage3_qc_and_boundaries.ipynb) — Scripting explicit `.h5ad` column mappings, inspecting ambient RNA and dissociation stress, and comparing closely related subtypes.
  - [Downstream Scanpy & Pseudobulk Analysis](tutorials/06_custom_h5ad_and_scanpy.ipynb) — Filtering cells by QC metrics and aggregating donor-level raw-count pseudobulk matrices.
- **Reference**
  - [CLI Reference & Multi-Dataset Evaluation](chapters/07_cli_and_benchmarks.md) — Subcommand options, exported `.obs` columns, 9-dataset benchmark results, and 6-dataset external generalization tests.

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
