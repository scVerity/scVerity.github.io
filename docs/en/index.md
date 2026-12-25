# scVerity Tutorials

`scVerity` annotates cell identities in human single-cell and single-nucleus RNA-seq datasets. Operating on raw integer UMI counts, it combines a pretrained continuous manifold prior, `Cell Ontology` constraints, and donor-replicated biostatistics across a three-stage workflow, exporting a 16-column `.h5ad` and an interactive audit report (`decision-tree.html`).

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 96%
:align: center

**Three-stage cell identity workflow**: Stage 1 measures donor-replicated expression signals on an initial partition; Stage 2 assigns tentative cluster and per-cell `Cell Ontology` labels; Stage 3 tests ambient RNA, dissociation stress, and sibling contrasts, running gated local Split/Merge trials on raw counts with automatic rollback when statistical criteria are not met.
```

## Quickstart

```bash
# 1. Check Python / R environments and external assets
scverity doctor --strict

# 2. Run the full pipeline end-to-end on any raw-count .h5ad
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort

# 3. Query per-cluster evidence and cell conservation offline
scverity inspect --analysis ./runs/cohort/analysis --review ./runs/cohort/analysis/review
```

## Guide Structure

Start with Chapters 1–2 for the modeling rationale, follow Chapters 3–4 to **run the complete system end-to-end first**, and then use Chapters 5–6 for custom metadata overrides, targeted QC diagnostics, and downstream pseudobulk workflows:

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} I. Motivation & Three-Stage Framework
:link: chapters/01_motivation
:link-type: doc

Continuous manifold geometry, combinatorial biological attributes, method comparison, and Stage 0–3 statistical design.
:::

:::{grid-item-card} II. Installation & Asset Setup
:link: chapters/03_installation
:link-type: doc

Install isolated Python / R environments and pull or symlink pretrained manifold weights, `Cell Ontology`, and tutorial cohorts.
:::

:::{grid-item-card} III. Complete End-to-End Run (Start Here)
:link: tutorials/04_pancreas_quickstart
:link-type: doc

Run the full pipeline from input `.h5ad` to `annotated.h5ad` on multi-donor human pancreatic islets (8,569 cells) and inspect every output plot.
:::

:::{grid-item-card} IV. Custom & Downstream Analysis
:link: tutorials/05_stage3_qc_and_boundaries
:link-type: doc

Customize heterogeneous `.h5ad` metadata, run standalone `UCell` stress and QC diagnostics, and build donor-level pseudobulk matrices in `Scanpy`.
:::

::::

```{toctree}
:maxdepth: 2
:hidden:
:caption: Overview & Framework

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Setup & Complete Run

chapters/03_installation
tutorials/04_pancreas_quickstart
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Custom & Downstream Analysis

tutorials/05_stage3_qc_and_boundaries
tutorials/06_custom_h5ad_and_scanpy
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Reference & Benchmarks

chapters/07_cli_and_benchmarks
```
