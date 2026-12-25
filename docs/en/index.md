# scVerity: Open-World Three-Stage Closed-Loop Single-Cell Annotation

> **Language Edition / 语言版本**: Viewing **English Edition** · [🌐 点击切换至中文版 (`/`)](https://scverity.github.io/) (Use the `🌐 中文版` pill in the top-right toolbar on any page to switch 1-to-1 between English and Chinese chapters.)

`scVerity` is an **open-world, three-stage closed-loop cell identity inference framework** for human single-cell and single-nucleus transcriptomics (scRNA-seq / snRNA-seq). Grounded in the dual biological motivation of **continuous differentiation manifold geometry** and **combinatorial biological attribute constraints**, `scVerity` operates directly from raw integer UMI count matrices across **Stage 0 (blind metadata standardization) → Stage 1 (controlled integration & donor-paired quantitative characterization) → Stage 2 (cluster & single-cell dual-scale tentative decision) → Stage 3 (non-destructive multi-axis QC, sibling contrast & transactional split/merge review)**, delivering a lossless 16-column `.h5ad` alongside an interactive audit tree (`decision-tree.html`).

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 98%
:align: center

**Figure 0.1 · Overview of scVerity Three-Stage Closed-Loop Inference**: Stage 1 quantifies donor-reproducible expression programs on an initial stability-selected graph, and Stage 2 assigns dual-scale tentative `Cell Ontology` identities. Stage 3 prioritizes non-destructive technical decoupling (ambient RNA, dissociation stress, stratified doublets), sibling contrasts, and single-cell rare-population rescue—executing transactional local Split/Merge trials on raw counts with automatic rollback whenever cross-donor statistical gates are not met.
```

## Three-Command Quickstart

Once installed with external model and ontology assets linked, a single command annotates any `.h5ad` containing raw integer UMI counts without manual `study.json` authoring or dataset-specific rules:

```bash
# 1. Verify isolated Python / R biostatistics runtimes and model assets
scverity doctor --strict

# 2. Zero-preset end-to-end annotation (Stage 0 blind intake -> Stage 1-3 loops -> audit & H5AD export)
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort

# 3. Read-only offline inspection of per-cluster evidence and dual-path zero-loss cell accounting
scverity inspect --analysis ./runs/cohort/analysis --review ./runs/cohort/analysis/review
```

## Tutorial Book Structure

Built with the official **`Sphinx Book Theme` + `MyST-NB`** documentation stack adopted across the `scverse` / `Scanpy Tutorials` ecosystem, all hands-on chapters render pre-executed Jupyter Notebooks run on real multi-donor human cohorts:

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Part I · Scientific Motivation & Architecture
:link: chapters/01_motivation
:link-type: doc

Explore why open-world cell identity requires both continuous manifold local geometry and discrete biological attribute combinations, compare four annotation paradigms, and examine the three-stage closed-loop architecture.
:::

:::{grid-item-card} Part II · Installation & Asset Configuration
:link: chapters/03_installation
:link-type: doc

Deploy isolated Python 3.11 and R 4.3 (`SCTransform v2`, `edgeR`, `DecontX`, `scDblFinder`, `UCell`) environments and mount pretrained geodesic manifold checkpoints from Hugging Face.
:::

:::{grid-item-card} Part III · Illustrated Tutorials (Jupyter Notebooks)
:link: tutorials/04_pancreas_quickstart
:link-type: doc

Walk through zero-preset human pancreatic islet annotation (8,569 cells across 4 donors & 12 libraries), Stage 3 non-destructive QC and `UCell` stress decoupling, 10-cell rare lineage rescue, and heterogeneous `.h5ad` pseudobulk workflows.
:::

:::{grid-item-card} Part IV · CLI Reference & 862k-Cell Benchmarks
:link: chapters/07_cli_and_benchmarks
:link-type: doc

Consult the complete CLI subcommand reference, the 16-column exported `.obs` schema, and frozen `Cell Ontology` benchmarks across 8 human cohorts (862,119 working cells).
:::

::::

```{toctree}
:maxdepth: 2
:hidden:
:caption: I. Motivation & Architecture

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: II. Installation & Assets

chapters/03_installation
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: III. Hands-On Tutorials (Notebooks)

tutorials/04_pancreas_quickstart
tutorials/05_stage3_qc_and_boundaries
tutorials/06_custom_h5ad_and_scanpy
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: IV. CLI Reference & Benchmarks

chapters/07_cli_and_benchmarks
```
