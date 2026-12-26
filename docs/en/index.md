# scVerity Documentation

`scVerity` is a cell-type annotation system for human single-cell and single-nucleus RNA-seq data. Starting from raw integer UMI count `.h5ad` files, it combines the pretrained `scManifold` reference model, the `Cell Ontology` hierarchy, and cross-donor differential expression statistics across an iterative three-stage workflow to separate core cell lineage from physiological state and experimental confounders (ambient RNA, doublets, enzymatic dissociation stress, and physiological high mitochondrial load), while producing a complete per-cluster **AI judgment basis**, **falsifiable unresolved/transitional hypotheses**, and **auditable invocation trajectory**.

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 94%
:align: center

Overview of the `scVerity` three-stage workflow: nuclear-library-normalized graph construction and cross-donor raw-count differential statistics (Stage 1) feed initial cluster and single-cell decisions (Stage 2), followed by targeted evaluation of ambient RNA, dissociation stress, intact high-mitochondrial parenchymal protection, sibling contrasts, local boundary trials, and open hypothesis distillation (Stage 3).
```

## Basic Usage

After completing [Step-by-Step Installation & One-Time API Setup](chapters/03_installation.md), run either automated batch mode or the interactive `scVerity TUI` Agent dialog on a remote Linux server or local workstation:

```bash
# 1. Verify Python / R bioinformatics environments, API config, and reference assets
scverity doctor --strict

# 2A. Automated batch mode (runs end-to-end and exports annotated.h5ad, judgment basis, hypotheses & trajectory)
scverity annotate ./cohort.h5ad --cluster-workers 16 --output ./runs/cohort

# 2B. Interactive mode (opens the split-pane scVerity TUI live board + Agent dialog box)
scverity tui ./cohort.h5ad --cluster-workers 16 --output ./runs/cohort-interactive
```

Once finished, `annotated.h5ad` loads directly in `Scanpy`. In any terminal, run `scverity tui clusters`, `scverity tui cluster <id>`, `scverity tui hypotheses`, or `scverity tui trajectory` to inspect the three-stage AI judgment basis, open transitional hypotheses, and chronological execution trajectory, or open `analysis/review/decision-tree.html` in a browser.

## Contents

- **Method Overview**
  - [Background & Motivation](chapters/01_motivation.md) — Modeling continuous transcriptomic manifolds alongside discrete `Cell Ontology` hierarchies, compared with linear annotation pipelines.
  - [Three-Stage Workflow](chapters/02_components.md) — Raw-count and nuclear-transcriptome normalization, adaptive batch integration checks, Stage 3 non-destructive QC and boundary trials, and the three auditable system outputs.
- **Installation & Interactive Analysis**
  - [Step-by-Step Installation & Setup](chapters/03_installation.md) — Setting up `conda` / `gh` without `sudo`, building isolated Python/R environments, pulling Hugging Face assets, and saving your model API configuration once.
  - [Interactive Agent Dialog Guide (`scVerity TUI`)](chapters/04b_interactive_cli.md) — Confirming `.h5ad` metadata in plain language, watching live stage progress, querying AI judgment rationales, and resolving transitional populations inside the `scVerity TUI` dialog box.
- **Three Canonical End-to-End Case Studies**
  - [Case 1: Baron Adult Pancreatic Islets (Standard Annotation & Ultra-Rare Cell Recall)](tutorials/04_pancreas_quickstart.ipynb) — Recalling ultra-rare Schwann and islet $\varepsilon$ cells (~13–18 cells) amidst strong exocrine ambient RNA, with full AI judgment basis, open hypotheses, and invocation trajectory.
  - [Case 2: Articular Meniscus (Dissociation Stress Deconfounding & Transitional Hypotheses)](tutorials/05_stage3_qc_and_boundaries.ipynb) — Recovering reference-uncovered chondrocyte lineages under severe collagenase immediate-early and heat-shock stress without deleting cells, while surfacing pericyte–SMC and monocyte–macrophage continua as falsifiable hypotheses.
  - [Case 3: Adult Human Heart (High-Mitochondrial Parenchymal Normalization & Multi-Platform Resolution)](chapters/05b_case3_heart_high_mt.md) — Resolving atrial and ventricular cardiomyocytes (`IRX4`/`HEY2` vs. chamber myosins) and cardiac vascular beds across `10x 3' v3` + `Smart-seq2` when physiological mitochondrial RNA reaches 40%–75% of total UMIs.
- **Downstream Analysis & Reference**
  - [Downstream Scanpy & Pseudobulk Analysis](tutorials/06_custom_h5ad_and_scanpy.ipynb) — Filtering by confirmation status and `DecontX` ambient RNA, and aggregating donor-level raw integer pseudobulk matrices.
  - [CLI Reference & Three-Case Summary](chapters/07_cli_and_benchmarks.md) — Subcommand reference, exported `.obs` columns, auditable JSON schemas (`judgment_basis`, `unresolved-hypotheses.json`, `trajectory.json`), and same-snapshot comparison across the three canonical cases.

```{toctree}
:maxdepth: 2
:hidden:
:caption: Method Overview

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Installation & Interactive TUI

chapters/03_installation
chapters/04b_interactive_cli
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Three Canonical Case Studies

tutorials/04_pancreas_quickstart
tutorials/05_stage3_qc_and_boundaries
chapters/05b_case3_heart_high_mt
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: Downstream & Reference

tutorials/06_custom_h5ad_and_scanpy
chapters/07_cli_and_benchmarks
```
