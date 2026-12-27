# scVerity Documentation

`scVerity` is a closed-loop cell-type annotation system for human single-cell and single-nucleus RNA-seq data. Starting from raw integer UMI count `.h5ad` files, it integrates the `scManifold` mixed-curvature product-manifold reference classifier, the `Cell Ontology` hierarchy, and cross-donor differential statistics across three iterative stages to separate cell lineage from physiological state and technical artifacts (ambient RNA, doublets, enzymatic dissociation stress, and high mitochondrial load), exporting raw-count `annotated.h5ad` alongside a complete per-cluster **AI judgment basis**, **falsifiable unresolved/transitional hypotheses**, and **chronological invocation trajectory**.

```{figure} _static/figures/annotation-inference-en.svg
:name: fig-en-overview
:width: 94%
:align: center

The `scVerity` three-stage closed-loop workflow: Stage 1 computes nuclear-normalized neighborhood graphs and cross-donor raw-count statistics to synthesize biological cluster summaries; Stage 2 issues anatomy-compatible tentative calls and escalates contested questions; Stage 3 runs non-destructive QC, sibling contrasts, and held-out-donor Split/Merge trials before freezing final calls and distilling open hypotheses.
```

## Documentation Structure (Strict Separation of Setup, Autonomous Execution, Post-Hoc Audit & Downstream Analysis)

To prevent any ambiguity about hardware requirements or about what `scVerity` executes autonomously versus post-hoc evaluation or user downstream scripts, this documentation is organized into five separate parts:

1. **Part I: Method & Architecture**
   - [Background & Motivation](chapters/01_motivation.md) — Continuous transcriptomic manifolds and discrete `Cell Ontology` modeling.
   - [Three-Stage Closed-Loop Workflow](chapters/02_components.md) — Nuclear (`non-MT`) normalization, stress deconfounding, four-axis non-destructive QC, Split/Merge loops, and the three auditable JSON artifacts.
2. **Part II: Multi-Device Environment Setup, Clean-Room Deployment & Execution Modes**
   - [Multi-Platform From-Scratch Deployment Guide](chapters/03_installation.md) — Verified zero-assumption instructions for **Windows 10/11 (WSL2 Ubuntu)**, **CPU-only machines without an NVIDIA GPU**, **macOS (Apple Silicon & Intel)**, and **headless Linux servers without `sudo`**, including persistent API setup and a real clean-room fresh-install + CPU-only end-to-end verification receipt.
   - [Batch & Interactive `scVerity TUI` Modes](chapters/04b_interactive_cli.md) — Running unattended `scverity annotate` vs. the split-pane `scVerity TUI` live progress board + Agent natural-language dialog box.
3. **Part III: Three Canonical Case Studies (Full Step-by-Step AI Summary Walkthrough + Post-Hoc Verification)**
   - [Case 1: Baron Adult Pancreatic Islets (Secretory Soup & Ultra-Rare Cell Recall)](chapters/04_case1_baron_islets.md)
   - [Case 2: Articular Meniscus (Dissociation Stress Deconfounding, Closed-Loop Split & Transitional Hypotheses)](chapters/05_case2_meniscus_stress.md)
   - [Case 3: Adult Human Heart (40%–75% High-MT Nuclear Normalization, Three Closed-Loop Splits & Chamber Resolution)](chapters/05b_case3_heart_high_mt.md)
4. **Part IV: User Downstream Analysis (Separate From `scVerity` Core Execution)**
   - [Downstream Scanpy Filtering & Pseudobulk Aggregation](tutorials/06_custom_h5ad_and_scanpy.ipynb) — Optional Python / `Scanpy` analysis performed by the user *after* `scVerity` exports `annotated.h5ad`.
5. **Part V: CLI Reference & 9-Dataset Multi-Baseline Evaluation**
   - [CLI Reference & 9-Dataset 7-Baseline Benchmark](chapters/07_cli_and_benchmarks.md) — Complete subcommand, `.obs`, and JSON schemas plus head-to-head `Cell Ontology` `is_a` evaluation across **9 public human single-cell cohorts (`897,081` cells)** against `DSH`, `SingleR`, `CellTypist`, `SCimilarity`, `CASSIA`, and `mLLMCelltype`.

```{toctree}
:maxdepth: 2
:hidden:
:caption: I. Method & Architecture

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: II. Multi-Device Setup & Modes

chapters/03_installation
chapters/04b_interactive_cli
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: III. Canonical Case Studies

chapters/04_case1_baron_islets
chapters/05_case2_meniscus_stress
chapters/05b_case3_heart_high_mt
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: IV. User Downstream Analysis

tutorials/06_custom_h5ad_and_scanpy
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: V. CLI & 9-Dataset Benchmark

chapters/07_cli_and_benchmarks
```
