# Chapter 7 · CLI Reference, Output Schema, and 862k-Cell Multi-Cohort Benchmarks

This chapter documents the complete `scverity` CLI subcommand contract, the 16 standardized `.obs` columns written to `annotated.h5ad`, and zero-preset end-to-end benchmarks across **8 human single-cell cohorts totaling 862,119 working cells**.

```{figure} ../_static/figures/tutorial_main8_benchmark.png
:name: fig-en-ch07-benchmark
:width: 100%
:align: center

**Figure 7.1 · Zero-Preset End-to-End `Cell Ontology` Benchmark Across 8 Human Cohorts (862,119 Cells)**: (A) Per-cohort frozen Macro-F1 progression from pretrained geodesic manifold prior (`P0 Provider V3`) → dual-scale tentative decision (`Stage 2`) → closed-loop review (`Stage 3`), annotated with net Macro-F1 gains (`pp`); (B) Equal-weighted Main8 Ontology ACC and Macro-F1 summary, outperforming a same-LLM script-writing Agent baseline (9.19 h runtime) by **+12.14 pp ACC** and **+12.68 pp Macro-F1** with zero dual-path cell discrepancies.
```

---

## 7.1 Complete `scverity` CLI Subcommand Reference

| Category | Subcommand | Responsibility |
| :--- | :--- | :--- |
| **End-to-End Pipelines** | **`scverity annotate`** | **Zero-intervention single-command pipeline**: non-standard `.h5ad` → Stage 0 blind standardization → `scIB`-guarded integration → `P0 Provider V3` → Stage 1–3 closed loop → dual-path audit & `annotated.h5ad` export (with optional post-freeze `--reference` scoring). |
| **End-to-End Pipelines** | **`scverity h5ad`** / **`run`** | `h5ad` accepts an explicit human-reviewed `--study study.json`; `run` executes Stages 1–3 from an admitted `case.json`. |
| **Stage 0 Intake** | **`parse-h5ad`** / **`normalize-h5ad`** / **`admit`** | Auto-detect integer UMI layers, gene namespaces, anatomy (`UBERON`), and sample/donor/batch nesting; emit standardized `study.json` and blind count packages. |
| **Stage & QC Modules** | **`describe`** / **`summarize`** / **`decide`** / **`review`** | Modular execution of Stage 1 geometry & donor-paired DE, hypothesis summarization, Stage 2 tentative decision, and Stage 3 closed-loop review. |
| **Stage & QC Modules** | **`qc`** / **`decontx`** / **`doublet`** / **`contrast`** | Standalone stratified MAD outlier screening, `--mode stress` (`UCell` dissociation stress decoupling), `DecontX` ambient RNA estimation, `scDblFinder` scoring, or exact pairwise raw-count contrasts. |
| **Offline Audit & Export** | **`inspect`** / **`check`** / **`trace`** / **`score`** | **Zero network calls**: read-only cluster evidence query, protocol & dual-path conservation audit, `decision-tree.html` reconstruction, and frozen `Cell Ontology` `is_a` scoring. |
| **Offline Audit & Export** | **`export-h5ad`** / **`pseudobulk`** | Losslessly write 16 annotation/QC columns into an `.h5ad` copy, or aggregate raw integer UMI pseudobulk profiles by reviewed identity and donor stratum. |
| **Runtime & Assets** | **`doctor`** / **`assets`** / **`init-config`** | Full-stack health checks, Hugging Face asset management (`status/link/pull`), and LLM config generation. |

---

## 7.2 Standardized 16-Column `annotated.h5ad` `.obs` Schema

`scVerity` preserves the original count matrix untouched and appends 16 standardized `.obs` columns:

| Group | Column Names | Bioinformatics Definition |
| :--- | :--- | :--- |
| **Multi-Scale Topology (3)** | `scverity_leiden_coarser`<br>`scverity_leiden_selected`<br>`scverity_leiden_finer` | Coarse, stability-selected anchor, and fine Leiden cluster assignments from Stage 1 multi-resolution scanning. |
| **3-Stage Identity Trajectory (5)** | `provider_top1_cl`<br>`stage2_tentative_cl`<br>`final_reviewed_cl`<br>`final_reviewed_label`<br>`annotation_status` | Pretrained `P0 Provider V3` top-1 `CL`, Stage 2 tentative `CL`, Stage 3 reviewed `CL` ID & human-readable label, and confirmation status (`confirmed` / `unresolved`). |
| **4-Axis Non-Destructive QC (8)** | `qc_outlier_3mad`<br>`qc_decontx_contamination`<br>`qc_doublet_score`<br>`qc_doublet_percentile`<br>`qc_doublet_call`<br>`qc_doublet_status`<br>`qc_doublet_scope`<br>`qc_technical_class` | Within-batch `3-MAD` flag, `DecontX` ambient RNA fraction (`0–1`), `scDblFinder` score/percentile/call/status (`observed` vs `score_only` when physical capture lanes are absent)/scope, and composite technical class (`clean_retained`, `ambient_rna_elevated`, `low_rna_outlier_retained`). |

---

## 7.3 Zero-Preset Benchmark Table Across 8 Human Cohorts (862,119 Cells)

All scores follow the frozen directional `Cell Ontology` (`cl.obo`) rule: predictions matching ground truth (`EXACT`) or refining along `is_a` descendants (`REFINEMENT`) count as correct, whereas ancestor generalizations (`OVER_GENERAL`) and wrong branches (`WRONG`) count as errors. Every cohort was executed via the identical zero-preset command (`dual_path_discrepancies = 0` across 8/8 cohorts):

| Cohort | Blindly Inferred Tissue | Working Cells | Clusters (`S1→S3`) | `P0 Provider` ACC / Macro-F1 | `Stage 2` ACC / Macro-F1 | `Stage 3` ACC / Macro-F1 | `Stage 3` Net Macro-F1 Gain |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: | :---: |
| **`baron`** (Adult Pancreatic Islets) | `pancreas` | 8,569 | `14 → 14` | 90.94% / 70.31% | 92.24% / 74.51% | **95.15% / 93.37%** | **+23.06 pp** |
| **`gse249684_thymus`** (Human Thymus) | `thymus` | 37,369 | `13 → 15` | 7.47% / 18.14% | 7.45% / 17.99% | **63.83% / 49.30%** | **+31.17 pp** |
| **`lung`** (Human Lung Atlas) | `lung` | 65,847 | `16 → 17` | 79.07% / 61.49% | 75.70% / 59.53% | **81.56% / 67.61%** | **+6.13 pp** |
| **`prostate_apostolov_2024`** (Prostate) | `prostate gland` | 68,233 | `9 → 11` | 63.86% / 64.99% | 64.19% / 63.98% | **71.02% / 74.23%** | **+9.24 pp** |
| **`small_intestine`** (Intestinal Mucosa) | `small intestine` | 89,849 | `25 → 24` | 68.81% / 71.93% | 70.39% / 74.74% | **70.98% / 75.88%** | **+3.95 pp** |
| **`spleen`** (Human Spleen) | `spleen` | 105,038 | `31 → 32` | 64.61% / 65.15% | 64.73% / 65.10% | **71.24% / 71.12%** | **+5.97 pp** |
| **`gse179994`** (NSCLC T-Cell Cohort) | `human primary tissue` | 118,362 | `11 → 13` | 68.91% / 40.15% | 69.22% / 38.27% | **69.54% / 43.47%** | **+3.32 pp** |
| **`gse156728`** (Pan-Cancer T-Cell Atlas) | `multi-organ` | 368,852 | `34 → 43` | 62.75% / 44.73% | 61.56% / 46.36% | **62.32% / 54.97%** | **+10.24 pp** |
| **Main8 Equal-Weighted Mean** | **8 Human Cohorts** | **862,119** | — | **63.30% / 54.61%** | **63.19% / 55.06%** | **73.20% / 66.24%** | **+11.63 pp** |
