# CLI Reference & 9-Dataset Multi-Baseline Benchmark

## 1. Subcommand Summary (Separated by Role)

| Subcommand | Role Category | Description |
| :--- | :--- | :--- |
| `scverity annotate` | Autonomous Run | **End-to-end unattended workflow**: blind `.h5ad` intake, nuclear-library normalization & batch guard, `scManifold` reference projection, and three-stage closed-loop annotation, writing `annotated.h5ad`, `inspection.json`, `unresolved-hypotheses.json`, `trajectory.json`, and `decision-tree.html` (pass `-i` for `scVerity TUI`). |
| `scverity tui` | Interactive / Query | **Split-pane live progress board + Agent natural-language dialog box**; also provides one-line queries `clusters / cluster <id> / hypotheses / trajectory / ask / resolve`. |
| `scverity parse-h5ad` / `normalize-h5ad` / `h5ad` | Stepwise Run | Inspect `.h5ad` count layers and `.obs` design columns, write `study.json`, and run Stages 1–3 with an explicit `--study`. |
| `scverity hypotheses` | Expert Iteration | Export Stage 3 unresolved/transitional hypotheses (`export`) or apply expert decisions into an immutable iteration directory (`resolve`). |
| `scverity qc` / `decontx` / `doublet` / `contrast` | Targeted Diagnostics | Standalone within-batch `3-MAD`, `--mode stress` (`UCell`), `DecontX`, `scDblFinder`, or pairwise raw-count differential contrasts. |
| `scverity check` / `inspect` / `trace` / `score` | **Post-Hoc Audit** | Offline post-freeze verification of dual-path cell conservation & HTTP ledgers (`check`), three-stage `judgment_basis` extraction (`inspect`), HTML tree rendering (`trace`), and `Cell Ontology` `is_a` evaluation against external `reference.tsv` (`score`). |
| `scverity export-h5ad` / `pseudobulk` | **Downstream Handoff** | Append annotation/QC columns to an `.h5ad` copy without altering raw counts, or aggregate `donor × cell-type` raw integer pseudobulk matrices. |
| `scverity doctor` / `assets` / `init-config` | Deployment & Setup | Verify Python/R packages and GPU/CPU device, download or link Hugging Face weights/cohorts, and save persistent API config (`-i`). |

---

## 2. Exported `.obs` Columns and Three Auditable JSON Artifacts

| Artifact / Field | Location | Description |
| :--- | :--- | :--- |
| **Multi-resolution partitions** | `adata.obs["scverity_leiden_{coarser,selected,finer}"]` | Coarse, stability-selected baseline, and fine Leiden partitions from Stage 1. |
| **Three-stage annotations** | `adata.obs["{provider_top1_cl,stage2_tentative_cl,final_reviewed_cl,final_reviewed_label,annotation_status}"]` | `scManifold` top-1 `CL`, Stage 2 tentative `CL`, Stage 3 final `CL` and canonical label, plus `confirmed` / `unresolved` status. |
| **Non-destructive QC metrics** | `adata.obs["qc_{outlier_3mad,decontx_contamination,doublet_*,technical_class}"]` | Within-batch `3-MAD` flag, `DecontX` ambient RNA fraction, `scDblFinder` doublet scores, and summary technical QC class. |
| **AI Judgment Basis** | `inspection.json` $\to$ `clusters[*].judgment_basis` | Complete per-cluster Stage 1 summary $\to$ Stage 2 tentative rationale $\to$ Stage 3 Reviewer rationale & member adjudications. |
| **Unresolved Hypotheses** | `analysis/review/unresolved-hypotheses.json` | Falsifiable competing `CL` hypotheses (`H1/H2/parent`), supporting markers, and exact cell counts for transitional continua and masked states. |
| **Invocation Trajectory** | `trajectory.json` | Chronological Stage 0–3 bioinformatic steps, `Split/Merge` trial outcomes, per-request wire SHA-256 digests, `HTTP 200` status, and token accounting. |

---

## 3. Evaluation Across 9 Public Human Single-Cell Datasets vs. 7 Baseline Methods (897,081 Cells)

We benchmarked unattended zero-preset `scVerity` across **9 public human single-cell cohorts** spanning large tumor-infiltrating T-cell atlases, lymphoid organs, mucosal epithelia, developing thymus, and severely dissociation-stressed fibrocartilage (**`897,081`** working cells; **`890,072`** cells with single-lineage `Cell Ontology` ground truth; all hosted on [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets)). Every method was scored offline on the exact same frozen `cl.obo` DAG via `score_ontology.py` (**exact matches and valid `is_a` descendants count as correct; overly general ancestors and cross-branch predictions count as errors**; cells formatted as **`Directional ACC (%) / Appearing-Class Macro-F1 (%)`**) against **7 external baseline methods**:

- **Same-LLM Bioinformatics Agent Baseline**: **`DSH` (`DeepSeek-V4.1-Flash` + open-source single-cell annotation bioinformatics skill)** (uses the exact same underlying LLM as `scVerity`; `scVerity` finishes the 8-cohort suite in `3.21 h` vs. `9.19 h` and `52.56M` tokens for `DSH`—a **`2.87×` speedup**);
- **Classical Reference Mapping Baselines**: **`SingleR (official)`** (organ-matched reference) and **`SingleR (shared)`** (cross-organ reference);
- **Supervised & Single-Cell Foundation Model Baselines**: **`CellTypist (shared)`** and **`SCimilarity (v1.1)`**;
- **Multi-Agent & Multi-LLM Consensus Baselines**: **`CASSIA (v1.4.0)`** and **`mLLMCelltype (v2.0.8)`**.

```{figure} ../_static/figures/tutorial_nine_cohorts_baselines.png
:name: fig-en-ch07-nine-baselines
:width: 100%
:align: center

Multi-baseline `Cell Ontology` evaluation across 9 public human single-cell cohorts (897,081 cells): (left) per-dataset appearing-class `Macro-F1 (%)`; (right) 9-dataset equal-weighted mean directional `ACC (%)` and `Macro-F1 (%)` across 7 external baselines and `scVerity` Stages 1–3.
```

| Dataset | Tissue / Cohort | Working (Evaluable) | `scVerity` Stage 1 (Prior) | `scVerity` Stage 2 (Initial) | **`scVerity` Stage 3 (Final)** | `DSH` (V4.1-Flash) | `SingleR` (official) | `SingleR` (shared) | `CellTypist` | `SCimilarity` v1.1 | `CASSIA` v1.4.0 | `mLLMCelltype` v2.0.8 |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `gse156728` | Pan-cancer T cells | 368,852 | 62.97 / 44.48 | 64.08 / 47.62 | **65.02 / 58.16** | 42.48 / 32.77 | 32.29 / 29.61 | 21.89 / 21.22 | 19.22 / 13.88 | 10.84 / 15.89 | 19.47 / 11.16 | 16.89 / 12.45 |
| `gse179994` | NSCLC T cells | 118,362 | 69.36 / 40.41 | 72.68 / 45.83 | **75.94 / 62.67** | 67.00 / 43.16 | 52.43 / 30.51 | 43.94 / 23.85 | 44.75 / 21.59 | 33.53 / 17.02 | 49.63 / 22.00 | 43.30 / 24.10 |
| `spleen` | Adult spleen | 105,038 | 64.27 / 65.57 | 63.50 / 66.35 | **70.74 / 71.38** | 62.28 / 56.80 | 38.31 / 37.45 | 36.72 / 51.35 | 26.00 / 36.40 | 65.04 / 65.91 | 30.31 / 28.14 | 17.67 / 19.01 |
| `small_intestine` | Small intestine | 89,849 | 69.06 / 72.51 | 70.31 / 74.93 | **70.56 / 75.96** | 59.61 / 64.52 | 54.78 / 53.68 | 45.26 / 49.73 | 60.81 / 61.90 | 56.28 / 50.69 | 61.83 / 46.80 | 61.27 / 38.49 |
| `prostate_apostolov_2024` | Prostate | 68,233 | 63.54 / 64.59 | 65.55 / 65.07 | **74.20 / 77.98** | 62.83 / 62.93 | 45.84 / 33.44 | 35.18 / 42.73 | 47.01 / 53.69 | 37.09 / 45.56 | 34.16 / 35.54 | 37.19 / 35.04 |
| `lung` | Adult lung | 65,847 | 79.39 / 63.06 | 79.46 / 62.54 | **82.44 / 69.11** | 68.00 / 37.37 | 75.98 / 48.67 | 69.55 / 52.44 | 71.49 / 37.87 | 69.88 / 48.84 | 70.08 / 33.86 | 66.09 / 32.01 |
| `gse249684_thymus` | Thymus development | 37,369 | 7.24 / 17.91 | 7.35 / 18.18 | **57.40 / 48.73** | 29.57 / 34.33 | 7.74 / 13.02 | 4.11 / 13.03 | 3.85 / 12.79 | 5.22 / 4.91 | 7.11 / 16.73 | 7.11 / 16.73 |
| `baron` | Pancreatic islets | 8,569 | 90.42 / 68.74 | 91.50 / 73.00 | 95.05 / 92.55 | **96.67 / 96.57** | 90.77 / 72.85 | 85.46 / 62.88 | 91.35 / 56.12 | 75.43 / 56.95 | 86.98 / 60.92 | 47.42 / 43.57 |
| `meniscus` | Articular meniscus | 34,962 (27,953) | 12.45 / 61.41 | 83.56 / 73.50 | **87.21 / 74.64** | 81.40 / 48.91 | 41.75 / 27.04 | 9.10 / 43.36 | 13.19 / 46.50 | 2.63 / 37.35 | 73.39 / 35.36 | 51.87 / 21.33 |
| **All-9 Equal Mean** | **All-9 Equal-Weighted Mean** | **897,081 (890,072)** | 57.63 / 55.41 | 66.44 / 58.56 | **75.40 / 70.13** | 63.32 / 53.04 | 48.88 / 38.47 | 39.02 / 40.07 | 41.96 / 37.86 | 39.55 / 38.13 | 48.11 / 32.28 | 38.75 / 26.97 |
| **All-9 Cell-Weighted Mean** | **All-9 Cell-Weighted Mean** | **897,081 (890,072)** | 62.18 / 51.82 | 65.53 / 54.61 | **70.37 / 64.90** | 54.46 / 44.03 | 42.05 / 34.43 | 32.94 / 32.71 | 33.47 / 28.62 | 31.35 / 30.78 | 35.73 / 23.22 | 31.15 / 21.34 |
| **Main8 Equal Mean** | **8-Cohort Equal-Weighted Mean** | **862,119** | 63.28 / 54.66 | 64.31 / 56.69 | **73.92 / 69.57** | 61.06 / 53.56 | 49.77 / 39.90 | 42.76 / 39.65 | 45.56 / 36.78 | 44.17 / 38.22 | 44.94 / 31.89 | 37.11 / 27.67 |
| **Main8 Cell-Weighted Mean** | **8-Cohort Cell-Weighted Mean** | **862,119** | 63.80 / 51.51 | 64.95 / 54.00 | **69.82 / 64.58** | 53.58 / 43.87 | 42.06 / 34.67 | 33.71 / 32.37 | 34.13 / 28.04 | 32.28 / 30.56 | 34.51 / 22.83 | 30.48 / 21.34 |

> **Key Takeaways**: Across all 9 datasets (`897,081` cells), `scVerity` Stage 3 reaches **`75.40%` equal-weighted directional ACC / `70.13%` equal-weighted Macro-F1** (cell-weighted **`70.37% / 64.90%`**), outperforming the same-LLM agent baseline `DSH` (`63.32% / 53.04%`) by **`+12.08 pp` ACC and `+17.09 pp` Macro-F1**, and surpassing `SingleR (official)`, `SingleR (shared)`, `CellTypist`, `SCimilarity v1.1`, `CASSIA v1.4.0`, and `mLLMCelltype v2.0.8` by **`+26.52` to `+36.65 pp` ACC** and **`+30.06` to `+43.16 pp` Macro-F1**, ranking first on `8 / 9` cohorts.

---

## 4. Same-Snapshot Summary of the Three Canonical Case Studies in Part III

In Part III, we walk step-by-step through the untruncated AI summaries, closed-loop Split trials, post-hoc checks, and trajectories of three canonical cases executed sequentially on the frozen snapshot `three-showcase-cases-20261226T223636Z`—covering **secretory soup & ultra-rare cell recall (`baron`)**, **enzymatic dissociation stress & transitional continua (`meniscus`)**, and **40%–75% high mitochondrial load & multi-platform chamber resolution (`heart`)**:

```{figure} ../_static/figures/tutorial_three_cases_comparison.png
:name: fig-en-ch07-three-cases
:width: 100%
:align: center

Same-snapshot three-stage progression across the three canonical Part III case studies (`Baron`, `Meniscus`, and `Heart`).
```

| Part III Case Study | Working (Evaluable) | Clusters (`S1→S3`) | Runtime | `scManifold` Prior | Stage 2 Tentative | Stage 3 Final | Trajectory & Open Hypotheses Ledger |
| :--- | ---: | :---: | ---: | :---: | :---: | :---: | :--- |
| **`baron`** (Case 1) | `8,569` (`8,569`) | `13 → 13` | `4.6 min` | `90.42% / 68.74%` | `91.50% / 73.02%` | **`95.19% / 92.69%`** | `39` steps · `15/15` HTTP 200 · `Split 0/0, Merge 0/0` · `5` hyps (`209` cells) |
| **`meniscus`** (Case 2) | `34,962` (`27,953`) | `10 → 11` | `9.6 min` | `12.45% / 61.41%` | `81.98% / 73.28%` | **`86.71% / 74.36%`** | `88` steps · `38/38` HTTP 200 · `Split 1/1, Merge 0/0` · `16` hyps (`12,472` cells) |
| **`heart`** (Case 3) | `25,832` (`25,832`) | `16 → 19` | `34.8 min` | `23.06% / 65.10%` | `45.34% / 66.98%` | **`46.33% / 70.10%`** | `125` steps · `54/54` HTTP 200 · `Split 3/3, Merge 0/0` · `16` hyps (`8,167` cells) |
