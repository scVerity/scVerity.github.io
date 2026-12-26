# CLI Reference & Three-Case Summary

## Subcommand Summary

| Subcommand | Description |
| :--- | :--- |
| `scverity annotate` | **Automated end-to-end workflow**: runs blind `.h5ad` intake, nuclear-library normalization & batch integration evaluation, `scManifold` reference projection, and three-stage closed-loop annotation, exporting `annotated.h5ad`, `inspection.json` (`judgment_basis`), `unresolved-hypotheses.json`, `trajectory.json`, and `decision-tree.html` (pass `-i` for `scVerity TUI` dialog mode). |
| `scverity tui` | **Interactive Agent dialog & post-run queries**: opens the split-pane **Live Progress Board + Agent Natural-Language Dialog Box**, and provides one-line terminal commands `clusters / cluster <id> / hypotheses / trajectory / ask / resolve`. |
| `scverity parse-h5ad` / `normalize-h5ad` | Read-only inspection of `.h5ad` count layers, gene identifiers, and candidate design columns, writing a standardized `study.json`. |
| `scverity hypotheses` | Export Stage 3 unresolved or transitional-continuum hypotheses (`export`), or apply expert decisions into an immutable iteration directory (`resolve`). |
| `scverity qc` / `decontx` / `doublet` / `contrast` | Standalone within-batch `3-MAD` & high-MT nuclear-complexity checks, `--mode stress` (`UCell` dissociation stress), `DecontX` ambient RNA, `scDblFinder` doublet scoring, or pairwise raw-count contrasts. |
| `scverity inspect` / `check` / `trace` / `score` | Offline `inspection.json` generation (`judgment_basis`), dual-path cell conservation & ledger verification, `decision-tree.html` rendering, and post-freeze `Cell Ontology` `is_a` scoring. |
| `scverity export-h5ad` / `pseudobulk` | Append annotation and QC columns to an `.h5ad` copy without modifying raw counts, or aggregate `donor × cell-type` raw integer pseudobulk matrices. |
| `scverity doctor` / `assets` / `init-config` | Check Python/R dependencies, download or link Hugging Face weights and tutorial cohorts (`status / link / pull`), and save model API configuration (`-i` interactive setup). |

## Exported `.obs` Columns and Three Auditable JSON Artifacts

`scVerity` preserves the original count matrix and user metadata intact, appends 16 columns to `adata.obs`, and writes three verbatim-verifiable JSON audit files:

| Artifact / Field | Location | Description |
| :--- | :--- | :--- |
| **Multi-resolution partitions** | `adata.obs["scverity_leiden_{coarser,selected,finer}"]` | Coarse, stability-selected baseline, and fine Leiden partitions from Stage 1. |
| **Three-stage annotations** | `adata.obs["{provider_top1_cl,stage2_tentative_cl,final_reviewed_cl,final_reviewed_label,annotation_status}"]` | `scManifold` top-1 `CL`, Stage 2 tentative `CL`, Stage 3 final `CL` and canonical label, plus `confirmed` / `unresolved` status. |
| **Non-destructive QC metrics** | `adata.obs["qc_{outlier_3mad,decontx_contamination,doublet_*,technical_class}"]` | Within-batch `3-MAD` flag, `DecontX` ambient RNA fraction, `scDblFinder` doublet scores, and summary technical QC class. |
| **AI Judgment Basis** | `inspection.json` $\to$ `clusters[*].judgment_basis` | Per-cluster rationale chain from Stage 1 cross-donor summary $\to$ Stage 2 tentative call $\to$ Stage 3 Reviewer rationale & member adjudications. |
| **Unresolved Hypotheses** | `analysis/review/unresolved-hypotheses.json` | Falsifiable competing `CL` hypotheses (`H1/H2/parent`), supporting markers, and exact cell counts for transitional continua and masked states. |
| **Invocation Trajectory** | `trajectory.json` | Chronological Stage 0–3 bioinformatic steps, `Split/Merge` trial outcomes, per-request wire SHA-256 digests, `HTTP 200` status, and token accounting. |

## Same-Snapshot End-to-End Evaluation & Trajectory Summary Across the Three Canonical Cases

All three canonical cases in this tutorial were executed sequentially on the exact same frozen code snapshot (`source_immutability_verified = true`, zero preset `--study`, zero human intervention, zero dataset-specific rules) and scored post-freeze along the `Cell Ontology` `is_a` hierarchy (`equal_or_is_a_descendant`):

```{figure} ../_static/figures/tutorial_three_cases_comparison.png
:name: fig-en-ch07-three-cases
:width: 100%
:align: center

Same-snapshot three-stage progression across the three canonical cases (Baron pancreatic islets, articular meniscus, and adult human heart): (left) directional accuracy (`ACC %`); (right) appearing-truth `Macro-F1 (%)`.
```

| Canonical Case (Primary Challenge) | Working Cells (Evaluable Truth) | Clusters (`S1→S3`) | Runtime | `scManifold` Prior ACC / Macro-F1 | Stage 2 Tentative ACC / Macro-F1 | Stage 3 Final ACC / Macro-F1 | Real Trajectory & Open Hypotheses Ledger |
| :--- | ---: | :---: | ---: | :---: | :---: | :---: | :--- |
| **`baron`**<br>Pancreatic islets (secretory soup + ultra-rare cell recall) | `8,569` (`8,569`)<br>`0` deleted · diff `0` | `13 → 13` | `4.6 min`<br>(`277 s`) | `90.42% / 68.74%` | `91.50% / 73.02%` | **`95.19% / 92.69%`** | `39` steps · `15/15` HTTP 200 · `174,086` tokens · `Split 0/0, Merge 0/0` · `5` hyps (`209` cells) |
| **`meniscus`**<br>Articular meniscus (severe dissociation stress + continua) | `34,962` (`27,953`)<br>`0` deleted · diff `0` | `10 → 11` | `9.6 min`<br>(`579 s`) | `12.45% / 61.41%` | `81.98% / 73.28%` | **`86.71% / 74.36%`** | `88` steps · `38/38` HTTP 200 · `299,475` tokens · `Split 1/1, Merge 0/0` · `16` hyps (`12,472` cells) |
| **`heart`**<br>Adult human heart (40%–75% high MT + multi-platform chambers) | `25,832` (`25,832`)<br>`0` deleted · diff `0` | `16 → 19` | `34.8 min`<br>(`2088 s`) | `23.06% / 65.10%` | `45.34% / 66.98%` | **`46.33% / 70.10%`** | `125` steps · `54/54` HTTP 200 · `429,949` tokens · `Split 3/3, Merge 0/0` · `16` hyps (`8,167` cells) |
