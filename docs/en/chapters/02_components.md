# Chapter 2 · Three-Stage Closed-Loop Architecture & Six Bioinformatics Components

Building upon the dual scientific motivation in Chapter 1, `scVerity` integrates **Stage 0 blind intake** with the **Stage 1–3 closed-loop inference engine** across six modular bioinformatics components ([Figure 2.1](#fig-en-ch02-arch)). Throughout the entire workflow, one statistical principle is enforced: **variance stabilization and batch integration are used solely for neighborhood graph construction, whereas all differential expression, ambient RNA decontamination, and final identity decisions operate strictly on untransformed raw integer UMI counts.**

```{figure} ../_static/figures/three-stage-architecture-en.svg
:name: fig-en-ch02-arch
:width: 100%
:align: center

**Figure 2.1 · Current Three-Stage Closed-Loop Architecture of scVerity**: Starting from blind heterogeneous `.h5ad` standardization (Stage 0) and dual-channel high-recall nomination, cohorts progress through `scIB`-guarded manifold construction and donor-paired biostatistics (Stage 1), cluster- and barcode-level tentative `Cell Ontology` assignment (Stage 2), and hypothesis-driven Stage 3 review featuring 4-axis non-destructive QC, sibling contrasts, single-cell refinement, and transactional Split/Merge loops with automatic rollback.
```

---

## 2.1 Stage-by-Stage Bioinformatics Contract

| Stage | CLI Entrypoints | Inputs | Bioinformatics Methods & Responsibilities | Key Artifacts |
| :--- | :--- | :--- | :--- | :--- |
| **Stage 0 · Blind Intake** | `parse-h5ad` / `normalize-h5ad` / `admit` | Any `.h5ad` (`X`, `layers/*`, or `raw.X`; HGNC symbols or `ENSG` IDs) | Verify non-negative integer UMI matrix; map Ensembl to HGNC symbols; strip all author label columns; infer organ (`UBERON`) via parenchymal coexpression anchors and `donor/sample/batch` nesting; project to 32-hex blind barcodes. | `intake/study.json`, `admission/counts.h5ad` |
| **Prior Layer · Dual Nomination** | `Provider V3` + `KG407` | Blind integer count matrix + inferred anatomy | **Continuous manifold channel**: pretrained geodesic `P0 Provider V3` yields per-cell posteriors over 201 canonical `CL` classes; **Discrete knowledge channel**: holdout-filtered `KG407`, `cl.obo`, and `Uberon` marker profiles. | `admission/provider/bundle/`, `retrieval-profiles.json` |
| **Stage 1 · Quantify** | `describe` + `summarize` | Blind counts + donor/batch axis + dual priors | `scIB`-guarded adaptive `Harmony`; `SCTransform v2` + PCA/UMAP + multi-scale stability Leiden; raw-count `COSG` + donor-paired pseudobulk `edgeR-QLF` + `fgsea` to assemble positive/exclusionary marker evidence. | `analysis/evidence.json`, `geometry.npz`, `report.json` |
| **Stage 2 · Decide** | `decide` | `analysis/report.json` + per-barcode evidence | Synthesize cluster-level cross-donor statistics with per-cell posteriors and marker co-detection to assign tentative cluster and single-cell `CL` IDs while flagging boundary ties and rare pockets. | `analysis/decision/decision.json`, `cell-annotations.csv.gz` |
| **Stage 3 · Closed-Loop Review** | `review` (`qc` / `decontx` / `doublet` / `contrast`) | Stage 1/2 evidence axis + raw integer counts | 4-axis non-destructive QC (`3-MAD`, `DecontX`, `scDblFinder`, `UCell` stress); same-superlineage sibling contrasts; single-cell rare-subset refinement; gated local Split/Merge trials with automatic rollback. | `analysis/review/review.json`, `decision-tree.html` |
| **Audit & Delivery** | `check` + `inspect` + `export-h5ad` | Stage 1–3 outputs + original `.h5ad` | Offline dual-path cell conservation audit (`total_discrepancies == 0`); lossless 16-column `.obs` export; optional post-freeze `Cell Ontology` `is_a` evaluation. | `annotated.h5ad`, `inspection.json`, `pipeline-summary.json` |

---

## 2.2 Components 1 & 2: Blind Zero-Leakage Intake and Dual-Channel Nomination

1. **Heterogeneous `.h5ad` Standardization & Holdout Barrier**: Stage 0 automatically locates integer UMI layers (`layers/raw_umi`, `layers/counts`, or `raw.X`), normalizes Ensembl IDs to canonical HGNC symbols, **strips every author-provided annotation column**, hashes cell barcodes into a blind 32-hex axis, and excludes any publication-matched marker records during `KG407` retrieval (`author_labels_read = false`).
2. **Complementary Manifold (`P0 Provider V3`) + Ontology (`KG407` / `cl.obo`) Nomination**:
   - `P0 Provider V3` maps 28,231 human genes into a geodesic manifold covering 201 `Cell Ontology` classes, providing high-sensitivity local neighborhood nomination even for populations of 10–20 cells;
   - `KG407` and `cl.obo` contribute anatomy-aware positive markers and **exclusionary negative markers** for explicit hypothesis falsification.

---

## 2.3 Component 3: `scIB`-Guarded Integration, Multi-Scale Topology & Donor-Paired DE (Stage 1)

Unconditional batch correction frequently erases donor-asymmetric or ultra-rare cell types. As shown on real human islet data in [Figure 2.2](#fig-en-ch02-multiscale), Stage 1 protects biological structure via two mechanisms:

```{figure} ../_static/figures/tutorial_multiscale_and_scib.png
:name: fig-en-ch02-multiscale
:width: 100%
:align: center

**Figure 2.2 · Multi-Scale Leiden Topology and `scIB` Over-Correction Guard on Human Pancreatic Islets**: (A–C) Concurrent `coarser`, stability-selected (`14` clusters), and `finer` Leiden partitions on the `SCTransform v2` manifold; (D) Quantitative `--integration auto` guard: although candidate `Harmony` reduces local batch total variation (`local_tv`: `0.614 → 0.401`), it degrades worst-program biological neighborhood conservation (`worst_program_bio_delta = -0.0204`), automatically triggering `retained_baseline_overcorrection_guard` to preserve rare lineages.
```

On the stability-selected partition, Stage 1 returns to **raw integer UMI counts** to compute:
- **`COSG`** cosine-specificity marker rankings;
- **Donor-paired pseudobulk `edgeR-QLF`** quasi-likelihood $F$-tests controlling for donor main effects so single-donor artifacts cannot masquerade as lineage markers;
- **`fgsea`** pathway enrichment across cell-cycle, interferon, metabolic, and dissociation-stress modules.

---

## 2.4 Components 4 & 5: Dual-Scale Tentative Decision (Stage 2) and Closed-Loop Review (Stage 3)

Stage 2 (`decide`) aligns cluster-level donor-replicated evidence with single-cell posteriors to issue tentative `CL` calls and expose ambiguous boundaries. Stage 3 (`review`) resolves each open biological question through three controlled operations:

1. **Four-Axis Non-Destructive Stratified QC**:
   - **Within-batch `3-MAD` low-RNA retention**: flags low-UMI cells as `low_rna_outlier_retained` rather than deleting quiescent naive lymphocytes or endothelial cells;
   - **`DecontX` ambient RNA decontamination**: quantifies background cross-leakage from high-output secretory cells (`PRSS1`, `INS`, `IGKC`);
   - **Capture-channel-aware `scDblFinder`**: reports binary doublet calls only when true microfluidic capture lanes exist, gracefully degrading to `score_only` exploratory percentiles otherwise;
   - **`UCell` rank-based dissociation stress decoupling**: scores `immediate_early` (`FOS/JUN`) and `heat_shock` (`HSPA1A`) activity while testing whether stress-disjoint endogenous lineage RNA remains intact.
2. **Same-Superlineage Sibling Contrasts & Single-Cell Refinement**: Runs direct pairwise raw-count contrasts between competing sibling types (eliminating dilution from unrelated macro-lineages) and reassigns 10–30-cell rare subsets (e.g., `SOX10+` Schwann or `GHRL+` $\varepsilon$ cells) directly at single-cell resolution without shattering parent clusters.
3. **Gated Local Split & Merge Trials with Automatic Rollback**:
   - **Split gate**: requires cross-donor replication plus `AUC >= 0.70` and `>= 10 pp` detection difference on core lineage markers; single-donor or pure `FOS/JUN` stress splits are rolled back automatically;
   - **Merge gate**: requires shared `CL` identity across `>= 3` independent donors satisfying `±10 pp` two one-sided equivalence tests (TOST) with residual `AUC < 0.64`.

---

## 2.5 Component 6: Dual-Path Zero-Loss Audit and Traceable Delivery

Prior to release, `scverity check` and `inspect` reconcile cell counts independently along the **admitted working barcode axis** and **decision-tree leaf transitions** (`total_discrepancies == 0`), exporting the 16-column `annotated.h5ad` alongside the standalone interactive `decision-tree.html`.
