# Three-Stage Workflow & I/O Specification

## 1. Three-Stage Closed-Loop Architecture

`scVerity` constructs local-similarity-preserving neighborhood graphs in nuclear-normalized space while executing all differential expression and QC count models on **raw integer counts**—orthogonally decoupling technical confounders across the Cartesian attribute basis space and retaining **100% of input cells**.

```{figure} ../_static/figures/three-stage-architecture-en.svg
:name: fig-en-ch02-arch
:alt: scVerity three-stage closed-loop architecture diagram
:width: 96%
:align: center

`scVerity` three-stage architecture: automated data intake and `scManifold` prior projection feed cross-donor statistical summaries (Stage 1), anatomy-compatible initial calls (Stage 2), and four-axis non-destructive QC plus Split/Merge refinement (Stage 3).
```

1. **Automated Intake & `scManifold` Prior** (Stage 0): Locates raw integer counts, maps HGNC / Ensembl gene symbols, infers tissue context and sample hierarchy (`intake/study.json`), and computes per-cell initial `Cell Ontology` prior distributions using `scManifold` (`scVerity`'s mixed-curvature product-manifold pan-organ reference classifier covering `28,231` genes and `201` canonical `Cell Ontology` classes; logged as `Provider` in CLI/JSON outputs).
2. **Nuclear-Normalized Clustering & Cross-Donor Summaries** (Stage 1): Fits `SCTransform v2` using nuclear (`non-MT`) UMI depth to prevent high-mitochondrial dilution, masks acute dissociation-stress genes from HVG selection, verifies that batch integration preserves local biological neighborhood fidelity before selecting a baseline Leiden partition, and combines query-study-excluded curated marker panels (logged as `KG`) with raw-count `COSG` (cosine marker gene specificity) and donor-paired `edgeR-QLF` / `fgsea` statistics to build cluster summaries.

```{figure} ../_static/figures/tutorial_multiscale_clustering.png
:name: fig-en-ch02-multiscale
:alt: Multi-resolution Leiden clustering (12/13/15 clusters) and batch over-correction check
:width: 98%
:align: center

Multi-resolution Leiden partitions and batch over-correction protection: coarse, baseline, and fine clusters are retained while preserving unintegrated neighborhoods whenever forced integration would degrade local biological neighborhood structure.
```

3. **Anatomy-Compatible Initial Calls** (Stage 2): Combines cross-donor marker evidence, `UBERON` anatomical tissue compatibility, and `scManifold` priors to assign initial `Cell Ontology` terms (`stage2_tentative_cl`), forwarding contested sibling subtypes, dual-program mixtures, and reference-uncovered lineages to Stage 3.
4. **Four-Axis Non-Destructive QC & Subcluster Refinement** (Stage 3):
   - **Four-axis QC vector** ($\mathcal{T}_{\mathrm{QC}}$): combines within-batch **3-MAD outlier screening** (`3-MAD`: 3 × Median Absolute Deviation across log UMI depth, log detected genes, and mitochondrial fraction, protecting high-MT parenchymal cells with intact nuclear complexity), `DecontX` (ambient RNA fraction), `scDblFinder` (doublet scoring), and `UCell` (rank-based dissociation-stress scoring);
   - **Local Split/Merge & single-cell rare recall**: splits clusters carrying mutually exclusive lineage programs when replicated across donors, and recalls embedded `< 0.2%` rare subsets at single-cell resolution;
   - **Confirmation status & transitional hypotheses**: labels verified single-lineage cells as `confirmed`, while marking genuine developmental/spatial continua (`transitional_continuum`), mitotic-masked subsets (`proliferation_state_masked`), and tied subtypes as `unresolved` with structured, anatomically compatible competing `Cell Ontology` hypotheses (`unresolved-hypotheses.json`).

---

## 2. Input Specification (`.h5ad`)

Pass a single cell-called `.h5ad` file (e.g., Cell Ranger `filtered_feature_bc_matrix`) directly—no prior normalization, HVG selection, batch integration, or clustering is needed (existing cell-type or cluster columns are automatically quarantined from inference):

| Component | Required? | Format & Auto-Detection Rules |
| :--- | :---: | :--- |
| **Raw Integer Count Matrix** | **Required** | Untransformed **non-negative integer UMI or read counts** with `>= 50` single cells and `>= 1,200` endogenous RNA genes (`adata.X`, `adata.raw.X`, or `adata.layers/*`; co-stored `ADT/HTO`, ATAC peak, or `ERCC` channels are stripped automatically; **files storing only `log1p`, CPM/TPM, Z-score floats, or back-exponentiated pseudo-counts are rejected**). |
| **Human Gene Identifiers** | **Required** | Canonical **HGNC gene symbols** (`PTPRC`, `INS`, `MYL2`) or **Ensembl Gene IDs** (`ENSG...`, automatically stripping `.version` suffixes or `GRCh38_` prefixes and mapping to HGNC symbols) in `adata.var_names` or `adata.var`. |
| **Design Metadata** (`adata.obs`) | Recommended | **No column renaming required**—5 optional tiers are auto-detected via hierarchical nesting:<br>• **Donor column** (`donor_id`): activates paired `edgeR-QLF` (`>= 3` donors) and cross-donor Split/Merge replication;<br>• **Biological specimen column** (`sample_id`): sample-level ambient checks;<br>• **Physical microfluidic capture lane** (`10x` GEM well / lane): enables calibrated binary `qc_doublet_call` in `scDblFinder` (continuous scores only when unrecorded);<br>• **Assay platform column** (stratifies UMI vs. non-UMI regimes in multi-platform cohorts);<br>• **Processing batch column** (`batch`): within-batch `3-MAD` screening and integration checks.<br>*Single-sample files without `.obs` columns run directly; column bindings can also be confirmed in plain language inside the `scVerity TUI` terminal interface.* |

---

## 3. Output Specification

| Output Artifact / Command | Contents & Downstream Usage |
| :--- | :--- |
| `annotated.h5ad` | Preserves raw integer counts, 100% of input cells, and all original `.obs`/`.var`/`.layers`/`.obsm`, appending **16 standardized columns** to `adata.obs` (plus provenance metadata in `adata.uns["scverity_export"]`):<br>• **Final identity** (3 cols): `final_reviewed_cl` (`CL:XXXXXXX`), `final_reviewed_label`, `annotation_status` (`confirmed` verified single lineage vs. `unresolved` transitional continuum/tie);<br>• **Stage provenance** (2 cols): `provider_top1_cl` (`scManifold` top-1 initial prior), `stage2_tentative_cl` (Stage 2 initial call);<br>• **Multi-scale partitions** (3 cols): `scverity_leiden_coarser`, `scverity_leiden_selected`, `scverity_leiden_finer`;<br>• **Four-axis QC** (8 cols): `qc_outlier_3mad`, `qc_decontx_contamination`, `qc_doublet_score`, `qc_doublet_percentile`, `qc_doublet_call`, `qc_doublet_status`, `qc_doublet_scope`, `qc_technical_class`. |
| `analysis/review/decision-tree.html` | Standalone interactive HTML report displaying per-cluster markers, donor concordance, QC distributions, and Split/Merge rationales. |
| `inspection.json`<br>(`scverity tui clusters / cluster <id>`) | Complete per-cluster markers, QC summaries, and verbatim `judgment_basis` (Stage 1 summary, Stage 2 initial decision, Stage 3 final rationale, and single-cell `member_adjudications`). |
| `analysis/review/unresolved-hypotheses.json`<br>(`scverity tui hypotheses`) | Structured competing `Cell Ontology` options, supporting markers, and cell counts for transitional continua and cycling subsets, ready for adjudication in `scVerity TUI`. |
| `trajectory.json`<br>(`scverity tui trajectory`) | Chronological record of all Stage 0–3 bioinformatics steps, `Split/Merge` trial counts, and model request ledgers. |
