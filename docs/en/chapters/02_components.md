# Input/Output Specification & Three-Stage Workflow

## 1. Input Specification (`.h5ad`)

`scVerity` accepts a single standard `AnnData` (`.h5ad`) file directly—**no prior normalization, HVG selection, batch integration, dimensionality reduction, or clustering is needed** (any pre-existing cell-type label columns are automatically quarantined from inference):

| Input Component | Required? | Bioinformatics Specification & Auto-Detection |
| :--- | :---: | :--- |
| **Raw Integer Count Matrix** | **Required** | Untransformed **non-negative integer UMI counts** (droplet/microwell/split-pool assays) or **gene-level integer read counts** (`Smart-seq2`), with `>= 50` cells and transcriptome-wide coverage (`>= 1,200` endogenous RNA genes). Can reside in `adata.X`, `adata.raw.X`, or any `adata.layers["counts" / "raw_counts" / ...]` layer; Stage 0 automatically locates integer counts and strips co-stored `ADT/HTO`, ATAC peak, or `ERCC` features. |
| **Human Gene Identifiers (`adata.var`)** | **Required** | Canonical **HGNC gene symbols** (e.g., `PTPRC`, `EPCAM`, `MYL2`) or **Ensembl Gene IDs** (`ENSG00000167286`, automatically stripping `.version` suffixes or `GRCh38_` genome prefixes and mapping losslessly to HGNC symbols) in `adata.var_names` or `adata.var["feature_name" / "gene_symbol"]`. |
| **Cell-Level Design Metadata (`adata.obs`)** | Recommended | Automatically mapped via nesting analysis (`capture ⊂ sample ⊂ donor`) into 5 standardized design roles:<br>• **`donor` (subject / patient)**: activates donor-paired `edgeR-QLF` (`>= 3` donors), cross-donor Split/Merge replication checks, and downstream pseudobulk;<br>• **`sample` (biological specimen / biopsy)**: used for sample-scoped contamination and exploratory stratification;<br>• **`capture` (physical microfluidic `10x` lane / GEM well)**: enables calibrated binary `qc_doublet_call` in `scDblFinder` (when absent, continuous scores are reported as `score_only` without fabricating binary calls);<br>• **`panel` (assay chemistry stratum)**: stratifies UMI vs. non-UMI chemistries in multi-platform cohorts (e.g., `10x` + `Smart-seq2`);<br>• **`author_batch` (processing batch)**: used for within-batch `3-MAD` screening and over-correction-guarded integration.<br>*(Single-sample files without `.obs` columns run directly; pre-existing `cell_type`/`cluster` columns are automatically blind-locked.)* |

---

## 2. Three-Stage Closed-Loop Workflow

Because hard global UMI, stress, or mitochondrial filtering before knowing cell identity easily discards quiescent lymphocytes, dissociation-stressed chondrocytes, or healthy cardiomyocytes, `scVerity` builds neighborhood graphs in nuclear-normalized space while executing all differential expression and QC tests on **raw integer counts**, retaining **100% of input cells**.

```{figure} ../_static/figures/three-stage-architecture-en.svg
:name: fig-en-ch02-arch
:width: 96%
:align: center

`scVerity` three-stage architecture: after `.h5ad` count verification and `scManifold` reference projection, clusters progress through cross-donor statistical summaries (Stage 1), anatomy-compatible initial `Cell Ontology` calls (Stage 2), and four-axis non-destructive QC, sibling contrasts, and local Split/Merge refinement (Stage 3).
```

1. **Automated Intake & Reference Prior (Stage 0)**: Validates raw integer counts and HGNC/Ensembl symbols, infers tissue context, assay platform, and donor/batch hierarchy from parenchymal co-expression anchors and `.obs` structure, and computes single-cell `Cell Ontology` priors with `scManifold`.
2. **Nuclear-Normalized Clustering & Cross-Donor Summaries (Stage 1)**: Fits `SCTransform v2` using nuclear (`non-MT`) UMI depth to eliminate high-mitochondrial dilution, masks acute dissociation-stress genes from HVG competition, guards against batch over-correction, selects a stability-verified baseline Leiden partition, and computes raw-count `COSG` markers plus donor-paired `edgeR-QLF` / `fgsea` statistics to synthesize cluster evidence summaries.

```{figure} ../_static/figures/tutorial_multiscale_and_scib.png
:name: fig-en-ch02-multiscale
:width: 98%
:align: center

Multi-resolution Leiden clustering and batch over-correction guard: coarse, baseline, and fine partitions are preserved while avoiding batch distortion of rare biological subpopulations.
```

3. **Anatomy-Compatible Initial Decisions (Stage 2)**: Combines cross-donor marker evidence, anatomical tissue scope, and manifold priors to assign initial `Cell Ontology` terms (`stage2_tentative_cl`), forwarding contested sibling subtypes, co-expression mixtures, and reference-uncovered lineages to Stage 3.
4. **Four-Axis Non-Destructive QC, Subcluster Refinement & Continua (Stage 3)**:
   - **Four-axis biological QC**: integrates within-batch `3-MAD` (protecting high-MT parenchymal cells with intact nuclear gene complexity), `DecontX` ambient RNA checks, `scDblFinder` doublet scoring, and `UCell` stress scoring;
   - **Local Split/Merge & single-cell rare recall**: splits clusters carrying mutually exclusive lineage programs when replicated across donors, and recalls embedded `< 0.2%` rare cells at single-cell resolution;
   - **Transitional hypotheses**: flags genuine developmental/mural/myeloid continua and mitotic-masked cells as `annotation_status = "unresolved"` with structured competing `Cell Ontology` hypotheses.

---

## 3. Output Specification

Every completed run directory contains a lossless annotated `.h5ad` file alongside interactive and machine-readable biological reports:

| Output Artifact / Command | Contents & Downstream Usage |
| :--- | :--- |
| **`annotated.h5ad`** | **Preserves raw integer counts, 100% of input cells, and all original `.obs`/`.var`/`.layers`/`.obsm` intact**, adding **16 standardized columns** to `adata.obs` (plus provenance and transitional-phenotype metadata in `adata.uns["scverity_export"]`):<br>• **Final identity (3 cols)**: `final_reviewed_cl` (`CL:XXXXXXX`), `final_reviewed_label` (canonical name), `annotation_status` (`confirmed` single lineage vs. `unresolved` transitional continuum/tie);<br>• **Stage provenance (2 cols)**: `provider_top1_cl` (`scManifold` prior), `stage2_tentative_cl` (Stage 2 initial call);<br>• **Initial multi-scale partitions (3 cols)**: `scverity_leiden_coarser`, `scverity_leiden_selected`, `scverity_leiden_finer`;<br>• **Single-cell QC readouts (8 cols)**: `qc_outlier_3mad`, `qc_decontx_contamination`, `qc_doublet_score`, `qc_doublet_percentile`, `qc_doublet_call` (boolean when physical `capture` is verified, `NA` otherwise), `qc_doublet_status` (`observed` / `score_only` / `unavailable`), `qc_doublet_scope`, `qc_technical_class`. |
| **`analysis/review/decision-tree.html`** | Standalone interactive HTML report displaying per-cluster markers, donor concordance, QC distributions, and Split/Merge rationales. |
| **`inspection.json`**<br>(`scverity tui clusters / cluster <id>`) | Complete per-cluster Stage 1 summary $\to$ Stage 2 initial call $\to$ Stage 3 final rationale and within-cluster single-cell refinements. |
| **`analysis/review/unresolved-hypotheses.json`**<br>(`scverity tui hypotheses`) | Competing `Cell Ontology` options, supporting exclusionary markers, and cell counts for transitional continua and cycling subsets, ready for `scVerity TUI` adjudication or `scverity pseudobulk` aggregation. |
