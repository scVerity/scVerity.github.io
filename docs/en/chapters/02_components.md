# Three-Stage Workflow & Data Schema

## 1. Three-Stage Annotation Workflow

`scVerity` constructs local cell-to-cell neighborhood graphs in a confounder-adjusted feature space while performing all differential marker statistics and QC modeling directly on **raw non-negative integer counts**. Throughout annotation, `scVerity` applies soft cell-level QC flagging rather than hard cell filtering, ensuring that `annotated.h5ad` remains aligned cell-for-cell with the input `.h5ad`.

```{figure} ../_static/figures/three-stage-architecture-en.svg
:name: fig-en-ch02-arch
:alt: scVerity three-stage annotation workflow diagram
:width: 96%
:align: center

`scVerity` three-stage workflow: input validation and pan-organ reference projection feed neighborhood graph construction and cross-donor marker statistics (Stage 1), anatomy-compatible initial Cell Ontology annotation (Stage 2), and cell-level QC evaluation with iterative cluster refinement (Stage 3).
```

- **Input validation and reference projection**: Locates the raw integer count layer in `.h5ad`, maps Ensembl IDs or legacy aliases to canonical human HGNC symbols, detects sampled tissue context and experimental design columns (donor, sample, microfluidic capture channel, batch), and computes per-cell reference priors with the pretrained pan-organ classifier `scManifold`.
- **Stage 1 (Multi-scale neighborhood graph and cross-donor marker summary)**: Builds a local kNN graph controlling for high mitochondrial RNA dilution and acute dissociation stress, stores coarse, baseline (`selected`), and fine Leiden partitions simultaneously (Figure 2), and computes cross-donor marker specificity and cellular state scores on raw integer counts.

```{figure} ../_static/figures/tutorial_multiscale_clustering.png
:name: fig-en-ch02-multiscale
:alt: Multi-resolution Leiden clustering (coarse, selected baseline, and fine partitions) on UMAP
:width: 96%
:align: center

Multi-resolution Leiden partitions: coarse, stability-plateau baseline (`selected`), and fine cluster assignments are saved together in `annotated.h5ad` for subtype boundary checks and downstream multi-scale analyses.
```

- **Stage 2 (Anatomy-compatible initial ontology annotation)**: Combines cross-donor marker specificity, UBERON anatomical compatibility constraints, and reference manifold priors to assign initial Cell Ontology terms, flagging clusters with ambiguous sibling subtypes, mixed lineage programs, or out-of-reference cell types for Stage 3 refinement.
- **Stage 3 (Cell-level QC evaluation and iterative cluster refinement)**:
  - *Cell-level QC flagging*: combines within-batch library-depth and mitochondrial outlier screening (3-MAD, incorporating nuclear gene complexity so intact high-mitochondrial parenchymal cells are distinguished from lysed droplets), DecontX ambient RNA estimation, scDblFinder doublet scoring, and UCell dissociation-stress scoring;
  - *Iterative subclustering/merging and within-cluster rare subset resolution*: performs local subclustering on mixed clusters or merging on over-fragmented clusters when verified on raw counts across donors, and detects rare subpopulations embedded inside larger clusters at single-cell resolution;
  - *Confirmation status and candidate hypotheses*: labels verified single-lineage cells as `"confirmed"`, while marking continuous developmental or spatial gradients (`transitional_continuum`), mitotic-masked subsets (`proliferation_state_masked`), and unresolved sibling boundaries as `"unresolved"` with structured competing Cell Ontology hypotheses.

---

## 2. Input `.h5ad` Specification

Pass a single cell-called `.h5ad` file (such as a Cell Ranger `filtered_feature_bc_matrix`) directly. Prior normalization, highly variable gene selection, batch integration, or clustering is unnecessary, and any pre-existing cell-type or cluster columns in `adata.obs` are isolated from inference:

| Input Element | Required | Format and Automatic Handling |
| :--- | :---: | :--- |
| **Raw integer count matrix** | **Required** | Untransformed **non-negative integer UMI or read counts** stored in `adata.X`, `adata.raw.X`, or `adata.layers/*` (co-stored ADT/HTO, ATAC peak, or ERCC features are separated automatically; files containing only `log1p`, CPM/TPM, or Z-score floats are rejected). |
| **Human gene identifiers** | **Required** | Human **HGNC gene symbols** (e.g., *PTPRC*, *INS*, *MYL2*) or **Ensembl gene IDs** (`ENSG...`, with version suffixes stripped and mapped to HGNC symbols) in `adata.var_names` or an `adata.var` column. |
| **Study design metadata** (`adata.obs`) | Recommended | No fixed column names are required; donor (`donor_id`), sample (`sample_id`), microfluidic capture lane, assay chemistry, and batch columns are detected automatically. Single-sample files without extra `.obs` columns run directly, and metadata can also be confirmed interactively in `scVerity TUI`. |

---

## 3. Output Artifacts and `adata.obs` Schema

Completed runs write the following files under `--output` and can be inspected from the CLI:

| Artifact / Command | Contents and Downstream Role |
| :--- | :--- |
| `annotated.h5ad` | Retains the input count matrix, all cells, and existing `.obs` / `.var` / `.layers` / `.obsm` entries while appending 16 standardized annotation, clustering, and QC columns to `adata.obs` (detailed below). |
| `analysis/review/decision-tree.html` | Standalone interactive HTML report showing per-cluster marker specificity, cross-donor concordance, QC distributions, and local subclustering/merging rationales. |
| `scverity tui clusters` | Prints the cluster summary table (cell counts, confirmation status, final Cell Ontology labels/IDs, and top 5 specific markers) in the terminal. |
| `analysis/review/unresolved-hypotheses.json`<br>(`scverity tui hypotheses`) | Lists competing Cell Ontology candidates, supporting marker genes, and cell counts for transitional continua, cycling subsets, and boundary disputes for review in `scVerity TUI`. |

### Standardized `adata.obs` Columns in `annotated.h5ad`

| `adata.obs` Column | Type | Biological and QC Meaning |
| :--- | :--- | :--- |
| `final_reviewed_cl` | `string` | Final per-cell Cell Ontology identifier after Stage 3 review (e.g., `CL:0000169`). |
| `final_reviewed_label` | `string` | Canonical Cell Ontology term name corresponding to `final_reviewed_cl` (e.g., `type B pancreatic cell`). |
| `annotation_status` | `string` | Confirmation status: `confirmed` (verified single lineage), `unresolved` (transitional continuum, cell-cycle masked, or boundary tie), or `excluded` (non-human cells automatically excluded from chimeric PDX samples). |
| `scverity_leiden_coarser` | `string` | Coarse-resolution Leiden cluster assignment. |
| `scverity_leiden_selected` | `string` | Baseline stability-plateau initial Leiden cluster assignment. |
| `scverity_leiden_finer` | `string` | Fine-resolution Leiden cluster assignment. |
| `qc_outlier_3mad` | `boolean` | Within-batch stratified 3-MAD outlier flag across $\log_2$ UMI depth, $\log_2$ detected genes, and mitochondrial fraction. |
| `qc_decontx_contamination` | `float64` | DecontX cell-level ambient RNA contamination estimate (`0–1`). |
| `qc_doublet_score` | `float64` | Continuous doublet score (fitted per physical capture lane with scDblFinder by default). |
| `qc_doublet_percentile` | `float64` | Within-capture percentile rank of `qc_doublet_score`. |
| `qc_doublet_call` | `boolean` | Binary doublet call when a verified physical capture lane is available. |
| `qc_doublet_status` / `qc_doublet_scope` | `string` | Doublet model fit status (e.g., `observed` vs. missing-capture status) and grouping scope (2 columns). |
| `qc_technical_class` | `string` | Summary cell-level QC disposition (e.g., putative multiplet, elevated ambient RNA, 3-MAD outlier, or unflagged singlet). |
| *Intermediate stage CL IDs (2 cols)* | `string` | Initial reference projection and intermediate stage Cell Ontology IDs retained for provenance and diagnostics. |
