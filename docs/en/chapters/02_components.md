# Three-Stage Workflow & I/O Specification

## 1. Three-Stage Closed-Loop Workflow

`scVerity` builds local-similarity-preserving neighborhood graphs while executing differential marker and QC assessments on **raw integer counts**—orthogonally decoupling technical confounders across the Cartesian attribute basis space and retaining **100% of input cells**.

```{figure} ../_static/figures/three-stage-architecture-en.svg
:name: fig-en-ch02-arch
:alt: scVerity three-stage closed-loop architecture diagram
:width: 96%
:align: center

`scVerity` three-stage closed-loop workflow: automated data standardization and pan-organ manifold mapping feed cross-donor marker summaries (Stage 1), anatomy-compatible initial calls (Stage 2), and four-axis non-destructive QC plus Split/Merge boundary refinement (Stage 3).
```

1. **Automated Intake & Reference Mapping**: Locates raw integer counts, unifies HGNC / Ensembl gene symbols, detects tissue context and donor/sample design columns, and computes per-cell initial reference distributions via the built-in pan-organ pretrained classifier `scManifold`.
2. **Multi-Scale Neighborhood Graph & Cross-Donor Summaries** (Stage 1): Removes high-mitochondrial dilution and dissociation-stress distortion from local cell-to-cell distances, retains coarse, baseline, and fine Leiden clusterings simultaneously, and summarizes cross-donor marker specificity and cellular state programs on raw integer counts.

```{figure} ../_static/figures/tutorial_multiscale_clustering.png
:name: fig-en-ch02-multiscale
:alt: Multi-resolution Leiden clustering (coarse, selected baseline, and fine partitions) on UMAP
:width: 96%
:align: center

Multi-resolution Leiden clustering views: coarse, baseline, and fine partitions are preserved simultaneously in `annotated.h5ad` for downstream inspection and subcluster verification.
```

3. **Anatomy-Compatible Initial Calls** (Stage 2): Integrates cross-donor marker evidence, `UBERON` anatomical tissue compatibility, and manifold reference priors to assign initial `Cell Ontology` terms, forwarding contested sibling subtypes, mixed-signal clusters, and reference-uncovered lineages to Stage 3.
4. **Four-Axis Non-Destructive QC & Boundary Refinement** (Stage 3):
   - **Four-axis QC vector** ($\mathcal{T}_{\mathrm{QC}}$): combines within-batch depth/MT outlier screening (`3-MAD`, protecting high-MT parenchymal cells with intact nuclear complexity), `DecontX` ambient RNA quantification, `scDblFinder` doublet scoring, and `UCell` dissociation-stress scoring;
   - **Local Split/Merge & single-cell rare recall**: refines clusters carrying mutually exclusive lineage programs when replicated across donors, and identifies embedded rare populations at single-cell resolution;
   - **Confirmation status & open hypotheses**: marks verified single-lineage cells as `confirmed`, while labeling genuine developmental/spatial continua (`transitional_continuum`), mitotic-masked subsets (`proliferation_state_masked`), and tied sibling subtypes as `unresolved` with structured competing `Cell Ontology` hypotheses.

---

## 2. Input Specification (`.h5ad`)

Pass a single cell-called `.h5ad` file (e.g., Cell Ranger `filtered_feature_bc_matrix`) directly—no prior normalization, HVG selection, batch integration, or clustering is needed (existing cell-type or cluster columns are automatically isolated from inference):

| Component | Required? | Format & Auto-Detection Rules |
| :--- | :---: | :--- |
| **Raw Integer Count Matrix** | **Required** | Untransformed **non-negative integer UMI or read counts** (`adata.X`, `adata.raw.X`, or `adata.layers/*`; co-stored `ADT/HTO`, ATAC peak, or `ERCC` channels are stripped automatically; **files storing only `log1p`, CPM/TPM, or Z-score floats are rejected**). |
| **Human Gene Identifiers** | **Required** | Canonical **HGNC gene symbols** (`PTPRC`, `INS`, `MYL2`) or **Ensembl Gene IDs** (`ENSG...`, automatically stripping version suffixes and mapping to HGNC symbols) in `adata.var_names` or `adata.var`. |
| **Design Metadata** (`adata.obs`) | Recommended | **No column renaming required**—donor (`donor_id`), biological specimen (`sample_id`), physical microfluidic capture lane, assay platform, and processing batch columns are auto-detected.<br>*Single-sample files without `.obs` columns run directly; metadata can also be confirmed in plain language inside the `scVerity TUI` terminal interface.* |

---

## 3. Output Specification

| Output Artifact / Command | Contents & Downstream Usage |
| :--- | :--- |
| `annotated.h5ad` | Preserves raw integer counts, 100% of input cells, and all original `.obs`/`.var`/`.layers`/`.obsm`, appending **16 standardized columns** to `adata.obs`:<br>• **Final identity** (3 cols): `final_reviewed_cl` (`CL:XXXXXXX`), `final_reviewed_label`, `annotation_status` (`confirmed` verified single lineage vs. `unresolved` transitional continuum/tie);<br>• **Stage provenance** (2 cols): initial reference and intermediate `Cell Ontology` IDs;<br>• **Multi-scale partitions** (3 cols): `scverity_leiden_coarser`, `scverity_leiden_selected`, `scverity_leiden_finer`;<br>• **Four-axis QC** (8 cols): `qc_outlier_3mad`, `qc_decontx_contamination`, `qc_doublet_score`, `qc_doublet_percentile`, `qc_doublet_call`, `qc_doublet_status`, `qc_doublet_scope`, `qc_technical_class`. |
| `analysis/review/decision-tree.html` | Standalone interactive HTML report displaying per-cluster markers, donor concordance, QC distributions, and cluster revision rationales. |
| `scverity tui clusters` | Prints the complete cluster summary table (cell counts, confirmation status, final `Cell Ontology` terms, and top specific markers) in the terminal. |
| `analysis/review/unresolved-hypotheses.json`<br>(`scverity tui hypotheses`) | Structured competing `Cell Ontology` options, supporting markers, and cell counts for transitional continua and cycling subsets, ready for adjudication in `scVerity TUI`. |
