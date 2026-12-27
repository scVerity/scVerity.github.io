# Three-Stage Workflow

In single-cell analysis, quality control, clustering resolution, and cell-type naming depend on one another: hard global UMI, stress, or mitochondrial cutoffs applied before knowing cell identity easily discard quiescent lymphocytes, dissociation-stressed chondrocytes, or healthy cardiomyocytes, while a single fixed Leiden resolution rarely suits both major parenchymal populations and `< 0.2%` rare subtypes.

`scVerity` resolves this coupling through a **three-stage closed-loop workflow**: neighborhood graphs are built in nuclear-normalized space, while all differential expression and QC tests are verified on **raw integer UMI counts** without deleting input cells.

```{figure} ../_static/figures/three-stage-architecture-en.svg
:name: fig-en-ch02-arch
:width: 96%
:align: center

`scVerity` workflow: after automated `.h5ad` intake and `scManifold` reference projection, clusters progress through cross-donor statistical summaries (Stage 1), initial `Cell Ontology` calls (Stage 2), and non-destructive QC, sibling contrasts, and local Split/Merge refinement (Stage 3).
```

## Stage Breakdown

1. **Automated `.h5ad` Intake & Reference Prior (Stage 0)**  
   Locates raw integer count matrices, maps Ensembl IDs (`ENSG...`) to canonical HGNC gene symbols, infers tissue, assay platform, and donor/batch columns, and projects single-cell `Cell Ontology` priors using `scManifold`.
2. **Nuclear-Normalized Clustering & Cross-Donor Summaries (Stage 1)**  
   Fits `SCTransform v2` against nuclear (`non-MT`) UMI depth so abundant mitochondrial RNA never dilutes nuclear markers, masks acute dissociation-stress genes from HVG competition, guards against batch over-correction, and computes raw-count `COSG` markers plus donor-paired `edgeR-QLF` / `fgsea` statistics to form biological cluster summaries.

```{figure} ../_static/figures/tutorial_multiscale_and_scib.png
:name: fig-en-ch02-multiscale
:width: 98%
:align: center

Multi-resolution Leiden clustering and batch over-correction guard: coarse, baseline, and fine partitions are stored while preserving rare islet subclusters when batch integration would blur biological neighborhood fidelity.
```

3. **Initial `Cell Ontology` Decisions (Stage 2)**  
   Integrates cross-donor marker evidence, anatomical compatibility, and reference priors to assign initial `Cell Ontology` terms while escalating contested sibling subtypes, co-expression mixtures, and reference-uncovered lineages to Stage 3.
4. **Non-Destructive QC, Subcluster Refinement & Continua (Stage 3)**  
   - **Four-axis biological QC**: combines within-batch `3-MAD` (protecting high-MT parenchymal cells that retain intact nuclear gene complexity), `DecontX` ambient RNA checks, `scDblFinder` doublet scoring, and `UCell` stress scoring;
   - **Local Split/Merge & rare-cell recall**: splits clusters containing mutually exclusive lineage programs when replicated across donors, and rescues embedded ultra-rare cells at single-cell resolution;
   - **Transitional hypotheses**: flags genuine biological continua as `unresolved` with competing `Cell Ontology` options for researcher review.

## Main Outputs

| Output / Command | Description |
| :--- | :--- |
| `annotated.h5ad` | Preserves raw integer counts and original metadata while adding 16 cluster, `Cell Ontology`, and QC columns in `adata.obs` for `Scanpy`. |
| `analysis/review/decision-tree.html` | Standalone interactive HTML report visualizing per-cluster markers, QC diagnostics, and Split/Merge decisions. |
| `scverity tui clusters --output <dir>` | Prints the final cluster summary table in the terminal (`cluster <id>` shows the three-stage rationale for a single cluster). |
| `scverity tui hypotheses --output <dir>` | Lists transitional continua and cycling populations with competing identity options and supporting markers. |
