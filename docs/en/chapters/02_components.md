# Three-Stage Workflow

Quality control (QC), clustering resolution, and cell-type annotation interact closely in single-cell analysis: applying rigid global low-UMI or stress cutoffs *before* knowing cell identity risks removing quiescent lymphocytes, endothelial cells, or stressed parenchymal cells, whereas fixing a single clustering resolution *before* comparing closely related subtypes often leaves rare populations merged into neighboring clusters.

`scVerity` organizes annotation into an **iterative three-stage workflow**: individual cells are the unit of annotation, clusters provide shared statistical power, and biological donors serve as the unit of replication. Variance stabilization and batch integration are used solely for neighborhood graph construction; all differential expression, ambient RNA modeling, and subtype comparisons are performed on raw integer UMI counts.

```{figure} ../_static/figures/three-stage-architecture-en.svg
:name: fig-en-ch02-arch
:width: 98%
:align: center

The `scVerity` three-stage workflow: following raw-count validation and reference prior extraction, datasets progress through donor-paired differential expression (Stage 1), initial cluster and single-cell annotation (Stage 2), and iterative QC, sibling contrasts, and local boundary refinement (Stage 3).
```

## Input Standardization and Reference Priors

Before Stage 1 begins, `scVerity` standardizes the input `.h5ad`:
- **Raw integer counts and gene symbols**: locates non-negative integer UMI counts across `X`, `layers`, or `raw.X`, and maps Ensembl gene IDs to canonical HGNC symbols when needed.
- **Sample hierarchy and tissue context**: identifies tissue origin from abundant parenchymal transcripts and infers `donor`, `sample`, and `batch` nesting from `.obs` columns.
- **Reference priors**: computes per-cell `Cell Ontology` neighborhood probabilities using the pretrained manifold reference model, and retrieves anatomy-compatible positive and exclusionary markers from the curated `Cell Ontology` marker database.

## Stage 1: Neighborhood Graph and Cross-Donor Differential Expression

1. **Adaptive batch integration check**: `SCTransform v2` extracts regularized negative-binomial residual PCs. On multi-donor datasets, `--integration auto` evaluates candidate `Harmony` integration by comparing batch distance reduction (`local TV`) against biological neighborhood conservation; if batch alignment degrades biological neighborhood structure (risking loss of rare populations), the unintegrated `SCTransform v2` graph is retained.
2. **Multi-resolution clustering and donor-paired statistics**: stability scanning across random seeds selects a baseline Leiden clustering (while storing coarser and finer partitions for reference). On raw integer counts, Stage 1 then computes `COSG` marker specificity, `donor × cluster` paired pseudobulk `edgeR-QLF` differential expression, and `fgsea` pathway enrichment.

```{figure} ../_static/figures/tutorial_multiscale_and_scib.png
:name: fig-en-ch02-multiscale
:width: 100%
:align: center

Multi-resolution Leiden clustering and batch integration assessment on human pancreatic islets: (left three panels) coarse, stability-selected (14 clusters), and fine partitions; (right) `Harmony` reduces batch distance (`0.614 → 0.401`) but slightly lowers biological neighborhood conservation, prompting retention of the unintegrated `SCTransform v2` graph.
```

## Stage 2: Initial Cluster and Single-Cell Annotation

Combining Stage 1 cross-donor differential expression with per-cell manifold reference probabilities, Stage 2 assigns initial `Cell Ontology` labels at both cluster and single-cell resolution without altering cluster boundaries, while flagging ambiguous sibling clusters, mixed-program groups, and potential rare subsets for Stage 3 inspection.

## Stage 3: Iterative QC and Boundary Refinement

Stage 3 investigates specific ambiguities raised in Stage 2 through targeted technical checks, sibling contrasts, and local boundary adjustments:

1. **Stratified non-destructive QC**:
   - **Within-batch `3-MAD` screening**: flags cells with unusually low total UMI or gene counts within each batch while retaining them (`qc_outlier_3mad`), distinguishing naturally low-RNA cells (e.g., quiescent T cells, endothelial cells) from empty debris via lineage markers;
   - **`DecontX` ambient RNA estimation**: quantifies background contamination from high-output secretory cells (such as acinar `PRSS1`, $\beta$-cell `INS`, or plasma-cell immunoglobulins) to test whether apparent co-expression persists after decontamination;
   - **`scDblFinder` doublet scoring**: simulates doublets per microfluidic capture lane when lane metadata is available, or records continuous exploratory percentiles when lane IDs are absent;
   - **`UCell` dissociation stress assessment**: scores immediate-early (`FOS/JUN/EGR1`) and heat-shock (`HSPA1A/DNAJB1`) modules and checks whether endogenous lineage transcripts remain intact outside stress genes.
2. **Sibling contrasts and rare population identification**: runs direct pairwise raw-count differential expression between competing subtypes within the same lineage, and refines small populations of 10–30 cells (such as Schwann cells or islet $\varepsilon$ cells) directly at single-cell resolution when supported by exclusive markers across donors.
3. **Local split and merge checks (with feedback re-testing)**:
   - Clusters exhibiting mutually exclusive lineage programs are tested for local splitting on raw counts; splits are retained only when replicated across independent donors with clear separation (`AUC >= 0.70` and `>= 10%` detection difference), reverting to the parent cluster if driven solely by a single donor or dissociation stress;
   - Adjacent clusters assigned the same identity are merged when equivalent across at least 3 donors (`±10%` TOST equivalence, residual `AUC < 0.64`).
