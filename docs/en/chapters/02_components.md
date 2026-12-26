# Three-Stage Workflow

In single-cell and single-nucleus transcriptomics, quality control (QC), clustering resolution, and cell-type annotation are tightly coupled: applying rigid global low-UMI, stress-gene, or fixed mitochondrial cutoffs (such as `MT > 20%`) *before* knowing cell identity routinely discards quiescent lymphocytes, collagenase-stressed chondrocytes, or metabolically active adult cardiomyocytes rich in oxidative-phosphorylation transcripts; conversely, locking a single clustering resolution *before* testing sibling subtypes often leaves ultra-rare cells (0.1%–0.3%) absorbed into neighboring clusters.

`scVerity` organizes annotation into a **closed-loop three-stage workflow**: **individual cells** are the unit of annotation, **clusters** pool statistical power, and **independent donors** serve as the unit of biological replication. Variance stabilization and batch integration are used strictly for neighborhood graph construction; all differential expression, ambient RNA modeling, and quantitative subtype contrasts operate on raw integer UMI counts while **preserving 100% of input working cells by default (zero destructive cell deletion)**.

```{figure} ../_static/figures/three-stage-architecture-en.svg
:name: fig-en-ch02-arch
:width: 98%
:align: center

The `scVerity` closed-loop three-stage workflow: following raw-count standardization, nuclear-library depth calibration, manifold reference projection, and `Cell Ontology` candidate retrieval, cohorts progress through cross-donor differential statistics (Stage 1), anatomy-constrained initial annotation (Stage 2), and non-destructive QC, sibling contrasts, local split/merge trials, and falsifiable hypothesis distillation (Stage 3).
```

## Stage 0: Blind `.h5ad` Standardization and Reference Priors

Before statistical modeling begins, `scVerity` standardizes heterogeneous `.h5ad` inputs without manual schema rules:
- **Raw integer count discovery and HGNC harmonization**: automatically locates non-negative integer UMI/read counts across `X`, `layers`, or `raw.X`, converts Ensembl gene IDs (e.g., `ENSG00000159251`) to canonical HGNC symbols, and isolates any pre-existing author label columns to maintain strict blind inference.
- **Sample hierarchy and anatomical context inference**: infers organ context from multi-gene parenchymal co-expression anchors and detects `donor`, `sample`, and chemistry/capture `panel` / `author_batch` nesting from `.obs` cardinalities.
- **Manifold reference priors and curated ontology markers**: projects cells onto the `Cell Ontology` hierarchy via the pretrained `scManifold` mixed-curvature product-manifold classifier while retrieving anatomy-compatible positive and exclusionary markers from the curated literature knowledge base.

## Stage 1: Nuclear-Normalized Graph Construction and Cross-Donor Statistics

1. **Nuclear-transcriptome (`non-MT`) depth normalization and stress/MT HVG masking**: in metabolically intensive parenchymal tissues (such as myocardium, renal tubules, or liver), endogenous `MT-*` transcripts routinely account for 40%–75% of total cellular UMIs, compressing nuclear lineage transcript fractions under conventional total-UMI normalization. Stage 1 uses **nuclear (`non-MT`) library totals** as the sequencing-depth covariate in `SCTransform v2` and CP10K expression denominators, while masking `MT-*`, acute enzymatic dissociation immediate-early genes (`FOS/JUN/EGR1`), heat-shock chaperones (`HSPA1A/DNAJB1`), and ubiquitous `MALAT1` from batch-aware highly variable genes (`0` `MT-*` among all `2,000` HVGs) and marker ranking slots.
2. **Adaptive batch integration with over-correction guard**: on multi-donor or multi-platform cohorts (such as combined `10x 3' v3` + `Smart-seq2`), `--integration auto` evaluates candidate `Harmony` alignment by comparing local batch total-variation (`local TV`) reduction against core biological program neighborhood conservation, retaining the unintegrated baseline graph whenever alignment risks eroding rare subtype boundaries.
3. **Multi-resolution Leiden clustering and donor-paired statistics**: stability scanning across random seeds selects a baseline Leiden partition (storing coarser and finer partitions alongside it), then returns to raw integer counts to compute `COSG` marker specificity, `donor × cluster` paired pseudobulk `edgeR-QLF` differential expression, and `fgsea` pathway enrichment.

```{figure} ../_static/figures/tutorial_multiscale_and_scib.png
:name: fig-en-ch02-multiscale
:width: 100%
:align: center

Multi-resolution Leiden clustering and over-correction guard assessment on adult human pancreatic islets: (left three panels) coarse, stability-selected baseline, and fine partitions; (right) `Harmony` lowers batch distance but slightly reduces worst-program biological neighborhood fidelity, so `scVerity` retains the unintegrated `SCTransform v2` graph to protect ultra-rare islet populations.
```

## Stage 2: Anatomy-Compatible Initial Cluster and Single-Cell Decisions

Combining Stage 1 cross-donor differential statistics, direct RNA identity contrasts, and single-cell manifold priors, Stage 2 assigns tentative `Cell Ontology` terms (`stage2_tentative_cl`) with explicit rationales at both cluster and single-cell levels—enforcing organ anatomical compatibility and preventing unwarranted ontology coarsening while forwarding contested sibling subtypes, co-expression mixtures, and reference-uncovered (OOD) lineages to Stage 3.

## Stage 3: Non-Destructive QC, Sibling Contrasts, Boundary Trials, and Open Hypotheses

Stage 3 resolves targeted biological questions raised in Stage 2 through closed-loop statistical verification:

1. **Four-axis non-destructive QC (protecting low-RNA, high-stress, and physiological high-MT cells)**:
   - **Within-batch `3-MAD` screening with intact-nuclear-complexity high-MT protection**: flags within-batch low-UMI/low-gene or high-MT outliers (`qc_outlier_3mad`). Whenever high-MT populations maintain **nuclear gene complexity comparable to batch peers** (`>= 50%` of batch median nuclear detected genes) alongside endogenous parenchymal lineage expression, Stage 3 classifies their mitochondrial load as physiological oxidative metabolism (e.g., intact cardiomyocytes) rather than ruptured debris—with zero magic gene-count cutoffs and zero cell deletion;
   - **`DecontX` ambient RNA decontamination checks**: quantifies background soup from secretory or abundant parenchymal cells (acinar `PRSS1`, $\beta$-cell `INS`, or cardiomyocyte sarcomere soup) to test whether cross-lineage co-detection survives background removal;
   - **`scDblFinder` doublet scoring**: models per-lane artificial doublets when physical microfluidic capture lanes are recorded, or reports continuous exploratory percentiles without hard removal when lane metadata is absent;
   - **`UCell` dissociation stress deconfounding**: quantifies single-cell immediate-early and heat-shock scores and verifies endogenous lineage transcript retention outside stress modules.
2. **Quantitative sibling contrasts, chamber TF integration, and ultra-rare cell recall**: tests exclusionary raw-count dominance across competing sibling programs—for example integrating developmental/adult conserved ventricular transcription factors (`IRX4`/`HEY2`) with structural myosin isoform dominance in myocardium, or resolving 13–18 Schwann (`SOX10/PLP1/S100B`) and islet $\varepsilon$ (`GHRL`) cells embedded inside larger clusters and rescuing high-MT collapsed reference priors.
3. **Held-out-donor local Split and Merge trials (with automatic rollback)**:
   - Clusters exhibiting mutually exclusive core lineage programs undergo local Split trials on raw counts, accepted only when replicated across held-out donors (`AUC >= 0.70` and `>= 10%` detection gap) and rolled back automatically if driven by single-donor noise or stress gradients;
   - Adjacent clusters sharing the same identity are merged when equivalent across at least 3 independent donors (`±10%` TOST equivalence, residual `AUC < 0.64`).
4. **Falsifiable hypotheses for genuine biological continua and masked states**: cells occupying continuous developmental or mural/myeloid transitions (e.g., pericyte `RGS5/NOTCH3` $\leftrightarrow$ vascular smooth muscle `MYH11` continua, monocyte $\leftrightarrow$ macrophage continua), mitotic proliferation-masked states, or unresolved statistical ties are never forced into arbitrary narrow labels; instead they are marked `annotation_status = "unresolved"` and surfaced as structured, falsifiable hypotheses for expert review.

## Three Auditable System Outputs

Alongside `annotated.h5ad` (preserving raw counts) and the standalone `decision-tree.html` report, every run produces three verbatim-verifiable JSON artifacts:

| Output Artifact | Path & Terminal Inspection Command | Contents |
| :--- | :--- | :--- |
| **Three-Stage AI Judgment Basis** | `inspection.json` (`clusters[*].judgment_basis`)<br>`scverity tui cluster <id> --output <dir>` | Per-cluster trace linking Stage 1 evidence summary (primary hypothesis, competing alternatives, interpretation) $\to$ Stage 2 tentative `CL` call and rationale $\to$ Stage 3 Reviewer final rationale, quantitative marker basis, and within-cluster member adjudications. |
| **Falsifiable Unresolved Hypotheses** | `analysis/review/unresolved-hypotheses.json`<br>`scverity tui hypotheses --output <dir>` | Structured list of continuous transitional states, proliferation-masked populations, member disputes, and provisional clusters with competing `CL` options (`H1` / `H2` / shared `parent`), supporting markers, exact cell counts, and biological questions for `scVerity TUI` adjudication. |
| **Chronological Invocation Trajectory** | `trajectory.json`<br>`scverity tui trajectory --output <dir>` | Complete read-only execution trace joining Stage 0 intake, manifold prior inference, Stage 1–3 Python/R bioinformatic steps, `Split/Merge` trial acceptances or rollbacks, and per-request wire SHA-256 digests, `HTTP 200` counts, and prompt/completion token ledgers. |
