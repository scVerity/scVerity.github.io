# 2. Three-Stage Closed-Loop Framework

Quality control cutoffs, cluster resolution, and cell identity depend on one another: global low-UMI or stress filtering *before* knowing lineage identity deletes quiescent lymphocytes, endothelial cells, or stressed parenchymal cells, while fixing cluster boundaries *before* testing sibling lineages leaves rare populations absorbed inside larger neighbors.

`scVerity` sets **the single cell as the unit of annotation, the cluster as the unit of shared statistical evidence, and the donor as the unit of replication** across a three-stage closed-loop workflow ([Figure 2.1](#fig-en-ch02-arch)). Variance stabilization and batch integration are used only for graph construction; all differential expression, decontamination, and boundary reviews run on raw integer UMI counts.

```{figure} ../_static/figures/three-stage-architecture-en.svg
:name: fig-en-ch02-arch
:width: 100%
:align: center

**Figure 2.1 · scVerity System Architecture**: Stage 0 standardizes heterogeneous `.h5ad` inputs onto a blind barcode axis; `P0 Provider V3` and `KG407` nominate candidates; Stages 1–3 execute donor-paired quantification, dual-scale tentative assignment, and closed-loop QC, sibling contrasts, and gated Split/Merge trials.
```

## 2.1 Stage Responsibilities and Outputs

| Stage | CLI Subcommands | Core Computation | Key Outputs |
| :--- | :--- | :--- | :--- |
| **Stage 0 · Blind Intake** | `parse-h5ad` / `normalize-h5ad` / `admit` | Locate integer UMI layer; map Ensembl to HGNC; strip author labels; infer organ (`UBERON`) and `donor/sample/batch` nesting from parenchymal transcripts. | `intake/study.json`, `admission/counts.h5ad` |
| **Priors · Dual Nomination** | `Provider V3` + `KG407` | `P0 Provider V3` (28,231 genes → 201 `CL` classes) per-cell manifold posteriors; holdout-filtered `KG407` and `cl.obo` positive/negative marker profiles. | `admission/provider/bundle/`, `retrieval-profiles.json` |
| **Stage 1 · Graph & Paired DE** | `describe` + `summarize` | `scIB`-guarded `Harmony`; `SCTransform v2` graph and multi-scale Leiden; raw-count `COSG`, donor-paired pseudobulk `edgeR-QLF`, and `fgsea`. | `analysis/evidence.json`, `geometry.npz`, `report.json` |
| **Stage 2 · Tentative Decision** | `decide` | Combine cluster-level cross-donor statistics with per-cell posteriors and markers to assign tentative cluster and barcode `CL` IDs. | `analysis/decision/decision.json`, `cell-annotations.csv.gz` |
| **Stage 3 · Review & Boundaries** | `review` (`qc` / `decontx` / `doublet` / `contrast`) | 4-axis non-destructive QC, sibling contrasts, single-cell rare-subset refinement, and gated local Split/Merge trials with rollback. | `analysis/review/review.json`, `decision-tree.html` |
| **Audit & Export** | `check` + `inspect` + `export-h5ad` | Reconcile working barcodes against decision-tree leaves (`discrepancy = 0`) and write 16 annotation/QC columns into an `.h5ad` copy. | `annotated.h5ad`, `inspection.json` |

## 2.2 Controlled Batch Integration and Multi-Scale Topology

Aggressive integration across donors can erase low-frequency populations. `--integration auto` fits candidate `Harmony` and checks both batch mixing (`local_tv`) and biological neighborhood preservation (`worst_program_bio_delta`), retaining the baseline `SCTransform v2` manifold whenever biological conservation degrades beyond tolerance ([Figure 2.2](#fig-en-ch02-multiscale)).

```{figure} ../_static/figures/tutorial_multiscale_and_scib.png
:name: fig-en-ch02-multiscale
:width: 100%
:align: center

**Figure 2.2 · Multi-Scale Leiden Partitions and `scIB` Over-Correction Guard (Human Islets)**: (A–C) Coarser (12), stability-selected anchor (14), and finer (15) Leiden partitions; (D) Candidate `Harmony` lowers `local_tv` (`0.614 → 0.401`) but reduces worst-program bio-conservation (`-0.0204`), triggering the guard to retain the baseline manifold.
```

## 2.3 Stage 3 QC and Partition Revision Rules

Stage 3 resolves ambiguities flagged in Stage 2 through three controlled checks:

1. **Four-axis non-destructive QC**:
   - **Stratified `3-MAD`**: flags extreme low-UMI/gene cells within each batch while retaining them (`low_rna_outlier_retained`) unless lineage RNA is absent;
   - **`DecontX`**: estimates per-cell ambient RNA fraction to test whether cross-lineage co-detection reflects background bleed;
   - **`scDblFinder`**: simulates doublets per microfluidic capture lane when lane IDs exist, or reports `score_only` percentiles when lane metadata is absent;
   - **`UCell` stress scoring**: measures immediate-early (`FOS/JUN`) and heat-shock (`HSPA1A`) activity alongside stress-disjoint endogenous lineage RNA retention.
2. **Sibling contrasts and single-cell refinement**: executes direct pairwise raw-count contrasts between competing sibling types, and reassigns 10–30-cell rare subsets (such as Schwann or islet $\varepsilon$ cells) directly at barcode resolution.
3. **Gated Split and Merge trials**:
   - **Split**: requires cross-donor replication with `AUC >= 0.70` and `>= 10 pp` detection difference on core markers; single-donor or pure stress splits roll back automatically;
   - **Merge**: requires shared `CL` identity across `>= 3` donors satisfying `±10 pp` equivalence (TOST) with residual `AUC < 0.64`.
