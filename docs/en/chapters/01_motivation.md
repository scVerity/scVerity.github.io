# Biological Motivation

Cell-type annotation in single-cell transcriptomics balances two perspectives: **continuous variation across transcriptional states** and **discrete biological nomenclature**.

```{figure} ../_static/figures/motivation-manifold-attributes-en.svg
:name: fig-en-ch01-motivation
:width: 98%
:align: center

Continuous manifold density and biological attribute decomposition: (A) on Waddington's landscape, terminally differentiated lineages form compact high-density modes while differentiating or activated cells vary continuously; (B) observed single-cell profiles reflect core lineage combined with anatomical niche, maturation stage, physiological programs, and experimental stress or capture noise.
```

## Continuous Manifolds and Combinatorial Attributes

1. **Preserving local relationships on a continuous manifold**: Canonical cell types correspond to high-density regions in gene-expression space, whereas progenitors and immune activation states often form continuous gradients. Projecting cells onto a pretrained manifold reference preserves local neighborhood geometry and surfaces candidate identities even for low-frequency populations of 10–20 cells.
2. **Separating core lineage from cell state and technical noise**: Transcriptional differences across clinical or multi-organ samples do not always indicate distinct cell types. The same lineage shifts substantially across anatomical sites, cell cycle (`MKI67+`), interferon signaling, enzymatic dissociation stress (`FOS/JUN`), or ambient RNA contamination. Explicitly separating **core cell lineage** from **physiological programs and technical artifacts** prevents stressed clusters or doublets from being mislabeled as novel subtypes.

## Comparison with Existing Annotation Methods

| Approach | Representative Tools | Common Limitations | How `scVerity` Addresses It |
| :--- | :--- | :--- | :--- |
| **Clustering + Manual Marker Curation** | Standard Scanpy / Seurat workflow | Labor-intensive; a single clustering resolution rarely fits both major parenchymal groups and 10-cell rare subsets. | Stage 1 scans multi-resolution clustering stability and runs donor-paired `edgeR-QLF`; Stage 3 refines cluster boundaries or single-cell labels when supported across donors. |
| **Reference Similarity Mapping** | `SingleR`, `Azimuth` | Bound to the fixed label set of a single reference atlas; sensitive to tissue-specific state or stress genes. | Combines pretrained manifold neighborhood priors with `Cell Ontology` hierarchy and anatomical tissue context. |
| **Supervised Classifiers** | `CellTypist`, `SCimilarity` | Static forward pass without local verification when applied to underrepresented tissues (e.g., thymic epithelium) or heavy ambient RNA. | Uses manifold reference predictions as candidate priors that must be confirmed on local raw UMI counts via differential expression and exclusionary markers. |
| **LLM Marker-Prompt Tools** | `GPTCelltype`, `CASSIA` | Relying solely on cluster-average top genes can confuse doublets, ambient bleed, or `FOS/JUN` stress with biological subtypes. | Computes all statistics deterministically in Python/R (`SCTransform v2`, `edgeR`, `DecontX`, `scDblFinder`, `UCell`) and evaluates technical confounders in Stage 3 before finalizing labels. |

## References

1. Shen, Y., et al. (2026). *The cell cloud: Aligning systems biology concepts with new single-cell technologies*. **PLOS Biology**, 24(2), e3003645.
2. He, F., et al. (2025). *TCellAlign: Cross-study T-cell Population Alignment with Nomenclature-Guided Multi-Agent Workflow*. **bioRxiv**, 2025.07.24.
3. Heumos, L., et al. (2023). *Best practices for single-cell analysis across modalities*. **Nature Reviews Genetics**, 24, 550–572.
4. Choudhary, S., & Satija, R. (2022). *Comparison and evaluation of statistical error models for scRNA-seq*. **Genome Biology**, 23, 27.
5. Yang, S., et al. (2020). *Decontamination of ambient RNA in single-cell RNA-seq with DecontX*. **Genome Biology**, 21, 57.
6. Germain, P.-L., et al. (2021). *Doublet identification in single-cell sequencing data using scDblFinder*. **F1000Research**, 10, 979.
7. Andreatta, M., & Carmona, S. J. (2021). *UCell: Robust and scalable single-cell gene signature scoring*. **CSBJ**, 19, 3796–3798.
