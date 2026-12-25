# 1. Motivation

A central question in single-cell annotation is **whether cell types should be modeled as continuous distributions on a manifold or as discrete biological categories.**

```{figure} ../_static/figures/motivation-manifold-attributes-en.svg
:name: fig-en-ch01-motivation
:width: 100%
:align: center

**Figure 1.1 · Continuous Manifold Distributions and Combinatorial Biological Attributes**: (A) In Waddington's landscape, canalized terminal lineages form tight high-density clouds at steep valley floors, whereas plastic developmental or immune-activation states form broad continuous clouds; (B) Open-world tissue heterogeneity spans combinations of core lineage, anatomical niche, maturation stage, overlay programs, and dissociation stress or capture artifacts.
```

## 1.1 Local Manifold Geometry and Combinatorial Attributes

1. **Continuous variation captures local cellular relationships**: Canonical cell types correspond to high-density regions on a continuous expression manifold rather than isolated boxes. Pretrained manifold representations preserve local neighborhood geometry and developmental gradients, preventing early hard classification from severing transitional states or absorbing 10-cell rare subsets.
2. **Discrete attribute combinations describe open-world diversity**: Clinical and multi-organ cohorts routinely contain cell states absent from any fixed label list. Decomposing observed profiles into **core lineage**, **anatomical context**, **overlay physiological programs** (e.g., cycling `MKI67+`, interferon response), and **experimental stress or technical artifacts** (e.g., enzymatic `FOS/JUN` induction, ambient RNA, doublets) makes open-world annotation interpretable and verifiable.

## 1.2 Comparison of Annotation Approaches

| Paradigm | Examples | Limitations | `scVerity` Approach |
| :--- | :--- | :--- | :--- |
| **Clustering + Manual Markers** | Standard Scanpy / Seurat workflow | Time-consuming and subjective; a single Leiden resolution rarely suits both major lineages and 10-cell rare subsets. | `Stage 1` multi-resolution stability scan and donor-paired `edgeR-QLF`; `Stage 3` gated local Split/Merge trials and single-cell refinement. |
| **Reference Similarity Transfer** | `SingleR`, `Azimuth` | Restricted to a closed reference label set; sensitive to cross-organ microenvironment and stress shifts. | Manifold neighborhood prior combined with `Cell Ontology` (`cl.obo`) `is_a` hierarchy and `Uberon` anatomy constraints. |
| **Supervised Deep Classifiers** | `CellTypist`, `SCimilarity` | Static forward pass without local falsification under out-of-distribution (OOD) tissues, high ambient RNA, or stress. | Uses `P0 Provider V3` for high-recall candidate nomination; requires local raw-count donor-replicated DE verification. |
| **Single-Pass or Free-Script LLM Agents** | `GPTCelltype`, `CASSIA`, script-writing Agents | Cluster-mean top-gene prompts confuse doublets or stress clusters with new subtypes; unconstrained scripting takes hours without cell-count guarantees. | Deterministic Python/R statistical tools across Stages 1–3 with transactional rollback and zero-loss dual-path accounting. |

## References

1. Shen, Y., et al. (2026). *The cell cloud: Aligning systems biology concepts with new single-cell technologies*. **PLOS Biology**, 24(2), e3003645.
2. He, F., et al. (2025). *TCellAlign: Cross-study T-cell Population Alignment with Nomenclature-Guided Multi-Agent Workflow*. **bioRxiv**, 2025.07.24.
3. Choudhary, S., & Satija, R. (2022). *Comparison and evaluation of statistical error models for scRNA-seq* (`SCTransform v2`). **Genome Biology**, 23, 27.
4. Yang, S., et al. (2020). *Decontamination of ambient RNA in single-cell RNA-seq with DecontX*. **Genome Biology**, 21, 57.
5. Germain, P.-L., et al. (2021). *Doublet identification in single-cell sequencing data using scDblFinder*. **F1000Research**, 10, 979.
6. Andreatta, M., & Carmona, S. J. (2021). *UCell: Robust and scalable single-cell gene signature scoring*. **CSBJ**, 19, 3796–3798.
