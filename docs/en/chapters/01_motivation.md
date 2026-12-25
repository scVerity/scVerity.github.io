# Chapter 1 · Scientific Motivation: Continuous Manifolds and Combinatorial Cell Identity

Single-cell transcriptomics enables atlas-scale profiling of human organs, developmental trajectories, and disease microenvironments. Yet as multi-donor integration and clinical cohorts become standard, cell identity annotation faces a foundational biological question: **should cell types be modeled as continuous probability distributions on a manifold, or as discrete combinations of biological attributes?**

```{figure} ../_static/figures/motivation-manifold-attributes-en.svg
:name: fig-en-ch01-motivation
:width: 100%
:align: center

**Figure 1.1 · Dual Biological Motivation for Open-World Single-Cell Annotation**: (A) In Waddington's epigenetic landscape, strongly canalized terminal lineages form tight high-density probability clouds at steep valley floors, whereas plastic developmental and immune-activation states span broad continuous transitional clouds; (B) Open-world tissue heterogeneity exceeds any fixed reference nomenclature and spans a Cartesian product of discrete biological attributes—core lineage, anatomical niche, maturation stage, functional overlay programs, and dissociation stress or technical confounders.
```

---

## 1.1 Continuous Probabilistic Clouds vs. Combinatorial Biological Attributes

As illustrated in [Figure 1.1](#fig-en-ch01-motivation), single-cell transcriptional states exhibit both **continuous geometric transitions** and **discrete modular programs**:

1. **The Continuous View — Manifold Geometry Preserves Local Cellular Relationships**
   Canonical cell types are not isolated compartments, but high-density probability regions (*cell clouds*) embedded within a continuous gene-expression manifold:
   - **Canalization (Tight Clouds)**: Terminally differentiated lineages governed by locked core transcription-factor networks (e.g., pancreatic islet $\beta$ cells, exocrine acinar cells) occupy steep valleys with sharp boundaries.
   - **Phenotypic Plasticity (Broad Clouds)**: Differentiating progenitors, tissue-resident immune activation gradients, and remodeling stromal states form broad continuous distributions across shallow valleys, where rigid closed-set classifiers introduce arbitrary boundary artifacts.

2. **The Discrete Combinatorial View — Attribute Cartesian Space Unlocks Open-World Heterogeneity**
   Conversely, real clinical and cross-organ cohorts exhibit open-world heterogeneity that no fixed flat label list can exhaust. An observed single-cell transcriptome represents a point in the **Cartesian product of multiple biological and technical attribute axes**:
   - **Core developmental lineage** (e.g., endocrine islet, mononuclear phagocyte, $\alpha\beta$ T cell, neural-crest Schwann cell);
   - **Anatomical niche** (e.g., pancreatic islet vs. exocrine acinus, thymic cortex/medulla, intestinal crypt-villus axis, synovial interface);
   - **Maturation & differentiation stage** (e.g., stem/progenitor, quiescent naive, central/effector memory);
   - **Overlay physiological programs** (e.g., mitotic cell cycle `MKI67+`, type-I interferon response, hypoxic metabolic shift);
   - **Dissociation stress & capture artifacts** (e.g., collagenase-induced immediate-early genes `FOS/JUN` and heat-shock chaperones `HSPA1A`, ambient RNA cross-contamination, droplet co-encapsulation doublets).

```{admonition} Two Core Design Motivations of scVerity
:class: important

1. **Exploit continuous manifold variation for local neighborhood fidelity**: Leverage a pretrained geodesic manifold model (`P0 Provider V3`, trained across multi-million human single-cell profiles) to capture continuous local cellular relationships and nominate high-recall candidates—even for 10-cell rare populations.
2. **Respect discrete attribute composition to resolve open-world heterogeneity**: Combine `Cell Ontology` (`cl.obo`) hierarchy, `Uberon` anatomical priors, and three-stage donor-replicated biostatistics to explicitly decouple **core lineage identity** from **functional/stress overlays** and **technical confounders**.
```

---

## 1.2 From Closed Classification to Verifiable Closed-Loop Inference

The table below contrasts four prevailing single-cell annotation paradigms against `scVerity`'s **current three-stage closed-loop framework**:

| Paradigm | Representative Methods | Key Bottlenecks in Open-World Cohorts | `scVerity` Three-Stage Closed-Loop Advantage |
| :--- | :--- | :--- | :--- |
| **Unsupervised Clustering + Manual Marker Curation** | Standard Scanpy / Seurat manual workflow | Labor-intensive and subjective; no single Leiden resolution simultaneously avoids over-splitting major lineages and absorbing 10-cell rare subtypes (e.g., Schwann or $\varepsilon$ cells). | `Stage 1` multi-resolution stability scan + donor-paired `edgeR-QLF` statistics; `Stage 3` gated local Split/Merge trials and single-cell member refinement. |
| **Reference Similarity Transfer** | `SingleR`, `Azimuth` | Restricted to a closed reference label vocabulary; struggles to separate core lineage from organ-specific microenvironment or dissociation stress overlays. | Pretrained continuous manifold captures cross-organ local geometry while `Cell Ontology` `is_a` relations and `Uberon` priors constrain attribute combinations. |
| **Supervised Deep / Manifold Classifiers** | `CellTypist`, `SCimilarity` | Static black-box forward pass: lacks local falsification when facing out-of-distribution (OOD) tissues (e.g., thymus), heavy ambient RNA (`INS`/`PRSS1`), or stress. | Treats `P0 Provider V3` strictly as one half of a **high-recall nomination layer**; every candidate must pass local raw-count donor-replicated DE tests. |
| **Single-Pass Prompt or Free-Form Script LLM Agents** | `GPTCelltype`, `CASSIA`, unconstrained script-writing Agents | Cluster-mean top-gene prompts misclassify doublets or `FOS/JUN`-stressed cells as novel types; unconstrained script-writing agents take hours and lack cell-conservation guarantees. | **Stage 1 Quantify → Stage 2 Dual-Scale Decide → Stage 3 Non-Destructive QC, Sibling Contrast & Transactional Rollback** with zero-loss cell accounting. |

---

## 1.3 Why a Three-Stage Closed-Loop Framework Instead of a Linear Pipeline?

In real multi-donor cohorts, **quality control (QC)**, **cluster partitioning**, and **identity assignment** arecircularly coupled:
- Applying aggressive global UMI or stress cutoffs *before* knowing cell identity disproportionately deletes quiescent naive lymphocytes, capillary endothelial cells, or stressed parenchymal cells;
- Freezing cluster boundaries *before* testing competing sibling lineages leaves `0.15%` rare populations absorbed inside larger neighbors while fragmenting high-depth parenchymal clusters across donors.

`scVerity` resolves this deadlock by setting **the single cell as the unit of annotation, the cluster as the unit of shared statistical power, and the biological donor as the unit of replication**, linking **Stage 0 → Stage 1 → Stage 2 → Stage 3 (with transactional Split/Merge re-measurement loops)** as detailed in Chapter 2.

---

## References

1. Shen, Y., et al. (2026). *The cell cloud: Aligning systems biology concepts with new single-cell technologies*. **PLOS Biology**, 24(2), e3003645.
2. He, F., et al. (2025). *TCellAlign: Cross-study T-cell Population Alignment with Nomenclature-Guided Multi-Agent Workflow*. **bioRxiv**, 2025.07.24.
3. Choudhary, S., & Satija, R. (2022). *Comparison and evaluation of statistical error models for scRNA-seq* (`SCTransform v2`). **Genome Biology**, 23, 27.
4. Yang, S., et al. (2020). *Decontamination of ambient RNA in single-cell RNA-seq with DecontX*. **Genome Biology**, 21, 57.
5. Germain, P.-L., et al. (2021). *Doublet identification in single-cell sequencing data using scDblFinder*. **F1000Research**, 10, 979.
6. Andreatta, M., & Carmona, S. J. (2021). *UCell: Robust and scalable single-cell gene signature scoring*. **Computational and Structural Biotechnology Journal**, 19, 3796–3798.
