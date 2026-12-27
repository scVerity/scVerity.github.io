# Background, Core Motivation & Scope

## 1. Core Motivation: Local Biological Similarity on Continuous Atlases & Discrete Cartesian Attribute Basis Space

Single-cell and single-nucleus transcriptomic annotation must reconcile **continuous manifold geometry** with **multi-attribute discrete biological definitions**. Conventional single-resolution clustering and flat classifiers struggle on both fronts: on continuous atlases, sequencing depth shifts, batch effects, and dissociation stress distort local cell-to-cell neighborhoods; in discrete naming, cell lineage, anatomical niche, developmental stage, cell-cycle activity, and capture artifacts get collapsed into a single flat list of mutually exclusive cluster strings.

`scVerity` is built around two complementary principles addressing the continuous and discrete regimes:

```{figure} ../_static/figures/motivation-manifold-attributes-en.svg
:name: fig-en-ch01-motivation
:alt: Continuous local biological similarity and discrete ontology-constrained Cartesian basis space diagram
:width: 96%
:align: center

Continuous local biological fidelity and discrete Cartesian basis decomposition: (A) preserving local biological neighborhood similarity on the continuous manifold across both compact canalized/rare subsets and smooth developmental or spatial continua; (B) decomposing discrete cell representations across an ontology-constrained Cartesian basis space $\mathcal{L}_{\mathrm{CL}} \times \mathcal{A}_{\mathrm{UBERON}} \times \mathcal{D}_{\mathrm{stage}} \times \mathcal{S}_{\mathrm{state}}$, orthogonally decoupled from the four-axis technical confounder vector $\mathcal{T}_{\mathrm{QC}}$.
```

### 1.1 Continuous Atlas Regime — Preserving Local Biological Similarity

In gene-expression space, terminally differentiated cells form compact high-density attractors whereas differentiating progenitors, immune activation states, and spatially zoned populations (such as mural pericyte–smooth muscle or meniscus fibrocartilage gradients) vary smoothly along continuous trajectories. To ensure that **local geometric neighborhoods faithfully reflect biological similarity**:

- **Mixed-curvature product manifold metric**: `scManifold` (`scVerity`'s pretrained pan-organ human whole-transcriptome reference model) embeds sparse raw integer counts onto a Riemannian product manifold

  $$\mathcal{M} = \mathbb{H}_{-\kappa}^{128} \times \mathbb{S}_{\mathrm{sub}}^{255} \times \mathbb{S}_{\mathrm{id}}^{511}$$

  coupling Lorentz hyperbolic geodesic distance over `Cell Ontology` hierarchy cones ($\mathbb{H}_{-\kappa}^{128}$) with hyperspherical von Mises–Fisher substate ($\mathbb{S}_{\mathrm{sub}}^{255}$) and identity ($\mathbb{S}_{\mathrm{id}}^{511}$) angular kernels under molecular downsampling consistency—preserving local neighborhood anchors even for `< 0.2%` ultra-rare subsets across varying sequencing depths.
- **Deconfounded nuclear neighborhood graph & continuum preservation**: On the query dataset, Stage 1 fits `SCTransform v2` residuals normalized by nuclear (`non-MT`) UMI depth, masks acute enzymatic dissociation stress (`FOS/JUN`), heat-shock (`HSPA1A`), ribosomal, and clonal receptor genes from distorting local distances, and applies a batch over-correction guard so rare local neighborhoods are never collapsed. Where clean singlets genuinely co-express adjacent sibling programs without a discrete jump, Stage 3 preserves them as a `transitional_continuum` anchored to their shared `Cell Ontology` parent rather than fabricating an artificial cut.

### 1.2 Discrete Definition Regime — Ontology-Constrained Cartesian Basis Space of Biological Attributes

When discrete characterization is supported by evidence, a cell's biological definition is represented not as a flat label, but as coordinates in an **ontology-constrained Cartesian basis space** spanned by quasi-orthogonal biological attribute axes, decoupled from technical confounders:

$$y_i \in \mathcal{Y}_{\mathrm{adm}} \subset \mathcal{L}_{\mathrm{CL}} \times \mathcal{A}_{\mathrm{UBERON}} \times \mathcal{D}_{\mathrm{stage}} \times \mathcal{S}_{\mathrm{state}}, \qquad \mathbf{t}_i \in \mathcal{T}_{\mathrm{QC}}$$

1. **Core Lineage Hierarchy Axis** ($\mathcal{L}_{\mathrm{CL}}$): Anchored to the `Cell Ontology` (`CL`) `is_a` directed acyclic graph—resolving fine terminal subtypes when exclusive markers replicate across donors, or stopping conservatively at verified parent lineages when fine markers are absent.
2. **Anatomical Niche Axis** ($\mathcal{A}_{\mathrm{UBERON}}$): Constrained by `UBERON` `is_a` / `part_of` tissue compatibility (automatically projecting foreign-organ priors upward to compatible ancestors while supporting pure anatomical specialization within the sampled organ).
3. **Developmental & Maturation Stage Axis** ($\mathcal{D}_{\mathrm{stage}}$): Separates stem/progenitor niches, embryonic or thymic developmental contexts, and intermediate precursors (e.g., promonocytes) from mature terminal states.
4. **Physiological & Functional State Axis** ($\mathcal{S}_{\mathrm{state}}$): Captures cross-lineage physiological overlays such as S/G2/M mitotic cycling (`MKI67/TOP2A+`), effector activation, or 40%–75% oxidative mitochondrial load—flagging `proliferation_state_masked` when active mitosis obscures fine subtype receptors rather than miscalling cycling cells as a separate lineage.
5. **Orthogonally Decoupled Technical Confounder Vector** ($\mathcal{T}_{\mathrm{QC}}$): Quantifies dissociation stress (`UCell`), ambient RNA (`DecontX`), microfluidic doublets (`scDblFinder`), and within-batch `3-MAD` depth/MT tails independently—preventing `FOS/JUN` stress clusters or ambient bleed from being misidentified as novel subtypes while preserving 100% of raw counts and cells across 16 standardized `.obs` columns in `annotated.h5ad`.

### Comparison With Mainstream Annotation Paradigms

| Paradigm | Representative Tools | Typical Limitation | `scVerity` Mechanism |
| :--- | :--- | :--- | :--- |
| **Clustering + Manual Markers** | Standard `Scanpy` / `Seurat` | A single Leiden resolution misses `< 0.2%` rare cells and often splits clusters along cell-cycle or stress axes. | Continuous multi-resolution stability graph in Stage 1; confounder-decoupled donor-replicated local Split/Merge and single-cell rare recall in Stage 3. |
| **Reference Transcriptome Mapping** | `SingleR`, `Azimuth` | Bound to flat labels of one reference atlas; sensitive to tissue-specific stress and state shifts. | Couples product-manifold local priors with `Cell Ontology` `is_a` hierarchy and `UBERON` anatomical compatibility. |
| **Static Classifiers / Foundation Models** | `CellTypist`, `SCimilarity` | Single-pass static flat calls without local raw-count verification on uncovered tissues or heavy ambient soup. | Uses `scManifold` (recorded as `Provider` in output logs) as a local prior verified against exclusive markers on raw integer counts. |
| **Cluster-Marker LLM Prompts** | `CASSIA`, `mLLMCelltype` | Prompting LLMs with cluster top genes mistakes ambient bleed, doublets, or `FOS/JUN` stress for novel subtypes. | Computes all DE statistics and the four-axis QC vector $\mathcal{T}_{\mathrm{QC}}$ deterministically on raw counts, decoupling confounders in Stage 3. |

---

## 2. Scope of Applicability & Technical Boundaries

The table below defines `scVerity`'s biological and assay boundaries (see [Three-Stage Workflow & I/O Specification](02_components.md) for `.h5ad` input and 16-column output specifications):

| Dimension | Supported Scope (In-Scope) | Out-of-Scope / Auto-Blocked Boundaries |
| :--- | :--- | :--- |
| **Species & Chimeras** | • **Human** (*Homo sapiens*, `NCBITaxon:9606`) native full-stack support (`scManifold` weights, query-study-excluded curated marker library [logged as `KG`], and `UBERON` anatomy rules are human-specific);<br>• **Patient-derived xenografts** (`PDX`) & human–mouse chimeras: data intake automatically extracts human cells (`>= 90%` human UMI) and strips mouse genes. | Non-human datasets (mouse, rat, non-human primates `MAMU-*`, zebrafish, *Drosophila*, etc.) are automatically detected and blocked at intake to prevent cross-species misannotation. |
| **Human Organs & Contexts** | • **15 human organ systems** (57 `UBERON` anatomical tissues) across healthy homeostasis, development, tumor/inflammatory microenvironments, and organoids/`iPSC` models;<br>• Resolves both `scManifold`'s `201` canonical `Cell Ontology` terms and **reference-uncovered tissue-specific lineages** (e.g., chondrocytes, atrial/ventricular cardiomyocytes) via local raw-count markers. | Identifies epithelial cell-of-origin, stromal, and immune subsets in tumors; somatic aneuploid subclone calling defined purely by copy-number variations (CNVs) should be paired downstream with `inferCNV` or `Numbat`. |
| **Modalities & Platforms** | • **Whole-cell scRNA-seq** and **single-nucleus snRNA-seq**;<br>• **Multimodal RNA gene expression (GEX)**: automatically strips `10x Multiome` ATAC peaks, `CITE-seq` antibody/hashtag channels (`ADT/HTO`), and `ERCC` spike-ins;<br>• **25 chemistries across 5 platform families** (droplet, microwell, split-pool combinatorial, plate full-length `Smart-seq2/3`, and multi-platform cohorts). | • Standalone `scATAC-seq` peak matrices or standalone protein `ADT` matrices;<br>• Undeconvolved multi-cell spatial spots (`Visium` / `Slide-seq`) and `< 1,200`-gene targeted panels (small `Xenium` / `MERFISH` / `CosMx` panels);<br>• `Bulk RNA-seq`, pre-aggregated pseudobulk tables, or `< 50`-cell datasets. |

:::{dropdown} View full list of 15 supported human organ systems and 25 assay platforms
- **15 Organ Systems (57 `UBERON` Tissues)**: (1) Hematopoietic & lymphoid (`PBMC`, whole/cord blood, adult & fetal bone marrow, thymus, spleen, lymph node, tonsil); (2) Respiratory (lung parenchyma, airway, nasal mucosa, `BALF`, pleura); (3) Cardiovascular (atria, ventricles, valves, vasculature); (4) Renal & urinary (kidney cortex/medulla, ureter, bladder); (5) Gastrointestinal (oral/salivary, esophagus, stomach, small intestine, colon/rectum, ascites); (6) Hepatobiliary & pancreatic (liver, biliary tree, exocrine pancreas, islets); (7–9) CNS/PNS, sensory (retina/cornea/inner ear), and endocrine (thyroid/adrenal/pituitary); (10–15) Male/female reproductive (prostate, testis, mammary, ovary, uterus), maternal–fetal placenta/embryo, skin, skeletal muscle, adipose, and articular cartilage/meniscus/synovium.
- **25 Platforms Across 5 Families**: (1) Droplet (`10x Chromium 3' v1–v4 GEM-X`, `10x 5' v1–v3`, `10x Flex FFPE`, `inDrop`, `Drop-seq`, `MGI DNBelab C4`, `PIPseq`); (2) Microwell (`BD Rhapsody WTA`, `Seq-Well`, `Microwell-seq`, `Singleron GEXSCOPE`); (3) Combinatorial split-pool (`Parse Evercode`, `ScaleBio`, `sci-RNA-seq3 / SPLiT-seq`); (4) Plate full-length/UMI (`Smart-seq2` integer read counts, `Smart-seq3`, `CEL-Seq2 / MARS-seq`); (5) Multi-platform cohorts.
:::
