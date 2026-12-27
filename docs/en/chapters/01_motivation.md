# Background, Core Motivation & Scope

## 1. Core Motivation: Local Biological Similarity on Continuous Atlases & Discrete Cartesian Attribute Basis Space

Single-cell and single-nucleus transcriptomic annotation must reconcile **continuous manifold geometry** with **multi-attribute discrete biological definitions**. Conventional single-resolution clustering and flat classifiers struggle on both fronts: on continuous atlases, sequencing depth shifts, batch effects, and dissociation stress distort local cell-to-cell neighborhoods; in discrete naming, cell lineage, anatomical niche, developmental stage, cell-cycle activity, and capture artifacts get collapsed into a single flat list of mutually exclusive cluster strings.

`scVerity` is built around two complementary principles addressing the continuous and discrete regimes:

```{figure} ../_static/figures/motivation-manifold-attributes-en.svg
:name: fig-en-ch01-motivation
:alt: Continuous local biological similarity and discrete ontology-constrained Cartesian basis space diagram
:width: 96%
:align: center

Continuous local biological fidelity and discrete Cartesian basis decomposition: (A) preserving local biological neighborhood similarity on the continuous expression manifold $\mathcal{M}$ across both compact canalized/rare subsets and smooth developmental or spatial continua; (B) decomposing discrete cell representations across an ontology-constrained Cartesian basis space $\mathcal{L}_{\mathrm{CL}} \times \mathcal{A}_{\mathrm{UBERON}} \times \mathcal{D}_{\mathrm{stage}} \times \mathcal{S}_{\mathrm{state}}$, orthogonally decoupled from the four-axis technical confounder vector $\mathcal{T}_{\mathrm{QC}}$.
```

### 1.1 Continuous Atlas Regime — Preserving Local Biological Similarity

In gene-expression space, terminally differentiated cells form compact local modes whereas differentiating progenitors, immune activation states, and spatially zoned populations (such as mural pericyte–smooth muscle or meniscus fibrocartilage gradients) vary smoothly along continuous trajectories. To ensure that **local neighborhoods faithfully reflect biological similarity**:

- **Local neighborhood anchoring on the continuous manifold**: `scManifold` (`scVerity`'s pretrained pan-organ human reference model) maps sparse raw integer counts onto a continuous expression manifold $\mathcal{M}$ that couples `Cell Ontology` hierarchical relationships with local neighborhood similarity, maintaining stable local reference anchors for low-frequency rare populations and transitional cells across varying sequencing depths.
- **Deconfounded local graph & continuum preservation**: On the query dataset, local neighborhood construction removes distortions from mitochondrial RNA dilution and acute enzymatic dissociation stress. Where clean singlets genuinely co-express adjacent sibling programs without a discrete transcriptional jump, `scVerity` preserves them as a `transitional_continuum` anchored to their shared `Cell Ontology` parent rather than fabricating an artificial cut.

### 1.2 Discrete Definition Regime — Ontology-Constrained Cartesian Basis Space of Biological Attributes

When discrete characterization is supported by evidence, a cell's biological definition is represented not as a flat label, but as coordinates in an **ontology-constrained Cartesian basis space** spanned by four quasi-orthogonal biological attribute axes, decoupled from technical confounders:

$$y_i \in \mathcal{Y}_{\mathrm{adm}} \subset \mathcal{L}_{\mathrm{CL}} \times \mathcal{A}_{\mathrm{UBERON}} \times \mathcal{D}_{\mathrm{stage}} \times \mathcal{S}_{\mathrm{state}}, \qquad \mathbf{t}_i \in \mathcal{T}_{\mathrm{QC}}$$

1. **Core Lineage Hierarchy Axis** ($\mathcal{L}_{\mathrm{CL}}$): Anchored to the `Cell Ontology` (`CL`) `is_a` directed acyclic graph—resolving fine terminal subtypes when exclusive markers replicate across donors, or stopping conservatively at verified parent lineages when fine markers are absent.
2. **Anatomical Niche Axis** ($\mathcal{A}_{\mathrm{UBERON}}$): Constrained by `UBERON` anatomical tissue compatibility $\mathcal{Y}_{\mathrm{adm}}$, excluding foreign-organ labels while supporting organ-specific anatomical specialization.
3. **Developmental & Maturation Stage Axis** ($\mathcal{D}_{\mathrm{stage}}$): Separates stem/progenitor niches, developmental contexts, and intermediate precursors from mature terminal states.
4. **Physiological & Functional State Axis** ($\mathcal{S}_{\mathrm{state}}$): Captures cross-lineage physiological overlays such as mitotic cycling (`MKI67/TOP2A+`), effector activation, or high oxidative mitochondrial load in cardiomyocytes and renal tubules—flagging `proliferation_state_masked` when active mitosis obscures fine subtype receptors rather than miscalling cycling cells as a separate lineage.
5. **Orthogonally Decoupled Technical Confounder Vector** ($\mathcal{T}_{\mathrm{QC}}$): Quantifies dissociation stress, ambient RNA, microfluidic doublets, and depth/mitochondrial outliers independently—preventing stress clusters or ambient bleed from being misidentified as novel subtypes while preserving 100% of raw counts and cells in `annotated.h5ad`.

### Comparison With Mainstream Annotation Paradigms

| Paradigm | Representative Tools | Typical Limitation | `scVerity` Design Principle |
| :--- | :--- | :--- | :--- |
| **Clustering + Manual Markers** | Standard `Scanpy` / `Seurat` | A single clustering resolution misses rare cells and often splits clusters along cell-cycle or stress axes. | Multi-scale local graph paired with Stage 3 closed-loop Split/Merge and single-cell rare population recall. |
| **Reference Transcriptome Mapping** | `SingleR`, `Azimuth` | Bound to flat labels of one reference atlas; sensitive to tissue-specific stress and state shifts. | Couples continuous manifold priors with `Cell Ontology` `is_a` hierarchy and `UBERON` anatomical compatibility. |
| **Static Classifiers / Foundation Models** | `CellTypist`, `SCimilarity` | Single-pass static flat calls without local raw-count verification on uncovered tissues or heavy ambient soup. | Treats reference projections as initial cues that must be verified against exclusive markers on raw integer counts. |
| **Cluster-Marker LLM Prompts** | `CASSIA`, `mLLMCelltype` | Prompting LLMs with cluster top genes mistakes ambient bleed, doublets, or stress genes for novel subtypes. | Computes differential statistics and the four-axis QC vector $\mathcal{T}_{\mathrm{QC}}$ on raw integer counts, decoupling confounders in Stage 3. |

---

## 2. Scope of Applicability & Technical Boundaries

The table below defines `scVerity`'s biological and assay boundaries (see [Three-Stage Workflow & I/O Specification](02_components.md) for `.h5ad` input and output specifications):

| Dimension | Supported Scope (In-Scope) | Out-of-Scope / Auto-Blocked Boundaries |
| :--- | :--- | :--- |
| **Species & Chimeras** | • **Human** (*Homo sapiens*, `NCBITaxon:9606`) scRNA-seq and snRNA-seq datasets;<br>• **Patient-derived xenografts** (`PDX`) & human–mouse chimeras: data intake automatically extracts human cells and strips mouse features. | Non-human datasets (mouse, rat, non-human primates, zebrafish, *Drosophila*, etc.) are automatically detected and blocked at intake to prevent cross-species misannotation. |
| **Human Organs & Contexts** | • **15 human organ systems** (57 `UBERON` anatomical tissues) across healthy homeostasis, development, tumor/inflammatory microenvironments, and organoids/`iPSC` models;<br>• Resolves both pretrained reference cell types and **reference-uncovered tissue-specific lineages** (e.g., chondrocytes, atrial/ventricular cardiomyocytes) via local raw-count markers. | Identifies epithelial cell-of-origin, stromal, and immune subsets in tumors; somatic aneuploid subclone calling defined purely by copy-number variations (CNVs) should be paired downstream with `inferCNV` or `Numbat`. |
| **Modalities & Platforms** | • **Whole-cell scRNA-seq** and **single-nucleus snRNA-seq**;<br>• **Multimodal RNA gene expression (GEX)**: automatically strips `10x Multiome` ATAC peaks, `CITE-seq` antibody/hashtag channels (`ADT/HTO`), and `ERCC` spike-ins;<br>• **25 chemistries across 5 platform families** (droplet, microwell, split-pool combinatorial, plate full-length `Smart-seq2/3`, and multi-platform cohorts). | • Standalone `scATAC-seq` peak matrices or standalone protein `ADT` matrices;<br>• Undeconvolved multi-cell spatial spots (`Visium` / `Slide-seq`) and small targeted spatial gene panels;<br>• `Bulk RNA-seq`, pre-aggregated pseudobulk tables, or tiny sample sizes. |

:::{dropdown} View full list of 15 supported human organ systems and 25 assay platforms
- **15 Organ Systems (57 `UBERON` Tissues)**: (1) Hematopoietic & lymphoid (`PBMC`, whole/cord blood, adult & fetal bone marrow, thymus, spleen, lymph node, tonsil); (2) Respiratory (lung parenchyma, airway, nasal mucosa, `BALF`, pleura); (3) Cardiovascular (atria, ventricles, valves, vasculature); (4) Renal & urinary (kidney cortex/medulla, ureter, bladder); (5) Gastrointestinal (oral/salivary, esophagus, stomach, small intestine, colon/rectum, ascites); (6) Hepatobiliary & pancreatic (liver, biliary tree, exocrine pancreas, islets); (7–9) CNS/PNS, sensory (retina/cornea/inner ear), and endocrine (thyroid/adrenal/pituitary); (10–15) Male/female reproductive (prostate, testis, mammary, ovary, uterus), maternal–fetal placenta/embryo, skin, skeletal muscle, adipose, and articular cartilage/meniscus/synovium.
- **25 Platforms Across 5 Families**: (1) Droplet (`10x Chromium 3' v1–v4 GEM-X`, `10x 5' v1–v3`, `10x Flex FFPE`, `inDrop`, `Drop-seq`, `MGI DNBelab C4`, `PIPseq`); (2) Microwell (`BD Rhapsody WTA`, `Seq-Well`, `Microwell-seq`, `Singleron GEXSCOPE`); (3) Combinatorial split-pool (`Parse Evercode`, `ScaleBio`, `sci-RNA-seq3 / SPLiT-seq`); (4) Plate full-length/UMI (`Smart-seq2` integer read counts, `Smart-seq3`, `CEL-Seq2 / MARS-seq`); (5) Multi-platform cohorts.
:::
