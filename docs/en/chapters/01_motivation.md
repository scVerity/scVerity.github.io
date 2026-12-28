# Design Principles & Scope

## 1. Motivation: Local Similarity on Continuous Atlases and Multi-Attribute Ontology Decomposition

Cell-type annotation in single-cell and single-nucleus transcriptomics (scRNA-seq and snRNA-seq) must reconcile **local geometry across continuous expression landscapes** with **discrete, multi-attribute biological definitions**. Standard single-resolution clustering and one-shot classifiers face well-known trade-offs in both regimes: in continuous expression space, sequencing-depth variation, batch effects, and enzymatic dissociation stress can distort cell-to-cell neighborhood distances; in discrete labeling, cell lineage, anatomical origin, developmental stage, cell-cycle state, and technical artifacts (such as doublets or ambient RNA) are often collapsed into a single flat set of mutually exclusive cluster strings.

`scVerity` addresses these two regimes together by pairing local neighborhood construction with ontology-constrained attribute decomposition (Figure 1):

```{figure} ../_static/figures/motivation-manifold-attributes-en.svg
:name: fig-en-ch01-motivation
:alt: Local biological similarity on continuous atlases and ontology-constrained attribute decomposition
:width: 96%
:align: center

Local similarity on continuous expression landscapes and multi-attribute biological decomposition: (A) preserving local transcriptional similarity on the continuous expression manifold $\mathcal{M}$ across both compact differentiated/rare cell types and smooth developmental or spatial gradients; (B) decomposing discrete cell annotations across an ontology-constrained product space of biological attributes $\mathcal{L}_{\mathrm{CL}} \times \mathcal{A}_{\mathrm{UBERON}} \times \mathcal{D}_{\mathrm{stage}} \times \mathcal{S}_{\mathrm{state}}$, recorded independently of cell-level technical QC metrics $\mathcal{T}_{\mathrm{QC}}$.
```

### 1.1 Continuous Landscapes: Preserving Local Biological Similarity

In transcriptomic space, terminally differentiated cells and discrete rare subsets (such as neural-crest-derived Schwann cells in pancreatic islets) typically form compact clusters, whereas differentiating progenitors, immune activation states, and spatially zoned populations (such as vascular mural pericyte–smooth muscle transitions or inner-to-outer meniscus fibrocartilage gradients) vary smoothly without sharp cluster boundaries.

To keep local neighborhoods aligned with biological similarity, `scVerity` first projects sparse raw integer counts through its pretrained pan-organ reference model (`scManifold`) onto a continuous expression manifold $\mathcal{M}$ structured by the Cell Ontology hierarchy, providing stable local lineage priors across varying library depths. On the query dataset, kNN graph construction then controls for high mitochondrial RNA dilution and acute enzymatic dissociation stress. When QC-passing singlets genuinely co-express adjacent lineage programs along a smooth gradient without a discrete transcriptional boundary, `scVerity` flags them as a `transitional_continuum` anchored to their shared Cell Ontology parent term rather than imposing an arbitrary cluster split.

### 1.2 Discrete Annotation: Ontology-Constrained Biological Attribute Product Space

Where replicated marker expression supports a discrete label, a cell's biological annotation is modeled as a tuple $y_i$ within an anatomically admissible subset of a four-dimensional biological product space, alongside an independently recorded vector of technical QC metrics $\mathbf{t}_i$:

$$
y_i \in \mathcal{Y}_{\mathrm{adm}} \subset \mathcal{L}_{\mathrm{CL}} \times \mathcal{A}_{\mathrm{UBERON}} \times \mathcal{D}_{\mathrm{stage}} \times \mathcal{S}_{\mathrm{state}}, \qquad \mathbf{t}_i \in \mathcal{T}_{\mathrm{QC}}
$$

Each component captures a distinct biological or experimental factor:
- **Cell lineage hierarchy** ($\mathcal{L}_{\mathrm{CL}}$): Defined over the Cell Ontology (CL) `is_a` directed acyclic graph. Cells are mapped to fine terminal subtypes when lineage-specific markers replicate across donors, or retained at a supported parent lineage node when coverage or state variation precludes finer resolution.
- **Anatomical context** ($\mathcal{A}_{\mathrm{UBERON}}$): Uses UBERON tissue relationships to restrict admissible terms $\mathcal{Y}_{\mathrm{adm}}$ to cell types compatible with the sampled organ, ruling out ectopic cross-organ calls while supporting tissue-specialized terms.
- **Developmental and maturation stage** ($\mathcal{D}_{\mathrm{stage}}$): Distinguishes stem and progenitor populations, fetal or pediatric precursors, and mature adult cell states.
- **Physiological and functional state** ($\mathcal{S}_{\mathrm{state}}$): Captures cross-lineage physiological programs such as mitotic proliferation (*MKI67*<sup>+</sup>/*TOP2A*<sup>+</sup>), effector activation, or elevated oxidative phosphorylation in metabolically active tissues (e.g., cardiomyocytes and renal tubules). When active mitosis obscures fine subtype markers, cells are flagged as `proliferation_state_masked` rather than misclassified as a separate lineage.
- **Cell-level technical QC metrics** ($\mathcal{T}_{\mathrm{QC}}$): Independently records dissociation stress, ambient RNA contamination, doublet scores, and within-batch library-depth/mitochondrial outliers, preventing artifact-driven clusters from being misannotated as novel subtypes while preserving all cells in `annotated.h5ad` for customizable downstream filtering.

### Comparison with Common Annotation Approaches

| Approach | Representative Tools | Common Limitations | How `scVerity` Addresses It |
| :--- | :--- | :--- | :--- |
| **Unsupervised clustering + manual markers** | Standard Scanpy / Seurat workflows | A single clustering resolution masks rare within-cluster subsets and often over-splits clusters along cell-cycle or dissociation-stress gradients. | Retains multi-resolution Leiden partitions and combines Stage 3 local subclustering/merging with within-cluster detection of rare subpopulations. |
| **Reference transcriptome correlation** | SingleR, Azimuth | Constrained to the flat label vocabulary of a single reference atlas and sensitive to physiological state shifts across tissues. | Combines pan-organ continuous manifold priors with the Cell Ontology `is_a` hierarchy and UBERON anatomical compatibility. |
| **Static classifiers / foundation models** | CellTypist, SCimilarity | Single-pass static predictions lack local raw-count verification when encountering out-of-reference cell types or high ambient RNA background. | Treats reference projections as initial priors that must be verified against cross-donor lineage markers on raw integer counts. |
| **Cluster top-gene LLM prompting** | CASSIA, mLLMCelltype | Prompting LLMs solely with cluster top DE genes can mistake ambient RNA contamination, doublets, or stress transcripts for novel subtypes. | Evaluates differential markers jointly with cell-level QC metrics $\mathcal{T}_{\mathrm{QC}}$ on raw integer counts before finalizing lineage terms. |

---

## 2. Scope and Dataset Boundaries

`scVerity` is designed for human single-cell and single-nucleus RNA-seq data. The table below summarizes supported experimental designs and out-of-scope inputs rejected during input validation (see [Workflow & Data Schema](02_components.md) for `.h5ad` format details):

| Dimension | Supported Scope | Out-of-Scope Boundaries |
| :--- | :--- | :--- |
| **Species and chimeras** | Human (*Homo sapiens*, `NCBITaxon:9606`) scRNA-seq and snRNA-seq; patient-derived xenografts (PDX) and human–mouse chimeras (preprocessing automatically extracts human singlets and removes mouse features). | Non-human datasets (mouse, rat, non-human primates, zebrafish, *Drosophila*, etc.) are flagged and stopped during input validation to prevent cross-species misannotation. |
| **Organs and biological settings** | 15 human organ systems (57 UBERON anatomical tissues) spanning healthy homeostasis, embryonic/pediatric development, tumor and inflammatory microenvironments, and organoid/iPSC systems, including out-of-reference tissue-specific cell types (e.g., articular chondrocytes, atrial/ventricular cardiomyocytes). | Annotates epithelial cell-of-origin, stromal, and immune populations in tumors; subclonal aneuploidy calling defined purely by somatic copy-number alterations (CNVs) should be performed downstream with inferCNV or Numbat. |
| **Modalities and platforms** | Whole-cell scRNA-seq, single-nucleus snRNA-seq, and the RNA expression matrix of multimodal assays (automatically separating 10x Multiome ATAC peaks, CITE-seq ADT/HTO protein channels, and ERCC spike-ins) across 25 chemistries in 5 platform families. | Standalone scATAC-seq peak matrices, standalone surface-protein ADT matrices, undeconvolved multi-cell spatial spots (e.g., Visium), small targeted spatial panels, bulk RNA-seq, or pre-aggregated pseudobulk tables. |

:::{dropdown} View supported human organ systems (15) and assay platforms (25)
- **15 Human Organ Systems (57 UBERON Tissues)**:
  - *Hematopoietic and lymphoid*: peripheral blood mononuclear cells (PBMC), whole blood, cord blood, adult and fetal bone marrow, thymus, spleen, lymph node, tonsil;
  - *Respiratory, cardiovascular, and renal*: lung parenchyma, trachea/bronchi, nasal mucosa, bronchoalveolar lavage fluid (BALF), pleural effusion; atria, ventricles, heart valves, aorta and peripheral vasculature; kidney cortex/medulla, ureter, bladder;
  - *Gastrointestinal and hepatobiliary–pancreatic*: oral mucosa/salivary glands, esophagus, stomach, small intestine, colon/rectum, ascites; liver, biliary tract, exocrine pancreas, pancreatic islets;
  - *Neural, sensory, and endocrine*: central and peripheral nervous tissue; retina, cornea, inner ear; thyroid, adrenal gland, pituitary;
  - *Reproductive, developmental, and musculoskeletal/cutaneous*: prostate, testis, mammary gland, ovary, uterus; maternal–fetal placenta and embryonic tissues; skin, skeletal muscle, adipose tissue, articular cartilage, meniscus, and synovium.
- **25 Platforms Across 5 Assay Families**:
  - *Droplet microfluidics*: 10x Chromium 3' (v1–v4 GEM-X), 10x Chromium 5' (v1–v3), 10x Flex (FFPE), inDrop, Drop-seq, MGI DNBelab C4, PIPseq;
  - *Microwell arrays*: BD Rhapsody WTA, Seq-Well, Microwell-seq, Singleron GEXSCOPE;
  - *Split-pool combinatorial indexing*: Parse Evercode, ScaleBio, sci-RNA-seq3 / SPLiT-seq;
  - *Plate-based full-length or UMI*: Smart-seq2 (gene-level integer read counts), Smart-seq3, CEL-Seq2 / MARS-seq;
  - *Multi-platform cohorts*: Integrated studies combining droplet and plate-based chemistries.
:::
