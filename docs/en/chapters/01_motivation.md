# Background, Motivation & Scope

## 1. Biological Motivation

Automated cell-type identification in human single-cell and single-nucleus transcriptomics (scRNA-seq / snRNA-seq) faces two coupled challenges:

1. **Continuous biological states vs. standardized cross-study nomenclature**: Developmental progenitors, tissue adaptation, immune activation, and mitotic cycling (`MKI67+`) form continuous gradients, while free-text study labels hinder cross-cohort integration. `scVerity` anchors all calls to the `Cell Ontology` (`CL`) directed acyclic hierarchy—resolving fine subtypes when evidence is decisive, or stopping at parent lineages and flagging transitional continua when fine boundaries are ambiguous.
2. **Core lineage signals entangled with technical & physiological confounders**: **Ambient RNA soup**, **microfluidic doublets**, **collagenase dissociation stress** (`FOS/JUN/HSPA1A`), and **40%–75% physiological mitochondrial RNA** in oxidative parenchymal cells (heart, kidney, liver) mislead single-pass classifiers and top-marker LLM prompts while causing severe cell loss under rigid global cutoffs.

```{figure} ../_static/figures/motivation-manifold-attributes-en.svg
:name: fig-en-ch01-motivation
:width: 94%
:align: center

Continuous manifold density and single-cell expression decomposition: (A) differentiated lineages form high-density modes whereas differentiating or activated cells vary continuously; (B) observed profiles superimpose core lineage, anatomical niche, cell cycle, and experimental stress or capture noise.
```

### Comparison With Mainstream Annotation Paradigms

| Paradigm | Representative Tools | Typical Limitation | `scVerity` Mechanism |
| :--- | :--- | :--- | :--- |
| **Clustering + Manual Markers** | Standard `Scanpy` / `Seurat` | A single Leiden resolution rarely fits both major populations and `< 0.2%` rare cells. | Multi-resolution stability scan in Stage 1; donor-replicated local Split/Merge and single-cell rare recall in Stage 3. |
| **Reference Transcriptome Mapping** | `SingleR`, `Azimuth` | Bound to one reference atlas; sensitive to tissue-specific stress and disease shifts. | Combines pan-organ priors, `Cell Ontology` hierarchy, and anatomical tissue compatibility. |
| **Static Classifiers / Foundation Models** | `CellTypist`, `SCimilarity` | Single-pass static calls without local verification on uncovered tissues or heavy ambient soup. | Treats `scManifold` (`scVerity`'s pretrained pan-organ reference classifier) as an initial prior verified on local raw integer counts. |
| **Cluster-Marker LLM Prompts** | `CASSIA`, `mLLMCelltype` | Prompting LLMs with cluster-average top genes can mistake ambient bleed, doublets, or `FOS/JUN` stress for novel subtypes. | Computes all DE and QC models deterministically in local Python/R on raw counts and rules out confounders in Stage 3. |

---

## 2. Scope of Applicability & Technical Boundaries

The table below defines `scVerity`'s biological and assay boundaries (for `.h5ad` raw-count and `.obs` column conventions, see [Three-Stage Workflow & I/O Specification](02_components.md)):

| Dimension | Supported Scope (In-Scope) | Out-of-Scope / Auto-Blocked Boundaries |
| :--- | :--- | :--- |
| **Species & Chimeras** | • **Human** (*Homo sapiens*, `NCBITaxon:9606`) native full-stack support (`scManifold` weights, curated human markers, and `UBERON` anatomy rules are human-specific);<br>• **Patient-derived xenografts** (`PDX`) & human–mouse chimeras: data intake automatically extracts human cells (`>= 90%` human UMI) and strips mouse genes. | Non-human datasets (mouse, rat, non-human primates `MAMU-*`, zebrafish, *Drosophila*, etc.) are automatically detected and blocked at intake to prevent cross-species misannotation. |
| **Human Organs & Contexts** | • **15 human organ systems** (57 `UBERON` anatomical tissues) across healthy homeostasis, development, tumor/inflammatory microenvironments, and organoids/`iPSC` models;<br>• Resolves both `scManifold`'s `201` canonical `Cell Ontology` terms and **reference-uncovered lineages** (e.g., chondrocytes, atrial/ventricular cardiomyocytes) via local raw-count markers. | Identifies epithelial cell-of-origin, stromal, and immune subsets in tumors; somatic aneuploid subclone calling defined purely by copy-number variations (CNVs) should be paired downstream with `inferCNV` or `Numbat`. |
| **Modalities & Platforms** | • **Whole-cell scRNA-seq** and **single-nucleus snRNA-seq**;<br>• **Multimodal RNA gene expression (GEX)**: automatically strips `10x Multiome` ATAC peaks, `CITE-seq` antibody/hashtag channels (`ADT/HTO`), and `ERCC` spike-ins;<br>• **25 chemistries across 5 platform families** (droplet, microwell, split-pool combinatorial, plate full-length `Smart-seq2/3`, and multi-platform cohorts). | • Standalone `scATAC-seq` peak matrices or standalone protein `ADT` matrices;<br>• Undeconvolved multi-cell spatial spots (`Visium` / `Slide-seq`) and `< 1,200`-gene targeted panels (small `Xenium` / `MERFISH` / `CosMx` panels);<br>• `Bulk RNA-seq`, pre-aggregated pseudobulk tables, or `< 50`-cell datasets. |

:::{dropdown} View full list of 15 supported human organ systems and 25 assay platforms
- **15 Organ Systems (57 `UBERON` Tissues)**: (1) Hematopoietic & lymphoid (`PBMC`, whole/cord blood, adult & fetal bone marrow, thymus, spleen, lymph node, tonsil); (2) Respiratory (lung parenchyma, airway, nasal mucosa, `BALF`, pleura); (3) Cardiovascular (atria, ventricles, valves, vasculature); (4) Renal & urinary (kidney cortex/medulla, ureter, bladder); (5) Gastrointestinal (oral/salivary, esophagus, stomach, small intestine, colon/rectum, ascites); (6) Hepatobiliary & pancreatic (liver, biliary tree, exocrine pancreas, islets); (7–9) CNS/PNS, sensory (retina/cornea/inner ear), and endocrine (thyroid/adrenal/pituitary); (10–15) Male/female reproductive (prostate, testis, mammary, ovary, uterus), maternal–fetal placenta/embryo, skin, skeletal muscle, adipose, and articular cartilage/meniscus/synovium.
- **25 Platforms Across 5 Families**: (1) Droplet (`10x Chromium 3' v1–v4 GEM-X`, `10x 5' v1–v3`, `10x Flex FFPE`, `inDrop`, `Drop-seq`, `MGI DNBelab C4`, `PIPseq`); (2) Microwell (`BD Rhapsody WTA`, `Seq-Well`, `Microwell-seq`, `Singleron GEXSCOPE`); (3) Combinatorial split-pool (`Parse Evercode`, `ScaleBio`, `sci-RNA-seq3 / SPLiT-seq`); (4) Plate full-length/UMI (`Smart-seq2` integer read counts, `Smart-seq3`, `CEL-Seq2 / MARS-seq`); (5) Multi-platform cohorts.
:::
