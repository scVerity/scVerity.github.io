# Biological Background & Scope of Applicability

## 1. Biological Motivation

Automated cell-type identification in human single-cell and single-nucleus transcriptomics (scRNA-seq / snRNA-seq) must address two coupled challenges:

1. **Bridging continuous transcriptional states and standardized ontology nomenclature**: Terminally differentiated lineages form compact modes in expression space, whereas developmental progenitors, tissue adaptation, immune activation, and mitotic cycling (`MKI67+`) form continuous gradients. Free-text naming hinders cross-study integration. `scVerity` anchors all predictions to the **`Cell Ontology` (`CL`)** DAG—ensuring standardized pan-organ nomenclature while stopping at supported parent terms or flagging transitional continua when fine-subtype evidence is ambiguous.
2. **Decoupling core cell lineage from experimental & biophysical confounders**: Observed transcriptional shifts often stem from **ambient RNA soup** shed by secretory/parenchymal cells, **microfluidic doublets**, **collagenase dissociation stress (`FOS/JUN/HSPA1A`)**, or **40%–75% physiological mitochondrial RNA abundance** in oxidative tissues (heart, renal cortex, liver)—all of which mislead static classifiers and marker-only LLM prompts.

```{figure} ../_static/figures/motivation-manifold-attributes-en.svg
:name: fig-en-ch01-motivation
:width: 96%
:align: center

Continuous manifold density and single-cell attribute decomposition: (A) differentiated lineages form high-density modes while differentiating or activated cells vary continuously; (B) observed profiles combine core lineage with anatomical niche, maturation stage, physiological state, and experimental stress or capture noise.
```

## 2. Scope of Applicability & Technical Boundaries

Check your dataset against the bioinformatics scope below before running `scVerity`:

| Dimension | Supported Scope (In-Scope) | Out-of-Scope Boundaries |
| :--- | :--- | :--- |
| **Species & Chimeric PDX** | • **Human (*Homo sapiens*, `NCBITaxon:9606`)** native full-stack support (`scManifold` weights, curated human marker panels, MSigDB gene sets, and `UBERON` anatomical rules are calibrated on the human genome);<br>• **Human–Mouse Chimeric / `PDX` Xenografts**: when human (`ENSG`/`GRCh38_`) and mouse (`ENSMUSG`/`mm10_`) features coexist, Stage 0 automatically extracts human single cells (human UMI ratio `>= 90%`) and strips mouse genes prior to annotation. | Non-human species (mouse, rat, non-human primates `MAMU-*`, zebrafish, *Drosophila*, etc.) are automatically detected from Ensembl prefixes, MHC loci, and mitochondrial nomenclature and rejected at Stage 0 to prevent cross-species misannotation. |
| **Human Organ Systems & Contexts** | **15 human organ systems (`57` `UBERON` tissues)**:<br>• Hematopoietic & lymphoid (`PBMC`, whole/cord blood, adult & fetal bone marrow, thymus, spleen, lymph node, tonsil)<br>• Respiratory, cardiovascular & renal (lung, airway, nasal mucosa, `BALF`, pleura; heart chambers/valves & vasculature; kidney & bladder)<br>• GI & hepatobiliary-pancreatic (oral/salivary, esophagus, stomach, small intestine, colon/rectum, ascites; liver, biliary tree, exocrine pancreas & islets)<br>• Nervous, sensory & endocrine (brain regions, spinal cord, peripheral nerve, `CSF`; retina/cornea, inner ear; thyroid, adrenal, pituitary)<br>• Reproductive, maternal–fetal, skin & musculoskeletal (prostate, testis, mammary, ovary, uterus, placenta/decidua, fetal tissues, skin, skeletal muscle, adipose, articular cartilage/meniscus/synovium)<br>• **Clinical & *in vitro* contexts**: healthy homeostasis, development, **solid-tumor microenvironments (TIL)**, multi-organ atlases, and *in vitro* organoids/`iPSC` cultures—resolving both **`202` reference-covered `Cell Ontology` terms** and **reference-uncovered (OOD) tissue-specific lineages** (e.g., chondrocytes, atrial/ventricular cardiomyocytes). | Resolves epithelial cell-of-origin, stromal, and immune lineages within tumor biopsies, whereas somatic aneuploid tumor vs. diploid normal subclone calling defined purely by CNVs or gene fusions should be paired downstream with dedicated CNV tools (`inferCNV` / `Numbat`). |
| **Assay Modalities & Platforms** | • **Whole-cell scRNA-seq** and **single-nucleus snRNA-seq** (automatically distinguished via low-MT + nuclear `MALAT1/NEAT1` triad profiles);<br>• **Multimodal RNA GEX extraction**: automatically strips ATAC peaks (`10x Multiome`), `ADT/HTO` antibody channels (`CITE-seq / Cell Hashing`), and `ERCC` spike-ins so total UMI denominators remain pure RNA;<br>• **25 chemistries across 5 platform families**: droplet (`10x Chromium 3' v1–v4 GEM-X`, `10x 5' v1–v3`, `10x Flex FFPE`, `inDrop`, `Drop-seq`, `MGI DNBelab C4`, `Fluent PIPseq`), microwell (`BD Rhapsody WTA`, `Seq-Well`, `Microwell-seq`, `Singleron GEXSCOPE`), combinatorial split-pool (`Parse Evercode`, `ScaleBio`, `sci-RNA-seq3 / SPLiT-seq`), plate full-length/UMI (`Smart-seq2` non-UMI integer read counts, `Smart-seq3`, `CEL-Seq2 / MARS-seq`), plus **multi-platform cohorts**. | • **Non-RNA matrices blocked**: standalone `scATAC-seq` chromatin-peak matrices and standalone `ADT` / cytometry protein matrices;<br>• **Multi-cell spatial spots & small targeted panels blocked**: undeconvolved spatial spot grids (`Visium` / `Slide-seq`) and `< 1,200`-gene targeted *in situ* or amplicon panels (e.g., small `Xenium`/`MERFISH`/`CosMx` panels lacking transcriptome-wide background);<br>• **Non-single-cell tables blocked**: sample-level `Bulk RNA-seq`, pre-aggregated pseudobulk matrices, or datasets with `< 50` single cells. |
| **Upstream Preprocessing & Scale** | • Expects **cell-called raw non-negative integer counts** (`>= 50` cells, e.g., Cell Ranger `filtered_feature_bc_matrix` or STARsolo filtered output; if an unfiltered `> 150k`-barcode droplet matrix is detected, Stage 0 offers a `UMI >= 200 & genes >= 100` empty-droplet pre-filter);<br>• Scales from **single-sample runs** to **multi-donor atlases of hundreds of thousands of cells** (`>= 3` donors activate paired `edgeR-QLF` and held-out-donor Split/Merge validation; single-donor runs use `COSG` and exclusionary co-expression). | **Strictly rejects `.h5ad` files storing only `log1p`, CPM/TPM, or Z-score / Pearson-residual floats without raw integer counts (or back-exponentiated pseudo-counts)**—`SCTransform v2`, `edgeR-QLF`, `DecontX`, and `scDblFinder` count models require true discrete integers. |

## 3. Comparison With Mainstream Annotation Approaches

| Category | Representative Tools | Common Limitations | How `scVerity` Addresses It |
| :--- | :--- | :--- | :--- |
| **Unsupervised Clustering + Manual Markers** | Standard Scanpy / Seurat | Time-consuming; a single Leiden resolution rarely fits both major parenchymal populations and `< 0.2%` rare cells. | Scans multi-resolution stability with donor-paired `edgeR-QLF` in Stage 1; refines subclusters and rescues single-cell rare subsets in Stage 3. |
| **Reference Transcriptome Mapping** | `SingleR`, `Azimuth` | Restricted to one reference atlas's labels; sensitive to tissue-specific stress and state shifts. | Integrates pan-organ manifold priors, `Cell Ontology` hierarchy, and anatomical compatibility constraints. |
| **Static Classifiers / Foundation Models** | `CellTypist`, `SCimilarity` | Single-pass static predictions without local raw-count verification on uncovered tissues or heavy ambient soup. | Treats manifold predictions as priors that must be verified on local raw integer counts via exclusionary markers across donors. |
| **Marker-Prompt LLM Tools** | `GPTCelltype`, `CASSIA` | Prompting LLMs with cluster-average top genes can mistake ambient bleed, doublets, or `FOS/JUN` stress for novel subtypes. | Computes all statistics deterministically in Python/R (`SCTransform v2`, `edgeR`, `DecontX`, `scDblFinder`, `UCell`) and explicitly rules out technical confounders in Stage 3. |

## References

1. Shen, Y., et al. (2026). *The cell cloud: Aligning systems biology concepts with new single-cell technologies*. **PLOS Biology**, 24(2), e3003645.
2. Heumos, L., et al. (2023). *Best practices for single-cell analysis across modalities*. **Nature Reviews Genetics**, 24, 550–572.
3. Choudhary, S., & Satija, R. (2022). *Comparison and evaluation of statistical error models for scRNA-seq*. **Genome Biology**, 23, 27.
4. Yang, S., et al. (2020). *Decontamination of ambient RNA in single-cell RNA-seq with DecontX*. **Genome Biology**, 21, 57.
5. Germain, P.-L., et al. (2021). *Doublet identification in single-cell sequencing data using scDblFinder*. **F1000Research**, 10, 979.
6. Andreatta, M., & Carmona, S. J. (2021). *UCell: Robust and scalable single-cell gene signature scoring*. **CSBJ**, 19, 3796–3798.
