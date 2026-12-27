# Case 2: Articular Meniscus — Stress Deconfounding, Closed-Loop Split & Continua

Dense fibrocartilage requires prolonged collagenase digestion that triggers **immediate-early (`FOS/JUN`) and heat-shock (`HSPA1A`) stress in >85% of cells**. In human articular meniscus (Fu *et al.*, *eLife* 2022; `34,962` cells), `scManifold` also lacks a native chondrocyte class (`12.4%` prior accuracy), while thousands of vascular mural (`PCL.1/2`) and myeloid (`Mac.Mo`) cells occupy genuine biological continua.

---

## 1. Running Annotation & Step-by-Step Walkthrough

Run a single command on the raw `.h5ad` file (append `-i` if you prefer to watch live progress and chat inside `scVerity TUI`):

```bash
scverity annotate .scverity-runtime/data/cohorts/meniscus/input.h5ad \
  --cluster-workers 16 \
  --output runs/meniscus
```

The run finishes in **9.6 minutes** across **34,962** cells. Let us trace what happens at each step under the hood.

### Step 1: Detecting Count Layers & Study Design (Stage 0)

`Intake Agent` locates the raw non-negative integer count matrix, harmonizes `ENSG...` IDs to HGNC gene symbols when needed, and infers tissue, platform, and donor/batch columns from parenchymal co-expression anchors and `.obs` nesting:

| Detected Field | Value | How It Was Inferred |
| :--- | :--- | :--- |
| **Species & Tissue** | `human` / **`cartilage tissue, fibrocartilage, synovial membrane`** | Parenchymal co-expression anchors COL2A1, ACAN, COMP, PRG4, CHAD, FMOD (chondrocyte/cartilage matrix) in 46% of cells plus dominant fibroblast matrix transcripts COL1A1/COL1A2/COL3A1, DCN, LUM, FN1, SPARC, COMP, MGP — unambiguous articular  |
| **Assay Platform** | **`unspecified single-cell RNA-seq`** | Barcodes are generic anonymized IDs (r000000...), uns_scalars empty, no assay/chemistry column, and 13 MT genes with raw integer counts does not allow discriminating among droplet chemistries; no ERCC/chemistry metadata present. |
| **Design Columns** | `donor=donor_id`, `batch=None` | donor_id (8 levels) is the biological subject and sample_id (12 levels) is the specimen nested within donor (finer sample_id in coarser donor_id); no physical capture/run column, no panel chemistry column, no separate author batch column, a |

:::{dropdown} View full generated intake/study.json
```json
{
  "dataset_id": "meniscus",
  "study": {
    "species": "human",
    "tissue": "cartilage tissue, fibrocartilage, synovial membrane",
    "anatomical_site": "articular cartilage, fibrocartilage, synovial membrane, cortical bone",
    "condition": "unspecified",
    "developmental_stage": "unspecified",
    "preparation": "precalled single-cell RNA sequencing suspension",
    "assay": "scRNA-seq",
    "platform": "unspecified single-cell RNA-seq",
    "chemistry": "single-cell RNA counts"
  },
  "study_identifiers": [
    "local-cohort-meniscus"
  ],
  "gene_column": null,
  "columns": {
    "donor": "donor_id",
    "sample": "sample_id"
  }
}
```
:::

### Step 2: From Initial Clustering to Final Calls (Stages 1–3)

`scVerity` fits nuclear-depth (`non-MT`) `SCTransform v2` and multi-scale Leiden clustering (**10 initial clusters**, with `0` `MT-*` genes among `2,000` HVGs), then combines `scManifold` reference priors with cross-donor `COSG` / `edgeR-QLF` statistics across Stages 1–3, converging to **11 final clusters**.

```{figure} ../_static/figures/case2_meniscus_inrun.png
:name: fig-en-meniscus-inrun
:width: 100%
:align: center

Articular meniscus run progression: (A) Stage 1 initial 10 clusters and reference prior UMAP (chondrocytes fall into ectopic fibroblast priors; myeloid cluster `C7` mixes cDC2 and macrophages); (B) Stage 3 final UMAP (chondrocytes recovered, `C7` split into `CD1c+ cDC2` + macrophages, and mural continuum flagged `unresolved`); (C) endogenous matrix retention (`COMP/ACAN/PRG4`) amidst ubiquitous `FOS/HSPA1A` stress plus `C1QA`/`CD1C` split markers.
```

**What to look for in the figure**: In Panel **C**, nearly every cluster expresses dissociation-stress genes `FOS` and `HSPA1A` (columns 4–5)—hard stress filtering would wipe out the dataset. Once stress modules are masked from HVG/marker competition, chondrocytes retain strong `COMP/ACAN/PRG4` matrix expression (columns 1–3), and myeloid cluster `C7` cleanly separates into `C1QA+` macrophages and `CD1C+` cDC2s.

Below we walk through the most instructive clusters to see how the statistical summaries and biological rationales progress from Stage 1 to Stage 3:

#### Cluster `0` (8,137 cells · 8 donors)

**Recovering an uncovered chondrocyte lineage under heavy dissociation stress**: Although `scManifold` assigns ectopic cardiac/lung fibroblast priors to cluster `0` (`8,137` cells), Stage 1 verifies intact stress-disjoint lineage RNA and detects exclusive chondrocyte matrix co-expression in `7,053 / 8,137` cells across 8/8 donors. Stage 2 recovers **chondrocyte (`CL:0000138`)**, and Stage 3 rejects spurious subtype splits driven solely by `FOS` or metallothioneins (`MT1G/E`):

- **Stage progression**: Stage 1 `chondrocyte` vs. `fibroblast` $\to$ Stage 2 `chondrocyte (CL:0000138)` $\to$ **Stage 3 `chondrocyte (CL:0000138)`**  
- **Measured indicators**: top `COSG` markers `CHI3L1, C2orf40, GPX3, SERPINA1, CLU, CHI3L2` · median `DecontX` `0.03609` · median `scDblFinder` `0.00855`

:::{dropdown} View verbatim Stage 1–3 system output for Cluster 0
:open:
```text
[Stage 1 · Statistical Summary] Primary: chondrocyte  |  Alternative: fibroblast
  Does the chondrocyte pattern or a fibroblast identity better explain cluster 1? The strongest direct evidence for chondrocyte is the same-barcode chondrocyte versus pericyte pattern: chondrocyte-only barcodes predominate (7,053 of 8,137), are higher than in cluster 5 in six of six donors, and 6,561 callable barcodes carry the exclusive chondrocyte pattern against the reference rival in eight donors. Counterevidence is the fibroblast program: extracellular-matrix fibroblast RNA is detected in nearly all cells, and the provider reference favors fibroblast of cardiac tissue. Local comparison with cluster 7 supports a matrix-producing target over a CFD/SERPINF1/CXCL12 neighbor program, but does not settle this lineage. The stress load is high, yet stress-disjoint lineage RNA persists in almost all cells, so it is a state rather than grounds for deleting them.

[Stage 2 · Initial Call] chondrocyte (CL:0000138)
  The chondrocyte pattern is supported over fibroblast by exclusive chondrocyte detection in 7,053/8,137 barcodes and in 6,561/7,471 callable barcodes with 8/8 same-barcode donor wins (0 rival), whereas the fibroblast reference calls are not accompanied by a fibroblast-specific direct opponent after the chondrocyte pattern.

[Stage 3 · Final Verdict] chondrocyte (CL:0000138)  [status: confirmed]
  Exclusive chondrocyte-pattern RNA is present in 7,053/8,137 cells and exceeds pericytes 0/8,137; the chondrocyte marker pattern is detected in 7,018/8,137 across 8/8 donors, with regulatory and homeostatic chondrocyte programs also detected across 8/8 donors. Fibroblast-matrix RNA is a shared ECM state, while minor dual RNA and fibroblast reference calls remain mixed-capture or ambient ambiguity; finer chondrocyte subtype attribution is not resolved.
  [Within-cluster single-cell refinements]
    • 7973 cells -> regulatory chondrocyte (CL:0020019) [retain]: Regulatory chondrocyte markers (MT1G/MT1E/MT1X/MT1H, strongest cross-fitted panel advantage) are discordant: canonical chondrocyte genes ACAN/SOX9/COL2A1 are only 6–14% vs 18–48%, so a stress/activity signature does not establish a regulatory chondrocyte identity.
    • 202 cells -> fibroblast (CL:0000057) [change]: Fibroblast markers COL1A2 87% vs 49%, COL1A1 54% vs 30%, PDPN 26% vs 15% favor the change (+25.0 pp, 8/8 donors), while fibroblast of cardiac tissue markers EBF1, CDH19, ACSM3 and SCN7A are near zero.
    • 161 cells -> chondrocyte (CL:0000138) [change]: Chondrocyte markers COMP 93% vs 32%, ACAN 41% vs 10%, FNDC1 32% vs 8%, PRG4 20% favor the change (+46.2 pp, 7/7 donors), while lung fibroblast markers are essentially absent and its identity is anatomically incompatible with this tissue.
    • 2400 cells -> homeostatic chondrocyte (CL:0020020) [retain]: Homeostatic chondrocyte gains only FOS (an immediate-early stress gene) with marginal panel advantage (+7.8 pp, 2/8 donors oppose); canonical chondrocyte genes COL2A1, SOX9, COMP, ACAN are retained, so chondrocyte identity and stress state are not separated.
```
:::

#### Cluster `7 split 1` (124 cells · 5 donors)

**Closed-loop Stage 3 Split: separating `124` `CD1c+` dendritic cells from `2,154` macrophages**: Initially grouped into a single `2,278`-cell myeloid cluster (`Cluster 7`), Stage 3 detects a mutually exclusive `FCER1A/CD1C/CLEC10A` antigen-presenting subpopulation, validates a local `Split` across 5 donors, and resolves `7 split 1` (`124` cells) as **`CD1c+` myeloid dendritic cells (`CL:0002399`)** alongside `7 split 2` (`2,154` **macrophages, `CL:0000235`**):

- **Stage progression**: Stage 1 `macrophage` vs. `monocyte` $\to$ Stage 2 `macrophage (CL:0000235)` $\to$ **Stage 3 `CD1c-positive myeloid dendritic cell (CL:0002399)`**  
- **Measured indicators**: top `COSG` markers `FCER1A, CD1C, IL1R2, CD1E, CLEC10A, JAML` · median `DecontX` `0.00128` · median `scDblFinder` `0.00272`

:::{dropdown} View verbatim Stage 1–3 system output for Cluster 7 split 1
```text
[Stage 1 · Statistical Summary] Primary: macrophage  |  Alternative: monocyte
  Is the macrophage program dominant, or a monocyte state? The strongest direct evidence is the macrophage-only RNA pattern (C1QA or C1QC with MRC1 or APOE) present in 1,038 of 2,225 LST1/TYROBP-positive barcodes, monocyte-only RNA in 22, and the local majority program of C1QA, AIF1 and HLA-DRA beating an adjacent cluster-9 neighborhood in all five donors. Against that, a large monocyte-pattern-free fraction (neither in 1,163 cells) and 372 graph-neighbor lymphoid cells show that not all of cluster 8 is macrophage by RNA alone; the single-donor comparison constrains cluster 9 only. The 1,797-cell local population is massively separated from cluster 9 (AUC 0.98), so the 481-cell CXCL3/IL1B/CXCL1-high subpopulation is an activation state rather than an identity change. The same-prior comparison against displaced alveolar-macrophage neighbors was partial and available for only one to two donors for the revisable myeloid subtypes, so dendritic identity is not strongly supported. TNF–NF-κB rank and immediate-early RNA are activation, not lineage.

[Stage 2 · Initial Call] macrophage (CL:0000235)
  Macrophage-associated MRC1 RNA dominates (1,516 macrophage-only and 229 both versus 57 monocyte-only), and C1QC/C1QA/C1QB co-detection exceeds the remainder in all seven donors, separating macrophage from monocyte.

[Stage 3 · Final Verdict] CD1c-positive myeloid dendritic cell (CL:0002399)  [status: confirmed]
  Direct same-cell FCER1A/CD1C and CD1E/CLEC10A programs strongly favor CD1c-positive conventional dendritic cells over macrophages, including against closest neighbor cluster 8; a coherent minority CD1C/FCER1A tail and the 29/124 co-detections with macrophage RNA remain mixed-capture versus ambient possibilities.
  [Within-cluster single-cell refinements]
    • 1623 cells -> macrophage (CL:0000235) [change]: Macrophage is supported by C1QC 78% vs 0%, C1QA 98% vs 1%, C1QB 68% vs 0%, CD163 49% vs 0%, CSF1R 40% vs 0% with +80.4 pp across 7/7 donors; alveolar macrophage markers are absent and its identity is anatomically incompatible with this tissue.
    • 245 cells -> macrophage (CL:0000235) [change]: Macrophage markers SELENOP 80% vs 30%, C1QA 97% vs 39%, C1QB 67% vs 21%, CD163 52% vs 17% with +74.4 pp across 5/5 donors and loss of CD1C/CD1C-type2 dendritic RNA favor macrophage over CD1c-positive myeloid dendritic cell.
    • 12 cells -> CD1c-positive myeloid dendritic cell (CL:0002399) [change]: CD1c-positive myeloid dendritic cell markers HLA-DQB1 100% vs 8%, FCER1G 75% vs 6%, and IER3 66% vs 30% favor the proposed dendritic identity, while alveolar macrophage markers MARCO and MSR1 are not higher in selected cells.
    • 11 cells -> intermediate monocyte (CL:0002393) [change]: Intermediate monocyte markers CD14/LST1/FCGR3A/VCAN are enriched and the CD1c-positive dendritic marker CD1C is 0% versus 27%, with an unused-gene panel favoring intermediate monocyte; the prior CD1c dendritic call is the weaker rival.
```
:::

#### Cluster `4` (5,110 cells · 7 donors)

**Handling genuine mural continua honestly**: Cluster `4` (`5,110` cells) has a contractile `ACTA2/TAGLN/MYL9` smooth-muscle core (`CL:0000359`), alongside cells co-expressing or transitioning between pericyte (`RGS5/NOTCH3`) and VSMC (`MYH11`) programs (labeled `PCL.1/2` pericyte-like by the original authors). Transitional cells are marked `unresolved` and surfaced as competing hypotheses:

- **Stage progression**: Stage 1 `vascular smooth muscle cell` vs. `pericyte` $\to$ Stage 2 `unknown (None)` $\to$ **Stage 3 `vascular associated smooth muscle cell (CL:0000359)`**  
- **Measured indicators**: top `COSG` markers `ACTA2, TINAGL1, TAGLN, SPARCL1, C11orf96, RGS5` · median `DecontX` `0.00844` · median `scDblFinder` `0.0059`

:::{dropdown} View verbatim Stage 1–3 system output for Cluster 4
```text
[Stage 1 · Statistical Summary] Primary: vascular smooth muscle cell  |  Alternative: pericyte
  Is cluster 5 vascular smooth muscle or pericyte? Directly, smooth-muscle-only barcodes predominate (1,907 of 5,110), exceed cluster 7 in all seven donors, and the smooth muscle program (TAGLN, ACTA2) exceeds the remainder in all seven donors; pericyte-only barcodes are fewer (435). Against cluster 7, ACTA2/RGS5/TINAGL1 separate the target from DCN/LUM/MMP2 in all seven donors, and the mural program is higher than the neighbor in all seven donors. However, the pericyte pattern is higher than in cluster 7 in six donors with one tie, and the provider reference splits between pericyte and vascular associated smooth muscle. Pericyte and smooth-muscle co-detection is 1,007 of 4,504 mural cells. Within the parent, a 371-cell STEAP4/TM4SF1/THY1 subset separates from a RERGL/SORBS2/NET1 neighborhood in two of two donors; that contrast applies only to those members. Oxidative phosphorylation ranks higher than the remainder in all seven donors, an activation state.

[Stage 2 · Initial Call] unknown (None)
  The cluster is dominated by contractile vascular smooth muscle RNA (ACTA2/TAGLN/MYL9, with 3,460 VSMC-or-mural-only cells versus only 435 pericyte-only cells), which separates it from the pericyte rival.

[Stage 3 · Final Verdict] vascular associated smooth muscle cell (CL:0000359)  [status: confirmed]
  Contractile vascular smooth muscle RNA predominates: vascular smooth muscle cell-only pattern 1,907 versus pericyte-only 435, with ACTA2/TAGLN/MYL9 strongly enriched and PLN higher in the proposed core versus RGS5 in the remainder. A pericyte mural component, a 424/5,110 dual-program tail and 3,235 non-contractile cells remain; high mitochondrial fraction and possible mixed capture/ambient RNA warrant caution about the pericyte minority, not the broad vascular smooth-muscle identity.
  [Within-cluster single-cell refinements]
    • 202 cells -> fibroblast (CL:0000057) [change]: Fibroblast markers COL1A2 87% vs 49%, COL1A1 54% vs 30%, PDPN 26% vs 15% favor the change (+25.0 pp, 8/8 donors), while fibroblast of cardiac tissue markers EBF1, CDH19, ACSM3 and SCN7A are near zero.
    • 161 cells -> chondrocyte (CL:0000138) [change]: Chondrocyte markers COMP 93% vs 32%, ACAN 41% vs 10%, FNDC1 32% vs 8%, PRG4 20% favor the change (+46.2 pp, 7/7 donors), while lung fibroblast markers are essentially absent and its identity is anatomically incompatible with this tissue.
    • 202 cells -> vascular associated smooth muscle cell (CL:0000359) [change]: Vascular associated smooth muscle cell markers MYH11 100% vs 21%, PLN 73% vs 26%, ACTG2 45% vs 7% (+84.4 pp, 6/6 donors) favor the change; pericyte markers ABCC9 and KCNJ8 are absent, but the contractile smooth-muscle program dominates.
    • 136 cells -> fibroblast (CL:0000057) [unresolved]: Fibroblast and kidney interstitial fibroblast both match the chondrocyte-free ECM RNA pattern; the fibroblast panel has a modest +7.0 pp advantage with 5/8 donors but the kidney interstitial fibroblast markers are detectable at low rates, so the alternatives are not clearly separated.
```
:::

::::{dropdown} View three-stage reasoning chains for additional clusters

#### Cluster `7 split 2` (2,154 cells · 8 donors)

- **Stage progression**: Stage 1 `macrophage` vs. `monocyte` $\to$ Stage 2 `macrophage (CL:0000235)` $\to$ **Stage 3 `macrophage (CL:0000235)`**  
- **Measured indicators**: top `COSG` markers `C1QA, NPC2, RNASE1, C1QC, CTSB, PSAP` · median `DecontX` `0.00171` · median `scDblFinder` `0.00188`

```text
[Stage 1 · Statistical Summary] Primary: macrophage  |  Alternative: monocyte
  Is the macrophage program dominant, or a monocyte state? The strongest direct evidence is the macrophage-only RNA pattern (C1QA or C1QC with MRC1 or APOE) present in 1,038 of 2,225 LST1/TYROBP-positive barcodes, monocyte-only RNA in 22, and the local majority program of C1QA, AIF1 and HLA-DRA beating an adjacent cluster-9 neighborhood in all five donors. Against that, a large monocyte-pattern-free fraction (neither in 1,163 cells) and 372 graph-neighbor lymphoid cells show that not all of cluster 8 is macrophage by RNA alone; the single-donor comparison constrains cluster 9 only. The 1,797-cell local population is massively separated from cluster 9 (AUC 0.98), so the 481-cell CXCL3/IL1B/CXCL1-high subpopulation is an activation state rather than an identity change. The same-prior comparison against displaced alveolar-macrophage neighbors was partial and available for only one to two donors for the revisable myeloid subtypes, so dendritic identity is not strongly supported. TNF–NF-κB rank and immediate-early RNA are activation, not lineage.

[Stage 2 · Initial Call] macrophage (CL:0000235)
  Macrophage-associated MRC1 RNA dominates (1,516 macrophage-only and 229 both versus 57 monocyte-only), and C1QC/C1QA/C1QB co-detection exceeds the remainder in all seven donors, separating macrophage from monocyte.

[Stage 3 · Final Verdict] macrophage (CL:0000235)  [status: confirmed]
  The C1QA/C1QB/C1QC complement program and C1QA/RNASE1/C1QC enrichment strongly support macrophages over dendritic cells, while the minority CD1C/FCER1A calls and 51 dual positives remain compatible with ambient RNA or mixed capture rather than a separate lineage.
  [Within-cluster single-cell refinements]
    • 1623 cells -> macrophage (CL:0000235) [change]: Macrophage is supported by C1QC 78% vs 0%, C1QA 98% vs 1%, C1QB 68% vs 0%, CD163 49% vs 0%, CSF1R 40% vs 0% with +80.4 pp across 7/7 donors; alveolar macrophage markers are absent and its identity is anatomically incompatible with this tissue.
    • 245 cells -> macrophage (CL:0000235) [change]: Macrophage markers SELENOP 80% vs 30%, C1QA 97% vs 39%, C1QB 67% vs 21%, CD163 52% vs 17% with +74.4 pp across 5/5 donors and loss of CD1C/CD1C-type2 dendritic RNA favor macrophage over CD1c-positive myeloid dendritic cell.
    • 202 cells -> chondrocyte (CL:0000138) [change]: Chondrocyte markers COMP 94% vs 37%, PRELP 90% vs 40%, SOX9 29% vs 17% (+39.2 pp, 7/7 donors) favor the change with no melanocyte markers detected; melanocyte is absent from this tissue.
    • 54 cells -> osteoclast (CL:0000092) [change]: Osteoclast markers ACP5, CTSK, SPP1 and TCIRG1 are strongly replicated while alveolar macrophage MARCO is absent and the prior is tissue-incompatible, favoring osteoclast.
```

::::


### Step 3: Execution Trace, Final Cluster Table & Transitional Hypotheses

Across 88 execution steps, `scVerity` quantifies `UCell` stress scores, runs `DecontX` and `scDblFinder`, and accepts **1/1 held-out-donor `Split` trial** (`10 → 11` clusters).

:::{dropdown} View all 11 final clusters (scverity tui clusters output)
```text
========================================================================================
全部细胞簇演进总表 (共 11 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
0             8137  confirmed   chondrocyte (CL:0000138)              CHI3L1, C2orf40, GPX3, SERPINA1, CLU
3             6966  confirmed   fibroblast (CL:0000057)               COL1A1, COL3A1, COL5A1, COL6A3, COL5A2
4             5110  confirmed   vascular associated smooth muscle ce  ACTA2, TINAGL1, TAGLN, SPARCL1, C11orf96
5             3678  confirmed   blood vessel endothelial cell (CL:00  IFI27, GNG11, RAMP2, CD74, PECAM1
1             3234  confirmed   chondrocyte (CL:0000138)              DEFB1, SERPINA1, PRG4, CILP, PCOLCE2
2             2524  confirmed   chondrocyte (CL:0000138)              CILP, PCOLCE2, C2orf40, GPX3, FGFBP2
6             2378  confirmed   fibroblast (CL:0000057)               SERPINF1, CFD, CXCL12, SELENOP, MMP2
7 split 2     2154  confirmed   macrophage (CL:0000235)               C1QA, NPC2, RNASE1, C1QC, CTSB
8              372  confirmed   CD8-positive, alpha-beta T cell (CL:  CD52, IL32, CCL5, CD3D, TRAC
9              285  confirmed   fibroblast (CL:0000057)               ADAM12, CEP55, SAC3D1, HNRNPAB, ARL4A
7 split 1      124  confirmed   CD1c-positive myeloid dendritic cell  FCER1A, CD1C, IL1R2, CD1E, CLEC10A
========================================================================================
```
:::

:::{dropdown} View full chronological execution trace (trajectory.json, 88 steps)
```text
Total steps: 88 | LLM requests: 38/38 HTTP 200 (tokens=299,475) | Split trials: 1/1 accepted, Merge trials: 0/0 accepted
------------------------------------------------------------------------------------------------
#001 [Stage 0  ] Intake Agent               | Standardized 34962 cells × None features (counts=X, tissue=cartilage tissue, fibrocartilage, synovial membrane, platform=unspecified single-cell RNA-seq, agent_mode=applied).
#002 [Stage 0  ] Admission Guard            | Projected working count matrix with author_labels_read=False and query-source-excluded Cell Ontology marker bank.
#003 [Provider ] scManifold Provider V3     | Computed scverity-scmanifold-provider-v3 (epoch7-full39) posterior across 34962 cells × 203 canonical Cell Ontology classes.
#004 [Stage 1  ] Bioinformatics Engine      | Fitted nuclear-library SCTransform v2 (2000 HVGs, integration=auto), selected stable Leiden partition with 10 initial clusters (resolution=0.06).
#005 [Stage 1  ] Bioinformatics Engine      | Computed within-stratum 3-MAD QC, COSG specific markers, donor-paired edgeR-QLF/fgsea (estimable in 0/10 clusters), and UCell dissociation stress profiles.
#006 [Stage 1  ] Analyst LLM                | Synthesized biological evidence summary for scope=None (HTTP 200).
#007 [Stage 1  ] Analyst LLM                | Synthesized biological evidence summary for scope=None (HTTP 200).
#008 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#009 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#010 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#011 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#012 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#013 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#014 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#015 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#016 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#017 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#018 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#019 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#020 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#021 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#022 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#023 [Stage 2  ] Decision Engine            | Published Stage 2 tentative cluster & barcode table (member decisions: {'provider_retained': 13668, 'identity_pattern_change': 19104, 'replicated_rna_identity_change': 2190}).
#024 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-sensitivity
#025 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc
#026 [Stage 3  ] Stage 3 Bioinformatics Eng | event=decontx
#027 [Stage 3  ] Stage 3 Bioinformatics Eng | event=scDblFinder
#028 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-projection
#029 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 1', 'Cluster 2', 'Cluster 3', 'Cluster 4', 'Cluster 5', 'Cluster 6', 'Cluster 7', 'Cluster 9', 'Cluster 10'], HTTP 200
#030 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-contrasts
#031 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 1', 'Cluster 2', 'Cluster 3', 'Cluster 4'], HTTP 200
#032 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 5', 'Cluster 6', 'Cluster 7', 'Cluster 9', 'Cluster 10'], HTTP 200
#033 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['4']
#034 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['6']
#035 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['7']
#036 [Stage 3  ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
#037 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure-discovery
#038 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['3', '0']
#039 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['2', '0']
#040 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['6', '0']
#041 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['0', '1']
#042 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['1', '3']
#043 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 4', 'Cluster 5'], HTTP 200
#044 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 3', 'Cluster 7', 'Cluster 8'], HTTP 200
#045 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 1', 'Cluster 6'], HTTP 200
#046 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 1', 'Cluster 6'], HTTP 200
#047 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 2', 'Cluster 9', 'Cluster 10'], HTTP 200
#048 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['0']
#049 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['3']
#050 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['7']
#051 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['6']
#052 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['4']
#053 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5']
#054 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['1']
#055 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['9']
#056 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['2']
#057 [Stage 3  ] Stage 3 Bioinformatics Eng | event=member-contrasts
#058 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 1', 'Cluster 4', 'Cluster 8', 'Cluster 7', 'Cluster 2', 'Cluster 5', 'Cluster 10', 'Cluster 6'], HTTP 200
#059 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 1', 'Cluster 10', 'Cluster 4', 'Cluster 5', 'Cluster 3'], HTTP 200
#060 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 1', 'Cluster 6', 'Cluster 8', 'Cluster 2', 'Cluster 5', 'Cluster 7'], HTTP 200
#061 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 5', 'Cluster 1', 'Cluster 6', 'Cluster 8', 'Cluster 4'], HTTP 200
#062 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 2', 'Cluster 1', 'Cluster 5', 'Cluster 8', 'Cluster 7', 'Cluster 4'], HTTP 200
#063 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 5', 'Cluster 7', 'Cluster 1', 'Cluster 9', 'Cluster 6', 'Cluster 2', 'Cluster 3'], HTTP 200
#064 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 5', 'Cluster 6', 'Cluster 2', 'Cluster 4', 'Cluster 8', 'Cluster 3', 'Cluster 10'], HTTP 200
#065 [Stage 3  ] Stage 3 Bioinformatics Eng | event=lineage-refinement
#066 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure
#067 [Stage 3  ] Reviewer LLM               | event=structural, scope=['Cluster 8', 'Cluster 9'], HTTP 200
#068 [Stage 3  ] Stage 3 Bioinformatics Eng | event=Split
#069 [Stage 3  ] Stage 3 Bioinformatics Eng | event=recheck
#070 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-projection
#071 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-boundary
#072 [Stage 3  ] Reviewer LLM               | event=recheck, scope=['Cluster 8', 'Cluster 11', 'Cluster 9'], HTTP 200
#073 [Stage 3  ] Stage 3 Bioinformatics Eng | event=reuse QC
#074 [Stage 3  ] Stage 3 Bioinformatics Eng | event=dependent reannotation, scope=['8']
#075 [Stage 3  ] Stage 3 Bioinformatics Eng | event=local update
#076 [Stage 3  ] Stage 3 Bioinformatics Eng | event=Split
#077 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 11'], HTTP 200
#078 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-contrasts
#079 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 11'], HTTP 200
#080 [Stage 3  ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
#081 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure-discovery
#082 [Stage 3  ] Reviewer LLM               | event=names, scope=['7 split 2', 'Cluster 9', '7 split 1'], HTTP 200
#083 [Stage 3  ] Stage 3 Bioinformatics Eng | event=member-contrasts
#084 [Stage 3  ] Stage 3 Bioinformatics Eng | event=member-contrasts
#085 [Stage 3  ] Reviewer LLM               | event=members, scope=['7 split 2'], HTTP 200
#086 [Stage 3  ] Stage 3 Bioinformatics Eng | event=organ-compatibility-reconciliation
#087 [Stage 3  ] Stage 3 Bioinformatics Eng | event=unresolved-phenotypes
#088 [Stage 3  ] Hypothesis Distiller       | Emitted 16 falsifiable unresolved hypotheses covering 12472 cells ({'transitional_continuum': 7, 'proliferation_state_masked': 1, 'member_identity_dispute': 8}).
```
:::

For the pericyte $\leftrightarrow$ VSMC continuum, monocyte $\leftrightarrow$ macrophage continuum, and `MKI67+` cycling leukocytes, `scVerity` outputs **16 structured hypotheses** for downstream biological review:

| ID | Cluster(s) | Cells | Category | Competing Identity Options (Supporting Markers) |
| :--- | :---: | ---: | :--- | :--- |
| `None` | `4, 6` | 1,882 | `transitional_continuum` | `pericyte` (CL:0000669: RGS5, NOTCH3, KCNJ8, ABCC9) vs. `vascular associated smooth muscle cell` (CL:0000359: MYH11, CNN1, PLN, ACTG2) |
| `None` | `7 split 1, 7 split 2` | 832 | `transitional_continuum` | `monocyte` (CL:0000576: CD14, FCN1, S100A8, S100A9) vs. `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) |
| `None` | `7 split 1, 7 split 2` | 18 | `transitional_continuum` | `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) vs. `conventional dendritic cell` (CL:0000990: CD1C, FCER1A, CLEC10A, CD1E) |
| `None` | `5` | 62 | `transitional_continuum` | `endothelial cell of artery` (CL:1000413: GJA5, SEMA3G, BMX, DKK2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |
| `None` | `5` | 25 | `transitional_continuum` | `vein endothelial cell` (CL:0002543: ACKR1, SELE, VCAM1, NR2F2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |

---

## 2. Checking Cell Integrity & Benchmarking Against Reference Labels (Optional)

Once `scverity annotate` finishes, `runs/meniscus/annotated.h5ad` and the interactive `runs/meniscus/analysis/review/decision-tree.html` report are ready for research use.

If you want to verify cell conservation (`scverity check`) or evaluate accuracy on a public dataset that has independent author labels (`scverity score`—**not needed on your own unlabeled data**), run:

```bash
# 1. Verify cell conservation & cluster mapping integrity (no reference labels needed)
scverity check --analysis runs/meniscus/analysis \
  --ledger runs/meniscus/config/budget/budget.json \
  --output runs/meniscus/check

# 2. Score against author reference labels along the Cell Ontology is_a hierarchy
scverity score --analysis runs/meniscus/analysis \
  --reference .scverity-runtime/data/cohorts/meniscus/reference.tsv \
  --output runs/meniscus/evaluation/scores.json
```

All **`34,962 / 34,962`** input working cells are preserved (`0` deleted, `0` dual-path discrepancies). Comparison against author reference labels:

```{figure} ../_static/figures/case2_meniscus_eval.png
:name: fig-en-meniscus-eval
:width: 100%
:align: center

Articular meniscus benchmark comparison across the 27,953 single-lineage ground-truth cells (the remaining 7,009 composite `PCL.1/2`, `Mac.Mo`, and `Cycling` cells are captured as transitional/mitotic hypotheses): (left) three-stage ACC and Macro-F1 progression; (right) per-cell-type F1.
```

**Summary**: Without deleting a single stressed cell, directional accuracy jumps from `12.4%` to **`86.7%` (`+74.3 pp`)** and Macro-F1 reaches **`74.4%`**, lifting **chondrocyte F1 from `0.0%` to `93.1%`** (`23,790` cells) and **dendritic cell F1 to `92.0%`**.

:::{dropdown} View full per-cell-type F1 and TP/FP/FN table
```text
Cell Ontology ID Cell Type                              Cells  Prior F1  Stage2 F1  Stage3 F1        TP/FP/FN
------------------------------------------------------------------------------------------------------------
CL:0000138      chondrocyte                           23,790      0.0%      89.9%      93.1% 20705/0/  3085
CL:0000071      blood vessel endothelial cell          2,851     99.2%      99.2%      99.4% 2818/0/    33
CL:0002144      capillary endothelial cell               776     39.7%      37.3%      46.3% 242/27/   534
CL:0000084      T cell                                   339     98.8%      98.8%      98.8% 331/0/     8
CL:0000451      dendritic cell                           122     91.1%      95.7%      92.0% 104/0/    18
CL:0000775      neutrophil                                29      0.0%       0.0%       0.0% 0/1/    29
CL:0000097      mast cell                                 23    100.0%     100.0%     100.0% 23/0/     0
CL:0002138      endothelial cell of lymphatic vessel      23     62.5%      65.2%      65.2% 15/8/     8
```
:::

> **Next Step**: Continue to [Downstream Analysis in Scanpy](../tutorials/06_custom_h5ad_and_scanpy.ipynb) to subset high-purity cells and aggregate donor-level pseudobulk count matrices.
