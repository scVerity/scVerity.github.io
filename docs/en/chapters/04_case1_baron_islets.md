# Case 1: Adult Pancreatic Islets — Ambient Soup & Ultra-Rare Cell Recall

Pancreatic islets illustrate two classic annotation pitfalls in a single dataset. In Baron *et al.* (`8,569` cells across 4 donors and 12 `inDrop` libraries), abundant exocrine (`PRSS1/CTRB1`) and $\beta$-cell (`INS`) ambient RNA bleeds across droplets, while ultra-rare **Schwann cells** (~13 cells) and **islet $\varepsilon$ cells** (~18 cells) sit tucked inside larger stromal and endocrine clusters where standard cluster-level voting erases them.

---

## 1. Running Annotation & Step-by-Step Walkthrough

Run a single command on the raw `.h5ad` file (append `-i` if you prefer to watch live progress and chat inside `scVerity TUI`):

```bash
scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 16 \
  --output runs/baron
```

The run finishes in **4.6 minutes** across **8,569** cells. Let us trace what happens at each step under the hood.

### Step 1: Detecting Count Layers & Study Design (Stage 0)

`Intake Agent` locates the raw non-negative integer count matrix, harmonizes `ENSG...` IDs to HGNC gene symbols when needed, and infers tissue, platform, and donor/batch columns from parenchymal co-expression anchors and `.obs` nesting:

| Detected Field | Value | How It Was Inferred |
| :--- | :--- | :--- |
| **Species & Tissue** | `human` / **`pancreas`** | Parenchymal co-expression anchors INS, GCG, SST, PPY, PRSS1, CPA1 detected in 84.4% of cells — canonical pancreatic islet (INS/GCG/SST/PPY) and exocrine acinar (PRSS1/CPA1/CTRB1/CTRB2/CELA3A/PLA2G1B/CLPS/REG1A) transcripts dominate top expr |
| **Assay Platform** | **`unspecified single-cell RNA-seq`** | No assay/chemistry metadata (uns_scalars empty), no ERCC spike-in signal, barcodes are anonymized Bar-on style 'human1_lib1.final_cell_0001' identifiers rather than 10x GEM barcode grammar; only a single 'panel' level ('Released gene panel' |
| **Design Columns** | `donor=donor`, `batch=author_batch` | donor (4 levels: human1-human4) matches subjects; sample (4 levels, same labels, one per donor) is the biological specimen/biopsy; author_batch (12 levels, nested finer-in-coarser within sample and donor, values like human3_lib1) is a techn |

:::{dropdown} View full generated intake/study.json
```json
{
  "dataset_id": "baron",
  "study": {
    "species": "human",
    "tissue": "pancreas",
    "anatomical_site": "endocrine islets and exocrine pancreas",
    "condition": "normal",
    "developmental_stage": "unspecified",
    "preparation": "precalled single-cell RNA sequencing suspension",
    "assay": "scRNA-seq",
    "platform": "unspecified single-cell RNA-seq",
    "chemistry": "single-cell RNA counts"
  },
  "study_identifiers": [
    "baron"
  ],
  "gene_column": null,
  "columns": {
    "donor": "donor",
    "sample": "sample",
    "author_batch": "author_batch"
  }
}
```
:::

### Step 2: From Initial Clustering to Final Calls (Stages 1–3)

`scVerity` fits nuclear-depth (`non-MT`) `SCTransform v2` and multi-scale Leiden clustering (**13 initial clusters**, with `0` `MT-*` genes among `2,000` HVGs), then combines `scManifold` reference priors with cross-donor `COSG` / `edgeR-QLF` statistics across Stages 1–3, converging to **13 final clusters**.

```{figure} ../_static/figures/case1_baron_inrun.png
:name: fig-en-baron-inrun
:width: 100%
:align: center

Baron islet run progression: (A) Stage 1 initial 13 Leiden clusters and `scManifold` reference prior UMAP (prior misses Schwann, PP, and ε cells); (B) Stage 3 final reviewed UMAP (outlined points highlight recalled PP, ε, and ultra-rare Schwann cells); (C) endocrine, exocrine, and neural-crest marker dotplot across final cell types.
```

**What to look for in the figure**: Comparing **A** and **B** highlights two key corrections: (1) endocrine cluster `C7`—initially misassigned to $\alpha$/$\delta$ priors—is resolved to **PP cells** via donor-replicated `PPY` dominance while `GHRL+` **$\varepsilon$ cells** are recovered; (2) inside stromal cluster `C4` (pink, pancreatic stellate cells), 12 neural-crest cells co-expressing `SOX10` and `PLP1` (bottom row of Panel C) are rescued at single-cell resolution as **Schwann cells**.

Below we walk through the most instructive clusters to see how the statistical summaries and biological rationales progress from Stage 1 to Stage 3:

#### Cluster `0` (1,170 cells · 4 donors)

**Separating true lineage from shared keratin co-detection**: Although `784 / 1,170` cells co-detect ductal `KRT19`, Stage 1 quantifies exclusive acinar-enzyme barcodes (`1,034` acinar-only vs. `14` ductal-only, `+70.0 pp` across all 4 donors). Stage 2 calls pancreatic acinar cells (`CL:0002064`), and Stage 3 confirms the cluster via `DecontX` while reassigning 50 genuine `KRT19+/KRT7+/SOX9+` boundary cells to pancreatic ductal identity:

- **Stage progression**: Stage 1 `pancreatic acinar cell` vs. `pancreatic ductal cell` $\to$ Stage 2 `pancreatic acinar cell (CL:0002064)` $\to$ **Stage 3 `pancreatic acinar cell (CL:0002064)`**  
- **Measured indicators**: top `COSG` markers `CTRB2, CTRB1, PRSS2, PRSS1, SPINK1, REG1A` · median `DecontX` `0.007` · median `scDblFinder` `0.06952`

:::{dropdown} View verbatim Stage 1–3 system output for Cluster 0
:open:
```text
[Stage 1 · Statistical Summary] Primary: pancreatic acinar cell  |  Alternative: pancreatic ductal cell
  Is the dominant enzyme-RNA state acinar or ductal? Direct RNA favors acinar-only over ductal-only against cluster 6 in four donors (+70.0 vs −57.7 pp), supported by six acinar-specific markers in 4/4 donors; however, 116/1,170 barcodes meet both patterns, 784/1,170 detect ductal keratins, and acinar enzyme RNA co-detects with ductal RNA in 766/1,170, so the keratin state is not exclusive. Quality and stress do not explain the split: differential detection persists at UMI and gene cutoffs, and 1,149/1,149 stressed cells retain stress-disjoint lineage RNA. MYC transcription is higher, while beta-cell genes are lower in exploratory pseudobulk; these are state contrasts, not lineage. Same-RNA reference agrees for very few ductal calls but does not replicate the local RNA.

[Stage 2 · Initial Call] pancreatic acinar cell (CL:0002064)
  Acinar-only RNA dominates ductal-only in all four donors (+70.0 pp) with six acinar-specific markers higher in 4/4 donors, whereas ductal keratin/co-detection is shared and does not support a ductal identity.

[Stage 3 · Final Verdict] pancreatic acinar cell (CL:0002064)  [status: confirmed]
  Acinar enzyme RNA dominates ductal RNA in every donor (1,034/1,170 acinar-only versus 14/1,170 ductal-only; +70.0 pp versus cluster 6), supported by six acinar-specific markers higher in 4/4 donors. Ductal RNA and the 86 dual-positive barcodes are mostly outside QC tails, but mixed capture versus ambient RNA versus a transient acinar-ductal state remains unresolved; minor PP/type B and non-acinar calls do not overturn the dominant acinar lineage.
  [Within-cluster single-cell refinements]
    • 50 cells -> pancreatic ductal cell (CL:0002079) [change]: Pancreatic ductal cell is favored over tracheal goblet cell by KRT19 100% vs 12%, KRT7 87% vs 10%, TACSTD2 and SOX9 enrichment, with 4/4 donors and 46/46 proposal controls.
```
:::

#### Cluster `4` (466 cells · 4 donors)

**Rescuing ultra-rare Schwann cells inside a stromal cluster**: Cluster `4` (`466` cells) is dominated by `PDGFRB/COL6A2/BGN` across 4/4 donors and confirmed as **pancreatic stellate cells (`CL:0002410`)**. Instead of painting all 466 cells with one label, Stage 3's single-cell member review detects `SOX10 (100% vs 0%)` + `S100B/PMP22 (88%)` co-expression on embedded neural-crest cells and recalls **Schwann cells (`CL:0002573`)**:

- **Stage progression**: Stage 1 `pancreatic stellate cell` vs. `pericyte` $\to$ Stage 2 `pancreatic stellate cell (CL:0002410)` $\to$ **Stage 3 `pancreatic stellate cell (CL:0002410)`**  
- **Measured indicators**: top `COSG` markers `COL6A2, IGFBP4, C11orf96, PDGFRB, SPARC, BGN` · median `DecontX` `0.01492` · median `scDblFinder` `0.04528`

:::{dropdown} View verbatim Stage 1–3 system output for Cluster 4
```text
[Stage 1 · Statistical Summary] Primary: pancreatic stellate cell  |  Alternative: pericyte
  Is this an activated stellate/fibroblast state or a pericyte? Direct RNA is split: 91 barcodes are stellate-only, 94 pericyte-only, 35 both, and 246 neither, and no matched RNA comparator is reported. The extracellular-matrix fibroblast program is nevertheless detected in 368/466 and the stellate/PDGFRB/COL6A2/BGN/COL3A1 program is higher in 4/4 donors; the smooth-muscle alternative also recurs. Immediate-early RNA is common but 439/461 stressed cells retain stress-disjoint lineage RNA. Exploratory pseudobulk shows higher PDGFRB and LUM, lower PRSS1 and CTRB2, and higher EMT in 4/4 donors. Same-RNA reference calls 363 stellate and 56 pericyte; that agreement is not independent.

[Stage 2 · Initial Call] pancreatic stellate cell (CL:0002410)
  PDGFRB, COL6A2, BGN, COL3A1, COL1A2 and CYGB are higher in 4/4 donors with an ECM-fibroblast program in 368/466 cells, while the stellate-only versus pericyte-only RNA split (91 vs 94) and shared PDGFRB prevent a fully exclusive call.

[Stage 3 · Final Verdict] pancreatic stellate cell (CL:0002410)  [status: confirmed]
  PDGFRB/COL6A2/BGN/COL3A1/COL1A2/CYGB are higher in 4/4 donors, the ECM-fibroblast program is in 368/466 cells, and the pancreatic stellate marker pattern (335/466) exceeds pericyte (87/466) and fibroblast (273/466). The 94 pericyte-only and 35 both/neither ambiguity, plus 248 fibroblast–vascular co-detections and DecontX loss, leaves a mural/pericyte subpopulation or ambient/mixed capture unresolved rather than challenging the stellate identity.
  [Within-cluster single-cell refinements]
    • 7 cells -> pancreatic stellate cell (CL:0002410) [change]: Pancreatic stellate cell is favored over kidney interstitial fibroblast by COL1A2 100% vs 2% and DCN 92% vs 0%, with 2/2 donors; pericyte is the weaker mural rival.
    • 6 cells -> Schwann cell (CL:0002573) [change]: Schwann cell is favored over melanocyte by SOX10 100% vs 0%, S100B and PMP22 at 88%, and NGFR 75% vs 1%, with 2/2 donors and pancreatic tissue compatibility.
    • 3 cells -> pancreatic stellate cell (CL:0002410) [change]: Pancreatic stellate cell is favored over fibroblast of lung by COL1A2 and COL1A1 at 100% vs 1–7%, with LUM, DCN and 3/3 donors; pericyte is the weaker mural rival.
    • 3 cells -> pancreatic stellate cell (CL:0002410) [change]: Pancreatic stellate cell is favored over capillary endothelial cell by collagen/ECM markers COL1A1 and COL1A2 and COL3A1, with the capillary markers PLVAP, FLT1 and PECAM1 at 0% in selected cells despite 95–99% in the current reference.
```
:::

#### Cluster `7` (259 cells · 4 donors)

**Overriding an inaccurate reference prior with local raw-count evidence**: `scManifold` initially labels most of cluster `7` (`259` cells) as $\alpha$ cells (`171` calls). Stage 1 finds `153` PP-only vs. `0` $\alpha$-only barcodes (`+59.4 pp` in 4/4 donors), allowing Stages 2 and 3 to override the prior and confirm **pancreatic PP cells (`CL:0002275`)**:

- **Stage progression**: Stage 1 `pancreatic PP cell` vs. `pancreatic alpha cell` $\to$ Stage 2 `pancreatic PP cell (CL:0002275)` $\to$ **Stage 3 `pancreatic PP cell (CL:0002275)`**  
- **Measured indicators**: top `COSG` markers `PPY, DPYSL3, PRSS23, PLEKHB1, PPY2P, AQP3` · median `DecontX` `0.02009` · median `scDblFinder` `0.06853`

:::{dropdown} View verbatim Stage 1–3 system output for Cluster 7
```text
[Stage 1 · Statistical Summary] Primary: pancreatic PP cell  |  Alternative: pancreatic alpha cell
  Is this PP-cell or alpha-cell identity? Direct RNA favors PP-only over alpha-only against cluster 7 in four donors (+59.4 vs −52.0 pp), and PPY is marker-level and higher in 4/4 donors. However, 106/259 barcodes meet both PP and alpha patterns, 74/259 co-detect alpha and beta RNA, and the PP program is detected in all 259; a same-RNA reference subgroup of 95 callable barcodes has exclusive PP patterns but was called alpha, so reference disagreement is substantial. Stress and low depth do not appear to erase lineage RNA, since 256/256 stressed cells retain stress-disjoint lineage RNA, though most cluster cells are shallow. Exploratory pseudobulk shows higher PPY and ARX but lower INS and IAPP; EMT is lower. Same-RNA reference mostly calls alpha (171) and D (46), not PP; this is not independent replication, and the PP subgroup remains a transcriptomic hypothesis.

[Stage 2 · Initial Call] pancreatic PP cell (CL:0002275)
  PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors and the exclusive PP subgroup favors PP in 4 donors versus 0 for the rival, although reference labels mostly call alpha and 106/259 co-detect both patterns.

[Stage 3 · Final Verdict] pancreatic PP cell (CL:0002275)  [status: confirmed]
  PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors, and 243/259 cells show the PP-cell marker pattern despite reference labels favoring alpha. Alpha/beta co-detection in 74/259 barcodes and 15 donor-replicated unique genes leave rare transitional-state versus mixed-capture origin open, but pancreatic PP-cell identity is supported.
  [Within-cluster single-cell refinements]
    • 70 cells -> pancreatic PP cell (CL:0002275) [change]: Pancreatic PP cell is favored over pancreatic A cell by PPY 100% vs 29% and ETV1 37% vs 8%, with SLITRK6 support and 4/4 donor favor for the change; the earlier A-cell identity is the strongest rival.
    • 5 cells -> pancreatic PP cell (CL:0002275) [change]: Pancreatic PP cell is favored over pancreatic alpha cell by PPY 100% vs 46%, ETV1 67% vs 9%, and SLITRK6 17% vs 0%, with 3/3 donors.
    • 45 cells -> pancreatic PP cell (CL:0002275) [change]: Pancreatic PP cell is favored over pancreatic D cell by PPY 100% vs 29%, PAX6 92% vs 50%, SLITRK6 23% vs 2%, with 4/4 donor agreement; the D-cell markers are weak.
    • 39 cells -> pancreatic PP cell (CL:0002275) [change]: Pancreatic PP cell is favored over type B pancreatic cell by PPY 100% vs 28%, SLITRK6 17% vs 0%, and TM4SF4, with 4/4 donor agreement and rejection of the B-cell markers.
```
:::

::::{dropdown} View three-stage reasoning chains for additional clusters

#### Cluster `6` (1,733 cells · 4 donors)

- **Stage progression**: Stage 1 `pancreatic alpha cell` vs. `pancreatic beta cell` $\to$ Stage 2 `pancreatic A cell (CL:0000171)` $\to$ **Stage 3 `pancreatic A cell (CL:0000171)`**  
- **Measured indicators**: top `COSG` markers `GCG, GC, CLU, IRX2, TMEM176B, MUC13` · median `DecontX` `0.01142` · median `scDblFinder` `0.06996`

```text
[Stage 1 · Statistical Summary] Primary: pancreatic alpha cell  |  Alternative: pancreatic beta cell
  Is this alpha-dominant or beta-dominant? Direct RNA favors alpha-only over beta-only against cluster 2 in four donors (+37.9 vs −39.2 pp), and 1,725/1,733 detect alpha RNA; GCG is higher in 4/4 donors. However, 453/1,733 barcodes meet both alpha and beta patterns and 405/1,733 meet neither, leaving a beta-RNA minority and unresolved cells. Against cluster 12, alpha RNA is shared, heat-shock RNA is 9.3 pp lower here, and PP-cell RNA is 6.7 pp higher in the one matched donor; within-batch RNA shows higher PAX6 and PPY but lower GCG and TTR, so the PP shift is state-level, not a lineage switch. Stress and depth do not explain the alpha excess. Same-RNA reference agrees (1,706 A calls), which is not independent replication.

[Stage 2 · Initial Call] pancreatic A cell (CL:0000171)
  Alpha-only RNA exceeds beta-only in all four donors (+37.9 vs −39.2 pp) and alpha RNA is detected in 1,725/1,733 cells while beta RNA is detected in only 309/1,733, supporting pancreatic A cell over type B pancreatic cell.

[Stage 3 · Final Verdict] pancreatic A cell (CL:0000171)  [status: confirmed]
  Alpha-only RNA exceeds beta-only RNA across all four donors (+37.9 versus −39.2 pp), and GCG/GC/MAFB are supported across donors; alpha RNA is detected in 1,725/1,733 cells. The 331 acinar co-detections disappear after DecontX, so the beta/acinar signal is ambient or low-level co-detection rather than the dominant lineage.
  [Within-cluster single-cell refinements]
    • 3 cells -> pancreatic epsilon cell (CL:0005019) [change]: Pancreatic epsilon cell is favored over pancreatic D cell by GHRL 100% vs 4% and ISL1/NEUROD1 67% versus 61–64%, with 1/1 donor; the D-cell markers are not discriminating.
    • 12 cells -> pancreatic epsilon cell (CL:0005019) [change]: Pancreatic epsilon cell is favored over pancreatic A cell by GHRL 100% vs 3% and NEUROD1 88% vs 66%, with 4/4 donor support; the A-cell identity remains the rival.
```

::::


### Step 3: Execution Trace, Final Cluster Table & Transitional Hypotheses

Across 39 recorded steps, `scVerity` skips over-aggressive Harmony distortion via its batch over-correction guard, runs non-destructive `DecontX` and `scDblFinder` across all 13 clusters, and converges cleanly in 15 `HTTP 200` model calls.

:::{dropdown} View all 13 final clusters (scverity tui clusters output)
```text
========================================================================================
全部细胞簇演进总表 (共 13 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
6             1733  confirmed   pancreatic A cell (CL:0000171)        GCG, GC, CLU, IRX2, TMEM176B
1             1577  confirmed   type B pancreatic cell (CL:0000169)   IAPP, HADH, PCSK1, INS, TIMP2
0             1170  confirmed   pancreatic acinar cell (CL:0002064)   CTRB2, CTRB1, PRSS2, PRSS1, SPINK1
3              930  confirmed   type B pancreatic cell (CL:0000169)   IAPP, HADH, INS, ADCYAP1, IGF2
5              887  confirmed   pancreatic ductal cell (CL:0002079)   SERPINA1, TINAGL1, KRT19, PMEPA1, FLNA
2              600  confirmed   pancreatic D cell (CL:0000173)        RBP4, SST, PCSK1, LEPR, DHRS2
11             594  confirmed   pancreatic A cell (CL:0000171)        TM4SF4, GCG, SERPINA1, GC, CRYBA2
4              466  confirmed   pancreatic stellate cell (CL:0002410  COL6A2, IGFBP4, C11orf96, PDGFRB, SPARC
7              259  confirmed   pancreatic PP cell (CL:0002275)       PPY, DPYSL3, PRSS23, PLEKHB1, PPY2P
8              251  confirmed   blood vessel endothelial cell (CL:00  ENG, PLVAP, IFITM3, SPARC, PXDN
9               63  confirmed   macrophage (CL:0000235)               TYROBP, LCP1, CD53, ACP5, SPI1
10              27  confirmed   mast cell (CL:0000097)                TPSAB1, TPSB2, GATA2, CPA3, KIT
12              12  confirmed   pancreatic acinar cell (CL:0002064)   REG3A, FEV, PLVAP, MAFA, PCSK2
========================================================================================
```
:::

:::{dropdown} View full chronological execution trace (trajectory.json, 39 steps)
```text
Total steps: 39 | LLM requests: 15/15 HTTP 200 (tokens=174,086) | Split trials: 0/0 accepted, Merge trials: 0/0 accepted
------------------------------------------------------------------------------------------------
#001 [Stage 0  ] Intake Agent               | Standardized 8569 cells × None features (counts=X, tissue=pancreas, platform=unspecified single-cell RNA-seq, agent_mode=applied).
#002 [Stage 0  ] Admission Guard            | Projected working count matrix with author_labels_read=False and query-source-excluded Cell Ontology marker bank.
#003 [Provider ] scManifold Provider V3     | Computed scverity-scmanifold-provider-v3 (epoch7-full39) posterior across 8569 cells × 203 canonical Cell Ontology classes.
#004 [Stage 1  ] Bioinformatics Engine      | Fitted nuclear-library SCTransform v2 (2000 HVGs, integration=auto), selected stable Leiden partition with 13 initial clusters (resolution=0.06).
#005 [Stage 1  ] Bioinformatics Engine      | Computed within-stratum 3-MAD QC, COSG specific markers, donor-paired edgeR-QLF/fgsea (estimable in 0/13 clusters), and UCell dissociation stress profiles.
#006 [Stage 1  ] Analyst LLM                | Synthesized biological evidence summary for scope=None (HTTP 200).
#007 [Stage 1  ] Analyst LLM                | Synthesized biological evidence summary for scope=None (HTTP 200).
#008 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#009 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#010 [Stage 2  ] Decision LLM               | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200).
#011 [Stage 2  ] Decision Engine            | Published Stage 2 tentative cluster & barcode table (member decisions: {'provider_retained': 8474, 'identity_pattern_change': 95}).
#012 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-sensitivity
#013 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc
#014 [Stage 3  ] Stage 3 Bioinformatics Eng | event=decontx
#015 [Stage 3  ] Stage 3 Bioinformatics Eng | event=scDblFinder
#016 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-projection
#017 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 1', 'Cluster 2', 'Cluster 3', 'Cluster 4', 'Cluster 5', 'Cluster 6', 'Cluster 7', 'Cluster 8', 'Cluster 9', 'Cluster 10', 'Cluster 12'], HTTP 200
#018 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-contrasts
#019 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 1', 'Cluster 2', 'Cluster 3', 'Cluster 4', 'Cluster 5'], HTTP 200
#020 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 6', 'Cluster 7', 'Cluster 8', 'Cluster 9', 'Cluster 10', 'Cluster 12'], HTTP 200
#021 [Stage 3  ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
#022 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure-discovery
#023 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['7', '6']
#024 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5', '0']
#025 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['6', '1']
#026 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['2', '6']
#027 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['3', '6']
#028 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 6', 'Cluster 8', 'Cluster 9'], HTTP 200
#029 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 1', 'Cluster 5', 'Cluster 10'], HTTP 200
#030 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 1'], HTTP 200
#031 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 3', 'Cluster 7', 'Cluster 13'], HTTP 200
#032 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 2', 'Cluster 4', 'Cluster 12'], HTTP 200
#033 [Stage 3  ] Stage 3 Bioinformatics Eng | event=member-contrasts
#034 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 8', 'Cluster 6', 'Cluster 9', 'Cluster 5', 'Cluster 7', 'Cluster 10'], HTTP 200
#035 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 5', 'Cluster 10'], HTTP 200
#036 [Stage 3  ] Stage 3 Bioinformatics Eng | event=lineage-refinement
#037 [Stage 3  ] Stage 3 Bioinformatics Eng | event=organ-compatibility-reconciliation
#038 [Stage 3  ] Stage 3 Bioinformatics Eng | event=unresolved-phenotypes
#039 [Stage 3  ] Hypothesis Distiller       | Emitted 5 falsifiable unresolved hypotheses covering 209 cells ({'transitional_continuum': 5}).
```
:::

For **209 boundary cells** showing genuine dual-hormone or stellate–pericyte overlap, `scVerity` avoids forcing an arbitrary narrow call and surfaces **5 testable hypotheses**:

| ID | Cluster(s) | Cells | Category | Competing Identity Options (Supporting Markers) |
| :--- | :---: | ---: | :--- | :--- |
| `None` | `4` | 5 | `transitional_continuum` | `pericyte` (CL:0000669: RGS5, NOTCH3, KCNJ8, ABCC9) vs. `vascular associated smooth muscle cell` (CL:0000359: MYH11, CNN1, PLN, ACTG2) |
| `None` | `9` | 22 | `transitional_continuum` | `monocyte` (CL:0000576: CD14, FCN1, S100A8, S100A9) vs. `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) |
| `None` | `8` | 36 | `transitional_continuum` | `endothelial cell of artery` (CL:1000413: GJA5, SEMA3G, BMX, DKK2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |
| `None` | `8` | 6 | `transitional_continuum` | `vein endothelial cell` (CL:0002543: ACKR1, SELE, VCAM1, NR2F2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |
| `None` | `4, 8` | 140 | `transitional_continuum` | `fibroblast` (CL:0000057: DCN, LUM, PDGFRA, FBLN1) vs. `myofibroblast cell` (CL:0000186: ACTA2, TAGLN, POSTN, CTHRC1) |

---

## 2. Checking Cell Integrity & Benchmarking Against Reference Labels (Optional)

Once `scverity annotate` finishes, `runs/baron/annotated.h5ad` and the interactive `runs/baron/analysis/review/decision-tree.html` report are ready for research use.

If you want to verify cell conservation (`scverity check`) or evaluate accuracy on a public dataset that has independent author labels (`scverity score`—**not needed on your own unlabeled data**), run:

```bash
# 1. Verify cell conservation & cluster mapping integrity (no reference labels needed)
scverity check --analysis runs/baron/analysis \
  --ledger runs/baron/config/budget/budget.json \
  --output runs/baron/check

# 2. Score against author reference labels along the Cell Ontology is_a hierarchy
scverity score --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/evaluation/scores.json
```

All **`8,569 / 8,569`** input working cells are preserved (`0` deleted, `0` dual-path discrepancies). Comparison against author reference labels:

```{figure} ../_static/figures/case1_baron_eval.png
:name: fig-en-baron-eval
:width: 100%
:align: center

Baron adult islets benchmark comparison: (left) three-stage directional ACC and Macro-F1 progression; (right) per-cell-type F1 comparing Stage 1 reference prior (gray) against Stage 3 final calls (green).
```

**Summary**: Directional accuracy rises from `90.4%` to **`95.2%`**, while **Macro-F1 jumps from `68.7%` to `92.7%` (`+24.0 pp`)**, recovering **PP cells (`0% → 97.1%`), Schwann cells (`0% → 96.0%`), and $\varepsilon$ cells (`0% → 84.8%`)**.

:::{dropdown} View full per-cell-type F1 and TP/FP/FN table
```text
Cell Ontology ID Cell Type                              Cells  Prior F1  Stage2 F1  Stage3 F1        TP/FP/FN
------------------------------------------------------------------------------------------------------------
CL:0000169      type B pancreatic cell                 2,525     96.8%      96.8%      97.5% 2486/86/    39
CL:0000171      pancreatic A cell                      2,326     94.8%      96.7%      98.4% 2292/40/    34
CL:0002079      pancreatic ductal cell                 1,077     84.7%      84.7%      89.9% 883/5/   194
CL:0002064      pancreatic acinar cell                   958     91.5%      91.5%      91.5% 948/166/    10
CL:0000173      pancreatic D cell                        601     92.1%      92.1%      95.7% 574/24/    27
CL:0002410      pancreatic stellate cell                 457     86.5%      86.5%      92.0% 401/14/    56
CL:0002275      pancreatic PP cell                       255      0.0%      53.7%      97.1% 247/7/     8
CL:0000115      endothelial cell                         252     95.2%      95.2%      95.2% 229/0/    23
CL:0000235      macrophage                                55     70.6%      70.6%      85.4% 41/0/    14
CL:0000097      mast cell                                 25     98.0%      98.0%      98.0% 25/1/     0
CL:0005019      pancreatic epsilon cell                   18      0.0%       0.0%      84.8% 14/1/     4
CL:0002573      Schwann cell                              13      0.0%       0.0%      96.0% 12/0/     1
CL:0000084      T cell                                     7     83.3%      83.3%      83.3% 5/0/     2
```
:::

> **Next Step**: Continue to [Downstream Analysis in Scanpy](../tutorials/06_custom_h5ad_and_scanpy.ipynb) to subset high-purity cells and aggregate donor-level pseudobulk count matrices.
