# Case 3: Adult Human Heart — High-MT Protection, Multi-Platform Intake & Three Splits

Metabolically active organs rich in oxidative-phosphorylation mitochondria—such as heart, kidney tubules, and liver—routinely exhibit **40%–75% mitochondrial UMI fractions in healthy parenchymal cells**. On the multi-platform human heart cohort (Tabula Sapiens Heart; `25,832` cells across `10x 3' v3` + `Smart-seq2` with `60,606` Ensembl gene IDs), a conventional `20%` MT cutoff discards intact cardiomyocytes while mitochondrial abundance dilutes nuclear lineage transcripts.

---

## 1. Running Annotation & Step-by-Step Walkthrough

Run a single command on the raw `.h5ad` file (append `-i` if you prefer to watch live progress and chat inside `scVerity TUI`):

```bash
scverity annotate .scverity-runtime/data/cohorts/heart/input.h5ad \
  --cluster-workers 16 \
  --output runs/heart
```

The run finishes in **34.8 minutes** across **25,832** cells. Let us trace what happens at each step under the hood.

### Step 1: Detecting Count Layers & Study Design (Stage 0)

`Intake Agent` locates the raw non-negative integer count matrix, harmonizes `ENSG...` IDs to HGNC gene symbols when needed, and infers tissue, platform, and donor/batch columns from parenchymal co-expression anchors and `.obs` nesting:

| Detected Field | Value | How It Was Inferred |
| :--- | :--- | :--- |
| **Species & Tissue** | `human` / **`heart`** | Parenchymal co-expression anchors show 34.1% of cells co-expressing >=3 canonical cardiomyocyte genes (TNNT2, MYH7, MYBPC3, NPPA, NPPB, RYR2), and top expressed genes include cardiac/vascular markers VWF, ACTC1, MYL7, MYL6, TPM1, CAV1; a sm |
| **Assay Platform** | **`Multi-platform scRNA-seq`** | obs 'panel' has 2 complete levels explicitly naming chemistries: "10x 3' v3" and "Smart-seq2"; barcodes are anonymized 32-hex IDs with no single-chemistry grammar, so the cohort is a cross-platform integration (10x_3v3 + smart_seq2) -> mult |
| **Design Columns** | `donor=donor`, `batch=author_batch` | obs 'donor' has 6 levels (D01-D06) representing biological subjects -> donor. 'panel' has 2 levels, 0 missing cells, and explicitly encodes assay chemistry (10x 3' v3 vs Smart-seq2) -> panel. 'author_batch' is a 2-level technical processing |

:::{dropdown} View full generated intake/study.json
```json
{
  "dataset_id": "heart",
  "study": {
    "species": "human",
    "tissue": "heart",
    "anatomical_site": "cardiac atrium, ventricle and myocardium",
    "condition": "unspecified",
    "developmental_stage": "unspecified",
    "preparation": "precalled single-cell RNA sequencing suspension",
    "assay": "scRNA-seq",
    "platform": "Multi-platform scRNA-seq",
    "chemistry": "multiple count chemistries stratified by panel"
  },
  "study_identifiers": [
    "local-cohort-heart"
  ],
  "gene_column": null,
  "columns": {
    "donor": "donor",
    "panel": "panel",
    "author_batch": "author_batch"
  }
}
```
:::

### Step 2: From Initial Clustering to Final Calls (Stages 1–3)

`scVerity` fits nuclear-depth (`non-MT`) `SCTransform v2` and multi-scale Leiden clustering (**16 initial clusters**, with `0` `MT-*` genes among `2,000` HVGs), then combines `scManifold` reference priors with cross-donor `COSG` / `edgeR-QLF` statistics across Stages 1–3, converging to **19 final clusters**.

```{figure} ../_static/figures/case3_heart_inrun.png
:name: fig-en-heart-inrun
:width: 100%
:align: center

Adult human heart run progression: (A) Stage 1 initial 16 clusters and reference prior UMAP (cardiomyocytes collapse to pan-cardiomyocyte prior; mural `C5` and lymphoid `C10` are mixed); (B) Stage 3 final 19-cluster UMAP after 3 validated Splits and atrial/ventricular resolution; (C) mitochondrial UMI fraction vs. nuclear detected-gene complexity (high-MT cardiomyocytes to the right of the 20% dashed cutoff retain intact nuclear complexity and are 100% preserved).
```

**What to look for in the figure**: In Panel **C**, red points (cardiomyocytes) extend well past the conventional `20%` MT cutoff, yet detect `1,000–5,000` nuclear genes—matching healthy non-myocytes and confirming intact nuclei rather than ruptured debris. `scVerity` preserves 100% of cardiomyocytes, normalizes against **nuclear (`non-MT`) UMI depth** (`0` `MT-*` genes in HVGs), resolves atrial vs. ventricular chambers, and executes 3 local Splits (`16 → 19` clusters) in Panel **B**.

Below we walk through the most instructive clusters to see how the statistical summaries and biological rationales progress from Stage 1 to Stage 3:

#### Cluster `13` (382 cells · 4 donors)

**Resolving ventricular vs. atrial cardiomyocytes after removing mitochondrial dilution**: While `scManifold` collapses myocytes to generic `cardiac muscle cell (CL:0000746)`, nuclear-normalized Stage 1 statistics show `375 / 375` sarcomere-positive cells in cluster `13` (`382` cells) expressing ventricular myosin (`MYL2/MYL3/MYH7`) and chamber transcription factors `IRX4/HEY2` with `0` atrial-only cells—confirming **ventricular cardiac muscle cell (`CL:2000046`)** (while `Cluster 2` resolves to **regular atrial cardiac myocyte `CL:0002129`** via `NPPA/MYL7/MYL4` in `7,850/7,929` cells):

- **Stage progression**: Stage 1 `Ventricular cardiac muscle cell` vs. `Regular atrial cardiac myocyte` $\to$ Stage 2 `ventricular cardiac muscle cell (CL:2000046)` $\to$ **Stage 3 `ventricular cardiac muscle cell (CL:2000046)`**  
- **Measured indicators**: top `COSG` markers `S100A1, COX7A1, MYL2, DES, NRAP, ANKRD2` · median `DecontX` `None` · median `scDblFinder` `0.00034`

:::{dropdown} View verbatim Stage 1–3 system output for Cluster 13
:open:
```text
[Stage 1 · Statistical Summary] Primary: Ventricular cardiac muscle cell  |  Alternative: Regular atrial cardiac myocyte
  Are these ventricular or atrial cardiomyocytes? Among 375 sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only, and versus matched cluster 16 the same pattern is 67/67 versus 0/86 (2/2 donors). MYH7/MYH6 are higher and VCAN/MYH11 lower in pseudobulk (3/3 donors), and specific markers ANKRD2, NRAP, S100A1 and oxidative phosphorylation GSEA favor the cluster. The 204/382 atrial-plus-ventricular co-detections are joint detection, not co-expression, and the minority endothelial vessel RNA (18/382) does not change the dominant program. Reference calls are cardiac muscle cell rather than atrial, and the muscle/slow/fast KG candidates are non-specific; QC is low UMI and 19.5% mitochondrial RNA, which raises ambient concern but does not exclude identity.

[Stage 2 · Initial Call] ventricular cardiac muscle cell (CL:2000046)
  Among sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only pattern, and matched cluster 16 shows 67/67 ventricular-only versus 0/86 atrial-only in 2/2 donors, with ANKRD2, NRAP and S100A1 supporting ventricular cardiomyocyte rather than regular atrial myocyte.

[Stage 3 · Final Verdict] ventricular cardiac muscle cell (CL:2000046)  [status: confirmed]
  Ventricular cardiac muscle cell RNA (MYL2/MYL3/MYH7) dominates (375/375 classified cardiomyocyte barcodes), with 377/382 positive on subtype markers and MYH7/MYH6 enriched across donors. MYL7/atrial co-detection in 204/382 and low-RNA/high-mt tails are minority technical or state caveats.
  [Within-cluster single-cell refinements]
    • 189 cells -> endothelial cell of artery (CL:1000413) [change]: Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors.
    • 375 cells -> ventricular cardiac muscle cell (CL:2000046) [change]: Ventricular markers IRX4, HEY2, MYH7, MYL2 and MYL3 favor ventricular over generic cardiac muscle cell, while atrial NPPA and MYL4 are depleted.
```
:::

#### Cluster `5 split 1` (700 cells · 5 donors)

**Closed-loop Split 1: separating vascular smooth muscle (`700`) from pericytes (`2,807`)**: Parent `Cluster 5` (`3,507` cells) mixes pericyte and contractile smooth-muscle programs in Stage 2. Stage 3 validates a local `Split` across 5 donors, isolating `691/700` `MYH11+` **vascular smooth muscle cells (`5 split 1`, `CL:0000359`)** from `RGS5/ABCC9/KCNJ8+` **pericytes (`5 split 2`, `CL:0000669`)**:

- **Stage progression**: Stage 1 `pericyte` vs. `vascular associated smooth muscle cell` $\to$ Stage 2 `pericyte (CL:0000669)` $\to$ **Stage 3 `vascular associated smooth muscle cell (CL:0000359)`**  
- **Measured indicators**: top `COSG` markers `PLA2G5, MYH11, CASQ2, EBF1, PDGFRB, NR2F2-AS1` · median `DecontX` `None` · median `scDblFinder` `0.00075`

:::{dropdown} View verbatim Stage 1–3 system output for Cluster 5 split 1
```text
[Stage 1 · Statistical Summary] Primary: pericyte  |  Alternative: vascular associated smooth muscle cell
  Are these mainly pericytes or contractile vascular smooth muscle? Strong support for pericyte identity is donor-concordant higher mural markers such as NOTCH3 and PDGFRB, broad mural-program detection, and higher RGS5/PDGFRB co-detection than the remainder. Counterevidence is substantial smooth-muscle contractile RNA, including LMOD1, and higher MYH11 within batch; therefore a mixed mural population cannot be resolved as a single refined cell type. The same-barcode mural readout showed pericyte-only, smooth-muscle-only and both. Local neighbor RNA separates contractile versus other mural subsets only within those members. Co-detected fibroblast and ventricular cardiomyocyte programs are minority findings that do not define the whole cluster. UV-response genes ranked higher than the remainder, whereas inflammatory-response genes ranked lower, indicating state rather than lineage. Identity is not explained by QC because lineage RNA persisted in stress-positive cells. Same-RNA reference labels disagree with mural RNA.

[Stage 2 · Initial Call] pericyte (CL:0000669)
  Pericyte identity is favored over a single contractile smooth-muscle identity by broad pericyte-mural RNA and donor-concordant NOTCH3 and PDGFRB, but the mural panel shows 1,748 pericyte-only, 49 smooth-muscle-only and 1,695 both calls, so the cluster is a mixed mural population.

[Stage 3 · Final Verdict] vascular associated smooth muscle cell (CL:0000359)  [status: confirmed]
  MYH11 is detected in 691/700 cells and the vascular smooth-muscle marker pattern in 267/700 across 5/5 donors; smooth-muscle contractile RNA exceeds cluster 5 by 59.5 pp in 4/4 donors while fibroblast ECM RNA is lower by 34.8 pp. A minor pericyte-like fraction, cardiomyocyte RNA co-detection and a 1.55x dual-load tail remain, but the cluster-wide identity is supported.
  [Within-cluster single-cell refinements]
    • 38 cells -> pericyte (CL:0000669) [change]: The disputed vascular-associated smooth-muscle calls show pericyte markers PLXDC1 and ISG15 with lower smooth-muscle ITGA8, PLN and CNN1, +67.5 pp advantage and 4/4 donors favoring pericyte; the within-parent descriptive contrast and near-flat unused-gene pericyte shift (+13.1 pp) do not support the retained smooth-muscle identity, and local paired DEG was unavailable.
    • 9 cells -> vascular associated smooth muscle cell (CL:0000359) [change]: Vascular associated smooth muscle cell markers CNN1/ITGA8/PLN/KAT14 are co-detected in all 9 calls (+58.6 pp, 4/4 donors, +38.7 pp unused-gene shift) with higher smooth muscle contractile RNA, while pericyte markers PLXDC1/CSPG4/ISG15 are absent; the pericyte prior is outscored.
    • 3 cells -> mural cell (CL:0008034) [change]: Mural cell is favored over smooth muscle cell of prostate by donor-replicated NOTCH3 and PDGFRB co-detection (100% vs 8% and 11%); pericyte and vascular associated smooth muscle cell remain the competing mural subtypes, but both still support the proposed mural cell refinement.
```
:::

#### Cluster `10 split 1` (50 cells · 3 donors)

**Closed-loop Split 2: splitting `50` NK cells out of a cytotoxic T-cell cluster**: Because `CD8+` cytotoxic T cells and NK cells share lytic granules (`GZMB/PRF1`), they co-cluster in `Cluster 10` (`510` cells). Stage 3 detects a `KLRD1/NCR1/FCER1G+` TCR-negative subpopulation and splits out `50` **natural killer cells (`10 split 1`, `CL:0000623`)** from `460` `CD8+` cytotoxic T cells:

- **Stage progression**: Stage 1 `CD8-positive, alpha-beta T cell with effector activity` vs. `Natural killer cell` $\to$ Stage 2 `CD8-positive, alpha-beta T cell (CL:0000625)` $\to$ **Stage 3 `natural killer cell (CL:0000623)`**  
- **Measured indicators**: top `COSG` markers `KIR3DL2, ENSG00000229740, L3MBTL4, ENSG00000273112, LINGO2, PPM1L` · median `DecontX` `None` · median `scDblFinder` `0.00049`

:::{dropdown} View verbatim Stage 1–3 system output for Cluster 10 split 1
```text
[Stage 1 · Statistical Summary] Primary: CD8-positive, alpha-beta T cell with effector activity  |  Alternative: Natural killer cell
  Are these CD8 T cells or NK cells? Within 505 jointly assayed barcodes, T-cell receptor complex RNA alone occurs in 181 versus NK-only in 116 (both 31, neither 177); within T-cell receptor-positive cells, CD8 coreceptor RNA alone is 136 versus CD4-associated alone 28. CD8 beta over CD4 constant-region RNA favors 3/4 donors, and CD3G/GZMB pseudobulk shifts and T-cell markers (SKAP1, CD247, ITK) favor T lineage. The 157 CD16/CD56-dim NK reference calls conflict, and 54 jointly show ventricular cardiomyocyte plus myeloid RNA, but that is joint detection rather than co-expression; NK vs T RNA overlaps in a minority. Effector/cytotoxic and terminal effector programs are activity states within the CD8 parent, not separate lineages: cytokine/lytic RNA is higher than matched peers in 2/2 donors with GZMB/PRF1 high and TCF7 lower, and FGFBP2/CX3CR1/KLRG1 members show GNLY/GZMH higher and IL7R lower in 2/2 donors. The local 61-cell comparison separates a THEMIS/INPP4B/CD3D-high program from an FCER1G/HSH2D/TYROBP-high neighbor program, with 49 target-only and 45 neighbor-only barcodes, and is limited to those members, not the whole parent. Reference labels for activated CD8, CD4 cytotoxic T and mature NK T cells lack a matched same-prior contrast. Immune activation GSEA is higher and EMT lower in the cluster versus remainder (pathway FDR); IL10 direction disagrees between summaries. Mitochondrial RNA is high and UMIs low relative to remainder, so QC does not establish identity.

[Stage 2 · Initial Call] CD8-positive, alpha-beta T cell (CL:0000625)
  T-cell receptor complex RNA alone exceeds natural-killer-only RNA (181 versus 116), and among receptor-positive cells CD8 coreceptor RNA alone greatly outnumbers CD4-associated RNA (136 versus 28) with CD8 beta favoring conventional CD8, so this is a CD8-positive alpha-beta T cell rather than an NK cell, while cytotoxic RNA indicates an effector state rather than establishing a separate subtype.

[Stage 3 · Final Verdict] natural killer cell (CL:0000623)  [status: confirmed]
  NK-only RNA dominates (37/50; 36/49 vs 61/372 in cluster 10, +57.5 pp) with NK-enriched RNA in 48/50 and cytotoxic granules in 50/50; T-cell-only RNA is 3/50. Gamma-delta TCR RNA is detected but below T-cell-complex expectation, supporting NK over gamma-delta T; the 6/50 myeloid/vascular dual-RNA tail remains compatible with ambient RNA or doublets.
  [Within-cluster single-cell refinements]
    • 2 cells -> mucosal-associated invariant T cell (CL:0000940) [change]: Mucosal-associated invariant T cell is favored over CD16-positive CD56-dim natural killer cell by SLC4A10, TRAC, GZMK, and KLRB1 co-detection, with only one donor supporting the unused-gene comparison and one CD3-related marker absent.
```
:::

::::{dropdown} View three-stage reasoning chains for additional clusters

#### Cluster `2` (7,929 cells · 6 donors)

- **Stage progression**: Stage 1 `cardiac muscle cell` vs. `lymphocyte` $\to$ Stage 2 `cardiac muscle cell (CL:0000746)` $\to$ **Stage 3 `regular atrial cardiac myocyte (CL:0002129)`**  
- **Measured indicators**: top `COSG` markers `MYL6, MYL4, MIF, TNNI1, DYNLL1, COX6A1` · median `DecontX` `None` · median `scDblFinder` `0.01195`

```text
[Stage 1 · Statistical Summary] Primary: cardiac muscle cell  |  Alternative: lymphocyte
  Is the same-barcode co-detection of atrial and keratin RNA a cardiomyocyte identity, or contamination of another lineage? Direct support for cardiac muscle comes from majority detection of atrial marker RNA and sarcomere RNA in the same cluster, donor-concordant higher TNNI1, TNNT2 and ACTC1 within author batch, and higher oxidative-phosphorylation ranking than cluster 12. Counterevidence against a clean identity is broad epithelial keratin co-detection, plus a minority cardiac-endothelial and cardiac-fibroblast RNA panel in nomination contrasts; these composites do not prove independent lineages. Type I interferon genes ranked lower than the remainder while E2F cell-cycle genes ranked higher, but chromatin and cell-cycle shifts are state or proliferation, not separate lineage. Local cluster-12 contrasts show circulating-like and vascular RNA differences, including higher endothelial vessel detection in cluster 12 and more heat-shock RNA here. Quality or stress cannot explain these RNA differences, and lineage RNA persisted under stress. Same-RNA reference calls are contradicted by cardiac markers.

[Stage 2 · Initial Call] cardiac muscle cell (CL:0000746)
  Cardiac-muscle identity outranks the lymphocyte alternative because 7,850/7,929 cells detect atrial cardiomyocyte RNA and donor-concordant TNNI1 and TNNT2 mark the cluster; the keratin co-detection is not a measured T-cell program.

[Stage 3 · Final Verdict] regular atrial cardiac myocyte (CL:0002129)  [status: confirmed]
  Atrial cardiomyocyte RNA (7,850/7,929) and sarcomere RNA (7,828/7,929) are dominant, supported by donor-concordant TNNI1, TNNT2 and NKX2-5 against the endothelial sibling comparator. The keratin co-detection and small adipose-like or lymphocyte-like tails are minority or ambient signals rather than a competing lineage.
  [Within-cluster single-cell refinements]
    • 189 cells -> endothelial cell of artery (CL:1000413) [change]: Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors.
    • 178 cells -> ventricular cardiac muscle cell (CL:2000046) [unresolved]: Ventricular cardiac muscle cell versus class switched memory B cell is based on one donor with 146/178 rival-marker co-detections and a 0.47 library-size ratio, favoring an additive doublet over a single-cell state.
    • 165 cells -> ventricular cardiac muscle cell (CL:2000046) [unresolved]: Ventricular cardiomyocyte versus CD14-low CD16-positive monocyte uses one donor with all 165 cells co-detecting the prior monocyte panel and only modest ventricular marker gain, so mixed identity or doublet remains unresolved.
    • 156 cells -> regular atrial cardiac myocyte (CL:0002129) [unresolved]: Regular atrial cardiac myocyte versus class switched memory B cell is single-donor with 32/156 rival-marker co-detections and a weakly negative unused-gene shift, leaving identity unresolved.
```

---

#### Cluster `5 split 2` (2,807 cells · 6 donors)

- **Stage progression**: Stage 1 `pericyte` vs. `vascular associated smooth muscle cell` $\to$ Stage 2 `pericyte (CL:0000669)` $\to$ **Stage 3 `pericyte (CL:0000669)`**  
- **Measured indicators**: top `COSG` markers `RGS5, CD36, FRMD3, FABP4, ABCC9, AGT` · median `DecontX` `None` · median `scDblFinder` `0.00057`

```text
[Stage 1 · Statistical Summary] Primary: pericyte  |  Alternative: vascular associated smooth muscle cell
  Are these mainly pericytes or contractile vascular smooth muscle? Strong support for pericyte identity is donor-concordant higher mural markers such as NOTCH3 and PDGFRB, broad mural-program detection, and higher RGS5/PDGFRB co-detection than the remainder. Counterevidence is substantial smooth-muscle contractile RNA, including LMOD1, and higher MYH11 within batch; therefore a mixed mural population cannot be resolved as a single refined cell type. The same-barcode mural readout showed pericyte-only, smooth-muscle-only and both. Local neighbor RNA separates contractile versus other mural subsets only within those members. Co-detected fibroblast and ventricular cardiomyocyte programs are minority findings that do not define the whole cluster. UV-response genes ranked higher than the remainder, whereas inflammatory-response genes ranked lower, indicating state rather than lineage. Identity is not explained by QC because lineage RNA persisted in stress-positive cells. Same-RNA reference labels disagree with mural RNA.

[Stage 2 · Initial Call] pericyte (CL:0000669)
  Pericyte identity is favored over a single contractile smooth-muscle identity by broad pericyte-mural RNA and donor-concordant NOTCH3 and PDGFRB, but the mural panel shows 1,748 pericyte-only, 49 smooth-muscle-only and 1,695 both calls, so the cluster is a mixed mural population.

[Stage 3 · Final Verdict] pericyte (CL:0000669)  [status: confirmed]
  Pericyte identity is supported by RGS5/ABCC9/KCNJ8 and colocalization with PDGFRB/DLC1/NOTCH3 in most cells, exceeding vascular smooth muscle cell (MYH11/TAGLN) and the endothelial alternative. Minor endothelial/fibroblast co-detection and a small smooth-muscle subtype remain unresolved.
  [Within-cluster single-cell refinements]
    • 83 cells -> endothelial cell of artery (CL:1000413) [change]: The disputed capillary-endothelial calls express artery-endothelial markers GJA5, HEY1, SEMA3G and ARGLU1 and lack capillary markers CA4, RGCC and CD36, with +85.8 pp advantage and 6/6 donors favoring endothelial cell of artery over the retained capillary label.
    • 73 cells -> endocardial cell (CL:0002350) [change]: Disputed capillary-endothelial calls show endocardial markers NOTCH4, PRKCE, TRIO and IGF1R and lower CA4, BRK1, SAP18 and TUBB2A, with leave-one-donor-out advantage +30.9 pp and 4/4 donors favoring endocardial cell; the rival capillary identity is supported only by other-donor HVG profiles.
    • 61 cells -> capillary endothelial cell (CL:0002144) [change]: The disputed artery-endothelial calls express capillary markers RGCC, CA4, CD36 and TMEM100 and lower HEY1, SEMA3G, GJA5 and ARGLU1, with +71.0 pp advantage and 4/4 donors favoring capillary endothelial cell over the retained artery-endothelial label.
    • 38 cells -> pericyte (CL:0000669) [change]: The disputed vascular-associated smooth-muscle calls show pericyte markers PLXDC1 and ISG15 with lower smooth-muscle ITGA8, PLN and CNN1, +67.5 pp advantage and 4/4 donors favoring pericyte; the within-parent descriptive contrast and near-flat unused-gene pericyte shift (+13.1 pp) do not support the retained smooth-muscle identity, and local paired DEG was unavailable.
```

::::


### Step 3: Execution Trace, Final Cluster Table & Transitional Hypotheses

Across 125 steps, `scVerity` harmonizes `60,606` Ensembl IDs across `10x 3' v3` and `Smart-seq2`, runs nuclear-normalized clustering, and accepts **3/3 held-out-donor `Split` trials** (`Clusters 5, 10, 11`; `16 → 19` clusters).

:::{dropdown} View all 19 final clusters (scverity tui clusters output)
```text
========================================================================================
全部细胞簇演进总表 (共 19 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
1             9190  confirmed   cardiac endothelial cell (CL:0010008  A2M, F8, VWF, FABP5, TIMP3
2             7929  confirmed   regular atrial cardiac myocyte (CL:0  MYL6, MYL4, MIF, TNNI1, DYNLL1
5 split 2     2807  confirmed   pericyte (CL:0000669)                 RGS5, CD36, FRMD3, FABP4, ABCC9
11 split 2    1536  confirmed   fibroblast of cardiac tissue (CL:000  CDH19, CFD, NEGR1, FBLN2, FBLN5
7              790  confirmed   cardiac blood vessel endothelial cel  NPR3, SMOC1, PKHD1L1, CGNL1, PCDH7
8              727  confirmed   macrophage (CL:0000235)               CD163, CTSB, CST3, FMN1, NPC2
5 split 1      700  confirmed   vascular associated smooth muscle ce  PLA2G5, MYH11, CASQ2, EBF1, PDGFRB
10 split 2     460  confirmed   CD8-positive, alpha-beta cytotoxic T  CD2, BCL11B, CD44, TC2N, IL32
11 split 1     404  confirmed   fibroblast of cardiac tissue (CL:000  CDH19, NEGR1, CFD, COL15A1, GAS7
13             382  confirmed   ventricular cardiac muscle cell (CL:  S100A1, COX7A1, MYL2, DES, NRAP
4              198  confirmed   neutrophil (CL:0000775)               ADGRG3, G0S2, MCTP2, FCGR3B, AQP9
14             165  confirmed   erythroid lineage cell (CL:0000764)   HBA2, HBA1, HBB, ALAS2, SLC25A39
6              150  confirmed   mesothelial cell (CL:0000077)         PRG4, ITLN1, C3, PKHD1L1, MSLN
15              96  confirmed   regular atrial cardiac myocyte (CL:0  NPPA, MYL4, SLN, HAMP, MYBPHL
12              93  confirmed   cardiac neuron (CL:0010022)           NEGR1, LINC00486, CDH19, SCN7A, DST
0               64  confirmed   cardiac neuron (CL:0010022)           MTCO3P12, MTCO2P2, MTCO2P12, YWHAH, EIF4A2
9               56  confirmed   cardiac endothelial cell (CL:0010008  IGFBP2, CCDC144NL-AS1, IGF2BP1, HAPLN1, TSPAN13
10 split 1      50  confirmed   natural killer cell (CL:0000623)      KIR3DL2, ENSG00000229740, L3MBTL4, ENSG00000273112, LINGO2
3               35  confirmed   cardiac muscle cell (CL:0000746)      CADM2, PLP1, ATP8B4, NEGR1, CHL1
========================================================================================
```
:::

:::{dropdown} View full chronological execution trace (trajectory.json, 125 steps)
```text
Total steps: 125 | LLM requests: 54/54 HTTP 200 (tokens=429,949) | Split trials: 3/3 accepted, Merge trials: 0/0 accepted
------------------------------------------------------------------------------------------------
#001 [Stage 0  ] Intake Agent               | Standardized 25832 cells × None features (counts=X, tissue=heart, platform=Multi-platform scRNA-seq, agent_mode=applied).
#002 [Stage 0  ] Admission Guard            | Projected working count matrix with author_labels_read=False and query-source-excluded Cell Ontology marker bank.
#003 [Provider ] scManifold Provider V3     | Computed scverity-scmanifold-provider-v3 (epoch7-full39) posterior across 25832 cells × 203 canonical Cell Ontology classes.
#004 [Stage 1  ] Bioinformatics Engine      | Fitted nuclear-library SCTransform v2 (2000 HVGs, integration=auto), selected stable Leiden partition with 16 initial clusters (resolution=0.03).
#005 [Stage 1  ] Bioinformatics Engine      | Computed within-stratum 3-MAD QC, COSG specific markers, donor-paired edgeR-QLF/fgsea (estimable in 0/16 clusters), and UCell dissociation stress profiles.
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
#022 [Stage 2  ] Decision Engine            | Published Stage 2 tentative cluster & barcode table (member decisions: {'provider_retained': 18833, 'replicated_rna_identity_change': 6554, 'identity_pattern_change': 445}).
#023 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-sensitivity
#024 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc
#025 [Stage 3  ] Stage 3 Bioinformatics Eng | event=decontx
#026 [Stage 3  ] Stage 3 Bioinformatics Eng | event=scDblFinder
#027 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-projection
#028 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 2', 'Cluster 3', 'Cluster 4', 'Cluster 5', 'Cluster 6', 'Cluster 7', 'Cluster 8', 'Cluster 9', 'Cluster 10', 'Cluster 11', 'Cluster 12', 'Cluster 13'], HTTP 200
#029 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-contrasts
#030 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 2', 'Cluster 3', 'Cluster 4', 'Cluster 5', 'Cluster 6', 'Cluster 7'], HTTP 200
#031 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 8', 'Cluster 9', 'Cluster 10', 'Cluster 11', 'Cluster 12', 'Cluster 13'], HTTP 200
#032 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 14', 'Cluster 15', 'Cluster 16'], HTTP 200
#033 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-contrasts
#034 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 14', 'Cluster 15', 'Cluster 16'], HTTP 200
#035 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5']
#036 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['10']
#037 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['11']
#038 [Stage 3  ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
#039 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure-discovery
#040 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['1', '7']
#041 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5', '11']
#042 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['13', '15']
#043 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 2', 'Cluster 3', 'Cluster 5'], HTTP 200
#044 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 7', 'Cluster 8', 'Cluster 10'], HTTP 200
#045 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 1', 'Cluster 4', 'Cluster 9'], HTTP 200
#046 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 12', 'Cluster 14', 'Cluster 15'], HTTP 200
#047 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 11', 'Cluster 16'], HTTP 200
#048 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 6', 'Cluster 13'], HTTP 200
#049 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['1']
#050 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['2']
#051 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['7']
#052 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['8']
#053 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5']
#054 [Stage 3  ] Stage 3 Bioinformatics Eng | event=member-contrasts
#055 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 2', 'Cluster 3', 'Cluster 7', 'Cluster 8'], HTTP 200
#056 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 2', 'Cluster 8', 'Cluster 3', 'Cluster 7', 'Cluster 5'], HTTP 200
#057 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 3', 'Cluster 8', 'Cluster 10', 'Cluster 2', 'Cluster 1', 'Cluster 6', 'Cluster 5'], HTTP 200
#058 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 3', 'Cluster 8', 'Cluster 7', 'Cluster 2', 'Cluster 4', 'Cluster 1', 'Cluster 10'], HTTP 200
#059 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 7', 'Cluster 5', 'Cluster 10', 'Cluster 11', 'Cluster 3', 'Cluster 2', 'Cluster 4', 'Cluster 1'], HTTP 200
#060 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 3'], HTTP 200
#061 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 2', 'Cluster 7'], HTTP 200
#062 [Stage 3  ] Reviewer LLM               | event=members, scope=['Cluster 2'], HTTP 200
#063 [Stage 3  ] Stage 3 Bioinformatics Eng | event=lineage-refinement
#064 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure
#065 [Stage 3  ] Reviewer LLM               | event=structural, scope=['Cluster 5', 'Cluster 2'], HTTP 200
#066 [Stage 3  ] Stage 3 Bioinformatics Eng | event=Split
#067 [Stage 3  ] Stage 3 Bioinformatics Eng | event=recheck
#068 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-projection
#069 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-boundary
#070 [Stage 3  ] Reviewer LLM               | event=recheck, scope=['Cluster 5', 'Cluster 12', 'Cluster 2'], HTTP 200
#071 [Stage 3  ] Stage 3 Bioinformatics Eng | event=reuse QC
#072 [Stage 3  ] Stage 3 Bioinformatics Eng | event=local update
#073 [Stage 3  ] Stage 3 Bioinformatics Eng | event=Split
#074 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 5', 'Cluster 12'], HTTP 200
#075 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-contrasts
#076 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 5', 'Cluster 12'], HTTP 200
#077 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5 split 2']
#078 [Stage 3  ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
#079 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure-discovery
#080 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5 split 2', '11']
#081 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['5 split 1', '13']
#082 [Stage 3  ] Reviewer LLM               | event=names, scope=['5 split 2', 'Cluster 15'], HTTP 200
#083 [Stage 3  ] Reviewer LLM               | event=names, scope=['Cluster 11', '5 split 1'], HTTP 200
#084 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure
#085 [Stage 3  ] Reviewer LLM               | event=structural, scope=['Cluster 10', 'Cluster 8'], HTTP 200
#086 [Stage 3  ] Stage 3 Bioinformatics Eng | event=Split
#087 [Stage 3  ] Stage 3 Bioinformatics Eng | event=recheck
#088 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-projection
#089 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-boundary
#090 [Stage 3  ] Reviewer LLM               | event=recheck, scope=['Cluster 10', 'Cluster 15', 'Cluster 8'], HTTP 200
#091 [Stage 3  ] Stage 3 Bioinformatics Eng | event=reuse QC
#092 [Stage 3  ] Stage 3 Bioinformatics Eng | event=local update
#093 [Stage 3  ] Stage 3 Bioinformatics Eng | event=Split
#094 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 10', 'Cluster 15'], HTTP 200
#095 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-contrasts
#096 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 10', 'Cluster 15'], HTTP 200
#097 [Stage 3  ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
#098 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure-discovery
#099 [Stage 3  ] Reviewer LLM               | event=names, scope=['10 split 2', '10 split 1'], HTTP 200
#100 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure
#101 [Stage 3  ] Reviewer LLM               | event=structural, scope=['Cluster 11', 'Cluster 12'], HTTP 200
#102 [Stage 3  ] Stage 3 Bioinformatics Eng | event=Split
#103 [Stage 3  ] Stage 3 Bioinformatics Eng | event=recheck
#104 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-projection
#105 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-boundary
#106 [Stage 3  ] Reviewer LLM               | event=recheck, scope=['Cluster 11', 'Cluster 15', 'Cluster 12'], HTTP 200
#107 [Stage 3  ] Stage 3 Bioinformatics Eng | event=reuse QC
#108 [Stage 3  ] Stage 3 Bioinformatics Eng | event=local update
#109 [Stage 3  ] Stage 3 Bioinformatics Eng | event=Split
#110 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 11', 'Cluster 15'], HTTP 200
#111 [Stage 3  ] Stage 3 Bioinformatics Eng | event=qc-contrasts
#112 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 11', 'Cluster 15'], HTTP 200
#113 [Stage 3  ] Reviewer LLM               | event=qc, scope=['Cluster 15'], HTTP 200
#114 [Stage 3  ] Stage 3 Bioinformatics Eng | event=exploratory-boundaries
#115 [Stage 3  ] Stage 3 Bioinformatics Eng | event=structure-discovery
#116 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['11 split 2', '5 split 2']
#117 [Stage 3  ] Stage 3 Bioinformatics Eng | event=direct measurement, scope=['11 split 1', '5 split 2']
#118 [Stage 3  ] Reviewer LLM               | event=names, scope=['5 split 2'], HTTP 200
#119 [Stage 3  ] Reviewer LLM               | event=names, scope=['11 split 2', '11 split 1'], HTTP 200
#120 [Stage 3  ] Stage 3 Bioinformatics Eng | event=member-contrasts
#121 [Stage 3  ] Stage 3 Bioinformatics Eng | event=member-contrasts
#122 [Stage 3  ] Reviewer LLM               | event=members, scope=['10 split 2', '5 split 2'], HTTP 200
#123 [Stage 3  ] Stage 3 Bioinformatics Eng | event=organ-compatibility-reconciliation
#124 [Stage 3  ] Stage 3 Bioinformatics Eng | event=unresolved-phenotypes
#125 [Stage 3  ] Hypothesis Distiller       | Emitted 16 falsifiable unresolved hypotheses covering 8167 cells ({'transitional_continuum': 7, 'proliferation_state_masked': 1, 'member_identity_dispute': 8}).
```
:::

Boundary droplets carrying sarcomere ambient RNA alongside immune transcripts and continuous microvascular beds are distilled into **16 structured hypotheses**:

| ID | Cluster(s) | Cells | Category | Competing Identity Options (Supporting Markers) |
| :--- | :---: | ---: | :--- | :--- |
| `None` | `11 split 2, 14, 2, 5 split 1, 5 split 2` | 2,065 | `transitional_continuum` | `pericyte` (CL:0000669: RGS5, NOTCH3, KCNJ8, ABCC9) vs. `vascular associated smooth muscle cell` (CL:0000359: MYH11, CNN1, PLN, ACTG2) |
| `None` | `2, 8` | 318 | `transitional_continuum` | `monocyte` (CL:0000576: CD14, FCN1, S100A8, S100A9) vs. `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) |
| `None` | `8` | 48 | `transitional_continuum` | `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) vs. `conventional dendritic cell` (CL:0000990: CD1C, FCER1A, CLEC10A, CD1E) |
| `None` | `1, 14, 2, 4, 5 split 2, 7, 9` | 1,540 | `transitional_continuum` | `endothelial cell of artery` (CL:1000413: GJA5, SEMA3G, BMX, DKK2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |
| `None` | `1, 2, 5 split 2, 7, 9` | 360 | `transitional_continuum` | `vein endothelial cell` (CL:0002543: ACKR1, SELE, VCAM1, NR2F2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |

---

## 2. Checking Cell Integrity & Benchmarking Against Reference Labels (Optional)

Once `scverity annotate` finishes, `runs/heart/annotated.h5ad` and the interactive `runs/heart/analysis/review/decision-tree.html` report are ready for research use.

If you want to verify cell conservation (`scverity check`) or evaluate accuracy on a public dataset that has independent author labels (`scverity score`—**not needed on your own unlabeled data**), run:

```bash
# 1. Verify cell conservation & cluster mapping integrity (no reference labels needed)
scverity check --analysis runs/heart/analysis \
  --ledger runs/heart/config/budget/budget.json \
  --output runs/heart/check

# 2. Score against author reference labels along the Cell Ontology is_a hierarchy
scverity score --analysis runs/heart/analysis \
  --reference .scverity-runtime/data/cohorts/heart/reference.tsv \
  --output runs/heart/evaluation/scores.json
```

All **`25,832 / 25,832`** input working cells are preserved (`0` deleted, `0` dual-path discrepancies). Comparison against author reference labels:

```{figure} ../_static/figures/case3_heart_eval.png
:name: fig-en-heart-eval
:width: 100%
:align: center

Adult human heart benchmark comparison: (left) monotonic three-stage directional ACC and Macro-F1 progression; (right) per-cell-type F1 gains from Stage 1 prior to Stage 3 final calls.
```

**Summary**: Directional accuracy doubles from `23.1%` to **`46.3%`** while **Macro-F1 rises monotonically to `70.1%`**, recovering atrial myocytes, ventricular myocytes, and cardiac endothelium from near-zero priors. (*Note: in `cl.obo`, `cardiac endothelial cell (CL:0010008)` does not parent `capillary endothelial cell (CL:0002144)` or `vein endothelial cell (CL:0002543)`, so vessel-bed-specific capillary/vein calls are counted as orthogonal cross-branch differences under strict `CL:0010008` `is_a` scoring.*)

:::{dropdown} View full per-cell-type F1 and TP/FP/FN table
```text
Cell Ontology ID Cell Type                              Cells  Prior F1  Stage2 F1  Stage3 F1        TP/FP/FN
------------------------------------------------------------------------------------------------------------
CL:0010008      cardiac endothelial cell              10,092      0.1%      71.6%      60.5% 4379/0/  5713
CL:0002129      regular atrial cardiac myocyte         5,816      0.0%       1.1%      29.9% 1107/491/  4709
CL:2000046      ventricular cardiac muscle cell        2,599      0.0%      22.0%      27.5% 506/575/  2093
CL:0000669      pericyte                               2,029     85.7%      85.9%      86.3% 1986/586/    43
CL:0002548      fibroblast of cardiac tissue           1,947     97.9%      98.0%      96.3% 1914/115/    33
CL:0000192      smooth muscle cell                     1,517     68.2%      68.2%      67.4% 773/4/   744
CL:0000235      macrophage                               691     78.2%      45.1%      79.0% 462/17/   229
CL:0000625      CD8-positive, alpha-beta T cell          308     67.5%      70.6%      70.3% 167/0/   141
CL:0000077      mesothelial cell                         156     86.7%      86.7%      82.2% 134/36/    22
CL:0000232      erythrocyte                              143     88.8%      88.8%      88.8% 119/6/    24
CL:0000775      neutrophil                               140     92.7%      66.2%      84.1% 138/50/     2
CL:0000576      monocyte                                 124     54.1%      56.6%      55.0% 47/0/    77
CL:0000540      neuron                                    82    100.0%     100.0%     100.0% 82/0/     0
CL:0000623      natural killer cell                       79    100.0%     100.0%      98.7% 77/0/     2
CL:0000624      CD4-positive, alpha-beta T cell           69     86.0%      86.0%      85.0% 51/0/    18
CL:0000236      B cell                                    16    100.0%     100.0%     100.0% 16/0/     0
CL:0000814      mature NK T cell                           7      4.6%       5.2%       9.5% 2/33/     5
CL:0000784      plasmacytoid dendritic cell                6      0.0%       0.0%       0.0% 0/0/     6
CL:0000084      T cell                                     4     66.7%      66.7%      66.7% 2/0/     2
CL:0000097      mast cell                                  3     75.0%      75.0%      75.0% 3/2/     0
CL:0000786      plasma cell                                3     80.0%      80.0%      80.0% 2/0/     1
CL:0000233      platelet                                   1    100.0%     100.0%     100.0% 1/0/     0
```
:::

> **Next Step**: Continue to [Downstream Analysis in Scanpy](../tutorials/06_custom_h5ad_and_scanpy.ipynb) to subset high-purity cells and aggregate donor-level pseudobulk count matrices.
