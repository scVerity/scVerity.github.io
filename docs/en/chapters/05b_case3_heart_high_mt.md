# Case 3: Adult Human Heart — High-MT Protection, Multi-Platform Intake & Subtype Splits

Metabolically active organs rich in oxidative-phosphorylation mitochondria—such as heart, renal tubules, and liver—routinely exhibit **40%–75% mitochondrial UMI fractions in healthy parenchymal cells**. On the multi-platform human heart dataset (Tabula Sapiens Heart; `25,832` cells across `10x 3' v3` + `Smart-seq2` with `60,606` Ensembl gene IDs), a conventional `>20%` MT cutoff discards intact cardiomyocytes while abundant mitochondrial transcripts dilute nuclear lineage markers.

## 1. Download Data and Run Annotation

```bash
scverity assets pull --cohort heart

scverity annotate .scverity-runtime/data/cohorts/heart/input.h5ad \
  --cluster-workers 16 \
  --output runs/heart

scverity tui clusters --output runs/heart
```

Stage 3 executes **3 donor-validated local Splits**, refining `16` initial clusters into `19` final populations (`Status = confirmed` denotes verified single `Cell Ontology` lineages, as opposed to `unresolved` for transitional continua or tied competing identities):

```text
========================================================================================
Final Cluster Summary Table (19 clusters)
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

## 2. Three-Stage Biological Walkthrough

In Panel **A** below, initial clusters are colored by the Stage 1 prior from **`scManifold`** (`scVerity`'s built-in pretrained pan-organ human whole-transcriptome reference classifier):

```{figure} ../_static/figures/case3_heart_inrun.png
:name: fig-en-heart-inrun
:width: 100%
:align: center

Adult human heart progression: (A) Stage 1 initial 16 clusters and `scManifold` reference prior UMAP (cardiomyocytes collapse to generic cardiac muscle; mural `C5` and cytotoxic `C10` are mixed); (B) Stage 3 final 19-cluster UMAP after 3 local Splits and chamber resolution; (C) mitochondrial UMI fraction vs. nuclear detected-gene complexity (high-MT cardiomyocytes beyond the 20% dashed line retain intact nuclear complexity and are 100% preserved).
```

### Highlight 1: Protecting High-MT Cardiomyocytes and Resolving Ventricular vs. Atrial Chambers (`Cluster 13` & `Cluster 2`)

In Panel **C**, red points (cardiomyocytes) sit well above the conventional `20%` MT cutoff yet detect `1,000–5,000` nuclear genes, confirming intact nuclei. During within-batch `3-MAD` (3 × Median Absolute Deviation) outlier screening, `scVerity` automatically protects high-MT parenchymal cells with intact nuclear gene complexity, normalizes by **nuclear (`non-MT`) UMI depth**, and combines conserved ventricular transcription factors `IRX4/HEY2` + myosin isoforms `MYL2/MYL3/MYH7` (`375/375` sarcomere-positive cells in cluster `13`) versus atrial `NPPA/MYL7/MYL4` (`7,850/7,929` cells in cluster `2`) to resolve **ventricular (`CL:2000046`)** and **atrial (`CL:0002129`)** cardiomyocytes:

```text
Stage 1 (Evidence Summary) | Ventricular cardiac muscle cell vs. Regular atrial cardiac myocyte
  Are these ventricular or atrial cardiomyocytes? Among 375 sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only, and versus matched cluster 16 the same pattern is 67/67 versus 0/86 (2/2 donors). MYH7/MYH6 are higher and VCAN/MYH11 lower in pseudobulk (3/3 donors), and specific markers ANKRD2, NRAP, S100A1 and oxidative phosphorylation GSEA favor the cluster. The 204/382 atrial-plus-ventricular co-detections are joint detection, not co-expression, and the minority endothelial vessel RNA (18/382) does not change the dominant program. Reference calls are cardiac muscle cell rather than atrial, and the muscle/slow/fast curated marker library candidates are non-specific; QC is low UMI and 19.5% mitochondrial RNA, which raises ambient concern but does not exclude identity.

Stage 2 (Initial Call)     | ventricular cardiac muscle cell (CL:2000046)
  Among sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only pattern, and matched cluster 16 shows 67/67 ventricular-only versus 0/86 atrial-only in 2/2 donors, with ANKRD2, NRAP and S100A1 supporting ventricular cardiomyocyte rather than regular atrial myocyte.

Stage 3 (Final Verdict)    | ventricular cardiac muscle cell (CL:2000046)
  Ventricular cardiac muscle cell RNA (MYL2/MYL3/MYH7) dominates (375/375 classified cardiomyocyte barcodes), with 377/382 positive on subtype markers and MYH7/MYH6 enriched across donors. MYL7/atrial co-detection in 204/382 and low-RNA/high-mt tails are minority technical or state caveats.

  Single-cell refinements within cluster:
    • 189 cells -> endothelial cell of artery (CL:1000413): Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors.
```

### Highlight 2: Splitting Vascular Smooth Muscle From Pericytes (`5 split 1` & `5 split 2`)

When Stage 2 detects mixed pericyte and contractile smooth-muscle programs inside `Cluster 5` (`3,507` cells), Stage 3 validates a local `Split` across 5 donors, separating `691/700` `MYH11+` **vascular smooth muscle cells (`5 split 1`, `CL:0000359`)** from `2,807` `RGS5/ABCC9/KCNJ8+` **pericytes (`5 split 2`, `CL:0000669`)**:

:::{dropdown} View three-stage reasoning for subcluster 5 split 1 (vascular smooth muscle)
```text
Stage 1 (Evidence Summary) | pericyte vs. vascular associated smooth muscle cell
  Are these mainly pericytes or contractile vascular smooth muscle? Strong support for pericyte identity is donor-concordant higher mural markers such as NOTCH3 and PDGFRB, broad mural-program detection, and higher RGS5/PDGFRB co-detection than the remainder. Counterevidence is substantial smooth-muscle contractile RNA, including LMOD1, and higher MYH11 within batch; therefore a mixed mural population cannot be resolved as a single refined cell type. The same-barcode mural readout showed pericyte-only, smooth-muscle-only and both. Local neighbor RNA separates contractile versus other mural subsets only within those members. Co-detected fibroblast and ventricular cardiomyocyte programs are minority findings that do not define the whole cluster. UV-response genes ranked higher than the remainder, whereas inflammatory-response genes ranked lower, indicating state rather than lineage. Identity is not explained by QC because lineage RNA persisted in stress-positive cells. Same-RNA reference labels disagree with mural RNA.

Stage 2 (Initial Call)     | pericyte (CL:0000669)
  Pericyte identity is favored over a single contractile smooth-muscle identity by broad pericyte-mural RNA and donor-concordant NOTCH3 and PDGFRB, but the mural panel shows 1,748 pericyte-only, 49 smooth-muscle-only and 1,695 both calls, so the cluster is a mixed mural population.

Stage 3 (Final Verdict)    | vascular associated smooth muscle cell (CL:0000359)
  MYH11 is detected in 691/700 cells and the vascular smooth-muscle marker pattern in 267/700 across 5/5 donors; smooth-muscle contractile RNA exceeds cluster 5 by 59.5 pp in 4/4 donors while fibroblast ECM RNA is lower by 34.8 pp. A minor pericyte-like fraction, cardiomyocyte RNA co-detection and a 1.55x dual-load tail remain, but the cluster-wide identity is supported.
```
:::

### Highlight 3: Splitting 50 NK Cells Out of a Shared Cytotoxic T-Cell Cluster (`10 split 1`)

Because `CD8+` cytotoxic T cells and NK cells share lytic granules (`GZMB/PRF1`), they initially co-cluster in `Cluster 10` (`510` cells). Stage 3 isolates a `KLRD1/NCR1/FCER1G+` TCR-negative subpopulation, splitting out `50` **natural killer cells (`10 split 1`, `CL:0000623`)** from `460` `CD8+` cytotoxic T cells:

:::{dropdown} View three-stage reasoning for subcluster 10 split 1 (natural killer cell)
```text
Stage 1 (Evidence Summary) | CD8-positive, alpha-beta T cell with effector activity vs. Natural killer cell
  Are these CD8 T cells or NK cells? Within 505 jointly assayed barcodes, T-cell receptor complex RNA alone occurs in 181 versus NK-only in 116 (both 31, neither 177); within T-cell receptor-positive cells, CD8 coreceptor RNA alone is 136 versus CD4-associated alone 28. CD8 beta over CD4 constant-region RNA favors 3/4 donors, and CD3G/GZMB pseudobulk shifts and T-cell markers (SKAP1, CD247, ITK) favor T lineage. The 157 CD16/CD56-dim NK reference calls conflict, and 54 jointly show ventricular cardiomyocyte plus myeloid RNA, but that is joint detection rather than co-expression; NK vs T RNA overlaps in a minority. Effector/cytotoxic and terminal effector programs are activity states within the CD8 parent, not separate lineages: cytokine/lytic RNA is higher than matched peers in 2/2 donors with GZMB/PRF1 high and TCF7 lower, and FGFBP2/CX3CR1/KLRG1 members show GNLY/GZMH higher and IL7R lower in 2/2 donors. The local 61-cell comparison separates a THEMIS/INPP4B/CD3D-high program from an FCER1G/HSH2D/TYROBP-high neighbor program, with 49 target-only and 45 neighbor-only barcodes, and is limited to those members, not the whole parent. Reference labels for activated CD8, CD4 cytotoxic T and mature NK T cells lack a matched same-prior contrast. Immune activation GSEA is higher and EMT lower in the cluster versus remainder (pathway FDR); IL10 direction disagrees between summaries. Mitochondrial RNA is high and UMIs low relative to remainder, so QC does not establish identity.

Stage 2 (Initial Call)     | CD8-positive, alpha-beta T cell (CL:0000625)
  T-cell receptor complex RNA alone exceeds natural-killer-only RNA (181 versus 116), and among receptor-positive cells CD8 coreceptor RNA alone greatly outnumbers CD4-associated RNA (136 versus 28) with CD8 beta favoring conventional CD8, so this is a CD8-positive alpha-beta T cell rather than an NK cell, while cytotoxic RNA indicates an effector state rather than establishing a separate subtype.

Stage 3 (Final Verdict)    | natural killer cell (CL:0000623)
  NK-only RNA dominates (37/50; 36/49 vs 61/372 in cluster 10, +57.5 pp) with NK-enriched RNA in 48/50 and cytotoxic granules in 50/50; T-cell-only RNA is 3/50. Gamma-delta TCR RNA is detected but below T-cell-complex expectation, supporting NK over gamma-delta T; the 6/50 myeloid/vascular dual-RNA tail remains compatible with ambient RNA or doublets.
```
:::

## 3. Accuracy Against Published Reference Labels

Evaluate `runs/heart` along the `Cell Ontology` hierarchy using `scverity score`:
- **Directional Accuracy (`Directional ACC`)**: Along the `Cell Ontology` `is_a` hierarchy, exact matches and valid finer `is_a` subtype descendants count as **correct**, whereas overly broad ancestors or orthogonal/cross-branch terms count as **incorrect**.
- **`Macro-F1`**: Unweighted arithmetic mean of per-class F1 scores across all ground-truth `Cell Ontology` classes present in the dataset under the same `is_a` directional rule.

```bash
scverity score --analysis runs/heart/analysis \
  --reference .scverity-runtime/data/cohorts/heart/reference.tsv \
  --output runs/heart/scores.json
```

```{figure} ../_static/figures/case3_heart_eval.png
:name: fig-en-heart-eval
:width: 100%
:align: center

Adult human heart benchmark evaluation: (left) joint monotonic three-stage Directional ACC and Macro-F1 progression; (right) per-cell-type F1 gains from Stage 1 prior to Stage 3 final calls.
```

- Across `10x 3' v3` and `Smart-seq2`, `Directional ACC` doubles (`23.1% → 46.3%`) while **`Macro-F1` climbs monotonically to `70.1%`**;
- Atrial myocytes, ventricular myocytes, and cardiac endothelial cells recover from near-zero priors alongside high F1 on cardiac fibroblasts (`96.3%`), pericytes (`86.3%`), macrophages (`79.0%`), and `CD8+` T cells (`70.3%`) (note: the published reference labels group cardiac vessels under the organ-axis term `cardiac endothelial cell CL:0010008`, whereas `scVerity` resolves vascular-bed subtypes such as `CA4/RGCC+` capillary and `ACKR1+` venous endothelial cells, which sit on an orthogonal `is_a` branch to `CL:0010008`).
