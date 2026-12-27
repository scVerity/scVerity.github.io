# Case 1: Baron Adult Pancreatic Islets (Secretory Ambient Soup & Ultra-Rare Cell Recall)

This first canonical case study addresses **pervasive secretory ambient RNA bleed combined with ultra-rare cell recall (`< 0.2%`)**. In the Baron *et al.* human adult pancreatic islet dataset (`8,569` cells × `20,125` genes across 4 donors and 12 `inDrop` libraries), abundant acinar (`PRSS1/CTRB1/2`) and $\beta$-cell (`INS`) transcripts bleed across droplets, while ultra-rare Schwann cells (`CL:0002573`, 13 truth cells) and islet $\varepsilon$ cells (`CL:0005019`, 18 truth cells) sit embedded inside larger stromal and endocrine clusters.

```{admonition} Execution Boundary: Autonomous Run vs. Post-Hoc Verification vs. User Downstream Analysis
:class: important

To make completely transparent what `scVerity` performs on its own versus post-run evaluation or custom user scripts, this chapter is divided into three distinct sections:
- **Part A (Autonomous System Execution)**: Everything executed automatically inside **one blind `scverity annotate` (or `scverity tui`) command** across Stage 0 $\to$ Stage 1 $\to$ Stage 2 $\to$ Stage 3, including the **complete, untruncated AI summaries, rationales, closed-loop Split trials, and member adjudications**;
- **Part B (Post-Hoc Independent Audit & Ground-Truth Scoring)**: Offline verification executed *after* annotation freeze (`scverity check` cell-conservation/ledger audit and `scverity score` evaluation against external `reference.tsv`, which is never needed on your own unlabeled data);
- **Part C (Handoff to User Downstream Analysis)**: Clarifies where `scVerity` stops and where optional user-driven `Scanpy` / R downstream analysis begins.
```

---

## Part A: Autonomous System Execution (Single Blind Command)

Once installed, run one blind command on the raw `.h5ad` (omit `--reference` on your own unlabeled datasets; pass `-i` or use `scverity tui` to watch every step live in the interactive split-pane dialog):

```bash
scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 16 \
  --output runs/baron
```

Total wall-clock time is **`277.3 s` (`4.62 min`)**. Below is the chronological step-by-step walkthrough of how bioinformatic measurements and AI summaries progress autonomously inside this run.

### A.1 Stage 0: Blind `.h5ad` Standardization by `Intake Agent` (`intake/study.json`)

Without reading any author cell-type labels (`author_labels_read = False`), Stage 0 validates integer UMI counts, harmonizes Ensembl IDs to canonical HGNC symbols when needed, scores multi-gene parenchymal co-expression anchors, and inspects `.obs` column nesting. Verbatim `Intake Agent` reasoning:

```text
[Stage 0 · Intake Agent Reasoning (DeepSeek-V4.1-Flash, 2.704s)]
  • Organ inference (organ_reason)      : Parenchymal co-expression anchors INS, GCG, SST, PPY, PRSS1, CPA1 detected in 84.4% of cells — canonical pancreatic islet (INS/GCG/SST/PPY) and exocrine acinar (PRSS1/CPA1/CTRB1/CTRB2/CELA3A/PLA2G1B/CLPS/REG1A) transcripts dominate top expr
  • Platform inference (platform_reason): No assay/chemistry metadata (uns_scalars empty), no ERCC spike-in signal, barcodes are anonymized Bar-on style 'human1_lib1.final_cell_0001' identifiers rather than 10x GEM barcode grammar; only a single 'panel' level ('Released gene panel'
  • Design columns (columns_reason)     : donor (4 levels: human1-human4) matches subjects; sample (4 levels, same labels, one per donor) is the biological specimen/biopsy; author_batch (12 levels, nested finer-in-coarser within sample and donor, values like human3_lib1) is a techn
```

Standardized `runs/baron/intake/study.json` written automatically:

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

### A.2 Stage 1 $\to$ Stage 2 $\to$ Stage 3: Step-by-Step AI Summary & Rationale Walkthrough (Complete & Untruncated)

In Stage 1, `scVerity` fits `SCTransform v2` using **nuclear (`non-MT`) UMI depth** (**`0`** `MT-*` genes among all `2,000` batch-consistent HVGs), evaluates batch integration with the over-correction guard (`batch_variable="donor"` $\to$ `decision="retained_baseline_overcorrection_guard"`, `baseline_local_tv=0.6127`), selects **`13` baseline Leiden clusters**, and computes raw-count `COSG` markers plus donor-paired `edgeR-QLF` / `fgsea` statistics.

Each cluster (and any Stage 3 split child) then progresses through **`Analyst` (Stage 1 statistical summary)** $\to$ **`Decision` (Stage 2 tentative `Cell Ontology` call & escalated ambiguities)** $\to$ **`Reviewer` (Stage 3 non-destructive QC, Split/Merge loop, and single-cell member adjudications)**. Below are the **complete, untruncated three-stage reasoning chains** for representative focal clusters from `runs/baron/inspection.json`:

#### Focal Cluster `0` (`1,170` cells · `4` donor(s) · Stage 1 origin `{'0': 1170}`)

- **Autonomous Measured Evidence**: Top `COSG` markers = `CTRB2, CTRB1, PRSS2, PRSS1, SPINK1, REG1A, CPA2, PLA2G1B`; `scManifold` top priors = `pancreatic acinar cell (CL:0002064: 1111 top-1); pancreatic ductal cell (CL:0002079: 29 top-1); type B pancreatic cell (CL:0000169: 18 top-1)`; within-batch `3-MAD` outliers = low-RNA `2` / high-MT `0`; `DecontX` median ambient RNA = `0.007` (P90 = `0.11367`); `scDblFinder` median doublet score = `0.06952` (auto-flagged = `0`).

```text
[Stage 1 · Analyst Cross-Donor Statistical Summary (origin=0)]
  • Primary hypothesis   : pancreatic acinar cell
  • Competing alternative: pancreatic ductal cell
  • Full interpretation  : Is the dominant enzyme-RNA state acinar or ductal? Direct RNA favors acinar-only over ductal-only against cluster 6 in four donors (+70.0 vs −57.7 pp), supported by six acinar-specific markers in 4/4 donors; however, 116/1,170 barcodes meet both patterns, 784/1,170 detect ductal keratins, and acinar enzyme RNA co-detects with ductal RNA in 766/1,170, so the keratin state is not exclusive. Quality and stress do not explain the split: differential detection persists at UMI and gene cutoffs, and 1,149/1,149 stressed cells retain stress-disjoint lineage RNA. MYC transcription is higher, while beta-cell genes are lower in exploratory pseudobulk; these are state contrasts, not lineage. Same-RNA reference agrees for very few ductal calls but does not replicate the local RNA.

[Stage 2 · Decision Tentative Call & Escalation]
  • Tentative CL call    : pancreatic acinar cell (CL:0002064) | status: RNA patterns: pancreatic acinar cell (CPA1 or PRSS1 with CTRB2 or AMY2A) vs pancreatic ductal cell (KRT19 with CFTR or SOX9). Within this cluster (1,170 barcodes jointly assayed): pancreatic acinar cell only 1,034; pancreatic ductal cell only 14; both 116; neither 6. Versus cluster 6 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: pancreatic acinar cell only 1,034/1,170 vs 51/887, equal-donor +70.0 pp (of 4 donors: 4 higher, 0 lower, 0 tied); pancreatic ductal cell only 14/1,170 vs 504/887, equal-donor -57.7 pp (of 4 donors: 0 higher, 4 lower, 0 tied); both 116/1,170 vs 88/887; neither 6/1,170 vs 244/887. Cosine-specificity and detection-rate markers (1,170 cluster vs 7,399 remainder cells; 4 paired donors): CPA2 (COSG 0.92, 96% vs 4% cells, log2FC +6.9, 4/4 donors), CTRB1 (COSG 0.91, 99% vs 20% cells, log2FC +7.5, 4/4 donors), PRSS1 (COSG 0.90, 98% vs 17% cells, log2FC +7.5, 4/4 donors), CELA3B (COSG 0.90, 94% vs 10% cells, log2FC +7.5, 4/4 donors), KLK1 (COSG 0.90, 91% vs 2% cells, log2FC +6.0, 4/4 donors), PLA2G1B (COSG 0.90, 95% vs 12% cells, log2FC +7.3, 4/4 donors).
  • Retained alternative : CL:0002079
  • Cited evidence basis : ['Direct RNA identity patterns', 'Specific markers']
  • Full Stage 2 rationale: Acinar-only RNA dominates ductal-only in all four donors (+70.0 pp) with six acinar-specific markers higher in 4/4 donors, whereas ductal keratin/co-detection is shared and does not support a ductal identity.

[Stage 3 · Reviewer Closed-Loop Verdict & Member Adjudications]
  • Final cluster CL     : pancreatic acinar cell (CL:0002064) | review_status: confirmed (retained)
  • Cited review basis   : ['Direct RNA identity patterns', 'Specific markers', 'Reviewer measurement: Within-lineage sibling expression (cluster 6 versus cluster 1)']
  • Full Stage 3 rationale: Acinar enzyme RNA dominates ductal RNA in every donor (1,034/1,170 acinar-only versus 14/1,170 ductal-only; +70.0 pp versus cluster 6), supported by six acinar-specific markers higher in 4/4 donors. Ductal RNA and the 86 dual-positive barcodes are mostly outside QC tails, but mixed capture versus ambient RNA versus a transient acinar-ductal state remains unresolved; minor PP/type B and non-acinar calls do not overturn the dominant acinar lineage.
  • Within-cluster single-cell member adjudications:
      [1] target=pancreatic ductal cell (CL:0002079) | cells=50 | verdict=change
          option=Pair 2
          reason=Pancreatic ductal cell is favored over tracheal goblet cell by KRT19 100% vs 12%, KRT7 87% vs 10%, TACSTD2 and SOX9 enrichment, with 4/4 donors and 46/46 proposal controls.
```

#### Focal Cluster `4` (`466` cells · `4` donor(s) · Stage 1 origin `{'4': 466}`)

- **Autonomous Measured Evidence**: Top `COSG` markers = `COL6A2, IGFBP4, C11orf96, PDGFRB, SPARC, BGN, COL6A1, IFITM3`; `scManifold` top priors = `pancreatic stellate cell (CL:0002410: 363 top-1); kidney interstitial fibroblast (CL:1000692: 7 top-1); fibroblast of lung (CL:0002553: 3 top-1)`; within-batch `3-MAD` outliers = low-RNA `2` / high-MT `0`; `DecontX` median ambient RNA = `0.01492` (P90 = `0.11234`); `scDblFinder` median doublet score = `0.04528` (auto-flagged = `0`).

```text
[Stage 1 · Analyst Cross-Donor Statistical Summary (origin=4)]
  • Primary hypothesis   : pancreatic stellate cell
  • Competing alternative: pericyte
  • Full interpretation  : Is this an activated stellate/fibroblast state or a pericyte? Direct RNA is split: 91 barcodes are stellate-only, 94 pericyte-only, 35 both, and 246 neither, and no matched RNA comparator is reported. The extracellular-matrix fibroblast program is nevertheless detected in 368/466 and the stellate/PDGFRB/COL6A2/BGN/COL3A1 program is higher in 4/4 donors; the smooth-muscle alternative also recurs. Immediate-early RNA is common but 439/461 stressed cells retain stress-disjoint lineage RNA. Exploratory pseudobulk shows higher PDGFRB and LUM, lower PRSS1 and CTRB2, and higher EMT in 4/4 donors. Same-RNA reference calls 363 stellate and 56 pericyte; that agreement is not independent.

[Stage 2 · Decision Tentative Call & Escalation]
  • Tentative CL call    : pancreatic stellate cell (CL:0002410) | status: Cosine-specificity and detection-rate markers (466 cluster vs 8,103 remainder cells; 4 paired donors): PDGFRB (COSG 0.89, 89% vs 1% cells, log2FC +6.8, 4/4 donors), COL6A2 (COSG 0.86, 94% vs 4% cells, log2FC +6.8, 4/4 donors), BGN (COSG 0.86, 89% vs 3% cells, log2FC +7.4, 4/4 donors), COL3A1 (COSG 0.84, 82% vs 1% cells, log2FC +8.1, 4/4 donors), COL1A2 (COSG 0.82, 82% vs 1% cells, log2FC +7.9, 4/4 donors), CYGB (COSG 0.79, 75% vs 1% cells, log2FC +6.5, 4/4 donors). Immediate early response RNA (FOS, JUN, JUNB): 380/466 assayed cells (detected in a majority). Extracellular matrix fibroblast RNA (COL1A1, COL1A2, DCN): 368/466 assayed cells (detected in a majority).
  • Retained alternative : CL:0000669
  • Cited evidence basis : ['Specific markers', 'Programs']
  • Full Stage 2 rationale: PDGFRB, COL6A2, BGN, COL3A1, COL1A2 and CYGB are higher in 4/4 donors with an ECM-fibroblast program in 368/466 cells, while the stellate-only versus pericyte-only RNA split (91 vs 94) and shared PDGFRB prevent a fully exclusive call.

[Stage 3 · Reviewer Closed-Loop Verdict & Member Adjudications]
  • Final cluster CL     : pancreatic stellate cell (CL:0002410) | review_status: confirmed (retained)
  • Cited review basis   : ['Specific markers', 'Developmental and subtype markers', 'Programs']
  • Full Stage 3 rationale: PDGFRB/COL6A2/BGN/COL3A1/COL1A2/CYGB are higher in 4/4 donors, the ECM-fibroblast program is in 368/466 cells, and the pancreatic stellate marker pattern (335/466) exceeds pericyte (87/466) and fibroblast (273/466). The 94 pericyte-only and 35 both/neither ambiguity, plus 248 fibroblast–vascular co-detections and DecontX loss, leaves a mural/pericyte subpopulation or ambient/mixed capture unresolved rather than challenging the stellate identity.
  • Within-cluster single-cell member adjudications:
      [1] target=pancreatic stellate cell (CL:0002410) | cells=7 | verdict=change
          option=Pair 13
          reason=Pancreatic stellate cell is favored over kidney interstitial fibroblast by COL1A2 100% vs 2% and DCN 92% vs 0%, with 2/2 donors; pericyte is the weaker mural rival.
      [2] target=Schwann cell (CL:0002573) | cells=6 | verdict=change
          option=Pair 14
          reason=Schwann cell is favored over melanocyte by SOX10 100% vs 0%, S100B and PMP22 at 88%, and NGFR 75% vs 1%, with 2/2 donors and pancreatic tissue compatibility.
      [3] target=pancreatic stellate cell (CL:0002410) | cells=3 | verdict=change
          option=Pair 19
          reason=Pancreatic stellate cell is favored over fibroblast of lung by COL1A2 and COL1A1 at 100% vs 1–7%, with LUM, DCN and 3/3 donors; pericyte is the weaker mural rival.
      [4] target=pancreatic stellate cell (CL:0002410) | cells=3 | verdict=change
          option=Pair 23
          reason=Pancreatic stellate cell is favored over capillary endothelial cell by collagen/ECM markers COL1A1 and COL1A2 and COL3A1, with the capillary markers PLVAP, FLT1 and PECAM1 at 0% in selected cells despite 95–99% in the current reference.
      [5] target=Schwann cell (CL:0002573) | cells=1 | verdict=change
          option=Pair 24
          reason=Schwann cell is favored over pancreatic stellate cell by PMP22 100% vs 29%, SOX10 and CDH19 at 50% vs 0%, while collagen/LUM DCN markers are absent; only 1/1 donor supports it.
      [6] target=pancreatic stellate cell (CL:0002410) | cells=28 | verdict=change
          option=Pair 6
          reason=Pancreatic stellate cell is favored over pericyte by COL1A1 95% vs 45%, COL1A2 95% vs 55%, RBP1 45% vs 5%, and CYGB 97% vs 73%, with 3/3 donors.
```

#### Focal Cluster `6` (`1,733` cells · `4` donor(s) · Stage 1 origin `{'6': 1733}`)

- **Autonomous Measured Evidence**: Top `COSG` markers = `GCG, GC, CLU, IRX2, TMEM176B, MUC13, TM4SF4, TMEM176A`; `scManifold` top priors = `pancreatic A cell (CL:0000171: 1706 top-1); type B pancreatic cell (CL:0000169: 23 top-1); pancreatic D cell (CL:0000173: 4 top-1)`; within-batch `3-MAD` outliers = low-RNA `4` / high-MT `0`; `DecontX` median ambient RNA = `0.01142` (P90 = `0.05734`); `scDblFinder` median doublet score = `0.06996` (auto-flagged = `0`).

```text
[Stage 1 · Analyst Cross-Donor Statistical Summary (origin=6)]
  • Primary hypothesis   : pancreatic alpha cell
  • Competing alternative: pancreatic beta cell
  • Full interpretation  : Is this alpha-dominant or beta-dominant? Direct RNA favors alpha-only over beta-only against cluster 2 in four donors (+37.9 vs −39.2 pp), and 1,725/1,733 detect alpha RNA; GCG is higher in 4/4 donors. However, 453/1,733 barcodes meet both alpha and beta patterns and 405/1,733 meet neither, leaving a beta-RNA minority and unresolved cells. Against cluster 12, alpha RNA is shared, heat-shock RNA is 9.3 pp lower here, and PP-cell RNA is 6.7 pp higher in the one matched donor; within-batch RNA shows higher PAX6 and PPY but lower GCG and TTR, so the PP shift is state-level, not a lineage switch. Stress and depth do not explain the alpha excess. Same-RNA reference agrees (1,706 A calls), which is not independent replication.

[Stage 2 · Decision Tentative Call & Escalation]
  • Tentative CL call    : pancreatic A cell (CL:0000171) | status: RNA patterns: pancreatic beta cell (INS with IAPP or PDX1) vs pancreatic alpha cell (GCG with ARX or MAFB). Within this cluster (1,733 barcodes jointly assayed): pancreatic beta cell only 143; pancreatic alpha cell only 732; both 453; neither 405. Versus cluster 2 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: pancreatic beta cell only 143/1,733 vs 657/1,577, equal-donor -39.2 pp (of 4 donors: 0 higher, 4 lower, 0 tied); pancreatic alpha cell only 732/1,733 vs 6/1,577, equal-donor +37.9 pp (of 4 donors: 4 higher, 0 lower, 0 tied); both 453/1,733 vs 896/1,577; neither 405/1,733 vs 18/1,577. Pancreatic alpha-cell RNA (GCG, ARX, TTR): 1,725/1,733 assayed cells (detected in a majority). Pancreatic beta-cell RNA (INS, IAPP, PCSK1): 309/1,733 assayed cells (detected in a minority).
  • Retained alternative : CL:0000169
  • Cited evidence basis : ['Direct RNA identity patterns', 'Programs']
  • Full Stage 2 rationale: Alpha-only RNA exceeds beta-only in all four donors (+37.9 vs −39.2 pp) and alpha RNA is detected in 1,725/1,733 cells while beta RNA is detected in only 309/1,733, supporting pancreatic A cell over type B pancreatic cell.

[Stage 3 · Reviewer Closed-Loop Verdict & Member Adjudications]
  • Final cluster CL     : pancreatic A cell (CL:0000171) | review_status: confirmed (retained)
  • Cited review basis   : ['Direct RNA identity patterns', 'Programs', 'Ambient RNA challenge']
  • Full Stage 3 rationale: Alpha-only RNA exceeds beta-only RNA across all four donors (+37.9 versus −39.2 pp), and GCG/GC/MAFB are supported across donors; alpha RNA is detected in 1,725/1,733 cells. The 331 acinar co-detections disappear after DecontX, so the beta/acinar signal is ambient or low-level co-detection rather than the dominant lineage.
  • Within-cluster single-cell member adjudications:
      [1] target=pancreatic epsilon cell (CL:0005019) | cells=3 | verdict=change
          option=Pair 18
          reason=Pancreatic epsilon cell is favored over pancreatic D cell by GHRL 100% vs 4% and ISL1/NEUROD1 67% versus 61–64%, with 1/1 donor; the D-cell markers are not discriminating.
      [2] target=pancreatic epsilon cell (CL:0005019) | cells=12 | verdict=change
          option=Pair 7
          reason=Pancreatic epsilon cell is favored over pancreatic A cell by GHRL 100% vs 3% and NEUROD1 88% vs 66%, with 4/4 donor support; the A-cell identity remains the rival.
```

#### Focal Cluster `7` (`259` cells · `4` donor(s) · Stage 1 origin `{'7': 259}`)

- **Autonomous Measured Evidence**: Top `COSG` markers = `PPY, DPYSL3, PRSS23, PLEKHB1, PPY2P, AQP3, TUBB2A, CHRM3`; `scManifold` top priors = `pancreatic A cell (CL:0000171: 171 top-1); pancreatic D cell (CL:0000173: 46 top-1); type B pancreatic cell (CL:0000169: 42 top-1)`; within-batch `3-MAD` outliers = low-RNA `1` / high-MT `0`; `DecontX` median ambient RNA = `0.02009` (P90 = `0.06596`); `scDblFinder` median doublet score = `0.06853` (auto-flagged = `0`).

```text
[Stage 1 · Analyst Cross-Donor Statistical Summary (origin=7)]
  • Primary hypothesis   : pancreatic PP cell
  • Competing alternative: pancreatic alpha cell
  • Full interpretation  : Is this PP-cell or alpha-cell identity? Direct RNA favors PP-only over alpha-only against cluster 7 in four donors (+59.4 vs −52.0 pp), and PPY is marker-level and higher in 4/4 donors. However, 106/259 barcodes meet both PP and alpha patterns, 74/259 co-detect alpha and beta RNA, and the PP program is detected in all 259; a same-RNA reference subgroup of 95 callable barcodes has exclusive PP patterns but was called alpha, so reference disagreement is substantial. Stress and low depth do not appear to erase lineage RNA, since 256/256 stressed cells retain stress-disjoint lineage RNA, though most cluster cells are shallow. Exploratory pseudobulk shows higher PPY and ARX but lower INS and IAPP; EMT is lower. Same-RNA reference mostly calls alpha (171) and D (46), not PP; this is not independent replication, and the PP subgroup remains a transcriptomic hypothesis.

[Stage 2 · Decision Tentative Call & Escalation]
  • Tentative CL call    : pancreatic PP cell (CL:0002275) | status: RNA patterns: pancreatic alpha cell (GCG with ARX or MAFB) vs pancreatic PP cell (PPY with PAX6 or TM4SF4 or TTR). Within this cluster (259 barcodes jointly assayed): pancreatic alpha cell only 0; pancreatic PP cell only 153; both 106; neither 0. Versus cluster 7 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: pancreatic alpha cell only 0/259 vs 915/1,733, equal-donor -52.0 pp (of 4 donors: 0 higher, 4 lower, 0 tied); pancreatic PP cell only 153/259 vs 104/1,733, equal-donor +59.4 pp (of 4 donors: 4 higher, 0 lower, 0 tied); both 106/259 vs 270/1,733; neither 0/259 vs 444/1,733. 95/171 callable barcodes in the same-RNA reference competition carry the exclusive pancreatic PP cell pattern. Within those calls, the same-barcode detection favors this pattern in 4 donors, the rival in 0, with 0 mixed or tied. Reference labels on the proposed members include pancreatic A cell 95. This subgroup is a transcriptomic hypothesis; the rest of the cluster is a separate decision.
  • Retained alternative : CL:0000171
  • Cited evidence basis : ['Direct RNA identity patterns', 'RNA-supported pancreatic PP cell members']
  • Full Stage 2 rationale: PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors and the exclusive PP subgroup favors PP in 4 donors versus 0 for the rival, although reference labels mostly call alpha and 106/259 co-detect both patterns.

[Stage 3 · Reviewer Closed-Loop Verdict & Member Adjudications]
  • Final cluster CL     : pancreatic PP cell (CL:0002275) | review_status: confirmed (retained)
  • Cited review basis   : ['Direct RNA identity patterns', 'RNA-supported pancreatic PP cell members', 'Specific markers']
  • Full Stage 3 rationale: PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors, and 243/259 cells show the PP-cell marker pattern despite reference labels favoring alpha. Alpha/beta co-detection in 74/259 barcodes and 15 donor-replicated unique genes leave rare transitional-state versus mixed-capture origin open, but pancreatic PP-cell identity is supported.
  • Within-cluster single-cell member adjudications:
      [1] target=pancreatic PP cell (CL:0002275) | cells=70 | verdict=change
          option=Pair 1
          reason=Pancreatic PP cell is favored over pancreatic A cell by PPY 100% vs 29% and ETV1 37% vs 8%, with SLITRK6 support and 4/4 donor favor for the change; the earlier A-cell identity is the strongest rival.
      [2] target=pancreatic PP cell (CL:0002275) | cells=5 | verdict=change
          option=Pair 17
          reason=Pancreatic PP cell is favored over pancreatic alpha cell by PPY 100% vs 46%, ETV1 67% vs 9%, and SLITRK6 17% vs 0%, with 3/3 donors.
      [3] target=pancreatic PP cell (CL:0002275) | cells=45 | verdict=change
          option=Pair 3
          reason=Pancreatic PP cell is favored over pancreatic D cell by PPY 100% vs 29%, PAX6 92% vs 50%, SLITRK6 23% vs 2%, with 4/4 donor agreement; the D-cell markers are weak.
      [4] target=pancreatic PP cell (CL:0002275) | cells=39 | verdict=change
          option=Pair 5
          reason=Pancreatic PP cell is favored over type B pancreatic cell by PPY 100% vs 28%, SLITRK6 17% vs 0%, and TM4SF4, with 4/4 donor agreement and rejection of the B-cell markers.
      [5] target=pancreatic epsilon cell (CL:0005019) | cells=12 | verdict=change
          option=Pair 7
          reason=Pancreatic epsilon cell is favored over pancreatic A cell by GHRL 100% vs 3% and NEUROD1 88% vs 66%, with 4/4 donor support; the A-cell identity remains the rival.
```

### A.3 Chronological Invocation Trajectory (`trajectory.json`) & Closed-Loop Trials

`runs/baron/trajectory.json` (`scverity tui trajectory --output runs/baron`) records the exact sequence of Stage 0 intake, `scManifold` inference, Stage 1–3 Python/R bioinformatic tools, closed-loop `Split/Merge` trials, and every `HTTP 200` LLM request and token ledger entry:

```text
Schema: SCVERITY_INVOCATION_TRAJECTORY_V1 | Total chronological steps: 39
LLM HTTP 200 requests: 15/15 (Stage 1=2, Stage 2=3, Stage 3=10) | Prompt tokens=161,724, Completion tokens=12,362, Total=174,086
Closed-loop structural trials: Split=0 (accepted=0), Merge=0 (accepted=0), Rollbacks=0
--------------------------------------------------------------------------------------------------------
  #001 [Stage 0  ] Intake Agent                 | Standardized 8569 cells × None features (counts=X, tissue=pancreas, platform=unspecified single-cell RNA-seq, agent_mode=applied).
  #002 [Stage 0  ] Admission Guard              | Projected working count matrix with author_labels_read=False and query-source-excluded Cell Ontology marker bank.
  #003 [Provider ] scManifold Provider V3       | Computed scverity-scmanifold-provider-v3 (epoch7-full39) posterior across 8569 cells × 203 canonical Cell Ontology classes.
  #004 [Stage 1  ] Bioinformatics Engine        | Fitted nuclear-library SCTransform v2 (2000 HVGs, integration=auto), selected stable Leiden partition with 13 initial clusters (resolution=0.06).
  #005 [Stage 1  ] Bioinformatics Engine        | Computed within-stratum 3-MAD QC, COSG specific markers, donor-paired edgeR-QLF/fgsea (estimable in 0/13 clusters), and UCell dissociation stress profiles.
  #006 [Stage 1  ] Analyst LLM                  | Synthesized biological evidence summary for scope=None (HTTP 200). [in=8,354, out=2,429 tok]
  #007 [Stage 1  ] Analyst LLM                  | Synthesized biological evidence summary for scope=None (HTTP 200). [in=18,851, out=2,622 tok]
  #008 [Stage 2  ] Decision LLM                 | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200). [in=18,643, out=886 tok]
  #009 [Stage 2  ] Decision LLM                 | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200). [in=622, out=112 tok]
  #010 [Stage 2  ] Decision LLM                 | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200). [in=9,079, out=726 tok]
  #011 [Stage 2  ] Decision Engine              | Published Stage 2 tentative cluster & barcode table (member decisions: {'provider_retained': 8474, 'identity_pattern_change': 95}).
  #012 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-sensitivity
  #013 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc
  #014 [Stage 3  ] Stage 3 Bioinformatics Engin | event=decontx
  #015 [Stage 3  ] Stage 3 Bioinformatics Engin | event=scDblFinder
  #016 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-projection
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #018 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-contrasts
  ... (2 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #021 [Stage 3  ] Stage 3 Bioinformatics Engin | event=exploratory-boundaries
  #022 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure-discovery
  #023 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['7', '6']
  #024 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['5', '0']
  #025 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['6', '1']
  #026 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['2', '6']
  #027 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['3', '6']
  ... (4 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #032 [Stage 3  ] Reviewer LLM                 | event=names, scope=['Cluster 2', 'Cluster 4', 'Cluster 12'], HTTP 200 [in=14,116, out=441 tok]
  #033 [Stage 3  ] Stage 3 Bioinformatics Engin | event=member-contrasts
  #034 [Stage 3  ] Reviewer LLM                 | event=members, scope=['Cluster 8', 'Cluster 6', 'Cluster 9', 'Cluster 5', 'Cluster 7', 'Cluster 10'], HTTP 200 [in=13,191, out=1,652 tok]
  #035 [Stage 3  ] Reviewer LLM                 | event=members, scope=['Cluster 5', 'Cluster 10'], HTTP 200 [in=4,105, out=635 tok]
  #036 [Stage 3  ] Stage 3 Bioinformatics Engin | event=lineage-refinement
  #037 [Stage 3  ] Stage 3 Bioinformatics Engin | event=organ-compatibility-reconciliation
  #038 [Stage 3  ] Stage 3 Bioinformatics Engin | event=unresolved-phenotypes
  #039 [Stage 3  ] Hypothesis Distiller         | Emitted 5 falsifiable unresolved hypotheses covering 209 cells ({'transitional_continuum': 5}).
```

### A.4 Final Cluster Table & Falsifiable Unresolved/Transitional Hypotheses

Final **`13`-cluster summary** at Stage 3 freeze (`scverity tui clusters --output runs/baron`):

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

For cells occupying genuine biological continua, mitotic proliferation-masked states, or unresolved statistical ties at current sequencing depth, Stage 3 writes **`5` falsifiable hypotheses covering `209` cells** into `runs/baron/analysis/review/unresolved-hypotheses.json` for expert review in `scVerity TUI`:

```text
Schema: SCVERITY_UNRESOLVED_HYPOTHESES_V1 | Total falsifiable hypotheses: 5 | Unresolved cells covered: 209

* None [transitional_continuum] clusters=4 | cells=5
  Biological question: Transitional continuum between pericyte and vascular associated smooth muscle cell within mural cell?
  Measured evidence  : 5 clean singlets co-express multi-gene pericyte (CL:0000669) and vascular associated smooth muscle cell (CL:0000359) programs at balanced activity within single-cell UMI budget (shared parent mural cell, CL:0008034).
    - : pericyte (CL:0000669) [commit_pole_a] supporting_markers=[RGS5, NOTCH3, KCNJ8, ABCC9, HIGD1B, NDUFA4L2]
    - : vascular associated smooth muscle cell (CL:0000359) [commit_pole_b] supporting_markers=[MYH11, CNN1, PLN, ACTG2, LMOD1, RERGL]
    - : mural cell (CL:0008034) [shared_parent_continuum] supporting_markers=[RGS5, NOTCH3, KCNJ8, ABCC9, MYH11, CNN1]

* None [transitional_continuum] clusters=9 | cells=22
  Biological question: Transitional continuum between monocyte and macrophage within mononuclear phagocyte?
  Measured evidence  : 22 clean singlets co-express multi-gene monocyte (CL:0000576) and macrophage (CL:0000235) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
    - : monocyte (CL:0000576) [commit_pole_a] supporting_markers=[CD14, FCN1, S100A8, S100A9, S100A12, VCAN]
    - : macrophage (CL:0000235) [commit_pole_b] supporting_markers=[C1QA, C1QB, C1QC, MRC1, CD163, FOLR2]
    - : mononuclear phagocyte (CL:0000113) [shared_parent_continuum] supporting_markers=[CD14, FCN1, S100A8, S100A9, C1QA, C1QB]

* None [transitional_continuum] clusters=8 | cells=36
  Biological question: Transitional continuum between endothelial cell of artery and capillary endothelial cell within blood vessel endothelial cell?
  Measured evidence  : 36 clean singlets co-express multi-gene endothelial cell of artery (CL:1000413) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
    - : endothelial cell of artery (CL:1000413) [commit_pole_a] supporting_markers=[GJA5, SEMA3G, BMX, DKK2, HEY1, FBLN5]
    - : capillary endothelial cell (CL:0002144) [commit_pole_b] supporting_markers=[CA4, RGCC, FCN3, BTNL9, CD36, GPIHBP1]
    - : blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] supporting_markers=[GJA5, SEMA3G, BMX, DKK2, CA4, RGCC]

* None [transitional_continuum] clusters=8 | cells=6
  Biological question: Transitional continuum between vein endothelial cell and capillary endothelial cell within blood vessel endothelial cell?
  Measured evidence  : 6 clean singlets co-express multi-gene vein endothelial cell (CL:0002543) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
    - : vein endothelial cell (CL:0002543) [commit_pole_a] supporting_markers=[ACKR1, SELE, VCAM1, NR2F2, CPE, SELP]
    - : capillary endothelial cell (CL:0002144) [commit_pole_b] supporting_markers=[CA4, RGCC, FCN3, BTNL9, CD36, GPIHBP1]
    - : blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] supporting_markers=[ACKR1, SELE, VCAM1, NR2F2, CA4, RGCC]

* None [transitional_continuum] clusters=4,8 | cells=140
  Biological question: Transitional continuum between fibroblast and myofibroblast cell within connective tissue cell?
  Measured evidence  : 140 clean singlets co-express multi-gene fibroblast (CL:0000057) and myofibroblast cell (CL:0000186) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).
    - : fibroblast (CL:0000057) [commit_pole_a] supporting_markers=[DCN, LUM, PDGFRA, FBLN1, CFD, GSN]
    - : myofibroblast cell (CL:0000186) [commit_pole_b] supporting_markers=[ACTA2, TAGLN, POSTN, CTHRC1, COL11A1, FAP]
    - : connective tissue cell (CL:0002320) [shared_parent_continuum] supporting_markers=[DCN, LUM, PDGFRA, FBLN1, ACTA2, TAGLN]
```

### A.5 Files Autonomously Produced by `scVerity`

Without any custom scripts, `runs/baron/` contains:

| Output File | Producer | Purpose |
| :--- | :--- | :--- |
| `annotated.h5ad` | `scVerity` exporter | Preserves raw integer counts and original metadata **100% intact**, appending 16 `.obs` columns (multi-scale Leiden clusters, three-stage `CL` calls, and QC metrics). |
| `intake/study.json` | Stage 0 | Standardized species, tissue, platform, and donor/batch column bindings. |
| `analysis/summary.json` | Stage 1 | Cross-donor statistical evidence and full `Analyst` biological summaries per initial cluster. |
| `analysis/decision/label-resolution.json` | Stage 2 | Tentative cluster and single-cell `Cell Ontology` calls, rationales, and escalated questions. |
| `analysis/review/decision-tree.{json,html}` | Stage 3 | Complete decision tree and standalone HTML report covering QC, sibling contrasts, Split/Merge trials, and member adjudications. |
| `analysis/review/unresolved-hypotheses.json` | Stage 3 | Structured falsifiable hypotheses for transitional continua and contested cells (`scverity tui` / `scverity hypotheses resolve`). |
| `inspection.json` / `trajectory.json` | Post-freeze bundler | Complete per-cluster `judgment_basis`, dual-path cell conservation audit, and chronological tool/LLM execution trace. |

---

## Part B: Post-Hoc Independent Audit & Ground-Truth Evaluation (Executed Offline After Freeze)

> **Boundary Note**: Everything below runs **strictly after annotation freeze**. `reference.tsv` never enters Stage 0–3 inference. On your own unlabeled cohorts, `scverity check` runs automatically without any reference table, whereas `scverity score` is used solely for benchmark validation when independent truth labels exist.

### B.1 Dual-Path Cell Conservation & Ledger Audit (`scverity check`)

```bash
scverity check --analysis runs/baron/analysis \
  --ledger runs/baron/config/budget/budget.json \
  --output runs/baron/check
```

Verified dual-path audit (**`8,569`** working cells, **`8,569`** retained, **`0`** deleted, **`0`** discrepancies across all 6 independent checks):

```json
{
  "status": "verified",
  "total_discrepancies": 0,
  "checks": [
    {
      "name": "input_axis_cells",
      "path_a": 8569,
      "path_b": 8569,
      "discrepancy": 0
    },
    {
      "name": "working_axis_cells",
      "path_a": 8569,
      "path_b": 8569,
      "discrepancy": 0
    },
    {
      "name": "retained_and_deleted_cells",
      "path_a": [
        8569,
        0
      ],
      "path_b": [
        8569,
        0
      ],
      "discrepancy": 0
    },
    {
      "name": "membership_crosswalk_matrix",
      "verified": true,
      "max_abs_discrepancy": 0
    },
    {
      "name": "cell_annotation_decision_counts",
      "max_abs_discrepancy": 0
    },
    {
      "name": "decision_tree_cluster_distributions",
      "max_abs_discrepancy": 0
    }
  ]
}
```

### B.2 Post-Freeze `Cell Ontology` Directional `is_a` Evaluation (`scverity score`)

```bash
scverity score --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/evaluation/scores.json
```

```{figure} ../_static/figures/case1_baron_overview.png
:name: fig-en-case1-overview
:width: 100%
:align: center

Case 1 (Baron adult pancreatic islets, 8,569 cells) post-freeze verification summary: (left) Stage 3 final reviewed UMAP; (center) canonical endocrine, exocrine, and ultra-rare Schwann/ε marker dotplot; (right) `Cell Ontology` `is_a` progression (`ACC 90.42% → 91.50% → 95.19%`, `Macro-F1 68.74% → 73.02% → 92.69%`).
```

Stage-by-stage and per-class `Cell Ontology` `is_a` evaluation breakdown (`runs/baron/evaluation/scores.json`):

```text
Stage-by-stage Cell Ontology is_a directional progression (post-freeze offline evaluation):
  scManifold Prior  : ACC =  90.42% | Macro-F1 =  68.74% | EXACT=7,484, REFINEMENT=264, OVER_GENERAL=0, WRONG=821
  Stage 2 Tentative : ACC =  91.50% | Macro-F1 =  73.02% | EXACT=7,577, REFINEMENT=264, OVER_GENERAL=0, WRONG=728
  Stage 3 Final     : ACC =  95.19% | Macro-F1 =  92.69% | EXACT=7,914, REFINEMENT=243, OVER_GENERAL=0, WRONG=412

Per-class F1 progression across appearing ground-truth classes:
  Truth CL    Canonical Name                       Support  Prior F1  Stage2 F1  Stage3 F1     TP / FP / FN
  ---------------------------------------------------------------------------------------------------------
  CL:0000169  type B pancreatic cell                 2,525     96.8%      96.8%      97.5%       2486/86/39
  CL:0000171  pancreatic A cell                      2,326     94.8%      96.7%      98.4%       2292/40/34
  CL:0002079  pancreatic ductal cell                 1,077     84.7%      84.7%      89.9%        883/5/194
  CL:0002064  pancreatic acinar cell                   958     91.5%      91.5%      91.5%       948/166/10
  CL:0000173  pancreatic D cell                        601     92.1%      92.1%      95.7%        574/24/27
  CL:0002410  pancreatic stellate cell                 457     86.5%      86.5%      92.0%        401/14/56
  CL:0002275  pancreatic PP cell                       255      0.0%      53.7%      97.1%          247/7/8
  CL:0000115  endothelial cell                         252     95.2%      95.2%      95.2%         229/0/23
  CL:0000235  macrophage                                55     70.6%      70.6%      85.4%          41/0/14
  CL:0000097  mast cell                                 25     98.0%      98.0%      98.0%           25/1/0
  CL:0005019  pancreatic epsilon cell                   18      0.0%       0.0%      84.8%           14/1/4
  CL:0002573  Schwann cell                              13      0.0%       0.0%      96.0%           12/0/1
  CL:0000084  T cell                                     7     83.3%      83.3%      83.3%            5/0/2
```



---

## Part C: Boundary With User Downstream Analysis

`scVerity`'s autonomous scope ends once `annotated.h5ad` and the audit/hypothesis JSON reports are written. Tasks such as filtering cells by custom `DecontX` cutoffs, plotting publication figures in `Scanpy`/`Seurat`, or running case-control donor pseudobulk differential expression (`edgeR` / `DESeq2`) are **user-driven downstream analyses**, demonstrated separately in **[Part IV: Downstream Scanpy Filtering & Pseudobulk Aggregation](../tutorials/06_custom_h5ad_and_scanpy.ipynb)**.
