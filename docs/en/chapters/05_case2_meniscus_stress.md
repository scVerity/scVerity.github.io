# Case 2: Articular Meniscus (Dissociation Stress Deconfounding, Closed-Loop Split & Transitional Hypotheses)

Human articular meniscus (Fu *et al.*, *eLife* 2022; `34,962` working cells) exemplifies two coupled challenges of dense fibrocartilage scRNA-seq: (1) **prolonged collagenase digestion induces immediate-early (`FOS/JUN/EGR1`) and heat-shock (`HSPA1A/DNAJB1/CLU`) responses in >85% of cells**, while `scManifold`'s native class vocabulary lacks chondrocytes (`12.45%` prior accuracy); and (2) **`7,009` cells occupy genuine pericyte–VSMC mural continua (`PCL.1/2`, 4,896 cells), monocyte–macrophage mixtures (`Mac.Mo`, 2,077 cells), or mitotic-masked leukocyte states (`Cycling`, 36 cells)**. Below we trace how `scVerity` deconfounds stress without deleting a single cell, recovers `chondrocyte (CL:0000138)`, executes a closed-loop Stage 3 `Split` separating `124` `CD1c+` dendritic cells (`7 split 1`) from `2,154` macrophages (`7 split 2`), and surfaces the transitional populations as falsifiable hypotheses.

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
scverity annotate .scverity-runtime/data/cohorts/meniscus/input.h5ad \
  --cluster-workers 16 \
  --output runs/meniscus
```

Total wall-clock time is **`578.7 s` (`9.65 min`)**. Below is the chronological step-by-step walkthrough of how bioinformatic measurements and AI summaries progress autonomously inside this run.

### A.1 Stage 0: Blind `.h5ad` Standardization by `Intake Agent` (`intake/study.json`)

Without reading any author cell-type labels (`author_labels_read = False`), Stage 0 validates integer UMI counts, harmonizes Ensembl IDs to canonical HGNC symbols when needed, scores multi-gene parenchymal co-expression anchors, and inspects `.obs` column nesting. Verbatim `Intake Agent` reasoning:

```text
[Stage 0 · Intake Agent Reasoning (DeepSeek-V4.1-Flash, 3.203s)]
  • Organ inference (organ_reason)      : Parenchymal co-expression anchors COL2A1, ACAN, COMP, PRG4, CHAD, FMOD (chondrocyte/cartilage matrix) in 46% of cells plus dominant fibroblast matrix transcripts COL1A1/COL1A2/COL3A1, DCN, LUM, FN1, SPARC, COMP, MGP — unambiguous articular 
  • Platform inference (platform_reason): Barcodes are generic anonymized IDs (r000000...), uns_scalars empty, no assay/chemistry column, and 13 MT genes with raw integer counts does not allow discriminating among droplet chemistries; no ERCC/chemistry metadata present.
  • Design columns (columns_reason)     : donor_id (8 levels) is the biological subject and sample_id (12 levels) is the specimen nested within donor (finer sample_id in coarser donor_id); no physical capture/run column, no panel chemistry column, no separate author batch column, a
```

Standardized `runs/meniscus/intake/study.json` written automatically:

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

### A.2 Stage 1 $\to$ Stage 2 $\to$ Stage 3: Step-by-Step AI Summary & Rationale Walkthrough (Complete & Untruncated)

In Stage 1, `scVerity` fits `SCTransform v2` using **nuclear (`non-MT`) UMI depth** (**`0`** `MT-*` genes among all `2,000` batch-consistent HVGs), evaluates batch integration with the over-correction guard (`batch_variable="donor"` $\to$ `decision="retained_baseline_overcorrection_guard"`, `baseline_local_tv=0.6989`), selects **`10` baseline Leiden clusters**, and computes raw-count `COSG` markers plus donor-paired `edgeR-QLF` / `fgsea` statistics.

Each cluster (and any Stage 3 split child) then progresses through **`Analyst` (Stage 1 statistical summary)** $\to$ **`Decision` (Stage 2 tentative `Cell Ontology` call & escalated ambiguities)** $\to$ **`Reviewer` (Stage 3 non-destructive QC, Split/Merge loop, and single-cell member adjudications)**. Below are the **complete, untruncated three-stage reasoning chains** for representative focal clusters from `runs/meniscus/inspection.json`:

#### Focal Cluster `0` (`8,137` cells · `8` donor(s) · Stage 1 origin `{'0': 8137}`)

- **Autonomous Measured Evidence**: Top `COSG` markers = `CHI3L1, C2orf40, GPX3, SERPINA1, CLU, CHI3L2, SOD3, CEBPD`; `scManifold` top priors = `fibroblast of cardiac tissue (CL:0002548: 3151 top-1); fibroblast of lung (CL:0002553: 2084 top-1); kidney interstitial fibroblast (CL:1000692: 1907 top-1)`; within-batch `3-MAD` outliers = low-RNA `5` / high-MT `177`; `DecontX` median ambient RNA = `0.03609` (P90 = `0.28741`); `scDblFinder` median doublet score = `0.00855` (auto-flagged = `0`).

```text
[Stage 1 · Analyst Cross-Donor Statistical Summary (origin=0)]
  • Primary hypothesis   : chondrocyte
  • Competing alternative: fibroblast
  • Full interpretation  : Does the chondrocyte pattern or a fibroblast identity better explain cluster 1? The strongest direct evidence for chondrocyte is the same-barcode chondrocyte versus pericyte pattern: chondrocyte-only barcodes predominate (7,053 of 8,137), are higher than in cluster 5 in six of six donors, and 6,561 callable barcodes carry the exclusive chondrocyte pattern against the reference rival in eight donors. Counterevidence is the fibroblast program: extracellular-matrix fibroblast RNA is detected in nearly all cells, and the provider reference favors fibroblast of cardiac tissue. Local comparison with cluster 7 supports a matrix-producing target over a CFD/SERPINF1/CXCL12 neighbor program, but does not settle this lineage. The stress load is high, yet stress-disjoint lineage RNA persists in almost all cells, so it is a state rather than grounds for deleting them.

[Stage 2 · Decision Tentative Call & Escalation]
  • Tentative CL call    : chondrocyte (CL:0000138) | status: RNA patterns: chondrocyte (COMP or ACAN or COL2A1 with FMOD or PRELP or CILP or PRG4 or CHAD or MATN3 or SOX9) vs pericyte (RGS5 or MYH11 with KCNJ8 or ABCC9 or CNN1 or ACTA2). Within this cluster (8,137 barcodes jointly assayed): chondrocyte only 7,053; pericyte only 0; both 5; neither 1,079. Versus cluster 5 (matched RNA rival; donor/panel matched; capture unverified; 6 matched donors), pooled counts here vs comparator and effects here minus comparator: chondrocyte only 5,128/5,831 vs 19/4,625, equal-donor +81.4 pp (of 6 donors: 6 higher, 0 lower, 0 tied); pericyte only 0/5,831 vs 3,068/4,625, equal-donor -61.4 pp (of 6 donors: 0 higher, 6 lower, 0 tied); both 5/5,831 vs 43/4,625; neither 698/5,831 vs 1,495/4,625. 6,561/7,471 callable barcodes in the same-RNA reference competition carry the exclusive chondrocyte pattern. Within those calls, the same-barcode detection favors this pattern in 8 donors, the rival in 0, with 0 mixed or tied. A separate 315/7,471 barcodes assigned outside this lineage by the reference carry the chondrocyte pattern together with extracellular matrix stromal/mesenchymal RNA. Their measured comparison is against PTPRC, PECAM1, EPCAM and paired non-stromal marker detection. The exclusive identity pattern leads in 2 donors, the rival in 0, with 0 mixed or tied. Reference labels on the proposed members include fibroblast of cardiac tissue 2,784; fibroblast of lung 1,863. This subgroup is a transcriptomic hypothesis; the rest of the cluster is a separate decision.
  • Retained alternative : CL:0000057
  • Cited evidence basis : ['Direct RNA identity patterns', 'RNA-supported chondrocyte members']
  • Full Stage 2 rationale: The chondrocyte pattern is supported over fibroblast by exclusive chondrocyte detection in 7,053/8,137 barcodes and in 6,561/7,471 callable barcodes with 8/8 same-barcode donor wins (0 rival), whereas the fibroblast reference calls are not accompanied by a fibroblast-specific direct opponent after the chondrocyte pattern.

[Stage 3 · Reviewer Closed-Loop Verdict & Member Adjudications]
  • Final cluster CL     : chondrocyte (CL:0000138) | review_status: confirmed (retained)
  • Cited review basis   : ['Direct RNA identity patterns', 'Developmental and subtype markers', 'RNA-supported chondrocyte members']
  • Full Stage 3 rationale: Exclusive chondrocyte-pattern RNA is present in 7,053/8,137 cells and exceeds pericytes 0/8,137; the chondrocyte marker pattern is detected in 7,018/8,137 across 8/8 donors, with regulatory and homeostatic chondrocyte programs also detected across 8/8 donors. Fibroblast-matrix RNA is a shared ECM state, while minor dual RNA and fibroblast reference calls remain mixed-capture or ambient ambiguity; finer chondrocyte subtype attribution is not resolved.
  • Within-cluster single-cell member adjudications:
      [1] target=regulatory chondrocyte (CL:0020019) | cells=7973 | verdict=retain
          option=Pair 1
          reason=Regulatory chondrocyte markers (MT1G/MT1E/MT1X/MT1H, strongest cross-fitted panel advantage) are discordant: canonical chondrocyte genes ACAN/SOX9/COL2A1 are only 6–14% vs 18–48%, so a stress/activity signature does not establish a regulatory chondrocyte identity.
      [2] target=fibroblast (CL:0000057) | cells=202 | verdict=change
          option=Pair 10
          reason=Fibroblast markers COL1A2 87% vs 49%, COL1A1 54% vs 30%, PDPN 26% vs 15% favor the change (+25.0 pp, 8/8 donors), while fibroblast of cardiac tissue markers EBF1, CDH19, ACSM3 and SCN7A are near zero.
      [3] target=chondrocyte (CL:0000138) | cells=161 | verdict=change
          option=Pair 11
          reason=Chondrocyte markers COMP 93% vs 32%, ACAN 41% vs 10%, FNDC1 32% vs 8%, PRG4 20% favor the change (+46.2 pp, 7/7 donors), while lung fibroblast markers are essentially absent and its identity is anatomically incompatible with this tissue.
      [4] target=homeostatic chondrocyte (CL:0020020) | cells=2400 | verdict=retain
          option=Pair 2
          reason=Homeostatic chondrocyte gains only FOS (an immediate-early stress gene) with marginal panel advantage (+7.8 pp, 2/8 donors oppose); canonical chondrocyte genes COL2A1, SOX9, COMP, ACAN are retained, so chondrocyte identity and stress state are not separated.
      [5] target=hypertrophic chondrocyte (CL:0000743) | cells=469 | verdict=change
          option=Pair 5
          reason=Hypertrophic chondrocyte is supported by BHLHE41 77% vs 13%, CRISPLD1 65% vs 17%, WWP2 69% vs 18% (+68.4 pp, 7/7 donors); generic chondrocyte markers ACAN/COL2A1 are depleted, consistent with the hypertrophic differentiation program.
      [6] target=chondrocyte (CL:0000138) | cells=202 | verdict=change
          option=Pair 8
          reason=Chondrocyte markers COMP 94% vs 37%, PRELP 90% vs 40%, SOX9 29% vs 17% (+39.2 pp, 7/7 donors) favor the change with no melanocyte markers detected; melanocyte is absent from this tissue.
```

#### Focal Cluster `2` (`2,524` cells · `8` donor(s) · Stage 1 origin `{'2': 2524}`)

- **Autonomous Measured Evidence**: Top `COSG` markers = `CILP, PCOLCE2, C2orf40, GPX3, FGFBP2, CHAD, S100A1, SERPINA1`; `scManifold` top priors = `fibroblast of cardiac tissue (CL:0002548: 1079 top-1); fibroblast of lung (CL:0002553: 695 top-1); kidney interstitial fibroblast (CL:1000692: 654 top-1)`; within-batch `3-MAD` outliers = low-RNA `7` / high-MT `307`; `DecontX` median ambient RNA = `0.02169` (P90 = `0.18485`); `scDblFinder` median doublet score = `0.05603` (auto-flagged = `0`).

```text
[Stage 1 · Analyst Cross-Donor Statistical Summary (origin=2)]
  • Primary hypothesis   : effector chondrocyte
  • Competing alternative: fibroblast
  • Full interpretation  : Does an effector chondrocyte program or a fibroblast identity better explain cluster 3? Directly, chondrocyte-only barcodes predominate (2,477 of 2,524) and exceed cluster 5 in all three matched donors, and CHAD, CLEC3A, S100A1 and FRZB co-occur in 1,289 of 2,522 cells, higher than the remainder in all eight donors. COMP is higher than the remainder in four of four donors. Counterevidence is the near-universal fibroblast extracellular-matrix RNA and the provider reference favoring cardiac or lung fibroblast. Against cluster 2, the target leads on CHAD/CFH/ANGPTL7 versus DEFB1/C11orf96/PRG4 in all three donors. The immediate-early program is higher and the tissue-retention program lower than against cluster 2 in both donors. Within the parent, a 253-cell DPP4/ZFP36L2/PIK3R1 subset separates from a CLEC3A/COL2A1/SBSPON neighborhood in two donors; that contrast pertains only to those members. High heat-shock load is a state.

[Stage 2 · Decision Tentative Call & Escalation]
  • Tentative CL call    : effector chondrocyte (CL:0020023) | status: Cosine-specificity and detection-rate markers (2,524 cluster vs 32,438 remainder cells; 7 paired donors): CILP (COSG 0.50, 93% vs 24% cells, log2FC +4.4, 7/7 donors), CLEC3A (COSG 0.40, 31% vs 2% cells, log2FC +4.1, 6/7 donors), PPP1R3C (COSG 0.37, 45% vs 8% cells, log2FC +3.0, 5/7 donors), S100A1 (COSG 0.36, 46% vs 7% cells, log2FC +3.1, 6/7 donors), COLGALT2 (COSG 0.36, 45% vs 8% cells, log2FC +2.9, 6/7 donors), CILP2 (COSG 0.34, 63% vs 16% cells, log2FC +3.1, 6/7 donors). Versus closest neighbor cluster 2 (2,524 vs 3,234 cells; 7 paired donors): CHAD (COSG 0.66, 52% vs 8% cells, log2FC +4.1, 6/7 donors), CFH (COSG 0.60, 45% vs 9% cells, log2FC +4.3, 6/7 donors), ANGPTL7 (COSG 0.58, 40% vs 2% cells, log2FC +6.0, 7/7 donors), FRZB (COSG 0.57, 38% vs 3% cells, log2FC +4.8, 6/7 donors). 2,365/2,447 callable barcodes in the same-RNA reference competition carry the exclusive chondrocyte pattern. Within those calls, the same-barcode detection favors this pattern in 4 donors, the rival in 0, with 0 mixed or tied. Reference labels on the proposed members include fibroblast of cardiac tissue 1,045; fibroblast of lung 662. This subgroup is a transcriptomic hypothesis; the rest of the cluster is a separate decision.
  • Retained alternative : CL:0000057
  • Cited evidence basis : ['Specific markers', 'RNA-supported chondrocyte members']
  • Full Stage 2 rationale: Effector chondrocyte is favored over fibroblast by chondrocyte-only RNA in 2,477/2,524 barcodes, 2,365/2,447 callable members with 4/4 donor wins, and an effector signature led by CILP, CLEC3A, S100A1, FRZB, CHAD and ANGPTL7; the fibroblast hypothesis is not supported by the direct chondrocyte comparison.

[Stage 3 · Reviewer Closed-Loop Verdict & Member Adjudications]
  • Final cluster CL     : chondrocyte (CL:0000138) | review_status: confirmed (relabelled)
  • Cited review basis   : ['Developmental and subtype markers', 'Direct RNA identity patterns', 'RNA-supported chondrocyte members']
  • Full Stage 3 rationale: Chondrocyte identity is supported by same-barcode RNA in 2,477/2,524 cells, strong enrichment over the pericyte comparator in 3/3 donors, and a donor-replicated chondrocyte program. The effector-chondrocyte subtype is less uniform, and a small monocyte-fibroblast co-detection tail reflects unresolved ambient RNA or mixed capture rather than a competing dominant lineage.
  • Within-cluster single-cell member adjudications:
      [1] target=regulatory chondrocyte (CL:0020019) | cells=7973 | verdict=retain
          option=Pair 1
          reason=Regulatory chondrocyte markers (MT1G/MT1E/MT1X/MT1H, strongest cross-fitted panel advantage) are discordant: canonical chondrocyte genes ACAN/SOX9/COL2A1 are only 6–14% vs 18–48%, so a stress/activity signature does not establish a regulatory chondrocyte identity.
      [2] target=fibroblast (CL:0000057) | cells=202 | verdict=change
          option=Pair 10
          reason=Fibroblast markers COL1A2 87% vs 49%, COL1A1 54% vs 30%, PDPN 26% vs 15% favor the change (+25.0 pp, 8/8 donors), while fibroblast of cardiac tissue markers EBF1, CDH19, ACSM3 and SCN7A are near zero.
      [3] target=chondrocyte (CL:0000138) | cells=161 | verdict=change
          option=Pair 11
          reason=Chondrocyte markers COMP 93% vs 32%, ACAN 41% vs 10%, FNDC1 32% vs 8%, PRG4 20% favor the change (+46.2 pp, 7/7 donors), while lung fibroblast markers are essentially absent and its identity is anatomically incompatible with this tissue.
      [4] target=homeostatic chondrocyte (CL:0020020) | cells=2400 | verdict=retain
          option=Pair 2
          reason=Homeostatic chondrocyte gains only FOS (an immediate-early stress gene) with marginal panel advantage (+7.8 pp, 2/8 donors oppose); canonical chondrocyte genes COL2A1, SOX9, COMP, ACAN are retained, so chondrocyte identity and stress state are not separated.
      [5] target=hypertrophic chondrocyte (CL:0000743) | cells=469 | verdict=change
          option=Pair 5
          reason=Hypertrophic chondrocyte is supported by BHLHE41 77% vs 13%, CRISPLD1 65% vs 17%, WWP2 69% vs 18% (+68.4 pp, 7/7 donors); generic chondrocyte markers ACAN/COL2A1 are depleted, consistent with the hypertrophic differentiation program.
      [6] target=chondrocyte (CL:0000138) | cells=202 | verdict=change
          option=Pair 8
          reason=Chondrocyte markers COMP 94% vs 37%, PRELP 90% vs 40%, SOX9 29% vs 17% (+39.2 pp, 7/7 donors) favor the change with no melanocyte markers detected; melanocyte is absent from this tissue.
```

#### Focal Cluster `4` (`5,110` cells · `7` donor(s) · Stage 1 origin `{'4': 5110}`)

- **Autonomous Measured Evidence**: Top `COSG` markers = `ACTA2, TINAGL1, TAGLN, SPARCL1, C11orf96, RGS5, NR2F2, PPP1R14A`; `scManifold` top priors = `pericyte (CL:0000669: 2752 top-1); vascular associated smooth muscle cell (CL:0000359: 1758 top-1); bronchial smooth muscle cell (CL:0002598: 186 top-1)`; within-batch `3-MAD` outliers = low-RNA `1` / high-MT `422`; `DecontX` median ambient RNA = `0.00844` (P90 = `0.12649`); `scDblFinder` median doublet score = `0.0059` (auto-flagged = `0`).

```text
[Stage 1 · Analyst Cross-Donor Statistical Summary (origin=4)]
  • Primary hypothesis   : vascular smooth muscle cell
  • Competing alternative: pericyte
  • Full interpretation  : Is cluster 5 vascular smooth muscle or pericyte? Directly, smooth-muscle-only barcodes predominate (1,907 of 5,110), exceed cluster 7 in all seven donors, and the smooth muscle program (TAGLN, ACTA2) exceeds the remainder in all seven donors; pericyte-only barcodes are fewer (435). Against cluster 7, ACTA2/RGS5/TINAGL1 separate the target from DCN/LUM/MMP2 in all seven donors, and the mural program is higher than the neighbor in all seven donors. However, the pericyte pattern is higher than in cluster 7 in six donors with one tie, and the provider reference splits between pericyte and vascular associated smooth muscle. Pericyte and smooth-muscle co-detection is 1,007 of 4,504 mural cells. Within the parent, a 371-cell STEAP4/TM4SF1/THY1 subset separates from a RERGL/SORBS2/NET1 neighborhood in two of two donors; that contrast applies only to those members. Oxidative phosphorylation ranks higher than the remainder in all seven donors, an activation state.

[Stage 2 · Decision Tentative Call & Escalation]
  • Tentative CL call    : unknown (None) | status: RNA patterns: pericyte (RGS5 with CSPG4 or PDGFRB with ABCC9 or KCNJ8) vs vascular smooth muscle cell (MYH11 with TAGLN or ACTA2 or CNN1 or SMTN). Within this cluster (5,110 barcodes jointly assayed): pericyte only 435; vascular smooth muscle cell only 1,907; both 206; neither 2,562. Versus cluster 7 (graph neighbor; donor/panel matched; capture unverified; 7 matched donors), pooled counts here vs comparator and effects here minus comparator: pericyte only 428/5,084 vs 2/2,374, equal-donor +9.3 pp (of 7 donors: 6 higher, 0 lower, 1 tied); vascular smooth muscle cell only 1,904/5,084 vs 18/2,374, equal-donor +33.0 pp (of 7 donors: 7 higher, 0 lower, 0 tied); both 206/5,084 vs 0/2,374; neither 2,546/5,084 vs 2,354/2,374. Cosine-specificity and detection-rate markers (5,110 cluster vs 29,852 remainder cells; 7 paired donors): ACTA2 (COSG 0.80, 77% vs 8% cells, log2FC +6.5, 7/7 donors), TAGLN (COSG 0.76, 91% vs 17% cells, log2FC +5.2, 7/7 donors), TINAGL1 (COSG 0.72, 67% vs 4% cells, log2FC +4.6, 7/7 donors), RGS5 (COSG 0.70, 56% vs 1% cells, log2FC +6.8, 7/7 donors), PPP1R14A (COSG 0.68, 53% vs 1% cells, log2FC +5.7, 7/7 donors), MYL9 (COSG 0.65, 87% vs 29% cells, log2FC +4.7, 7/7 donors). Versus closest neighbor cluster 7 (5,110 vs 2,378 cells; 7 paired donors): TAGLN (COSG 0.85, 91% vs 44% cells, log2FC +3.5, 7/7 donors), ACTA2 (COSG 0.84, 77% vs 6% cells, log2FC +5.5, 7/7 donors), MYL9 (COSG 0.84, 87% vs 41% cells, log2FC +3.6, 7/7 donors), TPM2 (COSG 0.80, 75% vs 25% cells, log2FC +3.7, 7/7 donors).
  • Retained alternative : CL:0000669
  • Cited evidence basis : ['Direct RNA identity patterns', 'Specific markers']
  • Full Stage 2 rationale: The cluster is dominated by contractile vascular smooth muscle RNA (ACTA2/TAGLN/MYL9, with 3,460 VSMC-or-mural-only cells versus only 435 pericyte-only cells), which separates it from the pericyte rival.

[Stage 3 · Reviewer Closed-Loop Verdict & Member Adjudications]
  • Final cluster CL     : vascular associated smooth muscle cell (CL:0000359) | review_status: confirmed (relabelled)
  • Cited review basis   : ['Specific markers', 'Direct RNA identity patterns', 'Reviewer measurement: Core versus remainder RNA (cluster 5 proposed subset versus cluster 5 remainder)']
  • Full Stage 3 rationale: Contractile vascular smooth muscle RNA predominates: vascular smooth muscle cell-only pattern 1,907 versus pericyte-only 435, with ACTA2/TAGLN/MYL9 strongly enriched and PLN higher in the proposed core versus RGS5 in the remainder. A pericyte mural component, a 424/5,110 dual-program tail and 3,235 non-contractile cells remain; high mitochondrial fraction and possible mixed capture/ambient RNA warrant caution about the pericyte minority, not the broad vascular smooth-muscle identity.
  • Within-cluster single-cell member adjudications:
      [1] target=fibroblast (CL:0000057) | cells=202 | verdict=change
          option=Pair 10
          reason=Fibroblast markers COL1A2 87% vs 49%, COL1A1 54% vs 30%, PDPN 26% vs 15% favor the change (+25.0 pp, 8/8 donors), while fibroblast of cardiac tissue markers EBF1, CDH19, ACSM3 and SCN7A are near zero.
      [2] target=chondrocyte (CL:0000138) | cells=161 | verdict=change
          option=Pair 11
          reason=Chondrocyte markers COMP 93% vs 32%, ACAN 41% vs 10%, FNDC1 32% vs 8%, PRG4 20% favor the change (+46.2 pp, 7/7 donors), while lung fibroblast markers are essentially absent and its identity is anatomically incompatible with this tissue.
      [3] target=vascular associated smooth muscle cell (CL:0000359) | cells=202 | verdict=change
          option=Pair 9
          reason=Vascular associated smooth muscle cell markers MYH11 100% vs 21%, PLN 73% vs 26%, ACTG2 45% vs 7% (+84.4 pp, 6/6 donors) favor the change; pericyte markers ABCC9 and KCNJ8 are absent, but the contractile smooth-muscle program dominates.
      [4] target=fibroblast (CL:0000057) | cells=136 | verdict=unresolved
          option=Pair 13
          reason=Fibroblast and kidney interstitial fibroblast both match the chondrocyte-free ECM RNA pattern; the fibroblast panel has a modest +7.0 pp advantage with 5/8 donors but the kidney interstitial fibroblast markers are detectable at low rates, so the alternatives are not clearly separated.
      [5] target=chondrocyte (CL:0000138) | cells=135 | verdict=change
          option=Pair 14
          reason=Chondrocyte markers COMP 87% vs 28%, ACAN 44% vs 9%, and PRELP 65% vs 31% strongly favor chondrocyte over the anatomically incompatible cardiac fibroblast, although 8 cells still carry prior markers.
      [6] target=chondrocyte (CL:0000138) | cells=103 | verdict=change
          option=Pair 17
          reason=Chondrocyte markers COMP 82% vs 28%, ACAN 25% vs 8%, and PRG4 34% vs 14% with +42.1 pp across 7/7 donors favor chondrocyte over the anatomically incompatible kidney interstitial fibroblast.
```

#### Focal Cluster `7 split 1` (`124` cells · `5` donor(s) · Stage 1 origin `{'7': 124}`)

- **Autonomous Measured Evidence**: Top `COSG` markers = `FCER1A, CD1C, IL1R2, CD1E, CLEC10A, JAML, GPAT3, CFP`; `scManifold` top priors = `CD1c-positive myeloid dendritic cell (CL:0002399: 88 top-1); myeloid dendritic cell, human (CL:0001057: 21 top-1); alveolar macrophage (CL:0000583: 10 top-1)`; within-batch `3-MAD` outliers = low-RNA `0` / high-MT `8`; `DecontX` median ambient RNA = `0.00128` (P90 = `0.03183`); `scDblFinder` median doublet score = `0.00272` (auto-flagged = `0`).

```text
[Stage 1 · Analyst Cross-Donor Statistical Summary (origin=7)]
  • Primary hypothesis   : macrophage
  • Competing alternative: monocyte
  • Full interpretation  : Is the macrophage program dominant, or a monocyte state? The strongest direct evidence is the macrophage-only RNA pattern (C1QA or C1QC with MRC1 or APOE) present in 1,038 of 2,225 LST1/TYROBP-positive barcodes, monocyte-only RNA in 22, and the local majority program of C1QA, AIF1 and HLA-DRA beating an adjacent cluster-9 neighborhood in all five donors. Against that, a large monocyte-pattern-free fraction (neither in 1,163 cells) and 372 graph-neighbor lymphoid cells show that not all of cluster 8 is macrophage by RNA alone; the single-donor comparison constrains cluster 9 only. The 1,797-cell local population is massively separated from cluster 9 (AUC 0.98), so the 481-cell CXCL3/IL1B/CXCL1-high subpopulation is an activation state rather than an identity change. The same-prior comparison against displaced alveolar-macrophage neighbors was partial and available for only one to two donors for the revisable myeloid subtypes, so dendritic identity is not strongly supported. TNF–NF-κB rank and immediate-early RNA are activation, not lineage.

[Stage 2 · Decision Tentative Call & Escalation]
  • Tentative CL call    : macrophage (CL:0000235) | status: Within the 2,152 jointly assayed cells with Myeloid phagocyte RNA, Infiltrating monocyte RNA (CD14) alone in 57, Macrophage-associated RNA (MRC1) alone in 1,516, both in 229. Same-RNA hypotheses selected against the remainder. Consider “macrophage” (2 indexed papers, markers recur across papers). At least two of C1QC, C1QA, C1QB on the same cell in 2,002/2,275 vs 3/27,644 depth-matched cells from the remainder. Higher in 7/7 donors (mean +81.2 pp). Consider “non-classical monocyte” (curated profile, no site match or corroborating panel). At least two of TYROBP, CTSS, FCER1G, AIF1 on the same cell in 2,226/2,275 vs 29/27,644 depth-matched cells from the remainder. Higher in 6/7 donors (mean +84.0 pp). 281/2,226 positives detect ≥2 lineage markers from CD14, FCN1, S100A9, VCAN. Consider “dendritic cell, human” (curated profile, no site match or corroborating panel). At least two of TYROBP, FCER1G, HLA-DPB1, HLA-DPA1 on the same cell in 2,244/2,275 vs 606/27,644 depth-matched cells from the remainder. Higher in 7/7 donors (mean +91.0 pp). 76/2,244 positives detect ≥2 lineage markers from CD1C, CD1E, CLEC9A, FCER1A.
  • Retained alternative : CL:0000576
  • Cited evidence basis : ['Identity', 'KG candidates']
  • Full Stage 2 rationale: Macrophage-associated MRC1 RNA dominates (1,516 macrophage-only and 229 both versus 57 monocyte-only), and C1QC/C1QA/C1QB co-detection exceeds the remainder in all seven donors, separating macrophage from monocyte.

[Stage 3 · Reviewer Closed-Loop Verdict & Member Adjudications]
  • Final cluster CL     : CD1c-positive myeloid dendritic cell (CL:0002399) | review_status: confirmed (retained)
  • Cited review basis   : ['Specific markers', 'KG candidates', 'Neighbor']
  • Full Stage 3 rationale: Direct same-cell FCER1A/CD1C and CD1E/CLEC10A programs strongly favor CD1c-positive conventional dendritic cells over macrophages, including against closest neighbor cluster 8; a coherent minority CD1C/FCER1A tail and the 29/124 co-detections with macrophage RNA remain mixed-capture versus ambient possibilities.
  • Within-cluster single-cell member adjudications:
      [1] target=macrophage (CL:0000235) | cells=1623 | verdict=change
          option=Pair 3
          reason=Macrophage is supported by C1QC 78% vs 0%, C1QA 98% vs 1%, C1QB 68% vs 0%, CD163 49% vs 0%, CSF1R 40% vs 0% with +80.4 pp across 7/7 donors; alveolar macrophage markers are absent and its identity is anatomically incompatible with this tissue.
      [2] target=macrophage (CL:0000235) | cells=245 | verdict=change
          option=Pair 7
          reason=Macrophage markers SELENOP 80% vs 30%, C1QA 97% vs 39%, C1QB 67% vs 21%, CD163 52% vs 17% with +74.4 pp across 5/5 donors and loss of CD1C/CD1C-type2 dendritic RNA favor macrophage over CD1c-positive myeloid dendritic cell.
      [3] target=CD1c-positive myeloid dendritic cell (CL:0002399) | cells=12 | verdict=change
          option=Pair 58
          reason=CD1c-positive myeloid dendritic cell markers HLA-DQB1 100% vs 8%, FCER1G 75% vs 6%, and IER3 66% vs 30% favor the proposed dendritic identity, while alveolar macrophage markers MARCO and MSR1 are not higher in selected cells.
      [4] target=intermediate monocyte (CL:0002393) | cells=11 | verdict=change
          option=Pair 65
          reason=Intermediate monocyte markers CD14/LST1/FCGR3A/VCAN are enriched and the CD1c-positive dendritic marker CD1C is 0% versus 27%, with an unused-gene panel favoring intermediate monocyte; the prior CD1c dendritic call is the weaker rival.
```

#### Focal Cluster `7 split 2` (`2,154` cells · `8` donor(s) · Stage 1 origin `{'7': 2154}`)

- **Autonomous Measured Evidence**: Top `COSG` markers = `C1QA, NPC2, RNASE1, C1QC, CTSB, PSAP, CTSZ, C1QB`; `scManifold` top priors = `alveolar macrophage (CL:0000583: 1958 top-1); CD1c-positive myeloid dendritic cell (CL:0002399: 95 top-1); microglial cell (CL:0000129: 54 top-1)`; within-batch `3-MAD` outliers = low-RNA `11` / high-MT `284`; `DecontX` median ambient RNA = `0.00171` (P90 = `0.0343`); `scDblFinder` median doublet score = `0.00188` (auto-flagged = `0`).

```text
[Stage 1 · Analyst Cross-Donor Statistical Summary (origin=7)]
  • Primary hypothesis   : macrophage
  • Competing alternative: monocyte
  • Full interpretation  : Is the macrophage program dominant, or a monocyte state? The strongest direct evidence is the macrophage-only RNA pattern (C1QA or C1QC with MRC1 or APOE) present in 1,038 of 2,225 LST1/TYROBP-positive barcodes, monocyte-only RNA in 22, and the local majority program of C1QA, AIF1 and HLA-DRA beating an adjacent cluster-9 neighborhood in all five donors. Against that, a large monocyte-pattern-free fraction (neither in 1,163 cells) and 372 graph-neighbor lymphoid cells show that not all of cluster 8 is macrophage by RNA alone; the single-donor comparison constrains cluster 9 only. The 1,797-cell local population is massively separated from cluster 9 (AUC 0.98), so the 481-cell CXCL3/IL1B/CXCL1-high subpopulation is an activation state rather than an identity change. The same-prior comparison against displaced alveolar-macrophage neighbors was partial and available for only one to two donors for the revisable myeloid subtypes, so dendritic identity is not strongly supported. TNF–NF-κB rank and immediate-early RNA are activation, not lineage.

[Stage 2 · Decision Tentative Call & Escalation]
  • Tentative CL call    : macrophage (CL:0000235) | status: Within the 2,152 jointly assayed cells with Myeloid phagocyte RNA, Infiltrating monocyte RNA (CD14) alone in 57, Macrophage-associated RNA (MRC1) alone in 1,516, both in 229. Same-RNA hypotheses selected against the remainder. Consider “macrophage” (2 indexed papers, markers recur across papers). At least two of C1QC, C1QA, C1QB on the same cell in 2,002/2,275 vs 3/27,644 depth-matched cells from the remainder. Higher in 7/7 donors (mean +81.2 pp). Consider “non-classical monocyte” (curated profile, no site match or corroborating panel). At least two of TYROBP, CTSS, FCER1G, AIF1 on the same cell in 2,226/2,275 vs 29/27,644 depth-matched cells from the remainder. Higher in 6/7 donors (mean +84.0 pp). 281/2,226 positives detect ≥2 lineage markers from CD14, FCN1, S100A9, VCAN. Consider “dendritic cell, human” (curated profile, no site match or corroborating panel). At least two of TYROBP, FCER1G, HLA-DPB1, HLA-DPA1 on the same cell in 2,244/2,275 vs 606/27,644 depth-matched cells from the remainder. Higher in 7/7 donors (mean +91.0 pp). 76/2,244 positives detect ≥2 lineage markers from CD1C, CD1E, CLEC9A, FCER1A.
  • Retained alternative : CL:0000576
  • Cited evidence basis : ['Identity', 'KG candidates']
  • Full Stage 2 rationale: Macrophage-associated MRC1 RNA dominates (1,516 macrophage-only and 229 both versus 57 monocyte-only), and C1QC/C1QA/C1QB co-detection exceeds the remainder in all seven donors, separating macrophage from monocyte.

[Stage 3 · Reviewer Closed-Loop Verdict & Member Adjudications]
  • Final cluster CL     : macrophage (CL:0000235) | review_status: confirmed (retained)
  • Cited review basis   : ['KG candidates', 'Developmental and subtype markers', 'Neighbor']
  • Full Stage 3 rationale: The C1QA/C1QB/C1QC complement program and C1QA/RNASE1/C1QC enrichment strongly support macrophages over dendritic cells, while the minority CD1C/FCER1A calls and 51 dual positives remain compatible with ambient RNA or mixed capture rather than a separate lineage.
  • Within-cluster single-cell member adjudications:
      [1] target=macrophage (CL:0000235) | cells=1623 | verdict=change
          option=Pair 3
          reason=Macrophage is supported by C1QC 78% vs 0%, C1QA 98% vs 1%, C1QB 68% vs 0%, CD163 49% vs 0%, CSF1R 40% vs 0% with +80.4 pp across 7/7 donors; alveolar macrophage markers are absent and its identity is anatomically incompatible with this tissue.
      [2] target=macrophage (CL:0000235) | cells=245 | verdict=change
          option=Pair 7
          reason=Macrophage markers SELENOP 80% vs 30%, C1QA 97% vs 39%, C1QB 67% vs 21%, CD163 52% vs 17% with +74.4 pp across 5/5 donors and loss of CD1C/CD1C-type2 dendritic RNA favor macrophage over CD1c-positive myeloid dendritic cell.
      [3] target=chondrocyte (CL:0000138) | cells=202 | verdict=change
          option=Pair 8
          reason=Chondrocyte markers COMP 94% vs 37%, PRELP 90% vs 40%, SOX9 29% vs 17% (+39.2 pp, 7/7 donors) favor the change with no melanocyte markers detected; melanocyte is absent from this tissue.
      [4] target=osteoclast (CL:0000092) | cells=54 | verdict=change
          option=Pair 27
          reason=Osteoclast markers ACP5, CTSK, SPP1 and TCIRG1 are strongly replicated while alveolar macrophage MARCO is absent and the prior is tissue-incompatible, favoring osteoclast.
      [5] target=fibroblast (CL:0000057) | cells=54 | verdict=change
          option=Pair 28
          reason=Broad fibroblast markers PDPN and COL1A1 are elevated across donors whereas the lung-fibroblast markers are absent or lower, so fibroblast is favored.
      [6] target=intermediate monocyte (CL:0002393) | cells=43 | verdict=change
          option=Pair 32
          reason=Monocyte markers MS4A7, AIF1, HLA-DRA and CD14 are strongly replicated while the alveolar-macrophage panel is absent and the prior is tissue-incompatible, favoring intermediate monocyte.
```

### A.3 Chronological Invocation Trajectory (`trajectory.json`) & Closed-Loop Trials

`runs/meniscus/trajectory.json` (`scverity tui trajectory --output runs/meniscus`) records the exact sequence of Stage 0 intake, `scManifold` inference, Stage 1–3 Python/R bioinformatic tools, closed-loop `Split/Merge` trials, and every `HTTP 200` LLM request and token ledger entry:

```text
Schema: SCVERITY_INVOCATION_TRAJECTORY_V1 | Total chronological steps: 88
LLM HTTP 200 requests: 38/38 (Stage 1=2, Stage 2=15, Stage 3=21) | Prompt tokens=279,131, Completion tokens=20,344, Total=299,475
Closed-loop structural trials: Split=1 (accepted=1), Merge=0 (accepted=0), Rollbacks=0
--------------------------------------------------------------------------------------------------------
  #001 [Stage 0  ] Intake Agent                 | Standardized 34962 cells × None features (counts=X, tissue=cartilage tissue, fibrocartilage, synovial membrane, platform=unspecified single-cell RNA-seq, agent_mode=applied).
  #002 [Stage 0  ] Admission Guard              | Projected working count matrix with author_labels_read=False and query-source-excluded Cell Ontology marker bank.
  #003 [Provider ] scManifold Provider V3       | Computed scverity-scmanifold-provider-v3 (epoch7-full39) posterior across 34962 cells × 203 canonical Cell Ontology classes.
  #004 [Stage 1  ] Bioinformatics Engine        | Fitted nuclear-library SCTransform v2 (2000 HVGs, integration=auto), selected stable Leiden partition with 10 initial clusters (resolution=0.06).
  #005 [Stage 1  ] Bioinformatics Engine        | Computed within-stratum 3-MAD QC, COSG specific markers, donor-paired edgeR-QLF/fgsea (estimable in 0/10 clusters), and UCell dissociation stress profiles.
  #006 [Stage 1  ] Analyst LLM                  | Synthesized biological evidence summary for scope=None (HTTP 200). [in=20,446, out=2,389 tok]
  #007 [Stage 1  ] Analyst LLM                  | Synthesized biological evidence summary for scope=None (HTTP 200). [in=11,597, out=1,506 tok]
  #008 [Stage 2  ] Decision LLM                 | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200). [in=13,791, out=800 tok]
  #009 [Stage 2  ] Decision LLM                 | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200). [in=1,100, out=165 tok]
  #010 [Stage 2  ] Decision LLM                 | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200). [in=1,208, out=152 tok]
  ... (12 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #023 [Stage 2  ] Decision Engine              | Published Stage 2 tentative cluster & barcode table (member decisions: {'provider_retained': 13668, 'identity_pattern_change': 19104, 'replicated_rna_identity_change': 2190}).
  #024 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-sensitivity
  #025 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc
  #026 [Stage 3  ] Stage 3 Bioinformatics Engin | event=decontx
  #027 [Stage 3  ] Stage 3 Bioinformatics Engin | event=scDblFinder
  #028 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-projection
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #030 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-contrasts
  ... (2 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #033 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['4']
  #034 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['6']
  #035 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['7']
  #036 [Stage 3  ] Stage 3 Bioinformatics Engin | event=exploratory-boundaries
  #037 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure-discovery
  #038 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['3', '0']
  #039 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['2', '0']
  #040 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['6', '0']
  #041 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['0', '1']
  #042 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['1', '3']
  ... (5 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #048 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['0']
  #049 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['3']
  #050 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['7']
  #051 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['6']
  #052 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['4']
  #053 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['5']
  #054 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['1']
  #055 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['9']
  #056 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['2']
  #057 [Stage 3  ] Stage 3 Bioinformatics Engin | event=member-contrasts
  ... (7 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #065 [Stage 3  ] Stage 3 Bioinformatics Engin | event=lineage-refinement
  #066 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #068 [Stage 3  ] Stage 3 Bioinformatics Engin | event=Split
  #069 [Stage 3  ] Stage 3 Bioinformatics Engin | event=recheck
  #070 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-projection
  #071 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-boundary
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #073 [Stage 3  ] Stage 3 Bioinformatics Engin | event=reuse QC
  #074 [Stage 3  ] Stage 3 Bioinformatics Engin | event=dependent reannotation, scope=['8']
  #075 [Stage 3  ] Stage 3 Bioinformatics Engin | event=local update
  #076 [Stage 3  ] Stage 3 Bioinformatics Engin | event=Split
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #078 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-contrasts
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #080 [Stage 3  ] Stage 3 Bioinformatics Engin | event=exploratory-boundaries
  #081 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure-discovery
  #082 [Stage 3  ] Reviewer LLM                 | event=names, scope=['7 split 2', 'Cluster 9', '7 split 1'], HTTP 200 [in=15,528, out=386 tok]
  #083 [Stage 3  ] Stage 3 Bioinformatics Engin | event=member-contrasts
  #084 [Stage 3  ] Stage 3 Bioinformatics Engin | event=member-contrasts
  #085 [Stage 3  ] Reviewer LLM                 | event=members, scope=['7 split 2'], HTTP 200 [in=2,983, out=363 tok]
  #086 [Stage 3  ] Stage 3 Bioinformatics Engin | event=organ-compatibility-reconciliation
  #087 [Stage 3  ] Stage 3 Bioinformatics Engin | event=unresolved-phenotypes
  #088 [Stage 3  ] Hypothesis Distiller         | Emitted 16 falsifiable unresolved hypotheses covering 12472 cells ({'transitional_continuum': 7, 'proliferation_state_masked': 1, 'member_identity_dispute': 8}).
```

### A.4 Final Cluster Table & Falsifiable Unresolved/Transitional Hypotheses

Final **`11`-cluster summary** at Stage 3 freeze (`scverity tui clusters --output runs/meniscus`):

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

For cells occupying genuine biological continua, mitotic proliferation-masked states, or unresolved statistical ties at current sequencing depth, Stage 3 writes **`16` falsifiable hypotheses covering `12,472` cells** into `runs/meniscus/analysis/review/unresolved-hypotheses.json` for expert review in `scVerity TUI`:

```text
Schema: SCVERITY_UNRESOLVED_HYPOTHESES_V1 | Total falsifiable hypotheses: 16 | Unresolved cells covered: 12,472

* None [transitional_continuum] clusters=4,6 | cells=1,882
  Biological question: Transitional continuum between pericyte and vascular associated smooth muscle cell within mural cell?
  Measured evidence  : 1882 clean singlets co-express multi-gene pericyte (CL:0000669) and vascular associated smooth muscle cell (CL:0000359) programs at balanced activity within single-cell UMI budget (shared parent mural cell, CL:0008034).
    - : pericyte (CL:0000669) [commit_pole_a] supporting_markers=[RGS5, NOTCH3, KCNJ8, ABCC9, HIGD1B, NDUFA4L2]
    - : vascular associated smooth muscle cell (CL:0000359) [commit_pole_b] supporting_markers=[MYH11, CNN1, PLN, ACTG2, LMOD1, RERGL]
    - : mural cell (CL:0008034) [shared_parent_continuum] supporting_markers=[RGS5, NOTCH3, KCNJ8, ABCC9, MYH11, CNN1]

* None [transitional_continuum] clusters=7 split 1,7 split 2 | cells=832
  Biological question: Transitional continuum between monocyte and macrophage within mononuclear phagocyte?
  Measured evidence  : 832 clean singlets co-express multi-gene monocyte (CL:0000576) and macrophage (CL:0000235) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
    - : monocyte (CL:0000576) [commit_pole_a] supporting_markers=[CD14, FCN1, S100A8, S100A9, S100A12, VCAN]
    - : macrophage (CL:0000235) [commit_pole_b] supporting_markers=[C1QA, C1QB, C1QC, MRC1, CD163, FOLR2]
    - : mononuclear phagocyte (CL:0000113) [shared_parent_continuum] supporting_markers=[CD14, FCN1, S100A8, S100A9, C1QA, C1QB]

* None [transitional_continuum] clusters=7 split 1,7 split 2 | cells=18
  Biological question: Transitional continuum between macrophage and conventional dendritic cell within mononuclear phagocyte?
  Measured evidence  : 18 clean singlets co-express multi-gene macrophage (CL:0000235) and conventional dendritic cell (CL:0000990) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
    - : macrophage (CL:0000235) [commit_pole_a] supporting_markers=[C1QA, C1QB, C1QC, MRC1, CD163, FOLR2]
    - : conventional dendritic cell (CL:0000990) [commit_pole_b] supporting_markers=[CD1C, FCER1A, CLEC10A, CD1E, PKIB]
    - : mononuclear phagocyte (CL:0000113) [shared_parent_continuum] supporting_markers=[C1QA, C1QB, C1QC, MRC1, CD1C, FCER1A]

* None [transitional_continuum] clusters=5 | cells=62
  Biological question: Transitional continuum between endothelial cell of artery and capillary endothelial cell within blood vessel endothelial cell?
  Measured evidence  : 62 clean singlets co-express multi-gene endothelial cell of artery (CL:1000413) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
    - : endothelial cell of artery (CL:1000413) [commit_pole_a] supporting_markers=[GJA5, SEMA3G, BMX, DKK2, HEY1, FBLN5]
    - : capillary endothelial cell (CL:0002144) [commit_pole_b] supporting_markers=[CA4, RGCC, FCN3, BTNL9, CD36, GPIHBP1]
    - : blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] supporting_markers=[GJA5, SEMA3G, BMX, DKK2, CA4, RGCC]

* None [transitional_continuum] clusters=5 | cells=25
  Biological question: Transitional continuum between vein endothelial cell and capillary endothelial cell within blood vessel endothelial cell?
  Measured evidence  : 25 clean singlets co-express multi-gene vein endothelial cell (CL:0002543) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
    - : vein endothelial cell (CL:0002543) [commit_pole_a] supporting_markers=[ACKR1, SELE, VCAM1, NR2F2, CPE, SELP]
    - : capillary endothelial cell (CL:0002144) [commit_pole_b] supporting_markers=[CA4, RGCC, FCN3, BTNL9, CD36, GPIHBP1]
    - : blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] supporting_markers=[ACKR1, SELE, VCAM1, NR2F2, CA4, RGCC]

* None [transitional_continuum] clusters=0,1,2,3,4,6,9 | cells=6,194
  Biological question: Transitional continuum between fibroblast and chondrocyte within connective tissue cell?
  Measured evidence  : 6194 clean singlets co-express multi-gene fibroblast (CL:0000057) and chondrocyte (CL:0000138) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).
    - : fibroblast (CL:0000057) [commit_pole_a] supporting_markers=[COL1A1, COL3A1, DCN, LUM, PI16, CD34]
    - : chondrocyte (CL:0000138) [commit_pole_b] supporting_markers=[ACAN, COL2A1, CHAD, MATN3, CNMD, CILP]
    - : connective tissue cell (CL:0002320) [shared_parent_continuum] supporting_markers=[COL1A1, COL3A1, DCN, LUM, ACAN, COL2A1]

* None [transitional_continuum] clusters=0,1,2,3,4,6,9 | cells=3,137
  Biological question: Transitional continuum between fibroblast and myofibroblast cell within connective tissue cell?
  Measured evidence  : 3137 clean singlets co-express multi-gene fibroblast (CL:0000057) and myofibroblast cell (CL:0000186) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).
    - : fibroblast (CL:0000057) [commit_pole_a] supporting_markers=[DCN, LUM, PDGFRA, FBLN1, CFD, GSN]
    - : myofibroblast cell (CL:0000186) [commit_pole_b] supporting_markers=[ACTA2, TAGLN, POSTN, CTHRC1, COL11A1, FAP]
    - : connective tissue cell (CL:0002320) [shared_parent_continuum] supporting_markers=[DCN, LUM, PDGFRA, FBLN1, ACTA2, TAGLN]
```

### A.5 Files Autonomously Produced by `scVerity`

Without any custom scripts, `runs/meniscus/` contains:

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
scverity check --analysis runs/meniscus/analysis \
  --ledger runs/meniscus/config/budget/budget.json \
  --output runs/meniscus/check
```

Verified dual-path audit (**`34,962`** working cells, **`34,962`** retained, **`0`** deleted, **`0`** discrepancies across all 6 independent checks):

```json
{
  "status": "verified",
  "total_discrepancies": 0,
  "checks": [
    {
      "name": "input_axis_cells",
      "path_a": 34962,
      "path_b": 34962,
      "discrepancy": 0
    },
    {
      "name": "working_axis_cells",
      "path_a": 34962,
      "path_b": 34962,
      "discrepancy": 0
    },
    {
      "name": "retained_and_deleted_cells",
      "path_a": [
        34962,
        0
      ],
      "path_b": [
        34962,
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
scverity score --analysis runs/meniscus/analysis \
  --reference .scverity-runtime/data/cohorts/meniscus/reference.tsv \
  --output runs/meniscus/evaluation/scores.json
```

```{figure} ../_static/figures/case2_meniscus_overview.png
:name: fig-en-case2-overview
:width: 100%
:align: center

Case 2 (human articular meniscus, 34,962 working cells / 27,953 single-lineage evaluable cells) post-freeze verification summary: (left) Stage 3 final reviewed UMAP; (center) `UCell` dissociation stress scores and endogenous lineage retention; (right) `Cell Ontology` `is_a` progression (`ACC 12.45% → 81.98% → 86.71%`, `Macro-F1 61.41% → 73.28% → 74.36%`).
```

Stage-by-stage and per-class `Cell Ontology` `is_a` evaluation breakdown (`runs/meniscus/evaluation/scores.json`):

```text
Stage-by-stage Cell Ontology is_a directional progression (post-freeze offline evaluation):
  scManifold Prior  : ACC =  12.45% | Macro-F1 =  61.41% | EXACT=240, REFINEMENT=3,239, OVER_GENERAL=0, WRONG=24,474
  Stage 2 Tentative : ACC =  81.98% | Macro-F1 =  73.28% | EXACT=19,325, REFINEMENT=3,591, OVER_GENERAL=0, WRONG=5,037
  Stage 3 Final     : ACC =  86.71% | Macro-F1 =  74.36% | EXACT=19,993, REFINEMENT=4,245, OVER_GENERAL=45, WRONG=3,670

Per-class F1 progression across appearing ground-truth classes:
  Truth CL    Canonical Name                       Support  Prior F1  Stage2 F1  Stage3 F1     TP / FP / FN
  ---------------------------------------------------------------------------------------------------------
  CL:0000138  chondrocyte                           23,790      0.0%      89.9%      93.1%     20705/0/3085
  CL:0000071  blood vessel endothelial cell          2,851     99.2%      99.2%      99.4%        2818/0/33
  CL:0002144  capillary endothelial cell               776     39.7%      37.3%      46.3%       242/27/534
  CL:0000084  T cell                                   339     98.8%      98.8%      98.8%          331/0/8
  CL:0000451  dendritic cell                           122     91.1%      95.7%      92.0%         104/0/18
  CL:0000775  neutrophil                                29      0.0%       0.0%       0.0%           0/1/29
  CL:0000097  mast cell                                 23    100.0%     100.0%     100.0%           23/0/0
  CL:0002138  endothelial cell of lymphatic vessel      23     62.5%      65.2%      65.2%           15/8/8
```

> **Note on the `27,953`-cell evaluable truth denominator**: All `34,962` working cells are retained and annotated by `scVerity`; the `7,009` cells carrying composite or cycle-only author labels (`PCL.1/2`, `Mac.Mo`, `Cycling`) have no unique single-lineage `CL` leaf truth and are surfaced as transitional/proliferation hypotheses in Section A.4 rather than forced into arbitrary truth denominators.

---

## Part C: Boundary With User Downstream Analysis

`scVerity`'s autonomous scope ends once `annotated.h5ad` and the audit/hypothesis JSON reports are written. Tasks such as filtering cells by custom `DecontX` cutoffs, plotting publication figures in `Scanpy`/`Seurat`, or running case-control donor pseudobulk differential expression (`edgeR` / `DESeq2`) are **user-driven downstream analyses**, demonstrated separately in **[Part IV: Downstream Scanpy Filtering & Pseudobulk Aggregation](../tutorials/06_custom_h5ad_and_scanpy.ipynb)**.
