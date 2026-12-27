# 案例三：成人心脏（40%–75% 生理高线粒体核归一化、三次闭环拆簇与跨平台腔室解析）

心脏、肾小管、肝实质等高氧化磷酸化代谢器官普遍面临**生理性高线粒体 RNA 占比（40%–75%）**与**高丰度实质汤液背景渗漏**的共性问题。本案例以人类心脏跨平台盲态队列（Tabula Sapiens Heart，`25,832` 个细胞 × `60,606` 个 Ensembl 基因特征，横跨 `10x 3' v3` 与 `Smart-seq2` 双测序平台）为例，完整展示系统在**零心脏特判规则**下如何通过核转录组（`non-MT`）文库归一化、核复杂度匹配高线粒体保护、守恒腔室主控转录因子（`IRX4`/`HEY2`）与结构肌球蛋白协同判据，以及 Stage 3 的**三次闭环局部拆簇（`Cluster 5 → 周细胞 + 血管平滑肌`、`Cluster 10 → CD8+ 细胞毒 T + NK 细胞`、`Cluster 11 → 心脏成纤维亚群`，`16 → 19` 簇）**，实现三阶段 ACC 与 Macro-F1 双指标单调递增（Macro-F1 达 **`70.10%`**）。

```{admonition} 阅读说明：严格区分「系统自主运行」「事后独立检验」与「用户下游分析」
:class: important

为避免将后处理评估代码与注释系统本体混淆，本章严格按实际科研边界分为三节：
- **第一部分（系统自主运行过程）**：**仅输入一条 `scverity annotate`（或 `scverity tui`）命令**，系统在严格盲态（零参考真值输入、零人工干预）下内部自动完成的 Stage 0 $\to$ Stage 1 $\to$ Stage 2 $\to$ Stage 3 全过程及完整 AI 摘要/判词演进；
- **第二部分（事后独立检验与真值评估）**：系统冻结发布后，使用独立审计工具 `scverity check` 与外部真值表 `scverity score` 开展的事后核验（分析自有未知数据时无需 `--reference` 真值表）；
- **第三部分（下游生信分析边界）**：说明哪些分析不属于 `scVerity` 内置步骤，而是用户在拿到 `annotated.h5ad` 后在 `Scanpy` / R 中开展的下游研究。
```

---

## 第一部分：系统自主运行过程（单条命令盲态闭环执行）

在完成环境部署后，对盲态计数矩阵运行一条命令（分析自有数据时无需加 `--reference`；加 `-i` 或改用 `scverity tui` 可在分屏对话框中实时观察以下每一步）：

```bash
scverity annotate .scverity-runtime/data/cohorts/heart/input.h5ad \
  --cluster-workers 16 \
  --output runs/heart
```

全流程墙钟耗时 **`2088.1 s`（`34.80 min`）**，下面按真实执行顺序展示系统内部每一步是如何由定量生信测量与 AI 摘要闭环走通的。

### 1.1 Stage 0：`Intake Agent` 盲态 `.h5ad` 解析与标准化 `study.json`

系统在不读取任何作者细胞类型标签（`author_labels_read = False`）的前提下，扫描计数矩阵非负整数层、基因标识符（自动完成 Ensembl $\to$ HGNC 映射）、实质细胞多基因共表达锚点以及 `.obs` 列嵌套层级，`Intake Agent` 给出的原始推断依据如下：

```text
[Stage 0 · Intake Agent Reasoning (DeepSeek-V4.1-Flash, 3.511s)]
  • 组织器官推断依据 (organ_reason)   : Parenchymal co-expression anchors show 34.1% of cells co-expressing >=3 canonical cardiomyocyte genes (TNNT2, MYH7, MYBPC3, NPPA, NPPB, RYR2), and top expressed genes include cardiac/vascular markers VWF, ACTC1, MYL7, MYL6, TPM1, CAV1; a sm
  • 测序平台推断依据 (platform_reason): obs 'panel' has 2 complete levels explicitly naming chemistries: "10x 3' v3" and "Smart-seq2"; barcodes are anonymized 32-hex IDs with no single-chemistry grammar, so the cohort is a cross-platform integration (10x_3v3 + smart_seq2) -> mult
  • 实验设计列推断 (columns_reason)   : obs 'donor' has 6 levels (D01-D06) representing biological subjects -> donor. 'panel' has 2 levels, 0 missing cells, and explicitly encodes assay chemistry (10x 3' v3 vs Smart-seq2) -> panel. 'author_batch' is a 2-level technical processing
```

自动落盘的标准 `runs/heart/intake/study.json`：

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

### 1.2 Stage 1 $\to$ Stage 2 $\to$ Stage 3：AI 生物学摘要与判词如何一步步走通（完整不截断实录）

在 Stage 1 中，系统基于**核转录组（`non-MT`）总 UMI** 拟合 `SCTransform v2`（`2,000` 个批次一致高变基因中 `MT-*` 数量实测为 **`0`**），自动执行批次整合过校正守卫评估（`batch_variable="donor"` $\to$ `decision="retained_baseline_overcorrection_guard"`, `baseline_local_tv=0.6403`），选定初始 **`16` 个 Leiden 聚类簇**，并在原始整数计数上完成 `COSG` 特异标志物与跨供者配对 `edgeR-QLF` / `fgsea` 差异统计。

随后，**同一聚类簇（及局部拆分子簇）依次流经 `Analyst`（Stage 1 统计摘要）、`Decision`（Stage 2 暂定本体判定与疑问移交）与 `Reviewer`（Stage 3 质控核查、分合簇回环试改与单细胞成员裁决）**。以下为本案例代表性焦点簇的**完整不截断三阶段推理链原文**（直接提取自 `runs/heart/inspection.json`）：

#### 焦点簇 `2`（`7,929` 个细胞 · 覆盖 `6` 名供者 · 初始来源簇 `{'2': 7929}`）

- **系统实测定量指标**：Top `COSG` 特异标志物 = `MYL6, MYL4, MIF, TNNI1, DYNLL1, COX6A1, BEX3, MDK`；`scManifold` Top 先验分布 = `central memory CD4-positive, alpha-beta T cell (CL:0000904: 2845 top-1); class switched memory B cell (CL:0000972: 446 top-1); T follicular helper cell (CL:0002038: 193 top-1)`；批次内 `3-MAD` 离群 = 低 RNA `4` / 高线粒体 `381`；`DecontX` 环境 RNA 中位数 = `None`（P90 = `None`）；`scDblFinder` 双细胞中位分值 = `0.01195`（自动标记 = `0`）。

```text
[Stage 1 · Analyst 跨供者证据摘要原文 (origin=2)]
  • 主假设 (Primary hypothesis)   : cardiac muscle cell
  • 竞争备选 (Competing option)   : lymphocyte
  • 生物学统计摘要 (Interpretation): Is the same-barcode co-detection of atrial and keratin RNA a cardiomyocyte identity, or contamination of another lineage? Direct support for cardiac muscle comes from majority detection of atrial marker RNA and sarcomere RNA in the same cluster, donor-concordant higher TNNI1, TNNT2 and ACTC1 within author batch, and higher oxidative-phosphorylation ranking than cluster 12. Counterevidence against a clean identity is broad epithelial keratin co-detection, plus a minority cardiac-endothelial and cardiac-fibroblast RNA panel in nomination contrasts; these composites do not prove independent lineages. Type I interferon genes ranked lower than the remainder while E2F cell-cycle genes ranked higher, but chromatin and cell-cycle shifts are state or proliferation, not separate lineage. Local cluster-12 contrasts show circulating-like and vascular RNA differences, including higher endothelial vessel detection in cluster 12 and more heat-shock RNA here. Quality or stress cannot explain these RNA differences, and lineage RNA persisted under stress. Same-RNA reference calls are contradicted by cardiac markers.

[Stage 2 · Decision 初始判定与疑问移交原文]
  • 暂定本体身份 (Tentative CL)   : cardiac muscle cell (CL:0000746) | 状态: Atrial cardiomyocyte RNA (NPPA, MYL7, MYL4): 7,850/7,929 assayed cells (detected in a majority). Cardiomyocyte sarcomere RNA (TNNT2, ACTC1, TTN): 7,828/7,929 assayed cells (detected in a majority). Cosine-specificity and detection-rate markers (7,929 cluster vs 17,903 remainder cells; 2 paired donors): TNNI1 (COSG 0.91, 99% vs 18% cells, log2FC +4.9, 2/2 donors), EEF1A2 (COSG 0.84, 90% vs 10% cells, log2FC +3.6, 2/2 donors), FBN2 (COSG 0.83, 83% vs 6% cells, log2FC +5.3, 2/2 donors), TNNT2 (COSG 0.82, 98% vs 36% cells, log2FC +3.4, 2/2 donors), PFKP (COSG 0.81, 89% vs 17% cells, log2FC +3.2, 2/2 donors), ENSG00000286600 (COSG 0.80, 88% vs 10% cells, log2FC +3.3, 2/2 donors). Versus closest neighbor cluster 12 (7,929 vs 35 cells; within cohort scope): PHPT1 (COSG 0.96, 97% vs 86% cells, log2FC +0.7), CYCS (COSG 0.95, 96% vs 86% cells, log2FC +0.8), CIRBP (COSG 0.95, 95% vs 83% cells, log2FC +0.4), ATP5PO (COSG 0.94, 95% vs 74% cells, log2FC +1.0).
  • 保留竞争备选 (Alternative)    : CL:0000542
  • 引用证据编号 (Evidence basis) : ['Programs', 'Specific markers']
  • 初判推理判词 (Model rationale): Cardiac-muscle identity outranks the lymphocyte alternative because 7,850/7,929 cells detect atrial cardiomyocyte RNA and donor-concordant TNNI1 and TNNT2 mark the cluster; the keratin co-detection is not a measured T-cell program.

[Stage 3 · Reviewer 终审闭环裁决与单细胞成员改判原文]
  • 终审簇级身份 (Final CL)       : regular atrial cardiac myocyte (CL:0002129) | 复核状态: confirmed (relabelled)
  • 引用复核证据 (Review basis)   : ['Programs', 'Developmental and subtype markers', 'Specific markers']
  • 终审命名判词 (Final rationale): Atrial cardiomyocyte RNA (7,850/7,929) and sarcomere RNA (7,828/7,929) are dominant, supported by donor-concordant TNNI1, TNNT2 and NKX2-5 against the endothelial sibling comparator. The keratin co-detection and small adipose-like or lymphocyte-like tails are minority or ambient signals rather than a competing lineage.
  • 簇内单细胞成员逐支裁决 (Within-cluster member adjudications):
      [1] target=endothelial cell of artery (CL:1000413) | cells=189 | verdict=change
          option=Pair 10
          reason=Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors.
      [2] target=ventricular cardiac muscle cell (CL:2000046) | cells=178 | verdict=unresolved
          option=Pair 12
          reason=Ventricular cardiac muscle cell versus class switched memory B cell is based on one donor with 146/178 rival-marker co-detections and a 0.47 library-size ratio, favoring an additive doublet over a single-cell state.
      [3] target=ventricular cardiac muscle cell (CL:2000046) | cells=165 | verdict=unresolved
          option=Pair 14
          reason=Ventricular cardiomyocyte versus CD14-low CD16-positive monocyte uses one donor with all 165 cells co-detecting the prior monocyte panel and only modest ventricular marker gain, so mixed identity or doublet remains unresolved.
      [4] target=regular atrial cardiac myocyte (CL:0002129) | cells=156 | verdict=unresolved
          option=Pair 15
          reason=Regular atrial cardiac myocyte versus class switched memory B cell is single-donor with 32/156 rival-marker co-detections and a weakly negative unused-gene shift, leaving identity unresolved.
      [5] target=brush border epithelial cell (CL:0000239) | cells=152 | verdict=change
          option=Pair 16
          reason=Brush border epithelial markers CDH1, SCEL and KRT80 are enriched while proximal tubule markers CUBN and LRP2 are absent, though the advantage is modest across only two donors.
      [6] target=regular atrial cardiac myocyte (CL:0002129) | cells=146 | verdict=unresolved
          option=Pair 17
          reason=Regular atrial cardiac myocyte versus CD14-low CD16-positive monocyte is one-donor with 38/146 rival co-detections and an opposing negative unused-gene shift, so the split cannot be resolved.
```

#### 焦点簇 `13`（`382` 个细胞 · 覆盖 `4` 名供者 · 初始来源簇 `{'13': 382}`）

- **系统实测定量指标**：Top `COSG` 特异标志物 = `S100A1, COX7A1, MYL2, DES, NRAP, ANKRD2, CHCHD2, HSPB6`；`scManifold` Top 先验分布 = `cardiac muscle cell (CL:0000746: 367 top-1); pericyte (CL:0000669: 2 top-1); slow muscle cell (CL:0000189: 1 top-1)`；批次内 `3-MAD` 离群 = 低 RNA `34` / 高线粒体 `39`；`DecontX` 环境 RNA 中位数 = `None`（P90 = `None`）；`scDblFinder` 双细胞中位分值 = `0.00034`（自动标记 = `0`）。

```text
[Stage 1 · Analyst 跨供者证据摘要原文 (origin=13)]
  • 主假设 (Primary hypothesis)   : Ventricular cardiac muscle cell
  • 竞争备选 (Competing option)   : Regular atrial cardiac myocyte
  • 生物学统计摘要 (Interpretation): Are these ventricular or atrial cardiomyocytes? Among 375 sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only, and versus matched cluster 16 the same pattern is 67/67 versus 0/86 (2/2 donors). MYH7/MYH6 are higher and VCAN/MYH11 lower in pseudobulk (3/3 donors), and specific markers ANKRD2, NRAP, S100A1 and oxidative phosphorylation GSEA favor the cluster. The 204/382 atrial-plus-ventricular co-detections are joint detection, not co-expression, and the minority endothelial vessel RNA (18/382) does not change the dominant program. Reference calls are cardiac muscle cell rather than atrial, and the muscle/slow/fast KG candidates are non-specific; QC is low UMI and 19.5% mitochondrial RNA, which raises ambient concern but does not exclude identity.

[Stage 2 · Decision 初始判定与疑问移交原文]
  • 暂定本体身份 (Tentative CL)   : ventricular cardiac muscle cell (CL:2000046) | 状态: RNA patterns: regular atrial cardiac myocyte (NPPA or MYL7 with MYL4 or MYH6) vs ventricular cardiac muscle cell (MYL2 or MYH7 with MYL3 or FHL2). Within this cluster (375 cardiomyocyte sarcomere-expressing barcodes jointly assayed): regular atrial cardiac myocyte only 0; ventricular cardiac muscle cell only 375; both 0; neither 0. Joint panel coverage: 382/382 cluster barcodes before conditioning. Versus cluster 16 (matched RNA rival; donor/panel matched; capture unverified; 2 matched donors), pooled counts here vs comparator and effects here minus comparator: regular atrial cardiac myocyte only 0/67 vs 86/86, equal-donor -100.0 pp (of 2 donors: 0 higher, 2 lower, 0 tied); ventricular cardiac muscle cell only 67/67 vs 0/86, equal-donor +100.0 pp (of 2 donors: 2 higher, 0 lower, 0 tied); both 0/67 vs 0/86; neither 0/67 vs 0/86. Cosine-specificity and detection-rate markers (382 cluster vs 25,450 remainder cells; 3 paired donors): ANKRD2 (COSG 0.78, 83% vs 2% cells, log2FC +5.9, 3/3 donors), NRAP (COSG 0.67, 86% vs 3% cells, log2FC +5.2, 3/3 donors), NPY6R (COSG 0.62, 75% vs 2% cells, log2FC +4.4, 3/3 donors), S100A1 (COSG 0.61, 100% vs 13% cells, log2FC +6.0, 3/3 donors), TRDN-AS1 (COSG 0.59, 82% vs 9% cells, log2FC +4.7, 3/3 donors), HRAT17 (COSG 0.58, 75% vs 3% cells, log2FC +4.4, 3/3 donors).
  • 保留竞争备选 (Alternative)    : CL:0002129
  • 引用证据编号 (Evidence basis) : ['Direct RNA identity patterns', 'Specific markers']
  • 初判推理判词 (Model rationale): Among sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only pattern, and matched cluster 16 shows 67/67 ventricular-only versus 0/86 atrial-only in 2/2 donors, with ANKRD2, NRAP and S100A1 supporting ventricular cardiomyocyte rather than regular atrial myocyte.

[Stage 3 · Reviewer 终审闭环裁决与单细胞成员改判原文]
  • 终审簇级身份 (Final CL)       : ventricular cardiac muscle cell (CL:2000046) | 复核状态: confirmed (retained)
  • 引用复核证据 (Review basis)   : ['Direct RNA identity patterns', 'Developmental and subtype markers', 'RNA-supported ventricular cardiac muscle cell members']
  • 终审命名判词 (Final rationale): Ventricular cardiac muscle cell RNA (MYL2/MYL3/MYH7) dominates (375/375 classified cardiomyocyte barcodes), with 377/382 positive on subtype markers and MYH7/MYH6 enriched across donors. MYL7/atrial co-detection in 204/382 and low-RNA/high-mt tails are minority technical or state caveats.
  • 簇内单细胞成员逐支裁决 (Within-cluster member adjudications):
      [1] target=endothelial cell of artery (CL:1000413) | cells=189 | verdict=change
          option=Pair 10
          reason=Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors.
      [2] target=ventricular cardiac muscle cell (CL:2000046) | cells=375 | verdict=change
          option=Pair 7
          reason=Ventricular markers IRX4, HEY2, MYH7, MYL2 and MYL3 favor ventricular over generic cardiac muscle cell, while atrial NPPA and MYL4 are depleted.
```

#### 焦点簇 `1`（`9,190` 个细胞 · 覆盖 `6` 名供者 · 初始来源簇 `{'1': 9190}`）

- **系统实测定量指标**：Top `COSG` 特异标志物 = `A2M, F8, VWF, FABP5, TIMP3, CD36, CAV1, TCF4`；`scManifold` Top 先验分布 = `capillary endothelial cell (CL:0002144: 6077 top-1); endothelial cell of artery (CL:1000413: 2149 top-1); vein endothelial cell (CL:0002543: 942 top-1)`；批次内 `3-MAD` 离群 = 低 RNA `2` / 高线粒体 `215`；`DecontX` 环境 RNA 中位数 = `None`（P90 = `None`）；`scDblFinder` 双细胞中位分值 = `0.00077`（自动标记 = `0`）。

```text
[Stage 1 · Analyst 跨供者证据摘要原文 (origin=1)]
  • 主假设 (Primary hypothesis)   : endothelial cell
  • 竞争备选 (Competing option)   : endocardial cell
  • 生物学统计摘要 (Interpretation): Do these cells represent generic vessel endothelium or endocardium? Strongest direct support for endothelial identity is donor-concordant RNA for vessel markers and higher VWF, CLDN5 and related genes within author-batch comparisons, plus five-donor higher endocardial-associated panel co-detection and local RNA patterns separating proposed arterial from capillary members. Counterevidence against a single refined identity is substantial admixture: among PECAM1- or CDH5-expressing barcodes, arterial and vein patterns were largely separate, and most were neither. Endothelial vessel RNA was detected broadly, but atrial and sarcomere RNA co-detection in a minority does not prove a second lineage. Type I interferon genes ranked higher within batch than the remainder, whereas the epithelial–mesenchymal set ranked lower; these are state signals, not lineage markers. Local neighbor contrasts apply only to their members, not the whole parent. Quality cannot explain identity here because lineage RNA persisted in stressed cells; stress load may dilute low-copy transcripts. Same-RNA reference labels conflict with the vessel RNA.

[Stage 2 · Decision 初始判定与疑问移交原文]
  • 暂定本体身份 (Tentative CL)   : endothelial cell (CL:0000115) | 状态: Endothelial vessel RNA (PECAM1, VWF, EMCN): 9,152/9,190 assayed cells (detected in a majority). Cardiomyocyte sarcomere RNA (TNNT2, ACTC1, TTN): 4,277/9,190 assayed cells (detected in a minority). Exploratory author-batch pseudobulk, cluster 2 minus the remainder (5 donors; 9,018 cluster vs 16,401 remainder cells; physical capture unknown): 2,902 higher and 4,242 lower genes at 5% FDR. Higher in cluster 2: VWF (+3.5 log2FC, gene FDR 0.00287; 5/5 donors in that direction within author batch); Higher in cluster 2: CLDN5 (+3.92 log2FC, gene FDR 0.00315; 5/5 donors in that direction within author batch); Higher in the remainder: NCAM1 (-5.04 log2FC, gene FDR 0.000273; 5/5 donors in that direction within author batch); Higher in the remainder: GZMB (-8.77 log2FC, gene FDR 0.000439; 5/5 donors in that direction within author batch). ENSG00000226990 disagreed across RNA summaries: +3.88 log2FC versus -0.0372 donor-matched CP10k.
  • 保留竞争备选 (Alternative)    : CL:0002350
  • 引用证据编号 (Evidence basis) : ['Programs', 'Author-batch expression']
  • 初判推理判词 (Model rationale): Endothelial identity is supported by endothelial-vessel RNA in 9,152/9,190 cells and donor-concordant VWF and CLDN5 enrichment, whereas endocardial identity is not established by the largely endothelial and arterial/venous patterns and the atrial co-detection is only a minority.

[Stage 3 · Reviewer 终审闭环裁决与单细胞成员改判原文]
  • 终审簇级身份 (Final CL)       : cardiac endothelial cell (CL:0010008) | 复核状态: confirmed (retained)
  • 引用复核证据 (Review basis)   : ['Programs', 'Specific markers', 'Developmental and subtype markers']
  • 终审命名判词 (Final rationale): Endothelial-vessel RNA dominates (9,152/9,190) and donor-concordant VWF, CLDN5, PECAM1 and F8 mark the cluster, with endothelial markers on 8,746/8,746 KG positives. Arterial/venous and endocardial-like programs are heterogeneous child signatures; the atrial and mural co-detections are minority tails that do not overturn the shared endothelial identity.
  • 簇内单细胞成员逐支裁决 (Within-cluster member adjudications):
      [1] target=capillary endothelial cell (CL:0002144) | cells=1515 | verdict=change
          option=Pair 1
          reason=Capillary endothelial markers CA4, LPL, AQP1 and TCF15 are enriched in the disputed cells across 5/5 donors while opposing endocardial markers PLLP, ATP8A1, LINC02388 and THSD7A drop sharply, supporting capillary endothelium over endocardial cell.
      [2] target=endothelial cell of artery (CL:1000413) | cells=189 | verdict=change
          option=Pair 10
          reason=Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors.
      [3] target=endothelial cell of artery (CL:1000413) | cells=185 | verdict=change
          option=Pair 11
          reason=Endothelial cell of artery markers HEY1, SERPINE2, SEMA3G and IGFBP3 are enriched over endocardial PCDH15, CDH11 and NPR3, with 5/5 donor support and unused-gene validation.
      [4] target=endocardial cell (CL:0002350) | cells=99 | verdict=retain
          option=Pair 24
          reason=Endocardial NOTCH4, CMAHP and IGF1R are only weakly enriched and CA4/RGS5/ITGA7/CPE still favor capillary endothelium, with only 3/5 donors favoring the proposal.
      [5] target=endothelial cell of artery (CL:1000413) | cells=540 | verdict=change
          option=Pair 5
          reason=Endothelial cell of artery markers HEY1, SEMA3G, IGFBP3, FBLN5 and SOX17 are enriched while endocardial CA4, RGS5 and PROX1 are lost, supported by 5/5 donors.
      [6] target=vein endothelial cell (CL:0002543) | cells=415 | verdict=change
          option=Pair 6
          reason=Vein endothelial markers ACKR1, PLAT, TGFBR3 and TFPI are strongly enriched while endocardial BTNL9, GPIHBP1, CD300LG and TNNT3 are lost across 5/5 donors.
```

#### 焦点簇 `5 split 1`（`700` 个细胞 · 覆盖 `5` 名供者 · 初始来源簇 `{'5': 700}`）

- **系统实测定量指标**：Top `COSG` 特异标志物 = `PLA2G5, MYH11, CASQ2, EBF1, PDGFRB, NR2F2-AS1, CLMN, RGS6`；`scManifold` Top 先验分布 = `vascular associated smooth muscle cell (CL:0000359: 681 top-1); pericyte (CL:0000669: 11 top-1); smooth muscle cell of prostate (CL:1000487: 4 top-1)`；批次内 `3-MAD` 离群 = 低 RNA `0` / 高线粒体 `16`；`DecontX` 环境 RNA 中位数 = `None`（P90 = `None`）；`scDblFinder` 双细胞中位分值 = `0.00075`（自动标记 = `0`）。

```text
[Stage 1 · Analyst 跨供者证据摘要原文 (origin=5)]
  • 主假设 (Primary hypothesis)   : pericyte
  • 竞争备选 (Competing option)   : vascular associated smooth muscle cell
  • 生物学统计摘要 (Interpretation): Are these mainly pericytes or contractile vascular smooth muscle? Strong support for pericyte identity is donor-concordant higher mural markers such as NOTCH3 and PDGFRB, broad mural-program detection, and higher RGS5/PDGFRB co-detection than the remainder. Counterevidence is substantial smooth-muscle contractile RNA, including LMOD1, and higher MYH11 within batch; therefore a mixed mural population cannot be resolved as a single refined cell type. The same-barcode mural readout showed pericyte-only, smooth-muscle-only and both. Local neighbor RNA separates contractile versus other mural subsets only within those members. Co-detected fibroblast and ventricular cardiomyocyte programs are minority findings that do not define the whole cluster. UV-response genes ranked higher than the remainder, whereas inflammatory-response genes ranked lower, indicating state rather than lineage. Identity is not explained by QC because lineage RNA persisted in stress-positive cells. Same-RNA reference labels disagree with mural RNA.

[Stage 2 · Decision 初始判定与疑问移交原文]
  • 暂定本体身份 (Tentative CL)   : pericyte (CL:0000669) | 状态: Within the 3,496 jointly assayed cells with Vascular mural and smooth muscle RNA, Pericyte mural RNA alone in 1,748, Smooth muscle contractile RNA (LMOD1) alone in 49, both in 1,695. Cosine-specificity and detection-rate markers (3,507 cluster vs 22,325 remainder cells; 5 paired donors): CARMN (COSG 0.88, 91% vs 8% cells, log2FC +5.6, 5/5 donors), NOTCH3 (COSG 0.87, 92% vs 10% cells, log2FC +4.9, 5/5 donors), NDUFA4L2 (COSG 0.85, 93% vs 8% cells, log2FC +5.1, 5/5 donors), PDGFRB (COSG 0.85, 95% vs 9% cells, log2FC +4.6, 5/5 donors), EGFLAM (COSG 0.85, 82% vs 2% cells, log2FC +6.0, 5/5 donors), AGT (COSG 0.84, 89% vs 8% cells, log2FC +5.2, 5/5 donors).
  • 保留竞争备选 (Alternative)    : CL:0000359
  • 引用证据编号 (Evidence basis) : ['Identity', 'Specific markers']
  • 初判推理判词 (Model rationale): Pericyte identity is favored over a single contractile smooth-muscle identity by broad pericyte-mural RNA and donor-concordant NOTCH3 and PDGFRB, but the mural panel shows 1,748 pericyte-only, 49 smooth-muscle-only and 1,695 both calls, so the cluster is a mixed mural population.

[Stage 3 · Reviewer 终审闭环裁决与单细胞成员改判原文]
  • 终审簇级身份 (Final CL)       : vascular associated smooth muscle cell (CL:0000359) | 复核状态: confirmed (retained)
  • 引用复核证据 (Review basis)   : ['Developmental and subtype markers', 'Specific markers', 'Boundary programs']
  • 终审命名判词 (Final rationale): MYH11 is detected in 691/700 cells and the vascular smooth-muscle marker pattern in 267/700 across 5/5 donors; smooth-muscle contractile RNA exceeds cluster 5 by 59.5 pp in 4/4 donors while fibroblast ECM RNA is lower by 34.8 pp. A minor pericyte-like fraction, cardiomyocyte RNA co-detection and a 1.55x dual-load tail remain, but the cluster-wide identity is supported.
  • 簇内单细胞成员逐支裁决 (Within-cluster member adjudications):
      [1] target=pericyte (CL:0000669) | cells=38 | verdict=change
          option=Pair 44
          reason=The disputed vascular-associated smooth-muscle calls show pericyte markers PLXDC1 and ISG15 with lower smooth-muscle ITGA8, PLN and CNN1, +67.5 pp advantage and 4/4 donors favoring pericyte; the within-parent descriptive contrast and near-flat unused-gene pericyte shift (+13.1 pp) do not support the retained smooth-muscle identity, and local paired DEG was unavailable.
      [2] target=vascular associated smooth muscle cell (CL:0000359) | cells=9 | verdict=change
          option=Pair 70
          reason=Vascular associated smooth muscle cell markers CNN1/ITGA8/PLN/KAT14 are co-detected in all 9 calls (+58.6 pp, 4/4 donors, +38.7 pp unused-gene shift) with higher smooth muscle contractile RNA, while pericyte markers PLXDC1/CSPG4/ISG15 are absent; the pericyte prior is outscored.
      [3] target=mural cell (CL:0008034) | cells=3 | verdict=change
          option=Pair 98
          reason=Mural cell is favored over smooth muscle cell of prostate by donor-replicated NOTCH3 and PDGFRB co-detection (100% vs 8% and 11%); pericyte and vascular associated smooth muscle cell remain the competing mural subtypes, but both still support the proposed mural cell refinement.
```

#### 焦点簇 `5 split 2`（`2,807` 个细胞 · 覆盖 `6` 名供者 · 初始来源簇 `{'5': 2807}`）

- **系统实测定量指标**：Top `COSG` 特异标志物 = `RGS5, CD36, FRMD3, FABP4, ABCC9, AGT, PDZD2, PLCB4`；`scManifold` Top 先验分布 = `pericyte (CL:0000669: 2449 top-1); vascular associated smooth muscle cell (CL:0000359: 163 top-1); capillary endothelial cell (CL:0002144: 149 top-1)`；批次内 `3-MAD` 离群 = 低 RNA `0` / 高线粒体 `76`；`DecontX` 环境 RNA 中位数 = `None`（P90 = `None`）；`scDblFinder` 双细胞中位分值 = `0.00057`（自动标记 = `0`）。

```text
[Stage 1 · Analyst 跨供者证据摘要原文 (origin=5)]
  • 主假设 (Primary hypothesis)   : pericyte
  • 竞争备选 (Competing option)   : vascular associated smooth muscle cell
  • 生物学统计摘要 (Interpretation): Are these mainly pericytes or contractile vascular smooth muscle? Strong support for pericyte identity is donor-concordant higher mural markers such as NOTCH3 and PDGFRB, broad mural-program detection, and higher RGS5/PDGFRB co-detection than the remainder. Counterevidence is substantial smooth-muscle contractile RNA, including LMOD1, and higher MYH11 within batch; therefore a mixed mural population cannot be resolved as a single refined cell type. The same-barcode mural readout showed pericyte-only, smooth-muscle-only and both. Local neighbor RNA separates contractile versus other mural subsets only within those members. Co-detected fibroblast and ventricular cardiomyocyte programs are minority findings that do not define the whole cluster. UV-response genes ranked higher than the remainder, whereas inflammatory-response genes ranked lower, indicating state rather than lineage. Identity is not explained by QC because lineage RNA persisted in stress-positive cells. Same-RNA reference labels disagree with mural RNA.

[Stage 2 · Decision 初始判定与疑问移交原文]
  • 暂定本体身份 (Tentative CL)   : pericyte (CL:0000669) | 状态: Within the 3,496 jointly assayed cells with Vascular mural and smooth muscle RNA, Pericyte mural RNA alone in 1,748, Smooth muscle contractile RNA (LMOD1) alone in 49, both in 1,695. Cosine-specificity and detection-rate markers (3,507 cluster vs 22,325 remainder cells; 5 paired donors): CARMN (COSG 0.88, 91% vs 8% cells, log2FC +5.6, 5/5 donors), NOTCH3 (COSG 0.87, 92% vs 10% cells, log2FC +4.9, 5/5 donors), NDUFA4L2 (COSG 0.85, 93% vs 8% cells, log2FC +5.1, 5/5 donors), PDGFRB (COSG 0.85, 95% vs 9% cells, log2FC +4.6, 5/5 donors), EGFLAM (COSG 0.85, 82% vs 2% cells, log2FC +6.0, 5/5 donors), AGT (COSG 0.84, 89% vs 8% cells, log2FC +5.2, 5/5 donors).
  • 保留竞争备选 (Alternative)    : CL:0000359
  • 引用证据编号 (Evidence basis) : ['Identity', 'Specific markers']
  • 初判推理判词 (Model rationale): Pericyte identity is favored over a single contractile smooth-muscle identity by broad pericyte-mural RNA and donor-concordant NOTCH3 and PDGFRB, but the mural panel shows 1,748 pericyte-only, 49 smooth-muscle-only and 1,695 both calls, so the cluster is a mixed mural population.

[Stage 3 · Reviewer 终审闭环裁决与单细胞成员改判原文]
  • 终审簇级身份 (Final CL)       : pericyte (CL:0000669) | 复核状态: confirmed (retained)
  • 引用复核证据 (Review basis)   : ['Direct RNA identity patterns', 'Developmental and subtype markers', 'QC']
  • 终审命名判词 (Final rationale): Pericyte identity is supported by RGS5/ABCC9/KCNJ8 and colocalization with PDGFRB/DLC1/NOTCH3 in most cells, exceeding vascular smooth muscle cell (MYH11/TAGLN) and the endothelial alternative. Minor endothelial/fibroblast co-detection and a small smooth-muscle subtype remain unresolved.
  • 簇内单细胞成员逐支裁决 (Within-cluster member adjudications):
      [1] target=endothelial cell of artery (CL:1000413) | cells=83 | verdict=change
          option=Pair 28
          reason=The disputed capillary-endothelial calls express artery-endothelial markers GJA5, HEY1, SEMA3G and ARGLU1 and lack capillary markers CA4, RGCC and CD36, with +85.8 pp advantage and 6/6 donors favoring endothelial cell of artery over the retained capillary label.
      [2] target=endocardial cell (CL:0002350) | cells=73 | verdict=change
          option=Pair 30
          reason=Disputed capillary-endothelial calls show endocardial markers NOTCH4, PRKCE, TRIO and IGF1R and lower CA4, BRK1, SAP18 and TUBB2A, with leave-one-donor-out advantage +30.9 pp and 4/4 donors favoring endocardial cell; the rival capillary identity is supported only by other-donor HVG profiles.
      [3] target=capillary endothelial cell (CL:0002144) | cells=61 | verdict=change
          option=Pair 34
          reason=The disputed artery-endothelial calls express capillary markers RGCC, CA4, CD36 and TMEM100 and lower HEY1, SEMA3G, GJA5 and ARGLU1, with +71.0 pp advantage and 4/4 donors favoring capillary endothelial cell over the retained artery-endothelial label.
      [4] target=pericyte (CL:0000669) | cells=38 | verdict=change
          option=Pair 44
          reason=The disputed vascular-associated smooth-muscle calls show pericyte markers PLXDC1 and ISG15 with lower smooth-muscle ITGA8, PLN and CNN1, +67.5 pp advantage and 4/4 donors favoring pericyte; the within-parent descriptive contrast and near-flat unused-gene pericyte shift (+13.1 pp) do not support the retained smooth-muscle identity, and local paired DEG was unavailable.
      [5] target=vein endothelial cell (CL:0002543) | cells=34 | verdict=change
          option=Pair 47
          reason=The 34 disputed capillary-endothelial calls express vein-endothelial markers PLVAP, ACKR1, CALCRL and RAMP3 while lacking capillary CA4, RGCC, CD36 and TMEM100, with +73.7 pp advantage and 2/2 donors favoring vein endothelial cell; the higher ventricular cardiomyocyte RNA in selected cells is a mixed-cell signal rather than support for capillary identity.
      [6] target=capillary endothelial cell (CL:0002144) | cells=21 | verdict=change
          option=Pair 58
          reason=Capillary endothelial markers LPL/CA4/NOSTRIN are enriched (+63.8 pp, 3/3 donors) while arterial markers SEMA3G/GJA5/FBLN2/FBLN5 are depleted; the within-parent smooth muscle deficit and non-HVG leave-out retests favor capillary endothelial cell over endothelial cell of artery.
```

#### 焦点簇 `10 split 1`（`50` 个细胞 · 覆盖 `3` 名供者 · 初始来源簇 `{'10': 50}`）

- **系统实测定量指标**：Top `COSG` 特异标志物 = `KIR3DL2, ENSG00000229740, L3MBTL4, ENSG00000273112, LINGO2, PPM1L, MIR181A1HG, BNC2`；`scManifold` Top 先验分布 = `CD16-positive, CD56-dim natural killer cell, human (CL:0000939: 44 top-1); mature NK T cell (CL:0000814: 5 top-1); CD8-positive, alpha-beta cytotoxic T cell (CL:0000794: 1 top-1)`；批次内 `3-MAD` 离群 = 低 RNA `0` / 高线粒体 `0`；`DecontX` 环境 RNA 中位数 = `None`（P90 = `None`）；`scDblFinder` 双细胞中位分值 = `0.00049`（自动标记 = `0`）。

```text
[Stage 1 · Analyst 跨供者证据摘要原文 (origin=10)]
  • 主假设 (Primary hypothesis)   : CD8-positive, alpha-beta T cell with effector activity
  • 竞争备选 (Competing option)   : Natural killer cell
  • 生物学统计摘要 (Interpretation): Are these CD8 T cells or NK cells? Within 505 jointly assayed barcodes, T-cell receptor complex RNA alone occurs in 181 versus NK-only in 116 (both 31, neither 177); within T-cell receptor-positive cells, CD8 coreceptor RNA alone is 136 versus CD4-associated alone 28. CD8 beta over CD4 constant-region RNA favors 3/4 donors, and CD3G/GZMB pseudobulk shifts and T-cell markers (SKAP1, CD247, ITK) favor T lineage. The 157 CD16/CD56-dim NK reference calls conflict, and 54 jointly show ventricular cardiomyocyte plus myeloid RNA, but that is joint detection rather than co-expression; NK vs T RNA overlaps in a minority. Effector/cytotoxic and terminal effector programs are activity states within the CD8 parent, not separate lineages: cytokine/lytic RNA is higher than matched peers in 2/2 donors with GZMB/PRF1 high and TCF7 lower, and FGFBP2/CX3CR1/KLRG1 members show GNLY/GZMH higher and IL7R lower in 2/2 donors. The local 61-cell comparison separates a THEMIS/INPP4B/CD3D-high program from an FCER1G/HSH2D/TYROBP-high neighbor program, with 49 target-only and 45 neighbor-only barcodes, and is limited to those members, not the whole parent. Reference labels for activated CD8, CD4 cytotoxic T and mature NK T cells lack a matched same-prior contrast. Immune activation GSEA is higher and EMT lower in the cluster versus remainder (pathway FDR); IL10 direction disagrees between summaries. Mitochondrial RNA is high and UMIs low relative to remainder, so QC does not establish identity.

[Stage 2 · Decision 初始判定与疑问移交原文]
  • 暂定本体身份 (Tentative CL)   : CD8-positive, alpha-beta T cell (CL:0000625) | 状态: RNA patterns: natural killer cell (KLRD1 with NCR1 or NCAM1 with FCER1G or TYROBP) vs T cell (CD3D or CD3E or CD3G with TRAC or TRDC). Within this cluster (505 barcodes jointly assayed): natural killer cell only 116; T cell only 181; both 31; neither 177. Joint panel coverage: 505/510 cluster barcodes. No matched RNA comparator reported. Within 505 jointly assayed cells in this cluster, CD8 beta and alpha-beta receptor constant-region RNA alone (66) was detected more often than CD4 and alpha-beta receptor constant-region RNA alone (28); 1 detected both and 410 detected neither. Eligible donors: 3/4 favored the first pattern alone, 1/4 the second, 0 tied. RNA candidate — CD4-positive, alpha-beta T cell. Coreceptor/receptor RNA favors this lineage; receptor pairing and surface expression are not measured. RNA candidate — CD8-positive, alpha-beta T cell. CD8 beta supports conventional CD8 over CD8 alpha alone; receptor pairing and surface expression are not measured.
  • 保留竞争备选 (Alternative)    : CL:0000623
  • 引用证据编号 (Evidence basis) : ['Direct RNA identity patterns', 'Identity']
  • 初判推理判词 (Model rationale): T-cell receptor complex RNA alone exceeds natural-killer-only RNA (181 versus 116), and among receptor-positive cells CD8 coreceptor RNA alone greatly outnumbers CD4-associated RNA (136 versus 28) with CD8 beta favoring conventional CD8, so this is a CD8-positive alpha-beta T cell rather than an NK cell, while cytotoxic RNA indicates an effector state rather than establishing a separate subtype.

[Stage 3 · Reviewer 终审闭环裁决与单细胞成员改判原文]
  • 终审簇级身份 (Final CL)       : natural killer cell (CL:0000623) | 复核状态: confirmed (retained)
  • 引用复核证据 (Review basis)   : ['Direct RNA identity patterns', 'Programs', 'Neighbor']
  • 终审命名判词 (Final rationale): NK-only RNA dominates (37/50; 36/49 vs 61/372 in cluster 10, +57.5 pp) with NK-enriched RNA in 48/50 and cytotoxic granules in 50/50; T-cell-only RNA is 3/50. Gamma-delta TCR RNA is detected but below T-cell-complex expectation, supporting NK over gamma-delta T; the 6/50 myeloid/vascular dual-RNA tail remains compatible with ambient RNA or doublets.
  • 簇内单细胞成员逐支裁决 (Within-cluster member adjudications):
      [1] target=mucosal-associated invariant T cell (CL:0000940) | cells=2 | verdict=change
          option=Pair 102
          reason=Mucosal-associated invariant T cell is favored over CD16-positive CD56-dim natural killer cell by SLC4A10, TRAC, GZMK, and KLRB1 co-detection, with only one donor supporting the unused-gene comparison and one CD3-related marker absent.
```

### 1.3 全链路真实调用轨迹（`trajectory.json`）与闭环分合簇回环

系统自动生成的 `runs/heart/trajectory.json`（终端执行 `scverity tui trajectory --output runs/heart` 可随时查阅）按真实执行序号记录了从 Stage 0 准入、`scManifold` 先验投影、Stage 1–3 R/Python 生信工具调用、局部 `Split/Merge` 试改到每一笔 `HTTP 200` 请求的完整轨迹与 Token 账本：

```text
Schema: SCVERITY_INVOCATION_TRAJECTORY_V1 | Total chronological steps: 125
LLM HTTP 200 requests: 54/54 (Stage 1=2, Stage 2=14, Stage 3=38) | Prompt tokens=401,208, Completion tokens=28,741, Total=429,949
Closed-loop structural trials: Split=3 (accepted=3), Merge=0 (accepted=0), Rollbacks=0
--------------------------------------------------------------------------------------------------------
  #001 [Stage 0  ] Intake Agent                 | Standardized 25832 cells × None features (counts=X, tissue=heart, platform=Multi-platform scRNA-seq, agent_mode=applied).
  #002 [Stage 0  ] Admission Guard              | Projected working count matrix with author_labels_read=False and query-source-excluded Cell Ontology marker bank.
  #003 [Provider ] scManifold Provider V3       | Computed scverity-scmanifold-provider-v3 (epoch7-full39) posterior across 25832 cells × 203 canonical Cell Ontology classes.
  #004 [Stage 1  ] Bioinformatics Engine        | Fitted nuclear-library SCTransform v2 (2000 HVGs, integration=auto), selected stable Leiden partition with 16 initial clusters (resolution=0.03).
  #005 [Stage 1  ] Bioinformatics Engine        | Computed within-stratum 3-MAD QC, COSG specific markers, donor-paired edgeR-QLF/fgsea (estimable in 0/16 clusters), and UCell dissociation stress profiles.
  #006 [Stage 1  ] Analyst LLM                  | Synthesized biological evidence summary for scope=None (HTTP 200). [in=20,305, out=2,548 tok]
  #007 [Stage 1  ] Analyst LLM                  | Synthesized biological evidence summary for scope=None (HTTP 200). [in=16,969, out=2,852 tok]
  #008 [Stage 2  ] Decision LLM                 | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200). [in=3,701, out=636 tok]
  #009 [Stage 2  ] Decision LLM                 | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200). [in=1,409, out=245 tok]
  #010 [Stage 2  ] Decision LLM                 | Adjudicated Stage 2 tentative Cell Ontology call for scope=None (HTTP 200). [in=837, out=96 tok]
  ... (11 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #022 [Stage 2  ] Decision Engine              | Published Stage 2 tentative cluster & barcode table (member decisions: {'provider_retained': 18833, 'replicated_rna_identity_change': 6554, 'identity_pattern_change': 445}).
  #023 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-sensitivity
  #024 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc
  #025 [Stage 3  ] Stage 3 Bioinformatics Engin | event=decontx
  #026 [Stage 3  ] Stage 3 Bioinformatics Engin | event=scDblFinder
  #027 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-projection
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #029 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-contrasts
  ... (3 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #033 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-contrasts
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #035 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['5']
  #036 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['10']
  #037 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['11']
  #038 [Stage 3  ] Stage 3 Bioinformatics Engin | event=exploratory-boundaries
  #039 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure-discovery
  #040 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['1', '7']
  #041 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['5', '11']
  #042 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['13', '15']
  ... (6 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #049 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['1']
  #050 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['2']
  #051 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['7']
  #052 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['8']
  #053 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['5']
  #054 [Stage 3  ] Stage 3 Bioinformatics Engin | event=member-contrasts
  ... (8 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #063 [Stage 3  ] Stage 3 Bioinformatics Engin | event=lineage-refinement
  #064 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #066 [Stage 3  ] Stage 3 Bioinformatics Engin | event=Split
  #067 [Stage 3  ] Stage 3 Bioinformatics Engin | event=recheck
  #068 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-projection
  #069 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-boundary
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #071 [Stage 3  ] Stage 3 Bioinformatics Engin | event=reuse QC
  #072 [Stage 3  ] Stage 3 Bioinformatics Engin | event=local update
  #073 [Stage 3  ] Stage 3 Bioinformatics Engin | event=Split
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #075 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-contrasts
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #077 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['5 split 2']
  #078 [Stage 3  ] Stage 3 Bioinformatics Engin | event=exploratory-boundaries
  #079 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure-discovery
  #080 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['5 split 2', '11']
  #081 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['5 split 1', '13']
  #082 [Stage 3  ] Reviewer LLM                 | event=names, scope=['5 split 2', 'Cluster 15'], HTTP 200 [in=12,302, out=317 tok]
  #083 [Stage 3  ] Reviewer LLM                 | event=names, scope=['Cluster 11', '5 split 1'], HTTP 200 [in=12,087, out=347 tok]
  #084 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #086 [Stage 3  ] Stage 3 Bioinformatics Engin | event=Split
  #087 [Stage 3  ] Stage 3 Bioinformatics Engin | event=recheck
  #088 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-projection
  #089 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-boundary
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #091 [Stage 3  ] Stage 3 Bioinformatics Engin | event=reuse QC
  #092 [Stage 3  ] Stage 3 Bioinformatics Engin | event=local update
  #093 [Stage 3  ] Stage 3 Bioinformatics Engin | event=Split
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #095 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-contrasts
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #097 [Stage 3  ] Stage 3 Bioinformatics Engin | event=exploratory-boundaries
  #098 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure-discovery
  #099 [Stage 3  ] Reviewer LLM                 | event=names, scope=['10 split 2', '10 split 1'], HTTP 200 [in=13,560, out=352 tok]
  #100 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #102 [Stage 3  ] Stage 3 Bioinformatics Engin | event=Split
  #103 [Stage 3  ] Stage 3 Bioinformatics Engin | event=recheck
  #104 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-projection
  #105 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-boundary
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #107 [Stage 3  ] Stage 3 Bioinformatics Engin | event=reuse QC
  #108 [Stage 3  ] Stage 3 Bioinformatics Engin | event=local update
  #109 [Stage 3  ] Stage 3 Bioinformatics Engin | event=Split
  ... (1 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #111 [Stage 3  ] Stage 3 Bioinformatics Engin | event=qc-contrasts
  ... (2 batched LLM request step(s) omitted for brevity; full trace in trajectory.json) ...
  #114 [Stage 3  ] Stage 3 Bioinformatics Engin | event=exploratory-boundaries
  #115 [Stage 3  ] Stage 3 Bioinformatics Engin | event=structure-discovery
  #116 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['11 split 2', '5 split 2']
  #117 [Stage 3  ] Stage 3 Bioinformatics Engin | event=direct measurement, scope=['11 split 1', '5 split 2']
  #118 [Stage 3  ] Reviewer LLM                 | event=names, scope=['5 split 2'], HTTP 200 [in=8,076, out=150 tok]
  #119 [Stage 3  ] Reviewer LLM                 | event=names, scope=['11 split 2', '11 split 1'], HTTP 200 [in=13,443, out=338 tok]
  #120 [Stage 3  ] Stage 3 Bioinformatics Engin | event=member-contrasts
  #121 [Stage 3  ] Stage 3 Bioinformatics Engin | event=member-contrasts
  #122 [Stage 3  ] Reviewer LLM                 | event=members, scope=['10 split 2', '5 split 2'], HTTP 200 [in=3,089, out=239 tok]
  #123 [Stage 3  ] Stage 3 Bioinformatics Engin | event=organ-compatibility-reconciliation
  #124 [Stage 3  ] Stage 3 Bioinformatics Engin | event=unresolved-phenotypes
  #125 [Stage 3  ] Hypothesis Distiller         | Emitted 16 falsifiable unresolved hypotheses covering 8167 cells ({'transitional_continuum': 7, 'proliferation_state_masked': 1, 'member_identity_dispute': 8}).
```

### 1.4 终审细胞簇总表与收敛冻结时抛出的未决/过渡态假设

Stage 3 收敛冻结时的全部 **`19` 个终审细胞簇汇总表**（`scverity tui clusters --output runs/heart` 原始输出）：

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

对于跨谱系连续分化过渡态、有丝分裂周期遮蔽态或在当前测序深度下存在双程序竞争的单细胞，系统在 `runs/heart/analysis/review/unresolved-hypotheses.json` 中自动抛出 **`16` 项可证伪竞争假设（覆盖 `8,167` 个细胞）**，供研究者在 `scVerity TUI` 对话框中结合课题背景裁决：

```text
Schema: SCVERITY_UNRESOLVED_HYPOTHESES_V1 | Total falsifiable hypotheses: 16 | Unresolved cells covered: 8,167

* None [transitional_continuum] clusters=11 split 2,14,2,5 split 1,5 split 2 | cells=2,065
  Biological question: Transitional continuum between pericyte and vascular associated smooth muscle cell within mural cell?
  Measured evidence  : 2065 clean singlets co-express multi-gene pericyte (CL:0000669) and vascular associated smooth muscle cell (CL:0000359) programs at balanced activity within single-cell UMI budget (shared parent mural cell, CL:0008034).
    - : pericyte (CL:0000669) [commit_pole_a] supporting_markers=[RGS5, NOTCH3, KCNJ8, ABCC9, HIGD1B, NDUFA4L2]
    - : vascular associated smooth muscle cell (CL:0000359) [commit_pole_b] supporting_markers=[MYH11, CNN1, PLN, ACTG2, LMOD1, RERGL]
    - : mural cell (CL:0008034) [shared_parent_continuum] supporting_markers=[RGS5, NOTCH3, KCNJ8, ABCC9, MYH11, CNN1]

* None [transitional_continuum] clusters=2,8 | cells=318
  Biological question: Transitional continuum between monocyte and macrophage within mononuclear phagocyte?
  Measured evidence  : 318 clean singlets co-express multi-gene monocyte (CL:0000576) and macrophage (CL:0000235) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
    - : monocyte (CL:0000576) [commit_pole_a] supporting_markers=[CD14, FCN1, S100A8, S100A9, S100A12, VCAN]
    - : macrophage (CL:0000235) [commit_pole_b] supporting_markers=[C1QA, C1QB, C1QC, MRC1, CD163, FOLR2]
    - : mononuclear phagocyte (CL:0000113) [shared_parent_continuum] supporting_markers=[CD14, FCN1, S100A8, S100A9, C1QA, C1QB]

* None [transitional_continuum] clusters=8 | cells=48
  Biological question: Transitional continuum between macrophage and conventional dendritic cell within mononuclear phagocyte?
  Measured evidence  : 48 clean singlets co-express multi-gene macrophage (CL:0000235) and conventional dendritic cell (CL:0000990) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
    - : macrophage (CL:0000235) [commit_pole_a] supporting_markers=[C1QA, C1QB, C1QC, MRC1, CD163, FOLR2]
    - : conventional dendritic cell (CL:0000990) [commit_pole_b] supporting_markers=[CD1C, FCER1A, CLEC10A, CD1E, PKIB]
    - : mononuclear phagocyte (CL:0000113) [shared_parent_continuum] supporting_markers=[C1QA, C1QB, C1QC, MRC1, CD1C, FCER1A]

* None [transitional_continuum] clusters=1,14,2,4,5 split 2,7,9 | cells=1,540
  Biological question: Transitional continuum between endothelial cell of artery and capillary endothelial cell within blood vessel endothelial cell?
  Measured evidence  : 1540 clean singlets co-express multi-gene endothelial cell of artery (CL:1000413) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
    - : endothelial cell of artery (CL:1000413) [commit_pole_a] supporting_markers=[GJA5, SEMA3G, BMX, DKK2, HEY1, FBLN5]
    - : capillary endothelial cell (CL:0002144) [commit_pole_b] supporting_markers=[CA4, RGCC, FCN3, BTNL9, CD36, GPIHBP1]
    - : blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] supporting_markers=[GJA5, SEMA3G, BMX, DKK2, CA4, RGCC]

* None [transitional_continuum] clusters=1,2,5 split 2,7,9 | cells=360
  Biological question: Transitional continuum between vein endothelial cell and capillary endothelial cell within blood vessel endothelial cell?
  Measured evidence  : 360 clean singlets co-express multi-gene vein endothelial cell (CL:0002543) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
    - : vein endothelial cell (CL:0002543) [commit_pole_a] supporting_markers=[ACKR1, SELE, VCAM1, NR2F2, CPE, SELP]
    - : capillary endothelial cell (CL:0002144) [commit_pole_b] supporting_markers=[CA4, RGCC, FCN3, BTNL9, CD36, GPIHBP1]
    - : blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] supporting_markers=[ACKR1, SELE, VCAM1, NR2F2, CA4, RGCC]

* None [transitional_continuum] clusters=11 split 1,11 split 2,2,5 split 2 | cells=451
  Biological question: Transitional continuum between fibroblast and myofibroblast cell within connective tissue cell?
  Measured evidence  : 451 clean singlets co-express multi-gene fibroblast (CL:0000057) and myofibroblast cell (CL:0000186) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).
    - : fibroblast (CL:0000057) [commit_pole_a] supporting_markers=[DCN, LUM, PDGFRA, FBLN1, CFD, GSN]
    - : myofibroblast cell (CL:0000186) [commit_pole_b] supporting_markers=[ACTA2, TAGLN, POSTN, CTHRC1, COL11A1, FAP]
    - : connective tissue cell (CL:0002320) [shared_parent_continuum] supporting_markers=[DCN, LUM, PDGFRA, FBLN1, ACTA2, TAGLN]

* None [transitional_continuum] clusters=13,15,2,3 | cells=651
  Biological question: Transitional continuum between regular atrial cardiac myocyte and ventricular cardiac muscle cell within cardiac muscle cell?
  Measured evidence  : 651 clean singlets co-express multi-gene regular atrial cardiac myocyte (CL:0002129) and ventricular cardiac muscle cell (CL:2000046) programs at balanced activity within single-cell UMI budget (shared parent cardiac muscle cell, CL:0000746).
    - : regular atrial cardiac myocyte (CL:0002129) [commit_pole_a] supporting_markers=[NPPA, MYL7, MYL4, MYH6, NR2F2, TBX5]
    - : ventricular cardiac muscle cell (CL:2000046) [commit_pole_b] supporting_markers=[MYL2, MYH7, MYL3, FHL2, HEY2, IRX4]
    - : cardiac muscle cell (CL:0000746) [shared_parent_continuum] supporting_markers=[NPPA, MYL7, MYL4, MYH6, MYL2, MYH7]
```

### 1.5 系统自主产出的完整文件清单（无需编写任何额外脚本）

单条 `scverity annotate` 命令结束时，输出目录 `runs/heart/` 内由系统自主生成的标准产物如下：

| 产物文件 | 生成主体 | 用途说明 |
| :--- | :--- | :--- |
| `annotated.h5ad` | `scVerity` 自动导出 | 原始整数计数矩阵与原有元数据 **100% 原样保留**，仅在 `adata.obs` 新增 16 列多尺度分簇、三阶段 `CL` 注释与质控指标。 |
| `intake/study.json` | Stage 0 自动生成 | 盲态识别并标准化后的物种、器官、平台与供者/批次列绑定清单。 |
| `analysis/summary.json` | Stage 1 自动生成 | 全部初始聚类簇的跨供者生信证据与 `Analyst` 生物学摘要原文。 |
| `analysis/decision/label-resolution.json` | Stage 2 自动生成 | 簇级与单细胞初始 `Cell Ontology` 判定、推理判词及移交 Stage 3 的待解疑问。 |
| `analysis/review/decision-tree.{json,html}` | Stage 3 自动生成 | 闭环质控、近缘对比、分合簇回环试改与单细胞成员裁决的完整决策树及可交互单文件网页报告。 |
| `analysis/review/unresolved-hypotheses.json` | Stage 3 自动生成 | 结构化可证伪未决/连续过渡态竞争假设清单（支持 `scverity tui` / `scverity hypotheses resolve` 二轮专家裁决）。 |
| `inspection.json` / `trajectory.json` | 收尾自动汇总 | 逐簇三阶段 `judgment_basis` 完整判词链、双路径细胞守恒审计与按时间排序的全链路真实调用轨迹。 |

---

## 第二部分：事后独立检验与参考真值评估（盲态冻结后离线执行）

> **边界说明**：以下检验均在第一部分注释结果**完全冻结落盘之后**离线执行，外部参考表 `reference.tsv` 从未进入 Stage 0–3 的任何推断环节。对于你自己的无真值新数据集，`scverity check` 会自动完成无真值完整性校验，而 `scverity score` 仅用于具有独立参考标签的方法学评测。

### 2.1 双路径细胞集合守恒与请求账本离线审计（`scverity check`）

```bash
scverity check --analysis runs/heart/analysis \
  --ledger runs/heart/config/budget/budget.json \
  --output runs/heart/check
```

实测双路径独立对账结果（工作细胞 **`25,832`**，保留 **`25,832`**，删除 **`0`**，全部 6 项独立矩阵与决策计数偏差均为 **`0`**）：

```json
{
  "status": "verified",
  "total_discrepancies": 0,
  "checks": [
    {
      "name": "input_axis_cells",
      "path_a": 25832,
      "path_b": 25832,
      "discrepancy": 0
    },
    {
      "name": "working_axis_cells",
      "path_a": 25832,
      "path_b": 25832,
      "discrepancy": 0
    },
    {
      "name": "retained_and_deleted_cells",
      "path_a": [
        25832,
        0
      ],
      "path_b": [
        25832,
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

### 2.2 冻结后 `Cell Ontology` 有向 `is_a` 层级评估（`scverity score`）

```bash
scverity score --analysis runs/heart/analysis \
  --reference .scverity-runtime/data/cohorts/heart/reference.tsv \
  --output runs/heart/evaluation/scores.json
```

```{figure} ../_static/figures/case3_heart_overview.png
:name: fig-zh-case3-overview
:width: 100%
:align: center

案例三（人类心脏跨平台队列，25,832 细胞，`10x 3' v3` + `Smart-seq2`）事后核验总览：（左）Stage 3 终审注释 UMAP；（中）线粒体 UMI 占比与细胞核检出基因复杂度分布（虚线右侧高线粒体心肌细胞具完整核基因复杂度并获 100% 保留）；（右）冻结后沿 `cl.obo` `is_a` 层级的三阶段单调递进（ACC `23.06% → 45.34% → 46.33%`，Macro-F1 `65.10% → 66.98% → 70.10%`）。
```

实测三阶段逐类 `Cell Ontology` `is_a` 评测明细（源自 `runs/heart/evaluation/scores.json`）：

```text
Stage-by-stage Cell Ontology is_a directional progression (post-freeze offline evaluation):
  scManifold Prior  : ACC =  23.06% | Macro-F1 =  65.10% | EXACT=4,293, REFINEMENT=1,665, OVER_GENERAL=1,697, WRONG=18,177
  Stage 2 Tentative : ACC =  45.34% | Macro-F1 =  66.98% | EXACT=4,651, REFINEMENT=7,060, OVER_GENERAL=1,254, WRONG=12,867
  Stage 3 Final     : ACC =  46.33% | Macro-F1 =  70.10% | EXACT=6,373, REFINEMENT=5,595, OVER_GENERAL=3, WRONG=13,861

Per-class F1 progression across appearing ground-truth classes:
  Truth CL    Canonical Name                       Support  Prior F1  Stage2 F1  Stage3 F1     TP / FP / FN
  ---------------------------------------------------------------------------------------------------------
  CL:0010008  cardiac endothelial cell              10,092      0.1%      71.6%      60.5%      4379/0/5713
  CL:0002129  regular atrial cardiac myocyte         5,816      0.0%       1.1%      29.9%    1107/491/4709
  CL:2000046  ventricular cardiac muscle cell        2,599      0.0%      22.0%      27.5%     506/575/2093
  CL:0000669  pericyte                               2,029     85.7%      85.9%      86.3%      1986/586/43
  CL:0002548  fibroblast of cardiac tissue           1,947     97.9%      98.0%      96.3%      1914/115/33
  CL:0000192  smooth muscle cell                     1,517     68.2%      68.2%      67.4%        773/4/744
  CL:0000235  macrophage                               691     78.2%      45.1%      79.0%       462/17/229
  CL:0000625  CD8-positive, alpha-beta T cell          308     67.5%      70.6%      70.3%        167/0/141
  CL:0000077  mesothelial cell                         156     86.7%      86.7%      82.2%        134/36/22
  CL:0000232  erythrocyte                              143     88.8%      88.8%      88.8%         119/6/24
  CL:0000775  neutrophil                               140     92.7%      66.2%      84.1%         138/50/2
  CL:0000576  monocyte                                 124     54.1%      56.6%      55.0%          47/0/77
  CL:0000097  mast cell                                  3     75.0%      75.0%      75.0%            3/2/0
  CL:0000786  plasma cell                                3     80.0%      80.0%      80.0%            2/0/1
  CL:0000233  platelet                                   1    100.0%     100.0%     100.0%            1/0/0
```

> **关于 `Cell Ontology` 血管正交轴的说明**：在官方 `cl.obo` 中，`cardiac endothelial cell (CL:0010008)` 仅包含心内膜（`CL:0002350`）、冠状动脉内皮（`CL:2000018`）与瓣膜内皮（`CL:4030033`），未定义“心脏毛细血管内皮”或“心脏静脉内皮”交叉词条；因此系统基于 `CA4/RGCC/CD36` 与 `ACKR1` 真实识别出的毛细血管内皮（`CL:0002144`）与静脉内皮（`CL:0002543`）在严格 `is_a` 评分下相对于器官轴 `CL:0010008` 计为跨分支差异。`scVerity` 坚持输出真实血管床生物学亚型而不做任何特定参考表迎合改写。

---

## 第三部分：与用户下游生信分析的职责边界

`scVerity` 系统自主运行的边界止于导出准确、可追溯且保留原始整数 UMI 计数的 `annotated.h5ad` 与质控/假设账本。以下工作属于**研究者在拿到 `annotated.h5ad` 之后根据具体课题需求开展的下游生信分析**（已单独归纳于 **[第四部分：下游 Scanpy 子集筛选与供者伪批量构建](../tutorials/06_custom_h5ad_and_scanpy.ipynb)**，不混入系统自主流程）：

1. 按课题阈值筛选特定确认状态（`annotation_status == "confirmed"`）或特定 `DecontX` 环境 RNA 上限的细胞子集；
2. 在 `Scanpy` / `Seurat` 中针对特定目标亚群自定义配色绘制论文发表级 UMAP、小提琴图或轨迹拟时序分析；
3. 按 `供者 × 终审细胞类型` 聚合原始整数伪批量矩阵（可调用辅助子命令 `scverity pseudobulk` 或 `Scanpy`/`pandas`），开展疾病组 vs 健康对照组的下游差异表达建模。
