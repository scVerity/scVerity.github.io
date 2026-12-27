# 案例一：Baron 成人胰岛（高分泌背景渗漏与超稀有细胞召回）

本案例代表单细胞注释中经典的**高丰度分泌型环境游离 RNA 渗漏 + 超稀有细胞（`< 0.2%`）召回**场景。输入为 Baron *et al.* 人类成人胰岛数据集（`8,569` 个细胞 × `20,125` 个基因，4 名供者、12 个 `inDrop` 子文库）：外分泌腺泡（`PRSS1/CTRB1/2`）与胰岛 $\beta$ 细胞（`INS`）释放的背景游离 RNA 广泛渗入其他液滴，而施万细胞（`Schwann cell`, `CL:0002573`，全队列仅 13 个真值细胞）与胰岛 $\varepsilon$ 细胞（`pancreatic epsilon cell`, `CL:0005019`，仅 18 个真值细胞）嵌于邻近间质或内分泌大簇内。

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
scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 16 \
  --output runs/baron
```

全流程墙钟耗时 **`277.3 s`（`4.62 min`）**，下面按真实执行顺序展示系统内部每一步是如何由定量生信测量与 AI 摘要闭环走通的。

### 1.1 Stage 0：`Intake Agent` 盲态 `.h5ad` 解析与标准化 `study.json`

系统在不读取任何作者细胞类型标签（`author_labels_read = False`）的前提下，扫描计数矩阵非负整数层、基因标识符（自动完成 Ensembl $\to$ HGNC 映射）、实质细胞多基因共表达锚点以及 `.obs` 列嵌套层级，`Intake Agent` 给出的原始推断依据如下：

```text
[Stage 0 · Intake Agent Reasoning (DeepSeek-V4.1-Flash, 2.704s)]
  • 组织器官推断依据 (organ_reason)   : Parenchymal co-expression anchors INS, GCG, SST, PPY, PRSS1, CPA1 detected in 84.4% of cells — canonical pancreatic islet (INS/GCG/SST/PPY) and exocrine acinar (PRSS1/CPA1/CTRB1/CTRB2/CELA3A/PLA2G1B/CLPS/REG1A) transcripts dominate top expr
  • 测序平台推断依据 (platform_reason): No assay/chemistry metadata (uns_scalars empty), no ERCC spike-in signal, barcodes are anonymized Bar-on style 'human1_lib1.final_cell_0001' identifiers rather than 10x GEM barcode grammar; only a single 'panel' level ('Released gene panel'
  • 实验设计列推断 (columns_reason)   : donor (4 levels: human1-human4) matches subjects; sample (4 levels, same labels, one per donor) is the biological specimen/biopsy; author_batch (12 levels, nested finer-in-coarser within sample and donor, values like human3_lib1) is a techn
```

自动落盘的标准 `runs/baron/intake/study.json`：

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

### 1.2 Stage 1 $\to$ Stage 2 $\to$ Stage 3：AI 生物学摘要与判词如何一步步走通（完整不截断实录）

在 Stage 1 中，系统基于**核转录组（`non-MT`）总 UMI** 拟合 `SCTransform v2`（`2,000` 个批次一致高变基因中 `MT-*` 数量实测为 **`0`**），自动执行批次整合过校正守卫评估（`batch_variable="donor"` $\to$ `decision="retained_baseline_overcorrection_guard"`, `baseline_local_tv=0.6127`），选定初始 **`13` 个 Leiden 聚类簇**，并在原始整数计数上完成 `COSG` 特异标志物与跨供者配对 `edgeR-QLF` / `fgsea` 差异统计。

随后，**同一聚类簇（及局部拆分子簇）依次流经 `Analyst`（Stage 1 统计摘要）、`Decision`（Stage 2 暂定本体判定与疑问移交）与 `Reviewer`（Stage 3 质控核查、分合簇回环试改与单细胞成员裁决）**。以下为本案例代表性焦点簇的**完整不截断三阶段推理链原文**（直接提取自 `runs/baron/inspection.json`）：

#### 焦点簇 `0`（`1,170` 个细胞 · 覆盖 `4` 名供者 · 初始来源簇 `{'0': 1170}`）

- **系统实测定量指标**：Top `COSG` 特异标志物 = `CTRB2, CTRB1, PRSS2, PRSS1, SPINK1, REG1A, CPA2, PLA2G1B`；`scManifold` Top 先验分布 = `pancreatic acinar cell (CL:0002064: 1111 top-1); pancreatic ductal cell (CL:0002079: 29 top-1); type B pancreatic cell (CL:0000169: 18 top-1)`；批次内 `3-MAD` 离群 = 低 RNA `2` / 高线粒体 `0`；`DecontX` 环境 RNA 中位数 = `0.007`（P90 = `0.11367`）；`scDblFinder` 双细胞中位分值 = `0.06952`（自动标记 = `0`）。

```text
[Stage 1 · Analyst 跨供者证据摘要原文 (origin=0)]
  • 主假设 (Primary hypothesis)   : pancreatic acinar cell
  • 竞争备选 (Competing option)   : pancreatic ductal cell
  • 生物学统计摘要 (Interpretation): Is the dominant enzyme-RNA state acinar or ductal? Direct RNA favors acinar-only over ductal-only against cluster 6 in four donors (+70.0 vs −57.7 pp), supported by six acinar-specific markers in 4/4 donors; however, 116/1,170 barcodes meet both patterns, 784/1,170 detect ductal keratins, and acinar enzyme RNA co-detects with ductal RNA in 766/1,170, so the keratin state is not exclusive. Quality and stress do not explain the split: differential detection persists at UMI and gene cutoffs, and 1,149/1,149 stressed cells retain stress-disjoint lineage RNA. MYC transcription is higher, while beta-cell genes are lower in exploratory pseudobulk; these are state contrasts, not lineage. Same-RNA reference agrees for very few ductal calls but does not replicate the local RNA.

[Stage 2 · Decision 初始判定与疑问移交原文]
  • 暂定本体身份 (Tentative CL)   : pancreatic acinar cell (CL:0002064) | 状态: RNA patterns: pancreatic acinar cell (CPA1 or PRSS1 with CTRB2 or AMY2A) vs pancreatic ductal cell (KRT19 with CFTR or SOX9). Within this cluster (1,170 barcodes jointly assayed): pancreatic acinar cell only 1,034; pancreatic ductal cell only 14; both 116; neither 6. Versus cluster 6 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: pancreatic acinar cell only 1,034/1,170 vs 51/887, equal-donor +70.0 pp (of 4 donors: 4 higher, 0 lower, 0 tied); pancreatic ductal cell only 14/1,170 vs 504/887, equal-donor -57.7 pp (of 4 donors: 0 higher, 4 lower, 0 tied); both 116/1,170 vs 88/887; neither 6/1,170 vs 244/887. Cosine-specificity and detection-rate markers (1,170 cluster vs 7,399 remainder cells; 4 paired donors): CPA2 (COSG 0.92, 96% vs 4% cells, log2FC +6.9, 4/4 donors), CTRB1 (COSG 0.91, 99% vs 20% cells, log2FC +7.5, 4/4 donors), PRSS1 (COSG 0.90, 98% vs 17% cells, log2FC +7.5, 4/4 donors), CELA3B (COSG 0.90, 94% vs 10% cells, log2FC +7.5, 4/4 donors), KLK1 (COSG 0.90, 91% vs 2% cells, log2FC +6.0, 4/4 donors), PLA2G1B (COSG 0.90, 95% vs 12% cells, log2FC +7.3, 4/4 donors).
  • 保留竞争备选 (Alternative)    : CL:0002079
  • 引用证据编号 (Evidence basis) : ['Direct RNA identity patterns', 'Specific markers']
  • 初判推理判词 (Model rationale): Acinar-only RNA dominates ductal-only in all four donors (+70.0 pp) with six acinar-specific markers higher in 4/4 donors, whereas ductal keratin/co-detection is shared and does not support a ductal identity.

[Stage 3 · Reviewer 终审闭环裁决与单细胞成员改判原文]
  • 终审簇级身份 (Final CL)       : pancreatic acinar cell (CL:0002064) | 复核状态: confirmed (retained)
  • 引用复核证据 (Review basis)   : ['Direct RNA identity patterns', 'Specific markers', 'Reviewer measurement: Within-lineage sibling expression (cluster 6 versus cluster 1)']
  • 终审命名判词 (Final rationale): Acinar enzyme RNA dominates ductal RNA in every donor (1,034/1,170 acinar-only versus 14/1,170 ductal-only; +70.0 pp versus cluster 6), supported by six acinar-specific markers higher in 4/4 donors. Ductal RNA and the 86 dual-positive barcodes are mostly outside QC tails, but mixed capture versus ambient RNA versus a transient acinar-ductal state remains unresolved; minor PP/type B and non-acinar calls do not overturn the dominant acinar lineage.
  • 簇内单细胞成员逐支裁决 (Within-cluster member adjudications):
      [1] target=pancreatic ductal cell (CL:0002079) | cells=50 | verdict=change
          option=Pair 2
          reason=Pancreatic ductal cell is favored over tracheal goblet cell by KRT19 100% vs 12%, KRT7 87% vs 10%, TACSTD2 and SOX9 enrichment, with 4/4 donors and 46/46 proposal controls.
```

#### 焦点簇 `4`（`466` 个细胞 · 覆盖 `4` 名供者 · 初始来源簇 `{'4': 466}`）

- **系统实测定量指标**：Top `COSG` 特异标志物 = `COL6A2, IGFBP4, C11orf96, PDGFRB, SPARC, BGN, COL6A1, IFITM3`；`scManifold` Top 先验分布 = `pancreatic stellate cell (CL:0002410: 363 top-1); kidney interstitial fibroblast (CL:1000692: 7 top-1); fibroblast of lung (CL:0002553: 3 top-1)`；批次内 `3-MAD` 离群 = 低 RNA `2` / 高线粒体 `0`；`DecontX` 环境 RNA 中位数 = `0.01492`（P90 = `0.11234`）；`scDblFinder` 双细胞中位分值 = `0.04528`（自动标记 = `0`）。

```text
[Stage 1 · Analyst 跨供者证据摘要原文 (origin=4)]
  • 主假设 (Primary hypothesis)   : pancreatic stellate cell
  • 竞争备选 (Competing option)   : pericyte
  • 生物学统计摘要 (Interpretation): Is this an activated stellate/fibroblast state or a pericyte? Direct RNA is split: 91 barcodes are stellate-only, 94 pericyte-only, 35 both, and 246 neither, and no matched RNA comparator is reported. The extracellular-matrix fibroblast program is nevertheless detected in 368/466 and the stellate/PDGFRB/COL6A2/BGN/COL3A1 program is higher in 4/4 donors; the smooth-muscle alternative also recurs. Immediate-early RNA is common but 439/461 stressed cells retain stress-disjoint lineage RNA. Exploratory pseudobulk shows higher PDGFRB and LUM, lower PRSS1 and CTRB2, and higher EMT in 4/4 donors. Same-RNA reference calls 363 stellate and 56 pericyte; that agreement is not independent.

[Stage 2 · Decision 初始判定与疑问移交原文]
  • 暂定本体身份 (Tentative CL)   : pancreatic stellate cell (CL:0002410) | 状态: Cosine-specificity and detection-rate markers (466 cluster vs 8,103 remainder cells; 4 paired donors): PDGFRB (COSG 0.89, 89% vs 1% cells, log2FC +6.8, 4/4 donors), COL6A2 (COSG 0.86, 94% vs 4% cells, log2FC +6.8, 4/4 donors), BGN (COSG 0.86, 89% vs 3% cells, log2FC +7.4, 4/4 donors), COL3A1 (COSG 0.84, 82% vs 1% cells, log2FC +8.1, 4/4 donors), COL1A2 (COSG 0.82, 82% vs 1% cells, log2FC +7.9, 4/4 donors), CYGB (COSG 0.79, 75% vs 1% cells, log2FC +6.5, 4/4 donors). Immediate early response RNA (FOS, JUN, JUNB): 380/466 assayed cells (detected in a majority). Extracellular matrix fibroblast RNA (COL1A1, COL1A2, DCN): 368/466 assayed cells (detected in a majority).
  • 保留竞争备选 (Alternative)    : CL:0000669
  • 引用证据编号 (Evidence basis) : ['Specific markers', 'Programs']
  • 初判推理判词 (Model rationale): PDGFRB, COL6A2, BGN, COL3A1, COL1A2 and CYGB are higher in 4/4 donors with an ECM-fibroblast program in 368/466 cells, while the stellate-only versus pericyte-only RNA split (91 vs 94) and shared PDGFRB prevent a fully exclusive call.

[Stage 3 · Reviewer 终审闭环裁决与单细胞成员改判原文]
  • 终审簇级身份 (Final CL)       : pancreatic stellate cell (CL:0002410) | 复核状态: confirmed (retained)
  • 引用复核证据 (Review basis)   : ['Specific markers', 'Developmental and subtype markers', 'Programs']
  • 终审命名判词 (Final rationale): PDGFRB/COL6A2/BGN/COL3A1/COL1A2/CYGB are higher in 4/4 donors, the ECM-fibroblast program is in 368/466 cells, and the pancreatic stellate marker pattern (335/466) exceeds pericyte (87/466) and fibroblast (273/466). The 94 pericyte-only and 35 both/neither ambiguity, plus 248 fibroblast–vascular co-detections and DecontX loss, leaves a mural/pericyte subpopulation or ambient/mixed capture unresolved rather than challenging the stellate identity.
  • 簇内单细胞成员逐支裁决 (Within-cluster member adjudications):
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

#### 焦点簇 `6`（`1,733` 个细胞 · 覆盖 `4` 名供者 · 初始来源簇 `{'6': 1733}`）

- **系统实测定量指标**：Top `COSG` 特异标志物 = `GCG, GC, CLU, IRX2, TMEM176B, MUC13, TM4SF4, TMEM176A`；`scManifold` Top 先验分布 = `pancreatic A cell (CL:0000171: 1706 top-1); type B pancreatic cell (CL:0000169: 23 top-1); pancreatic D cell (CL:0000173: 4 top-1)`；批次内 `3-MAD` 离群 = 低 RNA `4` / 高线粒体 `0`；`DecontX` 环境 RNA 中位数 = `0.01142`（P90 = `0.05734`）；`scDblFinder` 双细胞中位分值 = `0.06996`（自动标记 = `0`）。

```text
[Stage 1 · Analyst 跨供者证据摘要原文 (origin=6)]
  • 主假设 (Primary hypothesis)   : pancreatic alpha cell
  • 竞争备选 (Competing option)   : pancreatic beta cell
  • 生物学统计摘要 (Interpretation): Is this alpha-dominant or beta-dominant? Direct RNA favors alpha-only over beta-only against cluster 2 in four donors (+37.9 vs −39.2 pp), and 1,725/1,733 detect alpha RNA; GCG is higher in 4/4 donors. However, 453/1,733 barcodes meet both alpha and beta patterns and 405/1,733 meet neither, leaving a beta-RNA minority and unresolved cells. Against cluster 12, alpha RNA is shared, heat-shock RNA is 9.3 pp lower here, and PP-cell RNA is 6.7 pp higher in the one matched donor; within-batch RNA shows higher PAX6 and PPY but lower GCG and TTR, so the PP shift is state-level, not a lineage switch. Stress and depth do not explain the alpha excess. Same-RNA reference agrees (1,706 A calls), which is not independent replication.

[Stage 2 · Decision 初始判定与疑问移交原文]
  • 暂定本体身份 (Tentative CL)   : pancreatic A cell (CL:0000171) | 状态: RNA patterns: pancreatic beta cell (INS with IAPP or PDX1) vs pancreatic alpha cell (GCG with ARX or MAFB). Within this cluster (1,733 barcodes jointly assayed): pancreatic beta cell only 143; pancreatic alpha cell only 732; both 453; neither 405. Versus cluster 2 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: pancreatic beta cell only 143/1,733 vs 657/1,577, equal-donor -39.2 pp (of 4 donors: 0 higher, 4 lower, 0 tied); pancreatic alpha cell only 732/1,733 vs 6/1,577, equal-donor +37.9 pp (of 4 donors: 4 higher, 0 lower, 0 tied); both 453/1,733 vs 896/1,577; neither 405/1,733 vs 18/1,577. Pancreatic alpha-cell RNA (GCG, ARX, TTR): 1,725/1,733 assayed cells (detected in a majority). Pancreatic beta-cell RNA (INS, IAPP, PCSK1): 309/1,733 assayed cells (detected in a minority).
  • 保留竞争备选 (Alternative)    : CL:0000169
  • 引用证据编号 (Evidence basis) : ['Direct RNA identity patterns', 'Programs']
  • 初判推理判词 (Model rationale): Alpha-only RNA exceeds beta-only in all four donors (+37.9 vs −39.2 pp) and alpha RNA is detected in 1,725/1,733 cells while beta RNA is detected in only 309/1,733, supporting pancreatic A cell over type B pancreatic cell.

[Stage 3 · Reviewer 终审闭环裁决与单细胞成员改判原文]
  • 终审簇级身份 (Final CL)       : pancreatic A cell (CL:0000171) | 复核状态: confirmed (retained)
  • 引用复核证据 (Review basis)   : ['Direct RNA identity patterns', 'Programs', 'Ambient RNA challenge']
  • 终审命名判词 (Final rationale): Alpha-only RNA exceeds beta-only RNA across all four donors (+37.9 versus −39.2 pp), and GCG/GC/MAFB are supported across donors; alpha RNA is detected in 1,725/1,733 cells. The 331 acinar co-detections disappear after DecontX, so the beta/acinar signal is ambient or low-level co-detection rather than the dominant lineage.
  • 簇内单细胞成员逐支裁决 (Within-cluster member adjudications):
      [1] target=pancreatic epsilon cell (CL:0005019) | cells=3 | verdict=change
          option=Pair 18
          reason=Pancreatic epsilon cell is favored over pancreatic D cell by GHRL 100% vs 4% and ISL1/NEUROD1 67% versus 61–64%, with 1/1 donor; the D-cell markers are not discriminating.
      [2] target=pancreatic epsilon cell (CL:0005019) | cells=12 | verdict=change
          option=Pair 7
          reason=Pancreatic epsilon cell is favored over pancreatic A cell by GHRL 100% vs 3% and NEUROD1 88% vs 66%, with 4/4 donor support; the A-cell identity remains the rival.
```

#### 焦点簇 `7`（`259` 个细胞 · 覆盖 `4` 名供者 · 初始来源簇 `{'7': 259}`）

- **系统实测定量指标**：Top `COSG` 特异标志物 = `PPY, DPYSL3, PRSS23, PLEKHB1, PPY2P, AQP3, TUBB2A, CHRM3`；`scManifold` Top 先验分布 = `pancreatic A cell (CL:0000171: 171 top-1); pancreatic D cell (CL:0000173: 46 top-1); type B pancreatic cell (CL:0000169: 42 top-1)`；批次内 `3-MAD` 离群 = 低 RNA `1` / 高线粒体 `0`；`DecontX` 环境 RNA 中位数 = `0.02009`（P90 = `0.06596`）；`scDblFinder` 双细胞中位分值 = `0.06853`（自动标记 = `0`）。

```text
[Stage 1 · Analyst 跨供者证据摘要原文 (origin=7)]
  • 主假设 (Primary hypothesis)   : pancreatic PP cell
  • 竞争备选 (Competing option)   : pancreatic alpha cell
  • 生物学统计摘要 (Interpretation): Is this PP-cell or alpha-cell identity? Direct RNA favors PP-only over alpha-only against cluster 7 in four donors (+59.4 vs −52.0 pp), and PPY is marker-level and higher in 4/4 donors. However, 106/259 barcodes meet both PP and alpha patterns, 74/259 co-detect alpha and beta RNA, and the PP program is detected in all 259; a same-RNA reference subgroup of 95 callable barcodes has exclusive PP patterns but was called alpha, so reference disagreement is substantial. Stress and low depth do not appear to erase lineage RNA, since 256/256 stressed cells retain stress-disjoint lineage RNA, though most cluster cells are shallow. Exploratory pseudobulk shows higher PPY and ARX but lower INS and IAPP; EMT is lower. Same-RNA reference mostly calls alpha (171) and D (46), not PP; this is not independent replication, and the PP subgroup remains a transcriptomic hypothesis.

[Stage 2 · Decision 初始判定与疑问移交原文]
  • 暂定本体身份 (Tentative CL)   : pancreatic PP cell (CL:0002275) | 状态: RNA patterns: pancreatic alpha cell (GCG with ARX or MAFB) vs pancreatic PP cell (PPY with PAX6 or TM4SF4 or TTR). Within this cluster (259 barcodes jointly assayed): pancreatic alpha cell only 0; pancreatic PP cell only 153; both 106; neither 0. Versus cluster 7 (matched RNA rival; donor/panel matched; capture unverified; 4 matched donors), pooled counts here vs comparator and effects here minus comparator: pancreatic alpha cell only 0/259 vs 915/1,733, equal-donor -52.0 pp (of 4 donors: 0 higher, 4 lower, 0 tied); pancreatic PP cell only 153/259 vs 104/1,733, equal-donor +59.4 pp (of 4 donors: 4 higher, 0 lower, 0 tied); both 106/259 vs 270/1,733; neither 0/259 vs 444/1,733. 95/171 callable barcodes in the same-RNA reference competition carry the exclusive pancreatic PP cell pattern. Within those calls, the same-barcode detection favors this pattern in 4 donors, the rival in 0, with 0 mixed or tied. Reference labels on the proposed members include pancreatic A cell 95. This subgroup is a transcriptomic hypothesis; the rest of the cluster is a separate decision.
  • 保留竞争备选 (Alternative)    : CL:0000171
  • 引用证据编号 (Evidence basis) : ['Direct RNA identity patterns', 'RNA-supported pancreatic PP cell members']
  • 初判推理判词 (Model rationale): PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors and the exclusive PP subgroup favors PP in 4 donors versus 0 for the rival, although reference labels mostly call alpha and 106/259 co-detect both patterns.

[Stage 3 · Reviewer 终审闭环裁决与单细胞成员改判原文]
  • 终审簇级身份 (Final CL)       : pancreatic PP cell (CL:0002275) | 复核状态: confirmed (retained)
  • 引用复核证据 (Review basis)   : ['Direct RNA identity patterns', 'RNA-supported pancreatic PP cell members', 'Specific markers']
  • 终审命名判词 (Final rationale): PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors, and 243/259 cells show the PP-cell marker pattern despite reference labels favoring alpha. Alpha/beta co-detection in 74/259 barcodes and 15 donor-replicated unique genes leave rare transitional-state versus mixed-capture origin open, but pancreatic PP-cell identity is supported.
  • 簇内单细胞成员逐支裁决 (Within-cluster member adjudications):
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

### 1.3 全链路真实调用轨迹（`trajectory.json`）与闭环分合簇回环

系统自动生成的 `runs/baron/trajectory.json`（终端执行 `scverity tui trajectory --output runs/baron` 可随时查阅）按真实执行序号记录了从 Stage 0 准入、`scManifold` 先验投影、Stage 1–3 R/Python 生信工具调用、局部 `Split/Merge` 试改到每一笔 `HTTP 200` 请求的完整轨迹与 Token 账本：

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

### 1.4 终审细胞簇总表与收敛冻结时抛出的未决/过渡态假设

Stage 3 收敛冻结时的全部 **`13` 个终审细胞簇汇总表**（`scverity tui clusters --output runs/baron` 原始输出）：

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

对于跨谱系连续分化过渡态、有丝分裂周期遮蔽态或在当前测序深度下存在双程序竞争的单细胞，系统在 `runs/baron/analysis/review/unresolved-hypotheses.json` 中自动抛出 **`5` 项可证伪竞争假设（覆盖 `209` 个细胞）**，供研究者在 `scVerity TUI` 对话框中结合课题背景裁决：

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

### 1.5 系统自主产出的完整文件清单（无需编写任何额外脚本）

单条 `scverity annotate` 命令结束时，输出目录 `runs/baron/` 内由系统自主生成的标准产物如下：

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
scverity check --analysis runs/baron/analysis \
  --ledger runs/baron/config/budget/budget.json \
  --output runs/baron/check
```

实测双路径独立对账结果（工作细胞 **`8,569`**，保留 **`8,569`**，删除 **`0`**，全部 6 项独立矩阵与决策计数偏差均为 **`0`**）：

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

### 2.2 冻结后 `Cell Ontology` 有向 `is_a` 层级评估（`scverity score`）

```bash
scverity score --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/evaluation/scores.json
```

```{figure} ../_static/figures/case1_baron_overview.png
:name: fig-zh-case1-overview
:width: 100%
:align: center

案例一（Baron 成人胰岛，8,569 细胞）事后核验与三阶段评测总览：（左）Stage 3 终审注释 UMAP；（中）内分泌、外分泌与超稀有施万/ε 细胞标志基因气泡图；（右）冻结后沿 `cl.obo` `is_a` 层级的三阶段递进（ACC `90.42% → 91.50% → 95.19%`，Macro-F1 `68.74% → 73.02% → 92.69%`）。
```

实测三阶段逐类 `Cell Ontology` `is_a` 评测明细（源自 `runs/baron/evaluation/scores.json`）：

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

## 第三部分：与用户下游生信分析的职责边界

`scVerity` 系统自主运行的边界止于导出准确、可追溯且保留原始整数 UMI 计数的 `annotated.h5ad` 与质控/假设账本。以下工作属于**研究者在拿到 `annotated.h5ad` 之后根据具体课题需求开展的下游生信分析**（已单独归纳于 **[第四部分：下游 Scanpy 子集筛选与供者伪批量构建](../tutorials/06_custom_h5ad_and_scanpy.ipynb)**，不混入系统自主流程）：

1. 按课题阈值筛选特定确认状态（`annotation_status == "confirmed"`）或特定 `DecontX` 环境 RNA 上限的细胞子集；
2. 在 `Scanpy` / `Seurat` 中针对特定目标亚群自定义配色绘制论文发表级 UMAP、小提琴图或轨迹拟时序分析；
3. 按 `供者 × 终审细胞类型` 聚合原始整数伪批量矩阵（可调用辅助子命令 `scverity pseudobulk` 或 `Scanpy`/`pandas`），开展疾病组 vs 健康对照组的下游差异表达建模。
