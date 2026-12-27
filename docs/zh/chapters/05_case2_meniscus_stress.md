# 案例二：关节半月板 — 酶解应激去混杂、闭环拆簇与过渡态识别

致密结缔组织在制备单细胞悬液时需要长时间胶原酶消化。在人类膝关节半月板数据集（Fu *et al.*, *eLife* 2022，`34,962` 个细胞）中，**超过 85% 的细胞出现强烈的即刻早期（`FOS/JUN`）与热休克（`HSPA1A`）应激反应**，且预训练参考模型词表中没有原生软骨类别（初始先验准确率仅 `12.4%`）；此外，组织内还客观存在大量周细胞–血管平滑肌连续过渡群体（原作者标为 `PCL.1/2`）与单核–巨噬混合群。

---

## 1. 启动注释与运行过程逐步拆解

准备好 `.h5ad` 文件后，只需在终端运行一条命令（若希望边看进度边在对话框中交互，在末尾加上 `-i` 即可）：

```bash
scverity annotate .scverity-runtime/data/cohorts/meniscus/input.h5ad \
  --cluster-workers 16 \
  --output runs/meniscus
```

全流程耗时 **9.6 分钟**（共处理 **34,962** 个细胞）。下面顺着系统的实际执行顺序，看看它在后台依次做了什么。

### 第一步：识别计数矩阵与实验设计（Stage 0）

读入 `.h5ad` 后，`Intake Agent` 会先定位未经 `log1p` 变换的原始整数计数层，检查基因名（若为 `ENSG...` 编号会自动转为标准基因符号），并根据实质细胞特征基因与 `.obs` 元数据列自动识别组织类型、测序平台与供者/批次列：

| 自动识别项 | 识别结果 | 判断依据简述 |
| :--- | :--- | :--- |
| **物种与组织** | `human` / **`cartilage tissue, fibrocartilage, synovial membrane`** | Parenchymal co-expression anchors COL2A1, ACAN, COMP, PRG4, CHAD, FMOD (chondrocyte/cartilage matrix) in 46% of cells plus dominant fibroblast matrix transcripts COL1A1/COL1A2/COL3A1, DCN, LUM, FN1, SPARC, COMP, MGP — unambiguous articular  |
| **测序平台** | **`unspecified single-cell RNA-seq`** | Barcodes are generic anonymized IDs (r000000...), uns_scalars empty, no assay/chemistry column, and 13 MT genes with raw integer counts does not allow discriminating among droplet chemistries; no ERCC/chemistry metadata present. |
| **实验设计列** | `donor=donor_id`, `batch=None` | donor_id (8 levels) is the biological subject and sample_id (12 levels) is the specimen nested within donor (finer sample_id in coarser donor_id); no physical capture/run column, no panel chemistry column, no separate author batch column, a |

:::{dropdown} 点击查看自动生成的完整 intake/study.json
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

### 第二步：从初始分簇到三阶段闭环定名（Stages 1–3）

进入主流程后，系统先基于细胞核转录组（`non-MT`）文库深度完成 `SCTransform v2` 建模与多尺度 Leiden 聚类（初始划分为 **10 个簇**，其中 `2,000` 个高变基因内线粒体基因数为 `0`），再结合 `scManifold` 参考先验与跨供者 `COSG` / `edgeR-QLF` 差异统计推进三阶段推理，最终收敛为 **11 个细胞簇**。

```{figure} ../_static/figures/case2_meniscus_inrun.png
:name: fig-zh-meniscus-inrun
:width: 100%
:align: center

关节半月板三阶段运行演进图：（A）Stage 1 初始 10 个簇与参考先验 UMAP（软骨群因词表未覆盖全部落入异位成纤维先验，左上髓系簇 `C7` 混有树突状细胞与巨噬细胞）；（B）Stage 3 终审注释 UMAP（软骨谱系全面找回，`C7` 闭环拆出 `CD1c+ cDC2`，血管壁连续过渡群标为 `unresolved`）；（C）高应激（`FOS/HSPA1A`）背景下内源软骨基质（`COMP/ACAN/PRG4`）与 `C1QA`/`CD1C` 拆簇标志物表达谱。
```

**读图要点**：观察图 **C** 可以发现，几乎所有细胞簇都高表达解离应激基因 `FOS` 与 `HSPA1A`（第 4–5 列橙色圆点）——如果因为高应激而删细胞，整套数据会损失大半；而剥离应激基因干扰后，软骨细胞完整保留了 `COMP/ACAN/PRG4` 基质程序（第 1–3 列），左上髓系簇 `C7` 也清晰分离出 `C1QA+` 巨噬细胞与 `CD1C+` 树突状细胞。

下面挑选本案例最具代表性的细胞簇，结合系统的真实统计摘要看看它是如何一步步排除干扰并做出判断的：

#### 簇 `0`（8,137 个细胞 · 8 名供者）

**参考模型里没有软骨类、细胞又高度应激时怎么找回真实身份？** 在簇 `0`（`8,137` 个细胞）中，预训练先验给出了“心脏/肺成纤维细胞”。Stage 1 用 `UCell` 量化应激负荷后确认内源谱系转录本并未丢失，并在 8/8 名供者中检出排他性的软骨基质共表达（`7,053 / 8,137` 个细胞），Stage 2 遂覆写先验定为**软骨细胞（`CL:0000138`）**；更有意思的是在 Stage 3，系统还自动拒绝了仅靠应激基因 `FOS` 或金属硫蛋白 `MT1G/E` 凑出来的过细软骨亚型提案（`verdict=retain`），避免把解离应激误判成新亚群：

- **三阶段演进概览**：Stage 1 候选 `chondrocyte` vs `fibroblast` $\to$ Stage 2 初判 `chondrocyte (CL:0000138)` $\to$ **Stage 3 终审 `chondrocyte (CL:0000138)`**  
- **实测定量指标**：特异标志基因 `CHI3L1, C2orf40, GPX3, SERPINA1, CLU, CHI3L2` · `DecontX` 环境污染中位数 `0.03609` · `scDblFinder` 双细胞中位分 `0.00855`

:::{dropdown} 查看簇 0 的系统三阶段输出原文
:open:
```text
[Stage 1 · 统计摘要] 主候选: chondrocyte  |  备选: fibroblast
  Does the chondrocyte pattern or a fibroblast identity better explain cluster 1? The strongest direct evidence for chondrocyte is the same-barcode chondrocyte versus pericyte pattern: chondrocyte-only barcodes predominate (7,053 of 8,137), are higher than in cluster 5 in six of six donors, and 6,561 callable barcodes carry the exclusive chondrocyte pattern against the reference rival in eight donors. Counterevidence is the fibroblast program: extracellular-matrix fibroblast RNA is detected in nearly all cells, and the provider reference favors fibroblast of cardiac tissue. Local comparison with cluster 7 supports a matrix-producing target over a CFD/SERPINF1/CXCL12 neighbor program, but does not settle this lineage. The stress load is high, yet stress-disjoint lineage RNA persists in almost all cells, so it is a state rather than grounds for deleting them.

[Stage 2 · 初始判定] chondrocyte (CL:0000138)
  The chondrocyte pattern is supported over fibroblast by exclusive chondrocyte detection in 7,053/8,137 barcodes and in 6,561/7,471 callable barcodes with 8/8 same-barcode donor wins (0 rival), whereas the fibroblast reference calls are not accompanied by a fibroblast-specific direct opponent after the chondrocyte pattern.

[Stage 3 · 复审定名] chondrocyte (CL:0000138)  [状态: confirmed]
  Exclusive chondrocyte-pattern RNA is present in 7,053/8,137 cells and exceeds pericytes 0/8,137; the chondrocyte marker pattern is detected in 7,018/8,137 across 8/8 donors, with regulatory and homeostatic chondrocyte programs also detected across 8/8 donors. Fibroblast-matrix RNA is a shared ECM state, while minor dual RNA and fibroblast reference calls remain mixed-capture or ambient ambiguity; finer chondrocyte subtype attribution is not resolved.
  [簇内单细胞精细改判]
    • 7973 cells -> regulatory chondrocyte (CL:0020019) [retain]: Regulatory chondrocyte markers (MT1G/MT1E/MT1X/MT1H, strongest cross-fitted panel advantage) are discordant: canonical chondrocyte genes ACAN/SOX9/COL2A1 are only 6–14% vs 18–48%, so a stress/activity signature does not establish a regulatory chondrocyte identity.
    • 202 cells -> fibroblast (CL:0000057) [change]: Fibroblast markers COL1A2 87% vs 49%, COL1A1 54% vs 30%, PDPN 26% vs 15% favor the change (+25.0 pp, 8/8 donors), while fibroblast of cardiac tissue markers EBF1, CDH19, ACSM3 and SCN7A are near zero.
    • 161 cells -> chondrocyte (CL:0000138) [change]: Chondrocyte markers COMP 93% vs 32%, ACAN 41% vs 10%, FNDC1 32% vs 8%, PRG4 20% favor the change (+46.2 pp, 7/7 donors), while lung fibroblast markers are essentially absent and its identity is anatomically incompatible with this tissue.
    • 2400 cells -> homeostatic chondrocyte (CL:0020020) [retain]: Homeostatic chondrocyte gains only FOS (an immediate-early stress gene) with marginal panel advantage (+7.8 pp, 2/8 donors oppose); canonical chondrocyte genes COL2A1, SOX9, COMP, ACAN are retained, so chondrocyte identity and stress state are not separated.
```
:::

#### 簇 `7 split 1`（124 个细胞 · 5 名供者）

**第三阶段闭环拆簇实战：从巨噬大簇里拆出 `124` 个树突状细胞**。在 Stage 1–2 时，`2,278` 个髓系细胞聚在同一个母簇 `Cluster 7` 并初判为巨噬细胞；Stage 3 检测到簇内存在互斥的 `CD1C/FCER1A/CLEC10A` 抗原呈递程序，自动触发局部试拆分（`Split trial`）并在 5 名供者上验证通过，将母簇一分为二——子簇 `7 split 1`（`124` 个细胞）定名为 **`CD1c+` 髓系树突状细胞（`CL:0002399`）**，子簇 `7 split 2`（`2,154` 个细胞）确认为 **`C1QA/B/C+` 巨噬细胞（`CL:0000235`）**：

- **三阶段演进概览**：Stage 1 候选 `macrophage` vs `monocyte` $\to$ Stage 2 初判 `macrophage (CL:0000235)` $\to$ **Stage 3 终审 `CD1c-positive myeloid dendritic cell (CL:0002399)`**  
- **实测定量指标**：特异标志基因 `FCER1A, CD1C, IL1R2, CD1E, CLEC10A, JAML` · `DecontX` 环境污染中位数 `0.00128` · `scDblFinder` 双细胞中位分 `0.00272`

:::{dropdown} 查看簇 7 split 1 的系统三阶段输出原文
```text
[Stage 1 · 统计摘要] 主候选: macrophage  |  备选: monocyte
  Is the macrophage program dominant, or a monocyte state? The strongest direct evidence is the macrophage-only RNA pattern (C1QA or C1QC with MRC1 or APOE) present in 1,038 of 2,225 LST1/TYROBP-positive barcodes, monocyte-only RNA in 22, and the local majority program of C1QA, AIF1 and HLA-DRA beating an adjacent cluster-9 neighborhood in all five donors. Against that, a large monocyte-pattern-free fraction (neither in 1,163 cells) and 372 graph-neighbor lymphoid cells show that not all of cluster 8 is macrophage by RNA alone; the single-donor comparison constrains cluster 9 only. The 1,797-cell local population is massively separated from cluster 9 (AUC 0.98), so the 481-cell CXCL3/IL1B/CXCL1-high subpopulation is an activation state rather than an identity change. The same-prior comparison against displaced alveolar-macrophage neighbors was partial and available for only one to two donors for the revisable myeloid subtypes, so dendritic identity is not strongly supported. TNF–NF-κB rank and immediate-early RNA are activation, not lineage.

[Stage 2 · 初始判定] macrophage (CL:0000235)
  Macrophage-associated MRC1 RNA dominates (1,516 macrophage-only and 229 both versus 57 monocyte-only), and C1QC/C1QA/C1QB co-detection exceeds the remainder in all seven donors, separating macrophage from monocyte.

[Stage 3 · 复审定名] CD1c-positive myeloid dendritic cell (CL:0002399)  [状态: confirmed]
  Direct same-cell FCER1A/CD1C and CD1E/CLEC10A programs strongly favor CD1c-positive conventional dendritic cells over macrophages, including against closest neighbor cluster 8; a coherent minority CD1C/FCER1A tail and the 29/124 co-detections with macrophage RNA remain mixed-capture versus ambient possibilities.
  [簇内单细胞精细改判]
    • 1623 cells -> macrophage (CL:0000235) [change]: Macrophage is supported by C1QC 78% vs 0%, C1QA 98% vs 1%, C1QB 68% vs 0%, CD163 49% vs 0%, CSF1R 40% vs 0% with +80.4 pp across 7/7 donors; alveolar macrophage markers are absent and its identity is anatomically incompatible with this tissue.
    • 245 cells -> macrophage (CL:0000235) [change]: Macrophage markers SELENOP 80% vs 30%, C1QA 97% vs 39%, C1QB 67% vs 21%, CD163 52% vs 17% with +74.4 pp across 5/5 donors and loss of CD1C/CD1C-type2 dendritic RNA favor macrophage over CD1c-positive myeloid dendritic cell.
    • 12 cells -> CD1c-positive myeloid dendritic cell (CL:0002399) [change]: CD1c-positive myeloid dendritic cell markers HLA-DQB1 100% vs 8%, FCER1G 75% vs 6%, and IER3 66% vs 30% favor the proposed dendritic identity, while alveolar macrophage markers MARCO and MSR1 are not higher in selected cells.
    • 11 cells -> intermediate monocyte (CL:0002393) [change]: Intermediate monocyte markers CD14/LST1/FCGR3A/VCAN are enriched and the CD1c-positive dendritic marker CD1C is 0% versus 27%, with an unused-gene panel favoring intermediate monocyte; the prior CD1c dendritic call is the weaker rival.
```
:::

#### 簇 `4`（5,110 个细胞 · 7 名供者）

**面对真实的连续过渡态细胞群，不强贴单一标签**：簇 `4`（`5,110` 个细胞）主体具有 `ACTA2/TAGLN/MYL9` 收缩平滑肌特征（Stage 3 定为血管平滑肌 `CL:0000359`），但内部同时存在大量 `RGS5/NOTCH3` 与 `MYH11` 共检或渐变过渡的壁细胞（对应原作者无法单一归类的 `PCL.1/2` 周细胞样群体）。系统将这部分连续过渡单细胞标记为 `unresolved`，交由下方假设表呈现：

- **三阶段演进概览**：Stage 1 候选 `vascular smooth muscle cell` vs `pericyte` $\to$ Stage 2 初判 `unknown (None)` $\to$ **Stage 3 终审 `vascular associated smooth muscle cell (CL:0000359)`**  
- **实测定量指标**：特异标志基因 `ACTA2, TINAGL1, TAGLN, SPARCL1, C11orf96, RGS5` · `DecontX` 环境污染中位数 `0.00844` · `scDblFinder` 双细胞中位分 `0.0059`

:::{dropdown} 查看簇 4 的系统三阶段输出原文
```text
[Stage 1 · 统计摘要] 主候选: vascular smooth muscle cell  |  备选: pericyte
  Is cluster 5 vascular smooth muscle or pericyte? Directly, smooth-muscle-only barcodes predominate (1,907 of 5,110), exceed cluster 7 in all seven donors, and the smooth muscle program (TAGLN, ACTA2) exceeds the remainder in all seven donors; pericyte-only barcodes are fewer (435). Against cluster 7, ACTA2/RGS5/TINAGL1 separate the target from DCN/LUM/MMP2 in all seven donors, and the mural program is higher than the neighbor in all seven donors. However, the pericyte pattern is higher than in cluster 7 in six donors with one tie, and the provider reference splits between pericyte and vascular associated smooth muscle. Pericyte and smooth-muscle co-detection is 1,007 of 4,504 mural cells. Within the parent, a 371-cell STEAP4/TM4SF1/THY1 subset separates from a RERGL/SORBS2/NET1 neighborhood in two of two donors; that contrast applies only to those members. Oxidative phosphorylation ranks higher than the remainder in all seven donors, an activation state.

[Stage 2 · 初始判定] unknown (None)
  The cluster is dominated by contractile vascular smooth muscle RNA (ACTA2/TAGLN/MYL9, with 3,460 VSMC-or-mural-only cells versus only 435 pericyte-only cells), which separates it from the pericyte rival.

[Stage 3 · 复审定名] vascular associated smooth muscle cell (CL:0000359)  [状态: confirmed]
  Contractile vascular smooth muscle RNA predominates: vascular smooth muscle cell-only pattern 1,907 versus pericyte-only 435, with ACTA2/TAGLN/MYL9 strongly enriched and PLN higher in the proposed core versus RGS5 in the remainder. A pericyte mural component, a 424/5,110 dual-program tail and 3,235 non-contractile cells remain; high mitochondrial fraction and possible mixed capture/ambient RNA warrant caution about the pericyte minority, not the broad vascular smooth-muscle identity.
  [簇内单细胞精细改判]
    • 202 cells -> fibroblast (CL:0000057) [change]: Fibroblast markers COL1A2 87% vs 49%, COL1A1 54% vs 30%, PDPN 26% vs 15% favor the change (+25.0 pp, 8/8 donors), while fibroblast of cardiac tissue markers EBF1, CDH19, ACSM3 and SCN7A are near zero.
    • 161 cells -> chondrocyte (CL:0000138) [change]: Chondrocyte markers COMP 93% vs 32%, ACAN 41% vs 10%, FNDC1 32% vs 8%, PRG4 20% favor the change (+46.2 pp, 7/7 donors), while lung fibroblast markers are essentially absent and its identity is anatomically incompatible with this tissue.
    • 202 cells -> vascular associated smooth muscle cell (CL:0000359) [change]: Vascular associated smooth muscle cell markers MYH11 100% vs 21%, PLN 73% vs 26%, ACTG2 45% vs 7% (+84.4 pp, 6/6 donors) favor the change; pericyte markers ABCC9 and KCNJ8 are absent, but the contractile smooth-muscle program dominates.
    • 136 cells -> fibroblast (CL:0000057) [unresolved]: Fibroblast and kidney interstitial fibroblast both match the chondrocyte-free ECM RNA pattern; the fibroblast panel has a modest +7.0 pp advantage with 5/8 donors but the kidney interstitial fibroblast markers are detectable at low rates, so the alternatives are not clearly separated.
```
:::

::::{dropdown} 展开查看更多细胞簇的三阶段推理原文

#### 簇 `7 split 2`（2,154 个细胞 · 8 名供者）

- **三阶段演进概览**：Stage 1 候选 `macrophage` vs `monocyte` $\to$ Stage 2 初判 `macrophage (CL:0000235)` $\to$ **Stage 3 终审 `macrophage (CL:0000235)`**  
- **实测定量指标**：特异标志基因 `C1QA, NPC2, RNASE1, C1QC, CTSB, PSAP` · `DecontX` 环境污染中位数 `0.00171` · `scDblFinder` 双细胞中位分 `0.00188`

```text
[Stage 1 · 统计摘要] 主候选: macrophage  |  备选: monocyte
  Is the macrophage program dominant, or a monocyte state? The strongest direct evidence is the macrophage-only RNA pattern (C1QA or C1QC with MRC1 or APOE) present in 1,038 of 2,225 LST1/TYROBP-positive barcodes, monocyte-only RNA in 22, and the local majority program of C1QA, AIF1 and HLA-DRA beating an adjacent cluster-9 neighborhood in all five donors. Against that, a large monocyte-pattern-free fraction (neither in 1,163 cells) and 372 graph-neighbor lymphoid cells show that not all of cluster 8 is macrophage by RNA alone; the single-donor comparison constrains cluster 9 only. The 1,797-cell local population is massively separated from cluster 9 (AUC 0.98), so the 481-cell CXCL3/IL1B/CXCL1-high subpopulation is an activation state rather than an identity change. The same-prior comparison against displaced alveolar-macrophage neighbors was partial and available for only one to two donors for the revisable myeloid subtypes, so dendritic identity is not strongly supported. TNF–NF-κB rank and immediate-early RNA are activation, not lineage.

[Stage 2 · 初始判定] macrophage (CL:0000235)
  Macrophage-associated MRC1 RNA dominates (1,516 macrophage-only and 229 both versus 57 monocyte-only), and C1QC/C1QA/C1QB co-detection exceeds the remainder in all seven donors, separating macrophage from monocyte.

[Stage 3 · 复审定名] macrophage (CL:0000235)  [状态: confirmed]
  The C1QA/C1QB/C1QC complement program and C1QA/RNASE1/C1QC enrichment strongly support macrophages over dendritic cells, while the minority CD1C/FCER1A calls and 51 dual positives remain compatible with ambient RNA or mixed capture rather than a separate lineage.
  [簇内单细胞精细改判]
    • 1623 cells -> macrophage (CL:0000235) [change]: Macrophage is supported by C1QC 78% vs 0%, C1QA 98% vs 1%, C1QB 68% vs 0%, CD163 49% vs 0%, CSF1R 40% vs 0% with +80.4 pp across 7/7 donors; alveolar macrophage markers are absent and its identity is anatomically incompatible with this tissue.
    • 245 cells -> macrophage (CL:0000235) [change]: Macrophage markers SELENOP 80% vs 30%, C1QA 97% vs 39%, C1QB 67% vs 21%, CD163 52% vs 17% with +74.4 pp across 5/5 donors and loss of CD1C/CD1C-type2 dendritic RNA favor macrophage over CD1c-positive myeloid dendritic cell.
    • 202 cells -> chondrocyte (CL:0000138) [change]: Chondrocyte markers COMP 94% vs 37%, PRELP 90% vs 40%, SOX9 29% vs 17% (+39.2 pp, 7/7 donors) favor the change with no melanocyte markers detected; melanocyte is absent from this tissue.
    • 54 cells -> osteoclast (CL:0000092) [change]: Osteoclast markers ACP5, CTSK, SPP1 and TCIRG1 are strongly replicated while alveolar macrophage MARCO is absent and the prior is tissue-incompatible, favoring osteoclast.
```

::::


### 第三步：运行轨迹、终审簇表与过渡态候选假设

在 88 步运行轨迹中，系统完成了全队列 `UCell` 酶解应激量化、`DecontX` 与 `scDblFinder` 质控，并在 Stage 3 执行 **1 次局部 `Split` 试拆分且一次通过留出供者验证**（总簇数由 `10` 变为 `11`）。

:::{dropdown} 查看最终全部 11 个细胞簇汇总表（scverity tui clusters 输出）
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

:::{dropdown} 查看按时间排序的完整运行步骤轨迹（trajectory.json，共 88 步）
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

半月板中客观存在周细胞 $\leftrightarrow$ 血管平滑肌壁细胞连续体、单核 $\leftrightarrow$ 巨噬连续体及少量 `MKI67+` 增殖白细胞。系统自动整理出 **16 项竞争假设**，供研究者结合课题决定合并为宽谱系或按梯度分析：

| 假设编号 | 所在簇 | 涉及细胞数 | 状态类别 | 竞争身份选项（支持标志基因） |
| :--- | :---: | ---: | :--- | :--- |
| `None` | `4, 6` | 1,882 | `transitional_continuum` | `pericyte` (CL:0000669: RGS5, NOTCH3, KCNJ8, ABCC9) vs. `vascular associated smooth muscle cell` (CL:0000359: MYH11, CNN1, PLN, ACTG2) |
| `None` | `7 split 1, 7 split 2` | 832 | `transitional_continuum` | `monocyte` (CL:0000576: CD14, FCN1, S100A8, S100A9) vs. `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) |
| `None` | `7 split 1, 7 split 2` | 18 | `transitional_continuum` | `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) vs. `conventional dendritic cell` (CL:0000990: CD1C, FCER1A, CLEC10A, CD1E) |
| `None` | `5` | 62 | `transitional_continuum` | `endothelial cell of artery` (CL:1000413: GJA5, SEMA3G, BMX, DKK2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |
| `None` | `5` | 25 | `transitional_continuum` | `vein endothelial cell` (CL:0002543: ACKR1, SELE, VCAM1, NR2F2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |

---

## 2. 检查结果完整性与准确性对比（可选）

跑完上方的 `scverity annotate` 后，`runs/meniscus/annotated.h5ad` 和网页报告 `runs/meniscus/analysis/review/decision-tree.html` 就已经可以直接用于你的课题分析了。

如果你还想确认分析前后有没有丢失细胞（`scverity check`），或者在拥有公开参考标签的数据集上定量对比各阶段准确率（`scverity score`；**分析你自己的未标注新数据时无需此步**），可以运行：

```bash
# 1. 检查细胞数守恒与分簇映射完整性（无需参考标签）
scverity check --analysis runs/meniscus/analysis \
  --ledger runs/meniscus/config/budget/budget.json \
  --output runs/meniscus/check

# 2. 在公开基准数据上与作者参考标签做 Cell Ontology 层级对比
scverity score --analysis runs/meniscus/analysis \
  --reference .scverity-runtime/data/cohorts/meniscus/reference.tsv \
  --output runs/meniscus/evaluation/scores.json
```

核验确认全部 **`34,962 / 34,962`** 个输入工作细胞 100% 保留（`0` 个细胞被删除，双路径矩阵对账偏差为 `0`）。与参考标签的对比结果如下：

```{figure} ../_static/figures/case2_meniscus_eval.png
:name: fig-zh-meniscus-eval
:width: 100%
:align: center

关节半月板准确性对比（在 27,953 个具单一细胞本体真值的细胞上评测；其余 7,009 个原作者复合标签 `PCL.1/2`、`Mac.Mo` 与 `Cycling` 细胞已由系统捕获为过渡态/增殖假设）：（左）三阶段 ACC 与 Macro-F1 跃升；（右）逐类 F1 对比。
```

**结果小结**：在不删除任何高应激细胞的前提下，方向准确率从 Stage 1 先验的 `12.4%` 大幅提升至 **`86.7%`（`+74.3 pp`）**，Macro-F1 达 **`74.4%`**；其中 `23,790` 个软骨细胞的 F1 由 **`0.0%` 跃升至 `93.1%`**，树突状细胞 F1 达 **`92.0%`**。

:::{dropdown} 点击查看全部细胞类型的逐类 F1 与 TP/FP/FN 明细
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

> **下一步**：想了解如何在 Python 中读取 `annotated.h5ad`、按质控条件过滤细胞并构建供者级伪批量矩阵，请参见 [在 Scanpy 中开展下游分析](../tutorials/06_custom_h5ad_and_scanpy.ipynb)。
