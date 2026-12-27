# 案例一：成人胰岛 — 高分泌背景渗漏与稀有细胞召回

胰岛组织是单细胞注释中最典型的入门与试金石场景。在 Baron *et al.* 成人胰岛数据集（`8,569` 个细胞，4 名供者、12 个 `inDrop` 子文库）中，高丰度的外分泌消化酶（`PRSS1/CTRB1`）和胰岛素（`INS`）游离 RNA 会广泛渗入其他液滴；同时，全队列仅有十余个细胞的**施万细胞（`Schwann cell`）**与**胰岛 $\varepsilon$ 细胞**嵌在邻近大簇内部，极易被常规整簇注释淹没。

---

## 1. 启动注释与运行过程逐步拆解

准备好 `.h5ad` 文件后，只需在终端运行一条命令（若希望边看进度边在对话框中交互，在末尾加上 `-i` 即可）：

```bash
scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 16 \
  --output runs/baron
```

全流程耗时 **4.6 分钟**（共处理 **8,569** 个细胞）。下面顺着系统的实际执行顺序，看看它在后台依次做了什么。

### 第一步：识别计数矩阵与实验设计（Stage 0）

读入 `.h5ad` 后，`Intake Agent` 会先定位未经 `log1p` 变换的原始整数计数层，检查基因名（若为 `ENSG...` 编号会自动转为标准基因符号），并根据实质细胞特征基因与 `.obs` 元数据列自动识别组织类型、测序平台与供者/批次列：

| 自动识别项 | 识别结果 | 判断依据简述 |
| :--- | :--- | :--- |
| **物种与组织** | `human` / **`pancreas`** | Parenchymal co-expression anchors INS, GCG, SST, PPY, PRSS1, CPA1 detected in 84.4% of cells — canonical pancreatic islet (INS/GCG/SST/PPY) and exocrine acinar (PRSS1/CPA1/CTRB1/CTRB2/CELA3A/PLA2G1B/CLPS/REG1A) transcripts dominate top expr |
| **测序平台** | **`unspecified single-cell RNA-seq`** | No assay/chemistry metadata (uns_scalars empty), no ERCC spike-in signal, barcodes are anonymized Bar-on style 'human1_lib1.final_cell_0001' identifiers rather than 10x GEM barcode grammar; only a single 'panel' level ('Released gene panel' |
| **实验设计列** | `donor=donor`, `batch=author_batch` | donor (4 levels: human1-human4) matches subjects; sample (4 levels, same labels, one per donor) is the biological specimen/biopsy; author_batch (12 levels, nested finer-in-coarser within sample and donor, values like human3_lib1) is a techn |

:::{dropdown} 点击查看自动生成的完整 intake/study.json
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

### 第二步：从初始分簇到三阶段闭环定名（Stages 1–3）

进入主流程后，系统先基于细胞核转录组（`non-MT`）文库深度完成 `SCTransform v2` 建模与多尺度 Leiden 聚类（初始划分为 **13 个簇**，其中 `2,000` 个高变基因内线粒体基因数为 `0`），再结合 `scManifold` 参考先验与跨供者 `COSG` / `edgeR-QLF` 差异统计推进三阶段推理，最终收敛为 **13 个细胞簇**。

```{figure} ../_static/figures/case1_baron_inrun.png
:name: fig-zh-baron-inrun
:width: 100%
:align: center

Baron 成人胰岛三阶段运行演进图：（A）Stage 1 初始 13 个 Leiden 簇与 `scManifold` 参考先验 UMAP（此时先验未检出施万细胞、PP 细胞与 ε 细胞）；（B）Stage 3 闭环核查后的终审注释 UMAP（加粗描边标出成功找回的 PP 细胞、ε 细胞与超稀有施万细胞）；（C）各细胞类型的内分泌/外分泌及超稀有神经胶质标志基因表达验证。
```

**读图要点**：对比上图 **A** 与 **B** 可以直观看到两处关键变化：① 左下内分泌区域原本被参考先验混判为 $\alpha$/$\delta$ 细胞的簇 `C7`，经本地 `PPY` 跨供者统计被修正为 **PP 细胞**，同时找回了 `GHRL+` **胰岛 $\varepsilon$ 细胞**；② 上方间质簇 `C4`（粉色，胰岛星状细胞）内部嵌着 12 个高表达 `SOX10/PLP1` 的细胞（图 C 最末行），在 Stage 3 簇内单细胞核查中被单独识别为**施万细胞**。

下面挑选本案例最具代表性的细胞簇，结合系统的真实统计摘要看看它是如何一步步排除干扰并做出判断的：

#### 簇 `0`（1,170 个细胞 · 4 名供者）

**为什么这个簇容易混？** `1,170` 个细胞里有 `784` 个同时检出了导管角蛋白 `KRT19`，单看基因检出率很容易怀疑是不是混了导管细胞。看看系统如何分三步解决：Stage 1 对比全部 4 名供者中“仅腺泡酶阳性（`1,034` 个）”与“仅导管阳性（仅 `14` 个）”的比例差（`+70.0 pp`）；Stage 2 据此初判为胰腺腺泡细胞；Stage 3 结合 `DecontX`（环境污染中位数仅 `0.7%`）确认主体为腺泡细胞，同时将簇内 50 个真实高表达 `KRT19/KRT7/SOX9` 的边缘细胞精细改判为胰导管细胞：

- **三阶段演进概览**：Stage 1 候选 `pancreatic acinar cell` vs `pancreatic ductal cell` $\to$ Stage 2 初判 `pancreatic acinar cell (CL:0002064)` $\to$ **Stage 3 终审 `pancreatic acinar cell (CL:0002064)`**  
- **实测定量指标**：特异标志基因 `CTRB2, CTRB1, PRSS2, PRSS1, SPINK1, REG1A` · `DecontX` 环境污染中位数 `0.007` · `scDblFinder` 双细胞中位分 `0.06952`

:::{dropdown} 查看簇 0 的系统三阶段输出原文
:open:
```text
[Stage 1 · 统计摘要] 主候选: pancreatic acinar cell  |  备选: pancreatic ductal cell
  Is the dominant enzyme-RNA state acinar or ductal? Direct RNA favors acinar-only over ductal-only against cluster 6 in four donors (+70.0 vs −57.7 pp), supported by six acinar-specific markers in 4/4 donors; however, 116/1,170 barcodes meet both patterns, 784/1,170 detect ductal keratins, and acinar enzyme RNA co-detects with ductal RNA in 766/1,170, so the keratin state is not exclusive. Quality and stress do not explain the split: differential detection persists at UMI and gene cutoffs, and 1,149/1,149 stressed cells retain stress-disjoint lineage RNA. MYC transcription is higher, while beta-cell genes are lower in exploratory pseudobulk; these are state contrasts, not lineage. Same-RNA reference agrees for very few ductal calls but does not replicate the local RNA.

[Stage 2 · 初始判定] pancreatic acinar cell (CL:0002064)
  Acinar-only RNA dominates ductal-only in all four donors (+70.0 pp) with six acinar-specific markers higher in 4/4 donors, whereas ductal keratin/co-detection is shared and does not support a ductal identity.

[Stage 3 · 复审定名] pancreatic acinar cell (CL:0002064)  [状态: confirmed]
  Acinar enzyme RNA dominates ductal RNA in every donor (1,034/1,170 acinar-only versus 14/1,170 ductal-only; +70.0 pp versus cluster 6), supported by six acinar-specific markers higher in 4/4 donors. Ductal RNA and the 86 dual-positive barcodes are mostly outside QC tails, but mixed capture versus ambient RNA versus a transient acinar-ductal state remains unresolved; minor PP/type B and non-acinar calls do not overturn the dominant acinar lineage.
  [簇内单细胞精细改判]
    • 50 cells -> pancreatic ductal cell (CL:0002079) [change]: Pancreatic ductal cell is favored over tracheal goblet cell by KRT19 100% vs 12%, KRT7 87% vs 10%, TACSTD2 and SOX9 enrichment, with 4/4 donors and 46/46 proposal controls.
```
:::

#### 簇 `4`（466 个细胞 · 4 名供者）

**超稀有细胞是怎么从大簇里找回来的？** 簇 `4`（`466` 个细胞）的主体在 4/4 名供者中高表达 `PDGFRB/COL6A2/BGN`，Stage 2–3 确认为**胰岛星状细胞（`CL:0002410`）**。但注意下方 `[簇内单细胞精细改判]`：系统并没有把整簇 466 个细胞一刀切涂成同一种标签，而是发现其中嵌有 `SOX10 (100% vs 0%)`、`S100B/PMP22 (88%)` 阳性的神经嵴胶质亚群，在单细胞水平把罕见的**施万细胞（`CL:0002573`）**单独拆出召回：

- **三阶段演进概览**：Stage 1 候选 `pancreatic stellate cell` vs `pericyte` $\to$ Stage 2 初判 `pancreatic stellate cell (CL:0002410)` $\to$ **Stage 3 终审 `pancreatic stellate cell (CL:0002410)`**  
- **实测定量指标**：特异标志基因 `COL6A2, IGFBP4, C11orf96, PDGFRB, SPARC, BGN` · `DecontX` 环境污染中位数 `0.01492` · `scDblFinder` 双细胞中位分 `0.04528`

:::{dropdown} 查看簇 4 的系统三阶段输出原文
```text
[Stage 1 · 统计摘要] 主候选: pancreatic stellate cell  |  备选: pericyte
  Is this an activated stellate/fibroblast state or a pericyte? Direct RNA is split: 91 barcodes are stellate-only, 94 pericyte-only, 35 both, and 246 neither, and no matched RNA comparator is reported. The extracellular-matrix fibroblast program is nevertheless detected in 368/466 and the stellate/PDGFRB/COL6A2/BGN/COL3A1 program is higher in 4/4 donors; the smooth-muscle alternative also recurs. Immediate-early RNA is common but 439/461 stressed cells retain stress-disjoint lineage RNA. Exploratory pseudobulk shows higher PDGFRB and LUM, lower PRSS1 and CTRB2, and higher EMT in 4/4 donors. Same-RNA reference calls 363 stellate and 56 pericyte; that agreement is not independent.

[Stage 2 · 初始判定] pancreatic stellate cell (CL:0002410)
  PDGFRB, COL6A2, BGN, COL3A1, COL1A2 and CYGB are higher in 4/4 donors with an ECM-fibroblast program in 368/466 cells, while the stellate-only versus pericyte-only RNA split (91 vs 94) and shared PDGFRB prevent a fully exclusive call.

[Stage 3 · 复审定名] pancreatic stellate cell (CL:0002410)  [状态: confirmed]
  PDGFRB/COL6A2/BGN/COL3A1/COL1A2/CYGB are higher in 4/4 donors, the ECM-fibroblast program is in 368/466 cells, and the pancreatic stellate marker pattern (335/466) exceeds pericyte (87/466) and fibroblast (273/466). The 94 pericyte-only and 35 both/neither ambiguity, plus 248 fibroblast–vascular co-detections and DecontX loss, leaves a mural/pericyte subpopulation or ambient/mixed capture unresolved rather than challenging the stellate identity.
  [簇内单细胞精细改判]
    • 7 cells -> pancreatic stellate cell (CL:0002410) [change]: Pancreatic stellate cell is favored over kidney interstitial fibroblast by COL1A2 100% vs 2% and DCN 92% vs 0%, with 2/2 donors; pericyte is the weaker mural rival.
    • 6 cells -> Schwann cell (CL:0002573) [change]: Schwann cell is favored over melanocyte by SOX10 100% vs 0%, S100B and PMP22 at 88%, and NGFR 75% vs 1%, with 2/2 donors and pancreatic tissue compatibility.
    • 3 cells -> pancreatic stellate cell (CL:0002410) [change]: Pancreatic stellate cell is favored over fibroblast of lung by COL1A2 and COL1A1 at 100% vs 1–7%, with LUM, DCN and 3/3 donors; pericyte is the weaker mural rival.
    • 3 cells -> pancreatic stellate cell (CL:0002410) [change]: Pancreatic stellate cell is favored over capillary endothelial cell by collagen/ECM markers COL1A1 and COL1A2 and COL3A1, with the capillary markers PLVAP, FLT1 and PECAM1 at 0% in selected cells despite 95–99% in the current reference.
```
:::

#### 簇 `7`（259 个细胞 · 4 名供者）

**当预训练参考模型判错时怎么办？** 在簇 `7`（`259` 个细胞）中，`scManifold` 参考先验把大多数细胞判成了胰岛 $\alpha$ 细胞（171 个）。但 Stage 1 在本地原始计数上发现 `153` 个细胞携带排他性的 `PPY` 程序而 `0` 个细胞表现为纯 $\alpha$ 程序（4/4 名供者一致 `+59.4 pp`），Stage 2 与 Stage 3 以本地跨供者统计为准推翻参考先验，修正为**胰岛 PP 细胞（`CL:0002275`）**：

- **三阶段演进概览**：Stage 1 候选 `pancreatic PP cell` vs `pancreatic alpha cell` $\to$ Stage 2 初判 `pancreatic PP cell (CL:0002275)` $\to$ **Stage 3 终审 `pancreatic PP cell (CL:0002275)`**  
- **实测定量指标**：特异标志基因 `PPY, DPYSL3, PRSS23, PLEKHB1, PPY2P, AQP3` · `DecontX` 环境污染中位数 `0.02009` · `scDblFinder` 双细胞中位分 `0.06853`

:::{dropdown} 查看簇 7 的系统三阶段输出原文
```text
[Stage 1 · 统计摘要] 主候选: pancreatic PP cell  |  备选: pancreatic alpha cell
  Is this PP-cell or alpha-cell identity? Direct RNA favors PP-only over alpha-only against cluster 7 in four donors (+59.4 vs −52.0 pp), and PPY is marker-level and higher in 4/4 donors. However, 106/259 barcodes meet both PP and alpha patterns, 74/259 co-detect alpha and beta RNA, and the PP program is detected in all 259; a same-RNA reference subgroup of 95 callable barcodes has exclusive PP patterns but was called alpha, so reference disagreement is substantial. Stress and low depth do not appear to erase lineage RNA, since 256/256 stressed cells retain stress-disjoint lineage RNA, though most cluster cells are shallow. Exploratory pseudobulk shows higher PPY and ARX but lower INS and IAPP; EMT is lower. Same-RNA reference mostly calls alpha (171) and D (46), not PP; this is not independent replication, and the PP subgroup remains a transcriptomic hypothesis.

[Stage 2 · 初始判定] pancreatic PP cell (CL:0002275)
  PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors and the exclusive PP subgroup favors PP in 4 donors versus 0 for the rival, although reference labels mostly call alpha and 106/259 co-detect both patterns.

[Stage 3 · 复审定名] pancreatic PP cell (CL:0002275)  [状态: confirmed]
  PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors, and 243/259 cells show the PP-cell marker pattern despite reference labels favoring alpha. Alpha/beta co-detection in 74/259 barcodes and 15 donor-replicated unique genes leave rare transitional-state versus mixed-capture origin open, but pancreatic PP-cell identity is supported.
  [簇内单细胞精细改判]
    • 70 cells -> pancreatic PP cell (CL:0002275) [change]: Pancreatic PP cell is favored over pancreatic A cell by PPY 100% vs 29% and ETV1 37% vs 8%, with SLITRK6 support and 4/4 donor favor for the change; the earlier A-cell identity is the strongest rival.
    • 5 cells -> pancreatic PP cell (CL:0002275) [change]: Pancreatic PP cell is favored over pancreatic alpha cell by PPY 100% vs 46%, ETV1 67% vs 9%, and SLITRK6 17% vs 0%, with 3/3 donors.
    • 45 cells -> pancreatic PP cell (CL:0002275) [change]: Pancreatic PP cell is favored over pancreatic D cell by PPY 100% vs 29%, PAX6 92% vs 50%, SLITRK6 23% vs 2%, with 4/4 donor agreement; the D-cell markers are weak.
    • 39 cells -> pancreatic PP cell (CL:0002275) [change]: Pancreatic PP cell is favored over type B pancreatic cell by PPY 100% vs 28%, SLITRK6 17% vs 0%, and TM4SF4, with 4/4 donor agreement and rejection of the B-cell markers.
```
:::

::::{dropdown} 展开查看更多细胞簇的三阶段推理原文

#### 簇 `6`（1,733 个细胞 · 4 名供者）

- **三阶段演进概览**：Stage 1 候选 `pancreatic alpha cell` vs `pancreatic beta cell` $\to$ Stage 2 初判 `pancreatic A cell (CL:0000171)` $\to$ **Stage 3 终审 `pancreatic A cell (CL:0000171)`**  
- **实测定量指标**：特异标志基因 `GCG, GC, CLU, IRX2, TMEM176B, MUC13` · `DecontX` 环境污染中位数 `0.01142` · `scDblFinder` 双细胞中位分 `0.06996`

```text
[Stage 1 · 统计摘要] 主候选: pancreatic alpha cell  |  备选: pancreatic beta cell
  Is this alpha-dominant or beta-dominant? Direct RNA favors alpha-only over beta-only against cluster 2 in four donors (+37.9 vs −39.2 pp), and 1,725/1,733 detect alpha RNA; GCG is higher in 4/4 donors. However, 453/1,733 barcodes meet both alpha and beta patterns and 405/1,733 meet neither, leaving a beta-RNA minority and unresolved cells. Against cluster 12, alpha RNA is shared, heat-shock RNA is 9.3 pp lower here, and PP-cell RNA is 6.7 pp higher in the one matched donor; within-batch RNA shows higher PAX6 and PPY but lower GCG and TTR, so the PP shift is state-level, not a lineage switch. Stress and depth do not explain the alpha excess. Same-RNA reference agrees (1,706 A calls), which is not independent replication.

[Stage 2 · 初始判定] pancreatic A cell (CL:0000171)
  Alpha-only RNA exceeds beta-only in all four donors (+37.9 vs −39.2 pp) and alpha RNA is detected in 1,725/1,733 cells while beta RNA is detected in only 309/1,733, supporting pancreatic A cell over type B pancreatic cell.

[Stage 3 · 复审定名] pancreatic A cell (CL:0000171)  [状态: confirmed]
  Alpha-only RNA exceeds beta-only RNA across all four donors (+37.9 versus −39.2 pp), and GCG/GC/MAFB are supported across donors; alpha RNA is detected in 1,725/1,733 cells. The 331 acinar co-detections disappear after DecontX, so the beta/acinar signal is ambient or low-level co-detection rather than the dominant lineage.
  [簇内单细胞精细改判]
    • 3 cells -> pancreatic epsilon cell (CL:0005019) [change]: Pancreatic epsilon cell is favored over pancreatic D cell by GHRL 100% vs 4% and ISL1/NEUROD1 67% versus 61–64%, with 1/1 donor; the D-cell markers are not discriminating.
    • 12 cells -> pancreatic epsilon cell (CL:0005019) [change]: Pancreatic epsilon cell is favored over pancreatic A cell by GHRL 100% vs 3% and NEUROD1 88% vs 66%, with 4/4 donor support; the A-cell identity remains the rival.
```

::::


### 第三步：运行轨迹、终审簇表与过渡态候选假设

在全部 39 步运行轨迹中，系统自动拦截了过激的 Harmony 批次矫正（保护小胰岛簇不被抹平，见 `geometry.json` 过校正守卫），完成 13 个簇的 `DecontX` 与 `scDblFinder` 非破坏性质控，并通过 15 次 `HTTP 200` 模型请求收敛定名（未发生不必要的整簇拆分）。

:::{dropdown} 查看最终全部 13 个细胞簇汇总表（scverity tui clusters 输出）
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

:::{dropdown} 查看按时间排序的完整运行步骤轨迹（trajectory.json，共 39 步）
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

对于少数同时共检出双激素（如 $\alpha/\beta$ 双高表达）或星状–周细胞过渡特征的 **209 个边界细胞**，系统没有强行归入单一窄类，而是整理出 **5 项待确认假设**（可在 `scVerity TUI` 中按需查看或拍板）：

| 假设编号 | 所在簇 | 涉及细胞数 | 状态类别 | 竞争身份选项（支持标志基因） |
| :--- | :---: | ---: | :--- | :--- |
| `None` | `4` | 5 | `transitional_continuum` | `pericyte` (CL:0000669: RGS5, NOTCH3, KCNJ8, ABCC9) vs. `vascular associated smooth muscle cell` (CL:0000359: MYH11, CNN1, PLN, ACTG2) |
| `None` | `9` | 22 | `transitional_continuum` | `monocyte` (CL:0000576: CD14, FCN1, S100A8, S100A9) vs. `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) |
| `None` | `8` | 36 | `transitional_continuum` | `endothelial cell of artery` (CL:1000413: GJA5, SEMA3G, BMX, DKK2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |
| `None` | `8` | 6 | `transitional_continuum` | `vein endothelial cell` (CL:0002543: ACKR1, SELE, VCAM1, NR2F2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |
| `None` | `4, 8` | 140 | `transitional_continuum` | `fibroblast` (CL:0000057: DCN, LUM, PDGFRA, FBLN1) vs. `myofibroblast cell` (CL:0000186: ACTA2, TAGLN, POSTN, CTHRC1) |

---

## 2. 检查结果完整性与准确性对比（可选）

跑完上方的 `scverity annotate` 后，`runs/baron/annotated.h5ad` 和网页报告 `runs/baron/analysis/review/decision-tree.html` 就已经可以直接用于你的课题分析了。

如果你还想确认分析前后有没有丢失细胞（`scverity check`），或者在拥有公开参考标签的数据集上定量对比各阶段准确率（`scverity score`；**分析你自己的未标注新数据时无需此步**），可以运行：

```bash
# 1. 检查细胞数守恒与分簇映射完整性（无需参考标签）
scverity check --analysis runs/baron/analysis \
  --ledger runs/baron/config/budget/budget.json \
  --output runs/baron/check

# 2. 在公开基准数据上与作者参考标签做 Cell Ontology 层级对比
scverity score --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/evaluation/scores.json
```

核验确认全部 **`8,569 / 8,569`** 个输入工作细胞 100% 保留（`0` 个细胞被删除，双路径矩阵对账偏差为 `0`）。与参考标签的对比结果如下：

```{figure} ../_static/figures/case1_baron_eval.png
:name: fig-zh-baron-eval
:width: 100%
:align: center

Baron 成人胰岛准确性对比：（左）从 Stage 1 参考先验到 Stage 2 初判、Stage 3 终审的方向准确率（ACC）与 Macro-F1 递进；（右）全部 13 个真实细胞类型的逐类 F1 对比（灰色为 Stage 1 先验，绿色为 Stage 3 终审）。
```

**结果小结**：全队列方向准确率由参考先验的 `90.4%` 提升至 **`95.2%`**，更能反映稀有群体表现的 **Macro-F1 由 `68.7%` 大幅跃升至 `92.7%`（`+24.0 pp`）**——其中先验完全漏检（`0%`）的 **PP 细胞（`97.1%`）、施万细胞（`96.0%`）与 $\varepsilon$ 细胞（`84.8%`）** 均被准确召回。

:::{dropdown} 点击查看全部细胞类型的逐类 F1 与 TP/FP/FN 明细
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

> **下一步**：想了解如何在 Python 中读取 `annotated.h5ad`、按质控条件过滤细胞并构建供者级伪批量矩阵，请参见 [在 Scanpy 中开展下游分析](../tutorials/06_custom_h5ad_and_scanpy.ipynb)。
