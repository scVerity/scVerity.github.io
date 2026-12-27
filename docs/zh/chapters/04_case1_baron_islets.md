# 案例一：成人胰岛 — 高分泌背景去干扰与超稀有细胞召回

Baron *et al.* 成人胰岛数据集（`8,569` 个细胞，4 名供者、12 个 `inDrop` 子文库）浓缩了常规单细胞注释的两类典型难题：① 高丰度外分泌酶（`PRSS1/CTRB1`）和胰岛素（`INS`）环境游离 RNA 渗入全套液滴；② 全队列仅十余个细胞的**施万细胞**（`Schwann cell`）与**胰岛 $\varepsilon$ 细胞**嵌在邻近大簇内，常规整簇投票会将其抹平。

## 1. 下载数据并运行注释

执行以下三条命令即可完整复现（耗时约 4.5 分钟）：

```bash
scverity assets pull --cohort baron

scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 8 \
  --output runs/baron

scverity tui clusters --output runs/baron
```

系统自动识别人类胰腺、`inDrop` 平台及 4 供者 / 12 批次结构，输出 13 个细胞簇（表中 `Status = confirmed` 表示已确认单一 `Cell Ontology` 身份，区别于连续过渡态或待定的 `unresolved`；`Top COSG Markers` 为原始计数上按 `COSG` 余弦特异性排出的标志基因）：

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

## 2. 三阶段注释过程与生物学分析

图 **A** 展示 Stage 1 初始分簇及内置人类跨器官预训练参考分类模型 `scManifold`（提供单细胞初始 `Cell Ontology` 先验）的首选预测：

```{figure} ../_static/figures/case1_baron_inrun.png
:name: fig-zh-baron-inrun
:width: 100%
:align: center

Baron 成人胰岛注释演进：（A）Stage 1 初始分簇与 `scManifold` 参考先验 UMAP（先验漏检了 PP 细胞、ε 细胞与施万细胞）；（B）Stage 3 终审 UMAP（描边标出成功找回的 PP、ε 与施万细胞）；（C）内分泌、外分泌及施万细胞（`SOX10/PLP1`）标志基因验证。
```

### 亮点一：从间质大簇内部单细胞召回 12 个施万细胞（簇 `4`）

间质簇 `C4`（466 个细胞）主体在 4 名供者上一致高表达 `PDGFRB/COL6A2/BGN`，属于**胰岛星状细胞**（`CL:0002410`）。Stage 3 没有对整簇一刀切涂色，而是在簇内单细胞核查中检出 `SOX10 (100% vs 0%)`、`S100B/PMP22 (88%)` 共表达的神经嵴胶质亚群，单细胞召回为**施万细胞**（`CL:0002573`）（可用 `scverity tui cluster 4 --output runs/baron` 查看原始英文判词）：

```text
Stage 1 (证据摘要) | 候选对比: pancreatic stellate cell vs. pericyte
  Is this an activated stellate/fibroblast state or a pericyte? Direct RNA is split: 91 barcodes are stellate-only, 94 pericyte-only, 35 both, and 246 neither, and no matched RNA comparator is reported. The extracellular-matrix fibroblast program is nevertheless detected in 368/466 and the stellate/PDGFRB/COL6A2/BGN/COL3A1 program is higher in 4/4 donors; the smooth-muscle alternative also recurs. Immediate-early RNA is common but 439/461 stressed cells retain stress-disjoint lineage RNA. Exploratory pseudobulk shows higher PDGFRB and LUM, lower PRSS1 and CTRB2, and higher EMT in 4/4 donors. Same-RNA reference calls 363 stellate and 56 pericyte; that agreement is not independent.

Stage 2 (初始判定) | pancreatic stellate cell (CL:0002410)
  PDGFRB, COL6A2, BGN, COL3A1, COL1A2 and CYGB are higher in 4/4 donors with an ECM-fibroblast program in 368/466 cells, while the stellate-only versus pericyte-only RNA split (91 vs 94) and shared PDGFRB prevent a fully exclusive call.

Stage 3 (复核结论) | pancreatic stellate cell (CL:0002410)
  PDGFRB/COL6A2/BGN/COL3A1/COL1A2/CYGB are higher in 4/4 donors, the ECM-fibroblast program is in 368/466 cells, and the pancreatic stellate marker pattern (335/466) exceeds pericyte (87/466) and fibroblast (273/466). The 94 pericyte-only and 35 both/neither ambiguity, plus 248 fibroblast–vascular co-detections and DecontX loss, leaves a mural/pericyte subpopulation or ambient/mixed capture unresolved rather than challenging the stellate identity.

  簇内单细胞精细修正:
    • 7 个细胞 -> pancreatic stellate cell (CL:0002410): Pancreatic stellate cell is favored over kidney interstitial fibroblast by COL1A2 100% vs 2% and DCN 92% vs 0%, with 2/2 donors; pericyte is the weaker mural rival.
    • 6 个细胞 -> Schwann cell (CL:0002573): Schwann cell is favored over melanocyte by SOX10 100% vs 0%, S100B and PMP22 at 88%, and NGFR 75% vs 1%, with 2/2 donors and pancreatic tissue compatibility.
```

### 亮点二：用本地跨供者计数纠正参考模型先验偏差（簇 `7`）

`scManifold` 在簇 `7`（259 个细胞）中将多数细胞初判为胰岛 $\alpha$ 细胞。Stage 1 在本地原始整数计数上检出 4/4 名供者均由排他性 `PPY` 程序占优（`153` 个仅 `PPY` 阳性 vs `0` 个仅 $\alpha$ 阳性，高出 `59.4` 个百分点），Stage 2–3 据此恢复**胰岛 PP 细胞**（`CL:0002275`）（同理在邻近内分泌簇内找回了 `GHRL+` **胰岛 $\varepsilon$ 细胞**）：

:::{dropdown} 查看簇 7（胰岛 PP 细胞）的三阶段推理摘要
```text
Stage 1 (证据摘要) | 候选对比: pancreatic PP cell vs. pancreatic alpha cell
  Is this PP-cell or alpha-cell identity? Direct RNA favors PP-only over alpha-only against cluster 7 in four donors (+59.4 vs −52.0 pp), and PPY is marker-level and higher in 4/4 donors. However, 106/259 barcodes meet both PP and alpha patterns, 74/259 co-detect alpha and beta RNA, and the PP program is detected in all 259; a same-RNA reference subgroup of 95 callable barcodes has exclusive PP patterns but was called alpha, so reference disagreement is substantial. Stress and low depth do not appear to erase lineage RNA, since 256/256 stressed cells retain stress-disjoint lineage RNA, though most cluster cells are shallow. Exploratory pseudobulk shows higher PPY and ARX but lower INS and IAPP; EMT is lower. Same-RNA reference mostly calls alpha (171) and D (46), not PP; this is not independent replication, and the PP subgroup remains a transcriptomic hypothesis.

Stage 2 (初始判定) | pancreatic PP cell (CL:0002275)
  PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors and the exclusive PP subgroup favors PP in 4 donors versus 0 for the rival, although reference labels mostly call alpha and 106/259 co-detect both patterns.

Stage 3 (复核结论) | pancreatic PP cell (CL:0002275)
  PP-only RNA exceeds alpha-only in all four donors (+59.4 vs −52.0 pp), PPY is higher in 4/4 donors, and 243/259 cells show the PP-cell marker pattern despite reference labels favoring alpha. Alpha/beta co-detection in 74/259 barcodes and 15 donor-replicated unique genes leave rare transitional-state versus mixed-capture origin open, but pancreatic PP-cell identity is supported.

  簇内单细胞精细修正:
    • 70 个细胞 -> pancreatic PP cell (CL:0002275): Pancreatic PP cell is favored over pancreatic A cell by PPY 100% vs 29% and ETV1 37% vs 8%, with SLITRK6 support and 4/4 donor favor for the change; the earlier A-cell identity is the strongest rival.
```
:::

### 亮点三：在背景 RNA 共检干扰下锁定外分泌腺泡身份（簇 `0`）

簇 `0`（1,170 个细胞）中有 784 个液滴共检出导管角蛋白 `KRT19`。系统对比 4 名供者中“仅腺泡酶阳性”（`1,034` 个）与“仅导管阳性”（`14` 个）的悬殊比例并结合 `DecontX` 低污染读数确认腺泡主群，同时将边缘 50 个真实高表达 `KRT19/KRT7/SOX9` 的细胞改判为胰导管细胞：

:::{dropdown} 查看簇 0（胰腺腺泡细胞）的三阶段推理摘要
```text
Stage 1 (证据摘要) | 候选对比: pancreatic acinar cell vs. pancreatic ductal cell
  Is the dominant enzyme-RNA state acinar or ductal? Direct RNA favors acinar-only over ductal-only against cluster 6 in four donors (+70.0 vs −57.7 pp), supported by six acinar-specific markers in 4/4 donors; however, 116/1,170 barcodes meet both patterns, 784/1,170 detect ductal keratins, and acinar enzyme RNA co-detects with ductal RNA in 766/1,170, so the keratin state is not exclusive. Quality and stress do not explain the split: differential detection persists at UMI and gene cutoffs, and 1,149/1,149 stressed cells retain stress-disjoint lineage RNA. MYC transcription is higher, while beta-cell genes are lower in exploratory pseudobulk; these are state contrasts, not lineage. Same-RNA reference agrees for very few ductal calls but does not replicate the local RNA.

Stage 2 (初始判定) | pancreatic acinar cell (CL:0002064)
  Acinar-only RNA dominates ductal-only in all four donors (+70.0 pp) with six acinar-specific markers higher in 4/4 donors, whereas ductal keratin/co-detection is shared and does not support a ductal identity.

Stage 3 (复核结论) | pancreatic acinar cell (CL:0002064)
  Acinar enzyme RNA dominates ductal RNA in every donor (1,034/1,170 acinar-only versus 14/1,170 ductal-only; +70.0 pp versus cluster 6), supported by six acinar-specific markers higher in 4/4 donors. Ductal RNA and the 86 dual-positive barcodes are mostly outside QC tails, but mixed capture versus ambient RNA versus a transient acinar-ductal state remains unresolved; minor PP/type B and non-acinar calls do not overturn the dominant acinar lineage.

  簇内单细胞精细修正:
    • 50 个细胞 -> pancreatic ductal cell (CL:0002079): Pancreatic ductal cell is favored over tracheal goblet cell by KRT19 100% vs 12%, KRT7 87% vs 10%, TACSTD2 and SOX9 enrichment, with 4/4 donors and 46/46 proposal controls.
```
:::

## 3. 与作者参考标签的准确性对比

运行 `scverity score` 按 `Cell Ontology` `is_a` 层级计算**方向准确率**（`Directional ACC`：命中参考真值或其合法更细 `is_a` 子类记为正确，过粗上位类或跨分支记为错误）与**宏平均 F1**（`Macro-F1`：数据集中实际出现的各参考真值类别 F1 的等权算术平均）：

```bash
scverity score --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/scores.json
```

```{figure} ../_static/figures/case1_baron_eval.png
:name: fig-zh-baron-eval
:width: 100%
:align: center

Baron 成人胰岛准确性评估：（左）三阶段方向准确率（Directional ACC）与 Macro-F1 同图对比；（右）全部 13 类细胞 Stage 1 先验（灰）与 Stage 3 终审（绿）逐类 F1 对比。
```

- 全队列 `Directional ACC` 由 `90.4%` 提升至 `95.2%`，`Macro-F1` 由 `68.7%` 跃升至 `92.7%`（`+24.0` 个百分点）；
- 初始参考先验漏检（`0%`）的 **PP 细胞**（`97.1%`）、**施万细胞**（`96.0%`）与**胰岛 $\varepsilon$ 细胞**（`84.8%`）均获高精度召回。

> **衔接下游分析**：在 [Scanpy 下游分析教程](../tutorials/06_custom_h5ad_and_scanpy.ipynb) 中，我们直接读取 `runs/baron/annotated.h5ad` 进行高纯度细胞筛选与供者伪批量构建。
