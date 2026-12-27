# 案例一：成人胰岛 — 高分泌背景去干扰与超稀有细胞召回

Baron *et al.* 成人胰岛数据集（`8,569` 个细胞，4 名供者、12 个 `inDrop` 子文库）浓缩了常规单细胞注释的两类典型难题：① 高丰度外分泌酶（`PRSS1/CTRB1`）和胰岛素（`INS`）环境游离 RNA 渗入全套液滴；② 全队列仅十余个细胞的**施万细胞**（`Schwann cell`）与**胰岛 $\varepsilon$ 细胞**嵌在邻近大簇内，常规整簇投票会将其抹平。

## 1. 下载数据并运行注释

```bash
scverity assets pull --cohort baron

scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 16 \
  --output runs/baron

scverity tui clusters --output runs/baron
```

`scverity tui clusters --output runs/baron` 终端细胞簇汇总表（共 13 个基准簇）：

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

## 2. UMAP 注释图谱、稀有细胞召回与连续过渡态假设

```{figure} ../_static/figures/case1_baron_inrun.png
:name: fig-zh-baron-inrun
:alt: Baron 成人胰岛初始无监督分簇 UMAP、终审注释 UMAP 与标志基因点图
:width: 100%
:align: center

Baron 成人胰岛分析结果：（A）初始无监督基准分簇 UMAP（`C0–C12`）；（B）`scVerity` 终审 `Cell Ontology` 注释 UMAP（描边标出在单细胞粒度识别的胰岛 PP 细胞、胰岛 $\varepsilon$ 细胞与施万细胞）；（C）内分泌、外分泌及超稀有神经胶质（`SOX10/PLP1`）与 $\varepsilon$ 细胞（`GHRL`）标志基因验证。
```

1. **大簇内部单细胞召回超稀有亚群**：间质簇 `C4`（466 个细胞）主体表达 `PDGFRB/COL6A2`，定名为**胰岛星状细胞**（`CL:0002410`）。`scVerity` 不对整簇一刀切涂色，而是在簇内单细胞粒度检出特异共表达 `SOX10/PLP1/S100B/NGFR` 的神经嵴胶质亚群，精准识别出 **12 个施万细胞**（`CL:0002573`），并在内分泌边界找回 **15 个 `GHRL+` 胰岛 $\varepsilon$ 细胞**（`CL:0005019`）。
2. **高分泌游离 RNA 背景去干扰**：尽管全套液滴普遍渗入背景 `INS`、`GCG` 与外分泌酶转录本（图 **C** 前两列浅色小点），系统结合排他标志基因程序与 `DecontX` 环境污染评估，清晰区分了胰岛 $\alpha$、$\beta$、$\delta$、`PP`（`CL:0002275`）、腺泡（`CL:0002064`）与导管上皮（`CL:0002079`）。
3. **如实输出微血管与间质连续过渡态假设**：运行 `scverity tui hypotheses --output runs/baron` 可查看系统在血管壁、单核—巨噬、动静脉—毛细血管分带及成纤维—肌成纤维轴上抛出的 5 项连续过渡态假设（覆盖 209 个洁净单细胞）：

```text
====================================================================================
[scVerity · Stage 3 Open Hypotheses] 共 5 项可证伪未决/过渡态假设 (覆盖 209 个细胞)
------------------------------------------------------------------------------------
  * HYP-001-mural_pericyte_vsmc_continuu [transitional_continuum] clusters=4 cells=5
    问题: Transitional continuum between pericyte and vascular associated smooth muscle cell within mural cell?
    证据: 5 clean singlets co-express multi-gene pericyte (CL:0000669) and vascular associated smooth muscle cell (CL:0000359) programs at balanced activity within single-cell UMI budget (shared parent mural cell, CL:0008034).
      - H1: pericyte (CL:0000669) [commit_pole_a] [markers: RGS5, NOTCH3, KCNJ8, ABCC9, HIGD1B]
      - H2: vascular associated smooth muscle cell (CL:0000359) [commit_pole_b] [markers: MYH11, CNN1, PLN, ACTG2, LMOD1]
      - H3: mural cell (CL:0008034) [shared_parent_continuum] [markers: RGS5, NOTCH3, KCNJ8, ABCC9, MYH11]
  * HYP-002-monocyte_macrophage_differen [transitional_continuum] clusters=9 cells=22
    问题: Transitional continuum between monocyte and macrophage within mononuclear phagocyte?
    证据: 22 clean singlets co-express multi-gene monocyte (CL:0000576) and macrophage (CL:0000235) programs at balanced activity within single-cell UMI budget (shared parent mononuclear phagocyte, CL:0000113).
      - H1: monocyte (CL:0000576) [commit_pole_a] [markers: CD14, FCN1, S100A8, S100A9, S100A12]
      - H2: macrophage (CL:0000235) [commit_pole_b] [markers: C1QA, C1QB, C1QC, MRC1, CD163]
      - H3: mononuclear phagocyte (CL:0000113) [shared_parent_continuum] [markers: CD14, FCN1, S100A8, S100A9, C1QA]
  * HYP-003-endothelial_arterio_capillar [transitional_continuum] clusters=8 cells=36
    问题: Transitional continuum between endothelial cell of artery and capillary endothelial cell within blood vessel endothelial cell?
    证据: 36 clean singlets co-express multi-gene endothelial cell of artery (CL:1000413) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
      - H1: endothelial cell of artery (CL:1000413) [commit_pole_a] [markers: GJA5, SEMA3G, BMX, DKK2, HEY1]
      - H2: capillary endothelial cell (CL:0002144) [commit_pole_b] [markers: CA4, RGCC, FCN3, BTNL9, CD36]
      - H3: blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] [markers: GJA5, SEMA3G, BMX, DKK2, CA4]
  * HYP-004-endothelial_veno_capillary_z [transitional_continuum] clusters=8 cells=6
    问题: Transitional continuum between vein endothelial cell and capillary endothelial cell within blood vessel endothelial cell?
    证据: 6 clean singlets co-express multi-gene vein endothelial cell (CL:0002543) and capillary endothelial cell (CL:0002144) programs at balanced activity within single-cell UMI budget (shared parent blood vessel endothelial cell, CL:0000071).
      - H1: vein endothelial cell (CL:0002543) [commit_pole_a] [markers: ACKR1, SELE, VCAM1, NR2F2, CPE]
      - H2: capillary endothelial cell (CL:0002144) [commit_pole_b] [markers: CA4, RGCC, FCN3, BTNL9, CD36]
      - H3: blood vessel endothelial cell (CL:0000071) [shared_parent_continuum] [markers: ACKR1, SELE, VCAM1, NR2F2, CA4]
  * HYP-005-fibroblast_myofibroblast_act [transitional_continuum] clusters=4,8 cells=140
    问题: Transitional continuum between fibroblast and myofibroblast cell within connective tissue cell?
    证据: 140 clean singlets co-express multi-gene fibroblast (CL:0000057) and myofibroblast cell (CL:0000186) programs at balanced activity within single-cell UMI budget (shared parent connective tissue cell, CL:0002320).
      - H1: fibroblast (CL:0000057) [commit_pole_a] [markers: DCN, LUM, PDGFRA, FBLN1, CFD]
      - H2: myofibroblast cell (CL:0000186) [commit_pole_b] [markers: ACTA2, TAGLN, POSTN, CTHRC1, COL11A1]
      - H3: connective tissue cell (CL:0002320) [shared_parent_continuum] [markers: DCN, LUM, PDGFRA, FBLN1, ACTA2]
------------------------------------------------------------------------------------
```

## 3. 与作者参考标签的准确性对比

导出注释结果后，运行 `scverity score` 按 `Cell Ontology` `is_a` 层级计算**方向准确率**（`Directional ACC`）与**宏平均 F1**（`Macro-F1`）：

```bash
scverity score --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/scores.json
```

```{figure} ../_static/figures/case1_baron_eval.png
:name: fig-zh-baron-eval
:alt: Baron 成人胰岛整体方向准确率、Macro-F1 与全部 13 类细胞 F1 评估图
:width: 100%
:align: center

Baron 成人胰岛参考真值评估（保留 100% 共 8,569 个细胞）：（左）全队列 `Directional ACC` 与 `Macro-F1` 汇总；（右）全部 13 类细胞逐类 `F1` 得分。
```

- 在 100% 保留全部 `8,569` 个细胞的前提下，全队列 `Directional ACC` 达 **`95.2%`**，`Macro-F1` 达 **`92.7%`**；
- 低频稀有的**施万细胞**（`n=13`，F1 `96.0%`）、**胰岛 PP 细胞**（`n=255`，F1 `97.1%`）与**胰岛 $\varepsilon$ 细胞**（`n=18`，F1 `84.8%`）均获得高准确度鉴定。

> **衔接下游分析**：在 [Scanpy 下游分析教程](../tutorials/06_custom_h5ad_and_scanpy.ipynb) 中，我们直接读取 `runs/baron/annotated.h5ad` 进行高纯度细胞筛选与供者伪批量构建。
