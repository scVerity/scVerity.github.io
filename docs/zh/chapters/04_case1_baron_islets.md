# 成人胰岛（Baron et al.）：高分泌环境 RNA 背景与簇内稀有亚群识别

Baron *et al.*（*Cell Systems*, 2016）成人胰腺胰岛数据集包含来自 4 名供体、12 个 inDrop 测序文库的 8,569 个单细胞。该数据集体现了内分泌与外分泌组织单细胞注释中的两类典型情形：一是胰岛激素（*INS*、*GCG*、*SST*）与腺泡消化酶（*PRSS1*、*CTRB1*）表达丰度极高，细胞裂解释放的环境游离 RNA（ambient RNA）广泛渗入各液滴背景；二是全队列仅十余个细胞的施万细胞（Schwann cell）与胰岛 $\varepsilon$ 细胞嵌在邻近较大细胞簇内部，常规按簇多数投票（cluster-level majority voting）容易将其掩盖。

## 1. 下载数据并运行注释

拉取示例队列数据并执行批处理注释：

```bash
scverity assets pull --cohort baron

scverity annotate .scverity-runtime/data/cohorts/baron/input.h5ad \
  --cluster-workers 16 \
  --output runs/baron

scverity tui clusters --output runs/baron
```

`scverity tui clusters --output runs/baron` 输出的 13 个初始基准簇注释汇总表如下：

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

## 2. 结果解读：主群谱系区分、簇内稀有亚群与微血管连续梯度

```{figure} ../_static/figures/case1_baron_inrun.png
:name: fig-zh-baron-inrun
:alt: Baron 成人胰岛初始无监督分簇 UMAP、最终 Cell Ontology 注释 UMAP 与标志基因气泡图
:width: 100%
:align: center

Baron 成人胰岛注释结果：（A）初始无监督基准分簇 UMAP（C0–C12）；（B）`scVerity` 最终 Cell Ontology 注释 UMAP（描边点群标出胰岛 PP 细胞以及在簇内单细胞粒度检出的胰岛 $\varepsilon$ 细胞与施万细胞）；（C）主要内分泌、外分泌及神经胶质（*SOX10*、*PLP1*）与 $\varepsilon$ 细胞（*GHRL*）标志基因表达分布。
```

从图 **C** 前两列可以看到，*INS*、*GCG* 及外分泌消化酶基因在非内分泌细胞簇中也存在低比例、低丰度的背景信号，符合胰岛悬液环境游离 RNA 的渗入特征。`scVerity` 结合多基因谱系特异标志组合（如 $\alpha$ 细胞的 *GCG*、*IRX2*，$\beta$ 细胞的 *INS*、*IAPP*、*HADH*，$\delta$ 细胞的 *SST*、*RBP4*，PP 细胞簇 C7 的 *PPY*，腺泡细胞的 *PRSS1*、*CTRB1*、*SPINK1* 及导管上皮的 *KRT19*）与 DecontX 单细胞背景估计，区分了各内分泌与外分泌主群。

对于初始基准聚类中未能独立成簇的极低频细胞，间质簇 C4（共 466 个细胞，主体表达 *PDGFRB*、*COL6A2*，主标签为胰腺星状细胞 `CL:0002410`）内部包含一小群跨供体共表达神经嵴胶质转录因子与髓鞘基因（*SOX10*、*PLP1*、*S100B*、*NGFR*）的单细胞。Stage 3 不沿用整簇统一标签，而是在簇内单细胞粒度识别出这 12 个施万细胞（`CL:0002573`），并在内分泌簇边界识别出 15 个高表达胃饥饿素基因 *GHRL* 的胰岛 $\varepsilon$ 细胞（`CL:0005019`）（图 **B** 描边亚群与图 **C** 右侧两列）。

与此同时，胰岛微血管与间质中存在若干平滑渐变的转录状态。运行 `scverity tui hypotheses --output runs/baron` 可查看系统标记出的 5 组连续过渡态细胞群（共覆盖 209 个质控达标单细胞），包括血管壁周细胞—平滑肌过渡（`HYP-001`）、单核—巨噬分化过渡（`HYP-002`）、动脉/静脉—毛细血管内皮空间分带（`HYP-003`、`HYP-004`）以及成纤维—肌成纤维激活梯度（`HYP-005`）：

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

## 3. 与原文献参考标签对比

使用 `scverity score --cohort baron` 基于统一审查的参考标签映射表（`configs/benchmark/label_mapping.csv`，预测与参考细胞身份一致或为更细亚型记对）对照原文献发布的细胞标签计算准确率（ACC）与宏平均 F1（Macro-F1）：

```bash
scverity score --cohort baron \
  --analysis runs/baron/analysis \
  --reference .scverity-runtime/data/cohorts/baron/reference.tsv \
  --output runs/baron/scores.json
```

```{figure} ../_static/figures/case1_baron_eval.png
:name: fig-zh-baron-eval
:alt: Baron 成人胰岛整体准确率 ACC、Macro-F1 与 13 类细胞逐类 F1 评估图
:width: 100%
:align: center

Baron 成人胰岛参考标签评估（全部 8,569 个细胞）：（左）全队列 ACC 与 Macro-F1；（右）13 类参考细胞群的逐类 F1 得分。
```

在保留全部 8,569 个细胞的条件下，全队列 ACC 为 95.2%，13 个参考类别的 Macro-F1 为 92.6%。其中低频施万细胞（参考集 $n=13$，F1 为 96.0%）、胰岛 $\varepsilon$ 细胞（$n=18$，F1 为 84.8%）以及胰岛 PP 细胞（$n=255$，F1 为 97.1%）均与原文献注释高度一致。在后续的 [Scanpy 下游与 Pseudobulk 教程](../tutorials/06_custom_h5ad_and_scanpy.ipynb)中，我们将直接读取本案例输出的 `runs/baron/annotated.h5ad` 演示按质控字段筛选细胞与构建供体级 pseudobulk 矩阵。
