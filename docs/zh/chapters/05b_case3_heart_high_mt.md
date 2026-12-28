# 成人跨平台心脏（Tabula Sapiens）：高线粒体心肌质控与心腔/血管亚群细分

心肌、肾近端小管与肝实质等高耗能组织的健康实质细胞富含氧化磷酸化线粒体，单细胞测序中线粒体 UMI 占比常达 40%–75%。在混合 10x Chromium 3' v3 与 Smart-seq2 双平台且采用 Ensembl 基因 ID 的 Tabula Sapiens 成人心脏数据集（25,832 个细胞）中，直接套用常规 `>20%` 线粒体硬阈值会误删大量正常心肌细胞，而高丰度线粒体转录本也会稀释细胞核谱系基因的相对丰度。

## 1. 下载数据并运行注释

```bash
scverity assets pull --cohort heart

scverity annotate .scverity-runtime/data/cohorts/heart/input.h5ad \
  --cluster-workers 16 \
  --output runs/heart

scverity tui clusters --output runs/heart
```

`scverity tui clusters --output runs/heart` 输出结果如下（Stage 3 经跨供体差异复验完成 3 次局部拆分，将初始 16 簇细化为 19 簇）：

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

## 2. 高线粒体心肌细胞质控鉴别与局部亚群拆分

```{figure} ../_static/figures/case3_heart_inrun.png
:name: fig-zh-heart-inrun
:alt: 成人心脏初始无监督 16 簇 UMAP、最终 19 簇 UMAP 与高线粒体心肌细胞核基因复杂度散点图
:width: 100%
:align: center

成人心脏跨平台注释结果：（A）初始无监督 16 簇 UMAP（C0–C15）；（B）Stage 3 经 3 次局部拆簇后的 19 簇最终 UMAP（区分心房肌与心室肌，拆出血管平滑肌细胞与 NK 细胞）；（C）线粒体 UMI 占比与细胞核检出基因复杂度 $\log_{10}(\mathrm{Nuclear\ Genes\ Detected})$ 联合分布（20% 虚线右侧的心肌细胞具有完整的细胞核转录本复杂度）。
```

图 **C** 展示了单细胞线粒体转录本占比与细胞核检出基因复杂度 $\log_{10}(\mathrm{Nuclear\ Genes\ Detected})$ 的二维分布。20% 虚线右侧的红色心肌细胞点群尽管线粒体占比高达 40%–75%，其纵轴细胞核检出基因数仍与非心肌细胞相当，符合完整高代谢实质细胞的特征，而非胞质外泄导致核转录本匮乏的破损液滴。`scVerity` 结合组织生理特征避免将这些正常心肌细胞误标为低质量离群点，并在校正线粒体丰度稀释后，依据心室肌标志物（*MYL2*、*MYL3*、*MYH7*、*IRX4*、*HEY2*）与心房肌标志物（*NPPA*、*MYL7*、*MYL4*）区分出心室心肌细胞（`CL:2000046`）与心房心肌细胞（`CL:0002129`）。

在血管壁与免疫细胞群中，Stage 3 通过跨供体差异复验拆解了两个典型的混合簇（图 **B**）：将壁细胞簇 C5 拆分为 700 个 *MYH11*<sup>+</sup> 血管平滑肌细胞（`5 split 1`，`CL:0000359`）与 2,807 个 *RGS5*<sup>+</sup>/*ABCC9*<sup>+</sup> 周细胞（`5 split 2`，`CL:0000669`）；将细胞毒淋巴细胞簇 C10 拆分为 50 个 TCR 阴性自然杀伤（NK）细胞（`10 split 1`，`CL:0000623`，表达 *KLRD1*、*KIR3DL2*）与 460 个 CD8<sup>+</sup> $\alpha\beta$ 细胞毒性 T 细胞（`10 split 2`）。运行 `scverity tui hypotheses --output runs/heart` 可进一步查看壁细胞连续群、动静脉—毛细血管内皮分带及双心腔肌小节共表达细胞的待复核假设。

## 3. 与 Tabula Sapiens 参考标签对比及本体命名轴讨论

```bash
scverity score --analysis runs/heart/analysis \
  --reference .scverity-runtime/data/cohorts/heart/reference.tsv \
  --output runs/heart/scores.json
```

```{figure} ../_static/figures/case3_heart_eval.png
:name: fig-zh-heart-eval
:alt: 成人心脏跨平台队列整体方向准确率、Macro-F1 与主要细胞类型 F1 评估图
:width: 100%
:align: center

成人心脏跨平台队列参考标签评估（25,832 个细胞，10x Chromium 3' v3 + Smart-seq2）：（左）全队列 Directional ACC 与 Macro-F1；（右）主要参考细胞类型的 F1 得分。
```

在完整保留高线粒体心肌细胞并跨 10x 3' v3 与 Smart-seq2 双平台联合分析的条件下，全队列 Macro-F1 为 70.1%（其中占比较高的心脏成纤维细胞 F1 为 96.3%、周细胞 86.3%、巨噬细胞 79.0%、CD8<sup>+</sup> T 细胞 70.3%、血管平滑肌细胞 67.4%），而按冻结参考轴严格计算的 `is_a` 方向准确率（Directional ACC）为 46.3%。

Macro-F1 与 Directional ACC 之间的差异主要源于血管内皮细胞（占全队列细胞总数逾 38%）在 Cell Ontology 中的多轴分类结构：Tabula Sapiens 参考集按**所属解剖器官**将心脏血管内皮统一标注为 `cardiac endothelial cell`（`CL:0010008`），而 `scVerity` 依据 *CA4*/*RGCC* 与 *ACKR1* 等血管床标志基因将其中部分亚群按**血管口径类型**细分为毛细血管内皮细胞（`capillary endothelial cell`，`CL:0002144`）或静脉内皮细胞（`vein endothelial cell`，`CL:0002543`）。在 Cell Ontology 的 `is_a` 有向无环图中，按血管床划分的内皮子类并不位于 `cardiac endothelial cell` 子树之下，因此在严格单轴 `is_a` 计分规则下被记为跨分支差异。下游分析时可根据课题关注的是器官特异内皮还是动静脉/毛细血管分带选择相应粒度。
