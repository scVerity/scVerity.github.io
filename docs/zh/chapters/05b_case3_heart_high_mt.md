# 案例三：成人心脏 — 高线粒体实质细胞保护、跨平台整合与亚群拆分

心脏、肾小管、肝实质等高耗能器官富含氧化磷酸化线粒体，健康成年心肌细胞的**线粒体 UMI 占比常达 40%–75%**。在人类成人心脏跨平台数据集（Tabula Sapiens Heart，`25,832` 个细胞，混合 `10x 3' v3` 与 `Smart-seq2` 双平台及 Ensembl 基因 ID）中，传统 `>20%` 线粒体硬阈值会误删大批正常心肌细胞，同时高丰度线粒体 RNA 会稀释细胞核谱系基因信号。

## 1. 下载数据并运行注释

```bash
scverity assets pull --cohort heart

scverity annotate .scverity-runtime/data/cohorts/heart/input.h5ad \
  --cluster-workers 16 \
  --output runs/heart

scverity tui clusters --output runs/heart
```

`scverity tui clusters --output runs/heart` 终端输出（Stage 3 自动完成 3 次跨供者复现局部拆簇，将初始 `16` 簇细化为最终 `19` 簇）：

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

## 2. 高线粒体心肌保护、解剖腔室细分与闭环拆簇

```{figure} ../_static/figures/case3_heart_inrun.png
:name: fig-zh-heart-inrun
:alt: 成人心脏初始无监督 16 簇 UMAP、终审 19 簇 UMAP 与高线粒体心肌核基因复杂度散点图
:width: 100%
:align: center

成人心脏跨平台分析结果：（A）初始无监督 16 簇 UMAP（`C0–C15`）；（B）Stage 3 经 3 次局部拆簇后的 19 簇终审 UMAP（细分心房肌与心室肌，拆出血管平滑肌与 NK 细胞）；（C）线粒体占比与细胞核检出基因复杂度 $\log_{10}(\mathrm{Nuclear\ Genes\ Detected})$ 散点图（`20%` 虚线右侧高线粒体心肌细胞核复杂度完整，获 100% 保护保留）。
```

1. **保护高线粒体健康心肌细胞并细分心房/心室腔室**：观察图 **C**，红色散点（心肌细胞）虽大量位于 `20%` 线粒体过滤线右侧，但纵轴**细胞核检出基因数**与常规细胞相当。系统在生理状态轴 $\mathcal{S}_{\mathrm{state}}$ 与质控轴 $\mathcal{T}_{\mathrm{QC}}$ 上将其识别为高氧化代谢负荷而非细胞破裂，消除线粒体稀释后按心室特异（`MYL2/MYL3/MYH7/IRX4/HEY2`）与心房特异（`NPPA/MYL7/MYL4`）标志物解析出**心室心肌细胞**（`CL:2000046`）与**心房心肌细胞**（`CL:0002129`）。
2. **局部拆簇分离血管平滑肌与自然杀伤（NK）细胞**：Stage 3 在壁细胞混合簇 `C5` 内跨供者拆出 `700` 个 `MYH11+` **血管平滑肌细胞**（`5 split 1`，`CL:0000359`）与 `2,807` 个 `RGS5/ABCC9+` **周细胞**（`5 split 2`，`CL:0000669`）；在细胞毒淋巴簇 `C10` 内拆出 `50` 个 `KLRD1/KIR3DL2+` TCR 阴性 **NK 细胞**（`10 split 1`，`CL:0000623`）与 `460` 个 **`CD8+` 细胞毒性 T 细胞**（`10 split 2`）。
3. **输出微血管与心腔过渡态假设**：通过 `scverity tui hypotheses --output runs/heart` 可进一步查看周细胞—平滑肌壁细胞连续群、动静脉—毛细血管内皮分带连续群及双心腔肌小节共表达过渡群的结构化竞争假设。

## 3. 与作者参考标签的准确性对比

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

成人心脏跨平台队列参考真值评估（25,832 个细胞，`10x 3' v3` + `Smart-seq2`）：（左）`Directional ACC` 与 `Macro-F1` 汇总；（右）主要细胞类型 `F1` 得分。
```

- 在 100% 保留全部高线粒体心肌细胞并跨 `10x 3' v3` 与 `Smart-seq2` 双平台自动整合的条件下，全队列 `Macro-F1` 达 **`70.1%`**（`Directional ACC` 为 `46.3%`）；
- 心脏成纤维细胞（`96.3%`）、周细胞（`86.3%`）、巨噬细胞（`79.0%`）、`CD8+` T 细胞（`70.3%`）与血管平滑肌细胞（`67.4%`）均保持高精度（注：原参考表将心脏血管统一标为按器官命名的 `cardiac endothelial cell CL:0010008`，而 `scVerity` 进一步细分出 `CA4/RGCC+` 毛细血管内皮与 `ACKR1+` 静脉内皮亚型，在严格 `Cell Ontology` `is_a` 分支下二者属正交命名轴）。
