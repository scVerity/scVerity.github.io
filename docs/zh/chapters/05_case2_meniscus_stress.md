# 膝关节半月板（Fu et al.）：解离应激干扰下的软骨注释与髓系亚群拆分

致密纤维软骨组织的单细胞悬液制备通常需要长时间胶原酶消化。在人类膝关节半月板数据集（Fu *et al.*, *eLife*, 2022；共 34,962 个细胞）中，酶解过程诱发了全组织范围的即刻早期反应与热休克应激基因（*FOS*、*JUN*、*HSPA1A*）强表达；同时，关节软骨细胞往往不在常规血液或内脏单细胞参考集覆盖范围内，且组织内天然包含周细胞—血管平滑肌过渡群与单核—巨噬连续群。

## 1. 下载数据并运行注释

```bash
scverity assets pull --cohort meniscus

scverity annotate .scverity-runtime/data/cohorts/meniscus/input.h5ad \
  --cluster-workers 16 \
  --output runs/meniscus

scverity tui clusters --output runs/meniscus
```

`scverity tui clusters --output runs/meniscus` 终端输出如下（Stage 3 对混合髓系簇 C7 执行跨供体复验拆分后，由初始 10 簇细化为 11 簇）：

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

## 2. 解离应激背景下的软骨谱系识别与髓系亚群拆分

```{figure} ../_static/figures/case2_meniscus_inrun.png
:name: fig-zh-meniscus-inrun
:alt: 膝关节半月板初始无监督分簇 UMAP、最终拆簇注释 UMAP 与软骨基质及应激基因气泡图
:width: 100%
:align: center

膝关节半月板注释结果：（A）初始无监督 10 簇 UMAP（C0–C9）；（B）`scVerity` 最终 Cell Ontology 注释 UMAP（识别软骨与成纤维细胞群，将混合髓系簇 C7 拆分为 CD1c<sup>+</sup> 髓系树突状细胞与巨噬细胞，并将血管壁过渡群标为 `unresolved`）；（C）普遍高表达 *FOS*、*HSPA1A* 的应激背景下，内源软骨细胞外基质基因（*COMP*、*ACAN*、*PRG4*）与髓系拆簇标志物（*C1QA*、*CD1C*）的表达分布。
```

观察图 **C** 第 4–5 列可见，*FOS* 与 *HSPA1A* 在软骨、成纤维、血管内皮及免疫细胞中均呈高比例高表达；若按解离应激评分进行硬阈值剔除，将损失绝大部分有效组织细胞。`scVerity` 在邻域建图与差异统计中抑制了急性应激基因对细胞距离的主导作用，将应激程度单独记入质控指标，进而依据跨供体一致表达的软骨细胞外基质转录本（*COMP*、*ACAN*、*PRG4*、*CILP*）将 C0、C1、C2 准确注释为软骨细胞（`chondrocyte`，`CL:0000138`）。同时，初始髓系簇 C7 内部混有树突状细胞抗原呈递程序与巨噬细胞补体/吞噬程序；Stage 3 在原始整数计数上检验跨供体差异可分性后，将其局部拆分为 124 个 CD1c<sup>+</sup> 髓系树突状细胞（`7 split 1`，`CL:0002399`，特异表达 *CD1C*、*FCER1A*、*CLEC10A*）与 2,154 个巨噬细胞（`7 split 2`，`CL:0000235`，特异表达 *C1QA*、*C1QC*、*MRC1*）。

此外，半月板微环境中的连续分化与空间分带特征在 `scverity tui hypotheses --output runs/meniscus` 中以结构化待复核条目的形式保留下来：标记出的血管壁周细胞—平滑肌连续过渡群（`HYP-001`）、单核—巨噬浸润连续群（`HYP-002`）、半月板内区至外区的纤维—软骨空间转录梯度（`HYP-006`）以及 *MKI67*<sup>+</sup>/*TOP2A*<sup>+</sup> 增殖白细胞群（`HYP-008`），恰好对应 Fu *et al.* 原论文人工定义的复合或周期状态标签 `PCL.1/2`（pericyte-like mural cells）、`Mac.Mo` 与 `Cycling`。

## 3. 与原文献参考标签对比

全部 34,962 个细胞均保留在 `annotated.h5ad` 中参与建图与导出。原文献参考标签中有 27,953 个细胞具有明确的单一 Cell Ontology 谱系对应关系（其余 7,009 个细胞在原文中标注为跨谱系复合标签 `PCL.1/2`、`Mac.Mo` 或纯细胞周期标签 `Cycling`，不强行赋予单一终端谱系真值）：

```bash
scverity score --cohort meniscus \
  --analysis runs/meniscus/analysis \
  --reference .scverity-runtime/data/cohorts/meniscus/reference.tsv \
  --output runs/meniscus/scores.json
```

```{figure} ../_static/figures/case2_meniscus_eval.png
:name: fig-zh-meniscus-eval
:alt: 膝关节半月板整体准确率 ACC、Macro-F1 与逐细胞类型 F1 评估图
:width: 100%
:align: center

膝关节半月板参考标签评估（27,953 个具单一谱系参考标签的细胞）：（左）全队列 ACC 与 Macro-F1；（右）各参考细胞类型的 F1 得分。
```

在这 27,953 个单一谱系参考细胞上，`scVerity` 的 ACC 为 86.8%，Macro-F1 为 73.7%。其中 23,790 个软骨细胞的 F1 达到 93.1%，经局部拆分得到的树突状细胞 F1 达到 88.9%，肥大细胞（100.0%）、血管内皮细胞（99.9%）与 T 细胞（96.2%）也均保持高一致性。
