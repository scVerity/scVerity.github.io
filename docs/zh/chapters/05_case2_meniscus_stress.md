# 案例二：关节半月板 — 酶解应激去混杂、闭环拆簇与连续过渡态

致密纤维软骨解离需长时间胶原酶消化。在人类膝关节半月板数据集（Fu *et al.*, *eLife* 2022，`34,962` 个细胞）中，绝大多数细胞出现强烈的即刻早期与热休克应激（`FOS/JUN/HSPA1A`），同时组织内既包含预训练参考词表未覆盖的关节软骨细胞，又存在周细胞—血管平滑肌连续过渡群（原作者标为 `PCL.1/2`）与单核—巨噬连续群（原作者标为 `Mac.Mo`）。

## 1. 下载数据并运行注释

```bash
scverity assets pull --cohort meniscus

scverity annotate .scverity-runtime/data/cohorts/meniscus/input.h5ad \
  --cluster-workers 16 \
  --output runs/meniscus

scverity tui clusters --output runs/meniscus
```

`scverity tui clusters --output runs/meniscus` 终端输出（Stage 3 自动拆分混合髓系簇后由 `10` 簇细化为 `11` 簇）：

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

## 2. 应激去混杂、混合簇拆分与连续过渡态发现

```{figure} ../_static/figures/case2_meniscus_inrun.png
:name: fig-zh-meniscus-inrun
:alt: 关节半月板初始无监督分簇 UMAP、终审拆簇注释 UMAP 与基质及应激基因点图
:width: 100%
:align: center

关节半月板分析结果：（A）初始无监督 10 簇 UMAP（`C0–C9`）；（B）`scVerity` 终审注释 UMAP（准确鉴定软骨与基质细胞，将髓系混合簇 `C7` 拆分为 `CD1c+ cDC2` 与巨噬细胞，并将血管壁连续过渡群标为 `unresolved`）；（C）普遍 `FOS/HSPA1A` 应激背景下内源软骨基质（`COMP/ACAN/PRG4`）与 `C1QA`/`CD1C` 拆簇验证。
```

1. **正交剥离酶解应激并鉴定参考未覆盖软骨谱系**：如图 **C** 第 4–5 列所示，`FOS` 与 `HSPA1A` 遍布全组织，按应激阈值删细胞会丢失绝大部分样本。沿笛卡尔属性基空间将技术混杂轴 $\mathcal{T}_{\mathrm{QC}}$ 与核心谱系轴 $\mathcal{L}_{\mathrm{CL}}$ 解耦后，系统依据跨供者一致保留的 `COMP/ACAN/PRG4` 软骨基质程序准确鉴定出**软骨细胞**（`CL:0000138`）。
2. **闭环拆簇分离树突状细胞与巨噬细胞**：初始簇 `C7` 同时包含两套互斥的抗原呈递与吞噬程序。Stage 3 验证跨供者可分性后将 `C7` 局部拆分为 `124` 个 **`CD1c+` 髓系树突状细胞**（`7 split 1`，`CL:0002399`，高表达 `CD1C/FCER1A/CLEC10A`）与 `2,154` 个**巨噬细胞**（`7 split 2`，`CL:0000235`，高表达 `C1QA/C1QC/MRC1`）。
3. **如实保留连续空间梯度与周期遮蔽群**：运行 `scverity tui hypotheses --output runs/meniscus` 可查看系统抛出的连续过渡态与周期假设——精确覆盖了半月板周细胞 $\leftrightarrow$ 血管平滑肌壁细胞连续群（`HYP-001`，对应原论文复合标签 `PCL.1/2`）、单核 $\leftrightarrow$ 巨噬浸润连续群（`HYP-002`，对应 `Mac.Mo`）、半月板内外区纤维—软骨空间连续梯度（`HYP-006`）以及 `MKI67/TOP2A+` 增殖白细胞（`HYP-008`，对应 `Cycling`）。

## 3. 与作者参考标签的准确性对比

本数据集全部 `34,962` 个输入细胞均完整保留在 `annotated.h5ad` 中；其中 `27,953` 个细胞具有明确的单一谱系参考真值（其余 `7,009` 个细胞在原论文中标为跨谱系复合或纯周期标签 `PCL.1/2`、`Mac.Mo`、`Cycling`）：

```bash
scverity score --analysis runs/meniscus/analysis \
  --reference .scverity-runtime/data/cohorts/meniscus/reference.tsv \
  --output runs/meniscus/scores.json
```

```{figure} ../_static/figures/case2_meniscus_eval.png
:name: fig-zh-meniscus-eval
:alt: 关节半月板整体方向准确率、Macro-F1 与逐细胞类型 F1 评估图
:width: 100%
:align: center

关节半月板参考真值评估（27,953 个单一谱系参考真值细胞）：（左）`Directional ACC` 与 `Macro-F1` 汇总；（右）各细胞类型 `F1` 得分。
```

- 在不删除任何应激细胞的前提下，全队列 `Directional ACC` 达 **`86.7%`**，`Macro-F1` 达 **`74.4%`**；
- `23,790` 个**软骨细胞** F1 达 **`93.1%`**，局部拆簇分离出的**树突状细胞** F1 达 **`92.0%`**，肥大细胞（`100.0%`）、血管内皮（`99.4%`）与 T 细胞（`98.8%`）均保持高纯度。
