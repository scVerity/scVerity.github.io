# 案例二：关节半月板 — 酶解应激去混杂、闭环拆簇与连续过渡态

致密纤维软骨解离需长时间胶原酶消化。在人类膝关节半月板数据集（Fu *et al.*, *eLife* 2022，`34,962` 个细胞）中，**超过 85% 的细胞出现剧烈即刻早期与热休克应激**（`FOS/JUN/HSPA1A`），且内置人类跨器官预训练参考分类模型 `scManifold` 的 `201` 类规范词表未包含原生软骨细胞类（初始先验准确率仅 `12.4%`），同时存在大量周细胞–血管平滑肌连续过渡群（原作者标为 `PCL.1/2`）与单核–巨噬混合群。

## 1. 下载数据并运行注释

运行以下命令复现全流程（约 9.6 分钟）：

```bash
scverity assets pull --cohort meniscus

scverity annotate .scverity-runtime/data/cohorts/meniscus/input.h5ad \
  --cluster-workers 16 \
  --output runs/meniscus

scverity tui clusters --output runs/meniscus
```

Stage 3 自动拆分了混合髓系簇（簇数由 `10` 更新为 `11`；`Status = confirmed` 表示已确认单一 `Cell Ontology` 谱系，连续过渡态或周期遮蔽细胞在单细胞层面标为 `unresolved` 并在第 2.3 节输出竞争假设）：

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

## 2. 三阶段注释过程与生物学分析

```{figure} ../_static/figures/case2_meniscus_inrun.png
:name: fig-zh-meniscus-inrun
:width: 100%
:align: center

关节半月板注释演进：（A）Stage 1 初始 10 簇与 `scManifold` 参考先验 UMAP（软骨落入成纤维回退先验，髓系簇 `C7` 混杂）；（B）Stage 3 终审 UMAP（软骨谱系恢复，`C7` 拆出 `CD1c+ cDC2` 与巨噬细胞，壁细胞连续过渡群标为 `unresolved`）；（C）普遍 `FOS/HSPA1A` 应激背景下内源软骨基质（`COMP/ACAN/PRG4`）与 `C1QA`/`CD1C` 拆簇验证。
```

### 亮点一：在重度酶解应激且参考未覆盖时恢复软骨谱系（簇 `0–2`）

如图 **C** 第 4–5 列所示，`FOS` 与 `HSPA1A` 遍布全组织，按应激过滤会丢失绝大部分样本。`scVerity` 用 `UCell`（基于基因秩的模块评分）量化应激并屏蔽其对标志物排名的干扰，在簇 `0`（`8,137` 个细胞）的 8/8 名供者中检出完好保留的 `COMP/ACAN/PRELP/PRG4` 软骨基质程序（`7,053 / 8,137` 细胞阳性），推翻成纤维回退先验恢复**软骨细胞**（`CL:0000138`），同时拦截了仅由 `FOS` 驱动的伪亚群切分：

```text
Stage 1 (证据摘要) | 候选对比: chondrocyte vs. fibroblast
  Does the chondrocyte pattern or a fibroblast identity better explain cluster 1? The strongest direct evidence for chondrocyte is the same-barcode chondrocyte versus pericyte pattern: chondrocyte-only barcodes predominate (7,053 of 8,137), are higher than in cluster 5 in six of six donors, and 6,561 callable barcodes carry the exclusive chondrocyte pattern against the reference rival in eight donors. Counterevidence is the fibroblast program: extracellular-matrix fibroblast RNA is detected in nearly all cells, and the provider reference favors fibroblast of cardiac tissue. Local comparison with cluster 7 supports a matrix-producing target over a CFD/SERPINF1/CXCL12 neighbor program, but does not settle this lineage. The stress load is high, yet stress-disjoint lineage RNA persists in almost all cells, so it is a state rather than grounds for deleting them.

Stage 2 (初始判定) | chondrocyte (CL:0000138)
  The chondrocyte pattern is supported over fibroblast by exclusive chondrocyte detection in 7,053/8,137 barcodes and in 6,561/7,471 callable barcodes with 8/8 same-barcode donor wins (0 rival), whereas the fibroblast reference calls are not accompanied by a fibroblast-specific direct opponent after the chondrocyte pattern.

Stage 3 (复核结论) | chondrocyte (CL:0000138)
  Exclusive chondrocyte-pattern RNA is present in 7,053/8,137 cells and exceeds pericytes 0/8,137; the chondrocyte marker pattern is detected in 7,018/8,137 across 8/8 donors, with regulatory and homeostatic chondrocyte programs also detected across 8/8 donors. Fibroblast-matrix RNA is a shared ECM state, while minor dual RNA and fibroblast reference calls remain mixed-capture or ambient ambiguity; finer chondrocyte subtype attribution is not resolved.
```

### 亮点二：闭环拆簇分离 `CD1c+` 树突状细胞与巨噬细胞（`7 split 1` & `7 split 2`）

髓系母簇 `Cluster 7`（`2,278` 个细胞）内部检出与 `C1QA/B/C` 互斥的 `CD1C/FCER1A/CLEC10A` 抗原呈递亚群。Stage 3 自动执行局部拆簇并在 5 名供者上验证通过，将 `124` 个 **CD1c+ 髓系树突状细胞**（`7 split 1`, `CL:0002399`）从 `2,154` 个**巨噬细胞**（`7 split 2`, `CL:0000235`）中精准分离：

:::{dropdown} 查看拆分子簇 7 split 1（CD1c+ 树突状细胞）的三阶段推理摘要
```text
Stage 1 (证据摘要) | 候选对比: macrophage vs. monocyte
  Is the macrophage program dominant, or a monocyte state? The strongest direct evidence is the macrophage-only RNA pattern (C1QA or C1QC with MRC1 or APOE) present in 1,038 of 2,225 LST1/TYROBP-positive barcodes, monocyte-only RNA in 22, and the local majority program of C1QA, AIF1 and HLA-DRA beating an adjacent cluster-9 neighborhood in all five donors. Against that, a large monocyte-pattern-free fraction (neither in 1,163 cells) and 372 graph-neighbor lymphoid cells show that not all of cluster 8 is macrophage by RNA alone; the single-donor comparison constrains cluster 9 only. The 1,797-cell local population is massively separated from cluster 9 (AUC 0.98), so the 481-cell CXCL3/IL1B/CXCL1-high subpopulation is an activation state rather than an identity change. The same-prior comparison against displaced alveolar-macrophage neighbors was partial and available for only one to two donors for the revisable myeloid subtypes, so dendritic identity is not strongly supported. TNF–NF-κB rank and immediate-early RNA are activation, not lineage.

Stage 2 (初始判定) | macrophage (CL:0000235)
  Macrophage-associated MRC1 RNA dominates (1,516 macrophage-only and 229 both versus 57 monocyte-only), and C1QC/C1QA/C1QB co-detection exceeds the remainder in all seven donors, separating macrophage from monocyte.

Stage 3 (复核结论) | CD1c-positive myeloid dendritic cell (CL:0002399)
  Direct same-cell FCER1A/CD1C and CD1E/CLEC10A programs strongly favor CD1c-positive conventional dendritic cells over macrophages, including against closest neighbor cluster 8; a coherent minority CD1C/FCER1A tail and the 29/124 co-detections with macrophage RNA remain mixed-capture versus ambient possibilities.
```
:::

### 亮点三：识别连续分化过渡态并输出待确认假设

半月板血管壁细胞呈现周细胞（`RGS5/NOTCH3`）向血管平滑肌（`MYH11/ACTA2`）的连续表达梯度（原作者标为 `PCL.1/2`）。在排除批次内 `3-MAD`（3 倍中位数绝对偏差）离群、`DecontX` 环境污染与 `scDblFinder` 双细胞伪影后，系统将其标为 `annotation_status = "unresolved"`；运行 `scverity tui hypotheses --output runs/meniscus` 即可查看并在终端交互界面 `scVerity TUI` 中裁决：

| 假设编号 | 所在簇 | 细胞数 | 连续过渡 / 待确认竞争身份（支持基因） |
| :--- | :---: | ---: | :--- |
| `HYP-001-mural_pericyte_vsmc_continuu` | `4, 6` | 1,882 | `pericyte` (CL:0000669: RGS5, NOTCH3, KCNJ8, ABCC9) vs. `vascular associated smooth muscle cell` (CL:0000359: MYH11, CNN1, PLN, ACTG2) |
| `HYP-002-monocyte_macrophage_differen` | `7 split 1, 7 split 2` | 832 | `monocyte` (CL:0000576: CD14, FCN1, S100A8, S100A9) vs. `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) |
| `HYP-003-macrophage_cdc2_mononuclear_` | `7 split 1, 7 split 2` | 18 | `macrophage` (CL:0000235: C1QA, C1QB, C1QC, MRC1) vs. `conventional dendritic cell` (CL:0000990: CD1C, FCER1A, CLEC10A, CD1E) |
| `HYP-004-endothelial_arterio_capillar` | `5` | 62 | `endothelial cell of artery` (CL:1000413: GJA5, SEMA3G, BMX, DKK2) vs. `capillary endothelial cell` (CL:0002144: CA4, RGCC, FCN3, BTNL9) |

## 3. 与作者参考标签的准确性对比

本数据集 `27,953` 个细胞具有明确单一谱系参考真值（其余 `7,009` 个细胞在原论文中为复合标签 `PCL.1/2`、`Mac.Mo` 或 `Cycling`，全部保留在 `34,962` 个输出细胞中并对应上方过渡态假设）。运行 `scverity score` 按 `Cell Ontology` `is_a` 层级计算**方向准确率**（`Directional ACC`：命中参考真值或其合法更细 `is_a` 子类记为正确）与**宏平均 F1**（`Macro-F1`：出现真值类别的等权平均 F1）：

```bash
scverity score --analysis runs/meniscus/analysis \
  --reference .scverity-runtime/data/cohorts/meniscus/reference.tsv \
  --output runs/meniscus/scores.json
```

```{figure} ../_static/figures/case2_meniscus_eval.png
:name: fig-zh-meniscus-eval
:width: 100%
:align: center

关节半月板准确性评估（27,953 个单一谱系参考真值细胞）：（左）三阶段方向准确率（Directional ACC）与 Macro-F1 同图跃升；（右）逐类 F1 对比。
```

- 在不删除任何应激细胞的前提下，`Directional ACC` 由 `12.4%` 跃升至 `86.7%`（`+74.3` 个百分点），`Macro-F1` 达 `74.4%`；
- `23,790` 个**软骨细胞**的 F1 由 `0.0%` 恢复至 `93.1%`，**树突状细胞** F1 达 `92.0%`。
