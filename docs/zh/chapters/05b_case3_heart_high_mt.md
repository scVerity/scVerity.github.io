# 案例三：成人心脏 — 高线粒体实质细胞保护、跨平台整合与亚群拆分

心脏、肾小管、肝实质等高耗能器官富含氧化磷酸化线粒体，**健康成年心肌细胞的线粒体 UMI 占比常达 40%–75%**。在人类成人心脏跨平台数据集（Tabula Sapiens Heart，`25,832` 个细胞，混合 `10x 3' v3` 与 `Smart-seq2` 双平台且使用 `60,606` 个 Ensembl 基因编号）中，传统 `>20%` 线粒体阈值会误删大批正常心肌细胞，而超高丰度的线粒体 RNA 还会严重稀释细胞核谱系基因的相对表达量。

## 1. 下载数据并运行注释

运行以下命令即可完成 Ensembl 基因映射、双平台核转录组建模与三阶段闭环注释：

```bash
scverity assets pull --cohort heart

scverity annotate .scverity-runtime/data/cohorts/heart/input.h5ad \
  --cluster-workers 16 \
  --output runs/heart

scverity tui clusters --output runs/heart
```

系统在 Stage 3 自动完成了 **3 次跨供者验证的局部拆簇**，将初始 `16` 个簇细化为最终 `19` 个细胞簇（表中 `Status = confirmed` 表示已确认单一 `Cell Ontology` 身份，区别于表示连续过渡态或待定身份的 `unresolved`）：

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

## 2. 三阶段注释过程与生物学分析

在下方演进图中，图 **A** 展示 Stage 1 初始分簇及内置预训练全转录组参考分类模型 **`scManifold`**（提供单细胞初始 `Cell Ontology` 先验）的预测分布：

```{figure} ../_static/figures/case3_heart_inrun.png
:name: fig-zh-heart-inrun
:width: 100%
:align: center

成人心脏注释演进：（A）Stage 1 初始 16 簇与 `scManifold` 参考先验 UMAP（心肌细胞仅停留在泛心肌上位类，壁细胞 `C5` 与细胞毒淋巴簇 `C10` 内部混杂）；（B）Stage 3 经 3 次闭环拆簇后的 19 簇终审 UMAP（解析出心房肌与心室肌，拆出血管平滑肌与 NK 细胞）；（C）线粒体占比与细胞核检出基因复杂度散点图（20% 虚线右侧的高线粒体心肌细胞具完整核基因复杂度，获 100% 保护保留）。
```

### 亮点一：保护高线粒体心肌细胞并精细区分心室肌与心房肌（簇 `13` & 簇 `2`）

观察图 **C**：红色散点（心肌细胞）大量分布在传统 `20%` 线粒体过滤线右侧，但它们的纵轴**细胞核检出基因数（`1,000–5,000` 个核基因）**与左侧常规细胞完全相当，证明细胞核完好无损。`scVerity` 在批次内 `3-MAD`（3 倍校正中位数绝对偏差）筛查中自动保护具完整核基因复杂度的高线粒体心肌细胞，并改按**细胞核总 UMI（剔除 `MT-*`）**做归一化消除稀释效应，进而根据守恒心室转录因子 `IRX4/HEY2` + 心室肌球蛋白 `MYL2/MYL3/MYH7`（簇 `13` 中 `375/375` 肌节阳性细胞专一检出）与心房 `NPPA/MYL7/MYL4`（簇 `2` 中 `7,850/7,929` 细胞阳性），将泛心肌先验精准细分为**心室心肌细胞（`CL:2000046`）**与**心房心肌细胞（`CL:0002129`）**（注：模型推理判词以英文记录）：

```text
Stage 1 (证据摘要) | 候选对比: Ventricular cardiac muscle cell vs. Regular atrial cardiac myocyte
  Are these ventricular or atrial cardiomyocytes? Among 375 sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only, and versus matched cluster 16 the same pattern is 67/67 versus 0/86 (2/2 donors). MYH7/MYH6 are higher and VCAN/MYH11 lower in pseudobulk (3/3 donors), and specific markers ANKRD2, NRAP, S100A1 and oxidative phosphorylation GSEA favor the cluster. The 204/382 atrial-plus-ventricular co-detections are joint detection, not co-expression, and the minority endothelial vessel RNA (18/382) does not change the dominant program. Reference calls are cardiac muscle cell rather than atrial, and the muscle/slow/fast curated marker library candidates are non-specific; QC is low UMI and 19.5% mitochondrial RNA, which raises ambient concern but does not exclude identity.

Stage 2 (初始判定) | ventricular cardiac muscle cell (CL:2000046)
  Among sarcomere-positive barcodes, ventricular-only RNA is 375/375 with no atrial-only pattern, and matched cluster 16 shows 67/67 ventricular-only versus 0/86 atrial-only in 2/2 donors, with ANKRD2, NRAP and S100A1 supporting ventricular cardiomyocyte rather than regular atrial myocyte.

Stage 3 (复核结论) | ventricular cardiac muscle cell (CL:2000046)
  Ventricular cardiac muscle cell RNA (MYL2/MYL3/MYH7) dominates (375/375 classified cardiomyocyte barcodes), with 377/382 positive on subtype markers and MYH7/MYH6 enriched across donors. MYL7/atrial co-detection in 204/382 and low-RNA/high-mt tails are minority technical or state caveats.

  簇内单细胞精细修正:
    • 189 个细胞 -> endothelial cell of artery (CL:1000413): Endothelial cell of artery markers EFNB2, SOX17, HEY1, DLL4 and SEMA3G are enriched while capillary CA4, EDNRB, RGS5 and PROX1 are absent in the disputed cells across 5/5 donors.
```

### 亮点二：Stage 3 闭环拆簇分离血管平滑肌与周细胞（`5 split 1` & `5 split 2`）

血管壁细胞母簇 `Cluster 5`（3,507 个细胞）在 Stage 2 初判时检测到周细胞与平滑肌收缩程序共存。Stage 3 自动触发局部拆簇并在 5 名供者上复现通过，将 `691/700` 表达 `MYH11` 的**血管平滑肌细胞（`5 split 1`, `CL:0000359`）**与 `2,807` 个表达 `RGS5/ABCC9/KCNJ8` 的**周细胞（`5 split 2`, `CL:0000669`）**清晰分开：

:::{dropdown} 查看拆分子簇 5 split 1（血管平滑肌细胞）的三阶段推理摘要
```text
Stage 1 (证据摘要) | 候选对比: pericyte vs. vascular associated smooth muscle cell
  Are these mainly pericytes or contractile vascular smooth muscle? Strong support for pericyte identity is donor-concordant higher mural markers such as NOTCH3 and PDGFRB, broad mural-program detection, and higher RGS5/PDGFRB co-detection than the remainder. Counterevidence is substantial smooth-muscle contractile RNA, including LMOD1, and higher MYH11 within batch; therefore a mixed mural population cannot be resolved as a single refined cell type. The same-barcode mural readout showed pericyte-only, smooth-muscle-only and both. Local neighbor RNA separates contractile versus other mural subsets only within those members. Co-detected fibroblast and ventricular cardiomyocyte programs are minority findings that do not define the whole cluster. UV-response genes ranked higher than the remainder, whereas inflammatory-response genes ranked lower, indicating state rather than lineage. Identity is not explained by QC because lineage RNA persisted in stress-positive cells. Same-RNA reference labels disagree with mural RNA.

Stage 2 (初始判定) | pericyte (CL:0000669)
  Pericyte identity is favored over a single contractile smooth-muscle identity by broad pericyte-mural RNA and donor-concordant NOTCH3 and PDGFRB, but the mural panel shows 1,748 pericyte-only, 49 smooth-muscle-only and 1,695 both calls, so the cluster is a mixed mural population.

Stage 3 (复核结论) | vascular associated smooth muscle cell (CL:0000359)
  MYH11 is detected in 691/700 cells and the vascular smooth-muscle marker pattern in 267/700 across 5/5 donors; smooth-muscle contractile RNA exceeds cluster 5 by 59.5 pp in 4/4 donors while fibroblast ECM RNA is lower by 34.8 pp. A minor pericyte-like fraction, cardiomyocyte RNA co-detection and a 1.55x dual-load tail remain, but the cluster-wide identity is supported.
```
:::

### 亮点三：从共享细胞毒颗粒的 T 细胞簇中拆出稀有 NK 细胞（`10 split 1`）

`CD8+` 细胞毒 T 细胞与 NK 细胞均高表达穿孔素和颗粒酶（`GZMB/PRF1`），因此在初始聚类中合为 `Cluster 10`（510 个细胞）。Stage 3 依据 `KLRD1/NCR1/FCER1G` 阳性且缺乏 T 细胞受体复合物（`CD3D/E/TRAC`）的互斥模式，成功将 `50` 个 **NK 细胞（`10 split 1`, `CL:0000623`）** 从 `460` 个 `CD8+` T 细胞中独立拆分出来：

:::{dropdown} 查看拆分子簇 10 split 1（NK 细胞）的三阶段推理摘要
```text
Stage 1 (证据摘要) | 候选对比: CD8-positive, alpha-beta T cell with effector activity vs. Natural killer cell
  Are these CD8 T cells or NK cells? Within 505 jointly assayed barcodes, T-cell receptor complex RNA alone occurs in 181 versus NK-only in 116 (both 31, neither 177); within T-cell receptor-positive cells, CD8 coreceptor RNA alone is 136 versus CD4-associated alone 28. CD8 beta over CD4 constant-region RNA favors 3/4 donors, and CD3G/GZMB pseudobulk shifts and T-cell markers (SKAP1, CD247, ITK) favor T lineage. The 157 CD16/CD56-dim NK reference calls conflict, and 54 jointly show ventricular cardiomyocyte plus myeloid RNA, but that is joint detection rather than co-expression; NK vs T RNA overlaps in a minority. Effector/cytotoxic and terminal effector programs are activity states within the CD8 parent, not separate lineages: cytokine/lytic RNA is higher than matched peers in 2/2 donors with GZMB/PRF1 high and TCF7 lower, and FGFBP2/CX3CR1/KLRG1 members show GNLY/GZMH higher and IL7R lower in 2/2 donors. The local 61-cell comparison separates a THEMIS/INPP4B/CD3D-high program from an FCER1G/HSH2D/TYROBP-high neighbor program, with 49 target-only and 45 neighbor-only barcodes, and is limited to those members, not the whole parent. Reference labels for activated CD8, CD4 cytotoxic T and mature NK T cells lack a matched same-prior contrast. Immune activation GSEA is higher and EMT lower in the cluster versus remainder (pathway FDR); IL10 direction disagrees between summaries. Mitochondrial RNA is high and UMIs low relative to remainder, so QC does not establish identity.

Stage 2 (初始判定) | CD8-positive, alpha-beta T cell (CL:0000625)
  T-cell receptor complex RNA alone exceeds natural-killer-only RNA (181 versus 116), and among receptor-positive cells CD8 coreceptor RNA alone greatly outnumbers CD4-associated RNA (136 versus 28) with CD8 beta favoring conventional CD8, so this is a CD8-positive alpha-beta T cell rather than an NK cell, while cytotoxic RNA indicates an effector state rather than establishing a separate subtype.

Stage 3 (复核结论) | natural killer cell (CL:0000623)
  NK-only RNA dominates (37/50; 36/49 vs 61/372 in cluster 10, +57.5 pp) with NK-enriched RNA in 48/50 and cytotoxic granules in 50/50; T-cell-only RNA is 3/50. Gamma-delta TCR RNA is detected but below T-cell-complex expectation, supporting NK over gamma-delta T; the 6/50 myeloid/vascular dual-RNA tail remains compatible with ambient RNA or doublets.
```
:::

## 3. 与作者参考标签的准确性对比

运行 `scverity score` 在 `Cell Ontology` 层级树上计算两项标准指标：
- **方向准确率（`Directional ACC`）**：沿 `Cell Ontology` 的 `is_a` 层级关系判定——预测等于参考真值或属于其合法更细 `is_a` 子类计为**正确**，停留在过粗上位类或落入正交/错误分支计为**错误**。
- **`Macro-F1`（宏平均 F1）**：在相同 `is_a` 判定下，对数据集中实际出现的全部参考真值类别分别计算 `F1` 后取**等权算术平均**。

```bash
scverity score --analysis runs/heart/analysis \
  --reference .scverity-runtime/data/cohorts/heart/reference.tsv \
  --output runs/heart/scores.json
```

```{figure} ../_static/figures/case3_heart_eval.png
:name: fig-zh-heart-eval
:width: 100%
:align: center

成人心脏跨平台队列准确性评估：（左）三阶段方向准确率（Directional ACC）与 Macro-F1 同图单调递进；（右）主要细胞类型从 Stage 1 先验到 Stage 3 终审的 F1 提升。
```

- 跨 `10x 3' v3` 与 `Smart-seq2` 双平台，方向准确率（`Directional ACC`）较 Stage 1 先验翻倍提升（`23.1% → 46.3%`），**`Macro-F1` 单调递增至 `70.1%`**；
- 参考先验因缺乏腔室粒度而近乎 `0%` 的**心房心肌、心室心肌与心脏内皮细胞**全部得到恢复，同时心脏成纤维细胞（`96.3%`）、周细胞（`86.3%`）、巨噬细胞（`79.0%`）与 `CD8+` T 细胞（`70.3%`）均保持高精度（注：原数据集参考表将心脏血管统一标为按解剖器官命名的 `cardiac endothelial cell CL:0010008`，而 `scVerity` 进一步按 `CA4/RGCC` 与 `ACKR1` 细分出了毛细血管与静脉内皮亚型，在严格 `is_a` 分支判定下部分正交血管分支不计入 `CL:0010008` 子类）。
