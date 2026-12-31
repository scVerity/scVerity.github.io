# 三阶段工作流与数据规范

## 1. 三阶段分析流程

`scVerity` 在校正技术干扰的特征空间上构建局部细胞近邻图，同时将差异标志基因统计与质控建模固定在**原始非负整数计数矩阵**上执行。注释全过程采用单细胞软质控标记（soft QC flagging）策略，不作硬阈值细胞剔除，使导出的 `annotated.h5ad` 与输入矩阵保持逐细胞对齐。

```{figure} ../_static/figures/three-stage-architecture-zh.svg
:name: fig-zh-ch02-arch
:alt: scVerity 三阶段分析架构流程图
:width: 96%
:align: center

`scVerity` 三阶段分析流程：输入校验与跨器官参考投影后，依次执行邻域建图与跨供体差异统计（Stage 1）、解剖相容初始本体注释（Stage 2）以及单细胞质控评估与迭代分簇细化（Stage 3）。
```

- **输入校验与参考投影**：自动定位 `.h5ad` 中的原始整数计数层，将 Ensembl ID 或历史基因别名统一映射至标准人类 HGNC 基因符号，识别采样器官及供体、样本、捕获通道与批次设计列，并由内置跨器官预训练分类模型 `scManifold` 计算单细胞初始参考先验。
- **Stage 1（多尺度邻域建图与跨供体统计摘要）**：构建校正高线粒体占比稀释与急性解离应激干扰的局部近邻图，同步生成粗（Coarse）、基准（Selected）与细（Fine）三套多分辨率 Leiden 分簇（图 2），并在原始整数计数上汇总各簇跨供体一致的特异标志基因与生理状态评分。

```{figure} ../_static/figures/tutorial_multiscale_clustering.png
:name: fig-zh-ch02-multiscale
:alt: 多分辨率 Leiden 聚类（粗、基准与细分辨率）UMAP 对比图
:width: 96%
:align: center

多分辨率 Leiden 分簇视图：粗粒度（Coarse）、稳定性平台基准粒度（Selected）与细粒度（Fine）三套分簇同步写入 `annotated.h5ad`，供亚群边界检验与下游多尺度分析调用。
```

- **Stage 2（解剖相容的初始本体注释）**：综合跨供体特异标志基因、UBERON 器官解剖相容约束与参考流形先验，为各细胞簇与单细胞赋予初始 Cell Ontology 类型，同时标记出近缘亚型边界模糊、存在混合表达信号或超出参考集覆盖范围的细胞群进入第三阶段深入检验。
- **Stage 3（单细胞质控评估与迭代分簇细化）**：
  - *多维单细胞质控标记*：联合批次内离群测序深度/线粒体比例筛查（3-MAD，结合细胞核检出基因复杂度区分高代谢实质细胞与破损液滴）、DecontX 环境游离 RNA 比例估计、scDblFinder 双细胞评分与 UCell 解离应激评分，排查实验伪影对差异基因的干扰；
  - *局部亚群拆分/合并与簇内稀有细胞识别*：对混有互斥谱系程序且跨供体可复现的细胞簇执行局部拆分（subclustering），对缺乏真实生物差异的过分簇执行合并（merging），并在单细胞粒度识别嵌于大簇内部的低频稀有亚群；
  - *确认状态分层与过渡态假设输出*：谱系标志基因明确且排除技术伪影干扰的细胞标为 `"confirmed"`；真实连续分化或空间分带过渡群（`transitional_continuum`）、有丝分裂周期掩蔽群（`proliferation_state_masked`）及待定近缘亚群标为 `"unresolved"`，同时输出包含竞争 Cell Ontology 选项与支持标志基因的结构化假设清单。

---

## 2. 输入 `.h5ad` 规范

传入单个已完成空液滴过滤（如 Cell Ranger `filtered_feature_bc_matrix`）的 `.h5ad` 文件即可，无需预先做归一化、高变基因筛选、批次校正或聚类（原文件若带有旧的细胞类型或聚类列会自动隔离，不参与注释推断）：

| 输入要素 | 是否必需 | 格式要求与自动处理规则 |
| :--- | :---: | :--- |
| **原始整数计数矩阵** | **必需** | 未经 `log1p` 变换的**非负整数 UMI 或 Read 计数**，存放在 `adata.X`、`adata.raw.X` 或 `adata.layers/*` 均可（系统自动定位计数层并分离混存的 ADT/HTO、ATAC 峰值或 ERCC 特征；仅含对数归一化、CPM/TPM 或 Z-score 浮点数的矩阵会被拒绝）。 |
| **人类基因标识符** | **必需** | `adata.var_names` 或 `adata.var` 列中的人类 **HGNC 基因符号**（如 *PTPRC*、*INS*、*MYL2*）或 **Ensembl 基因 ID**（`ENSG...`，自动去除版本号后缀并映射为 HGNC 符号）。 |
| **实验设计元数据**（`adata.obs`） | 推荐 | 无需按固定列名重命名，自动识别供体列（如 `donor_id`）、样本列（如 `sample_id`）、微流控物理捕获通道列、测序平台列与实验批次列。单样本无附加元数据列可直接运行，也可在 `scVerity TUI` 中用自然语言补充或修改。 |

---

## 3. 输出文件与 `adata.obs` 字段规范

运行完成后，`--output` 目录下生成以下主要结果文件并可通过 CLI 子命令直接查阅：

| 输出文件 / 命令 | 内容与用途 |
| :--- | :--- |
| `annotated.h5ad` | 原样保留输入计数矩阵、全部细胞及原有 `.obs` / `.var` / `.layers` / `.obsm`，在 `adata.obs` 中新增 16 列标准注释、多尺度分簇与质控字段（详见下表）。 |
| `analysis/review/decision-tree.html` | 单文件交互式 HTML 报告，展示各细胞簇的特异标志基因、跨供体一致性、质控分布及局部拆分/合并依据。 |
| `scverity tui clusters` | 在终端打印细胞簇注释汇总表（细胞数、确认状态、最终 Cell Ontology 类型与前 5 个特异标志基因）。 |
| `analysis/review/unresolved-hypotheses.json`<br>（`scverity tui hypotheses`） | 记录连续过渡态、周期状态掩蔽及近缘争议亚群的竞争 Cell Ontology 候选类型、支持标志物与细胞数，可在 `scVerity TUI` 中交互复核。 |

### `annotated.h5ad` 新增 `adata.obs` 字段说明

| `adata.obs` 列名 | 类型 | 生物学与质控含义 |
| :--- | :--- | :--- |
| `final_reviewed_cl` | `string` | 最终复核后的单细胞 Cell Ontology 标识符（如 `CL:0000169`）。 |
| `final_reviewed_label` | `string` | `final_reviewed_cl` 对应的标准 Cell Ontology 细胞类型名称（如 `type B pancreatic cell`）。 |
| `annotation_status` | `string` | 注释确认状态：`confirmed`（确认单一谱系）、`unresolved`（连续过渡态、周期掩蔽或待定边界）或 `excluded`（如 PDX 样本中自动排除的非人源细胞）。 |
| `scverity_leiden_coarser` | `string` | 粗分辨率 Leiden 分簇编号。 |
| `scverity_leiden_selected` | `string` | 稳定性平台基准分辨率初始 Leiden 分簇编号。 |
| `scverity_leiden_finer` | `string` | 细分辨率 Leiden 分簇编号。 |
| `qc_outlier_3mad` | `boolean` | 批次内分层 3-MAD 离群标记（综合对数总 UMI、对数检出基因数与线粒体比例）。 |
| `qc_decontx_contamination` | `float64` | DecontX 估计的单细胞环境游离 RNA 比例（取值 `0–1`）。 |
| `qc_doublet_score` | `float64` | 双细胞连续评分（默认由 scDblFinder 按物理捕获通道拟合）。 |
| `qc_doublet_percentile` | `float64` | 捕获通道内双细胞评分百分位秩。 |
| `qc_doublet_call` | `boolean` | 具备有效物理捕获通道拟合时的双细胞二分类判定。 |
| `qc_doublet_status` / `qc_doublet_scope` | `string` | 双细胞模型拟合状态（如 `observed` 或缺测原因）与拟合分组范围（共 2 列）。 |
| `qc_technical_class` | `string` | 单细胞综合技术质控分类（如双细胞候选、高环境游离 RNA、3-MAD 离群或常规单细胞）。 |
| *中间阶段参考 ID（2 列）* | `string` | 同步保留初始参考投影与中间阶段 Cell Ontology 编号，供结果溯源与诊断对照。 |
