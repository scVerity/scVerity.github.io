# 三阶段架构与输入输出规范

## 1. 三阶段闭环分析流程

`scVerity` 在构建保持局部生物学相似性的表达邻域图的同时，将所有差异标志物统计与质控评估回到**原始整数计数矩阵**执行，沿笛卡尔生物学属性基空间正交剥离技术混杂，全程**不删除任何输入细胞**。

```{figure} ../_static/figures/three-stage-architecture-zh.svg
:name: fig-zh-ch02-arch
:alt: scVerity 三阶段闭环分析架构流程图
:width: 96%
:align: center

`scVerity` 三阶段闭环流程：输入标准化与参考映射后，依次完成邻域建图与统计摘要（Stage 1）、解剖相容初始注释（Stage 2）以及四维非破坏性质控与边界细化（Stage 3）。
```

1. **数据准入与参考映射**：自动定位原始整数计数层、统一 HGNC / Ensembl 基因符号、识别组织器官与供者/样本设计列，并由内置跨器官预训练参考模型 `scManifold` 给出单细胞初始参考分布。
2. **多尺度邻域建图与跨供者统计摘要**（Stage 1）：消除高线粒体与解离应激对局部距离的干扰，同步保存粗、基准与细三套多分辨率 Leiden 分簇，并在原始整数计数上计算跨供者特异标志基因与细胞状态程序摘要。

```{figure} ../_static/figures/tutorial_multiscale_clustering.png
:name: fig-zh-ch02-multiscale
:alt: 多分辨率 Leiden 聚类（粗、基准与细分辨率）UMAP 对比图
:width: 96%
:align: center

多尺度 Leiden 分簇视图：同步保留粗（Coarse）、基准（Selected）与细（Fine）三种粒度分簇，供下游亚群检验与用户按需调用。
```

3. **解剖相容的初始判定**（Stage 2）：综合跨供者特异标志证据、`UBERON` 器官解剖相容约束与连续流形参考分布，赋予初始 `Cell Ontology` 类型，并将近缘亚型争议、混合信号簇或参考未覆盖谱系移交第三阶段重点核查。
4. **四维非破坏性质控与边界细化**（Stage 3）：
   - **四维质控排查**（ $\mathcal{T}_{\mathrm{QC}}$ ）：联合批次内离群深度/线粒体筛查（`3-MAD`，自动保护具完整核基因复杂度的高线粒体实质细胞）、`DecontX` 环境游离 RNA 定量、`scDblFinder` 双细胞评分与 `UCell` 酶解应激评分正交区分实验伪影与内源表型；
   - **局部拆合簇与稀有细胞召回**：对跨供者一致复现的混合簇执行局部拆分（Split）或过分簇合并（Merge），并在单细胞粒度找回嵌于大簇内的低频稀有群体；
   - **终审确认与连续过渡态假设**：多源证据收敛的单一谱系细胞标为 `confirmed`；真实连续分化/空间梯度过渡态（`transitional_continuum`）、有丝分裂周期遮蔽（`proliferation_state_masked`）或待定近缘争议细胞标为 `unresolved`，并输出可供专家复核的结构化假设清单。

---

## 2. 输入数据规范（Input `.h5ad`）

直接传入单个已完成空液滴过滤（如 Cell Ranger `filtered_feature_bc_matrix`）的 `.h5ad` 文件即可，无需预做归一化、高变基因筛选、去批次或聚类（原表已有的旧细胞类型或聚类列会自动隔离，不参与推断）：

| 输入项 | 是否必需 | 格式要求与自动识别规则 |
| :--- | :---: | :--- |
| **原始整数计数矩阵** | **必需** | 未经 `log1p` 缩放的**非负整数 UMI / Read 计数**（位于 `adata.X`、`adata.raw.X` 或 `adata.layers/*` 均可，自动扫描定位并剥离混存的 `ADT/HTO`、ATAC 峰值或 `ERCC`；**拦截仅含 `log1p`、CPM/TPM 或 Z-score 浮点数的文件**）。 |
| **人类基因标识符** | **必需** | `adata.var_names` 或 `adata.var` 列中的标准 **HGNC 基因符号**（如 `PTPRC`、`INS`、`MYL2`）或 **Ensembl ID**（`ENSG...`，自动去除版本号前缀并映射为 HGNC 符号）。 |
| **实验设计元数据**（`adata.obs`） | 推荐 | **无需重命名原有列名**，自动识别供者列（如 `donor_id`）、生物样本列（如 `sample_id`）、微流控物理捕获通道列、测序平台列与实验批次列。<br>*单样本无上述列可直接运行；也可在终端分屏交互界面 `scVerity TUI` 中用自然语言确认或修改。* |

---

## 3. 输出结果规范（Output）

| 输出文件 / 查询命令 | 内容与下游用途 |
| :--- | :--- |
| `annotated.h5ad` | 100% 保留原始计数、全部输入细胞及原有 `.obs`/`.var`/`.layers`/`.obsm`，在 `adata.obs` 新增 **16 列标准字段**：<br>• **终审细胞身份**（3 列）：`final_reviewed_cl`（`CL:XXXXXXX`）、`final_reviewed_label`（标准名称）、`annotation_status`（`confirmed` 已确认单一身份 / `unresolved` 连续过渡态或待定）；<br>• **阶段溯源字段**（2 列）：初始参考与中间阶段 `Cell Ontology` 编号；<br>• **多尺度 Leiden 分簇**（3 列）：`scverity_leiden_coarser`、`scverity_leiden_selected`、`scverity_leiden_finer`；<br>• **四维单细胞质控**（8 列）：`qc_outlier_3mad`、`qc_decontx_contamination`、`qc_doublet_score`、`qc_doublet_percentile`、`qc_doublet_call`、`qc_doublet_status`、`qc_doublet_scope`、`qc_technical_class`。 |
| `analysis/review/decision-tree.html` | 单文件交互式网页报告，可视化浏览各簇特异标志基因、供者一致性、质控分布与分簇调整依据。 |
| `scverity tui clusters` | 在终端打印全部细胞簇汇总表（细胞数、确认状态、终审 `Cell Ontology` 类型与特异标志基因）。 |
| `analysis/review/unresolved-hypotheses.json`<br>（`scverity tui hypotheses`） | 结构化列出连续过渡态、周期遮蔽与近缘争议细胞群的竞争 `Cell Ontology` 选项、支持标志基因与细胞数，支持在 `scVerity TUI` 中交互裁决。 |
