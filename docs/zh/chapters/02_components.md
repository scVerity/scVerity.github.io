# 三阶段架构与输入输出规范

## 1. 三阶段闭环分析架构

`scVerity` 在细胞核归一化空间构建保持局部生物学相似性的邻域图，而所有差异统计与质控建模均回到**原始整数计数矩阵**执行，沿笛卡尔生物学属性基空间正交剥离技术混杂，全程**不删除任何输入细胞**。

```{figure} ../_static/figures/three-stage-architecture-zh.svg
:name: fig-zh-ch02-arch
:alt: scVerity 三阶段闭环分析架构流程图
:width: 96%
:align: center

`scVerity` 三阶段闭环架构：数据准入与 `scManifold` 参考先验投影后，依次完成跨供者统计摘要（Stage 1）、解剖相容初始判定（Stage 2）与四维非破坏性质控及拆合簇复核（Stage 3）。
```

1. **自动化数据准入与 `scManifold` 先验**（Stage 0）：自动定位原始整数计数层、转换 HGNC / Ensembl 基因符号、推断组织器官与实验列层级（生成标准 `intake/study.json`），并由内置混合曲率乘积流形参考模型 `scManifold`（覆盖 `28,231` 个人类基因与 `201` 类规范 `Cell Ontology` 细胞类型，在输出日志与 JSON 字段中记为 `Provider`）计算单细胞初始先验分布。
2. **核转录组建图与跨供者统计摘要**（Stage 1）：按细胞核（非线粒体 `non-MT`）总 UMI 执行 `SCTransform v2` 建模消除高线粒体稀释效应，屏蔽急性酶解应激基因对高变基因的干扰，在确认去批次不损害局部生物学邻域后选定多分辨率 Leiden 基准分簇；随后结合经同源研究排除的文献标志基因参考库（日志中记为 `KG`），在原始计数上计算 `COSG`（余弦特异标志基因评分）与供者配对 `edgeR-QLF` / `fgsea` 差异统计，生成簇级证据摘要。

```{figure} ../_static/figures/tutorial_multiscale_clustering.png
:name: fig-zh-ch02-multiscale
:alt: 多分辨率 Leiden 聚类（12/13/15 簇）与批次过校正保护对比图
:width: 98%
:align: center

多分辨率 Leiden 分簇与批次过校正保护：同步保存粗（Coarse）、基准（Selected）与细（Fine）三套分簇，并在强制去批次会削弱局部生物学邻域保真度时自动保留未失真表达图。
```

3. **解剖相容的初始判定**（Stage 2）：综合跨供者差异证据、`UBERON` 器官解剖相容约束与 `scManifold` 参考先验，给出初始 `Cell Ontology` 类型（`stage2_tentative_cl`），并将近缘亚型竞争、双谱系共表达或参考未覆盖谱系显式移交第三阶段。
4. **四维非破坏性质控与闭环拆合簇**（Stage 3）：
   - **四维质控排查**（$\mathcal{T}_{\mathrm{QC}}$）：联合批次内 **3-MAD 离群筛查**（`3-MAD`：对数总 UMI、对数检出基因数与线粒体占比的 3 倍中位数绝对偏差，自动保护具完整核基因复杂度的高线粒体实质细胞）、`DecontX`（环境游离 RNA 定量）、`scDblFinder`（双细胞评分）与 `UCell`（基于基因秩的酶解应激评分）正交区分技术伪影与内源表型；
   - **局部拆合簇与稀有细胞召回**：对跨供者复现的双极谱系混合簇执行局部拆簇（Split），并在单细胞粒度召回嵌于大簇内的 `< 0.2%` 稀有群体；
   - **终审确认与连续过渡态标记**：多源证据收敛的单一谱系细胞标为 `confirmed`；真实连续分化/空间梯度过渡态（`transitional_continuum`）、有丝分裂周期遮蔽（`proliferation_state_masked`）或待定近缘竞争细胞标为 `unresolved`，并输出包含所有解剖相容竞争选项与支持基因的结构化假设（`unresolved-hypotheses.json`）。

---

## 2. 输入数据规范（Input `.h5ad`）

直接传入单个已完成空液滴过滤（如 Cell Ranger `filtered_feature_bc_matrix`）的 `.h5ad` 文件即可，无需预做归一化、高变基因筛选、去批次或聚类（原表已有的旧细胞类型或聚类列会自动隔离，不参与推断）：

| 输入项 | 是否必需 | 格式要求与自动识别规则 |
| :--- | :---: | :--- |
| **原始整数计数矩阵** | **必需** | `>= 50` 个单细胞、`>= 1,200` 个内源 RNA 基因的**未经 `log1p` 缩放非负整数 UMI / Read 计数**（位于 `adata.X`、`adata.raw.X` 或 `adata.layers/*` 均可，自动扫描定位并剥离混存的 `ADT/HTO`、ATAC 峰值或 `ERCC`；**严格拦截仅含 `log1p`、CPM/TPM、Z-score 浮点数或反向取指数伪造计数的文件**）。 |
| **人类基因标识符** | **必需** | `adata.var_names` 或 `adata.var` 列中的标准 **HGNC 基因符号**（如 `PTPRC`、`INS`、`MYL2`）或 **Ensembl ID**（`ENSG...`，自动去除版本号或 `GRCh38_` 前缀并无损映射为 HGNC 符号）。 |
| **实验设计元数据**（`adata.obs`） | 推荐 | **无需重命名原有列名**，自动按层级包含关系识别 5 类可选列：<br>• **供者列**（如 `donor_id`）：`>= 3` 名供者启用配对 `edgeR-QLF` 与跨供者拆合簇复现检验；<br>• **生物样本列**（如 `sample_id`）：用于样本级环境污染评估；<br>• **微流控物理捕获通道列**（如 `10x` 芯片通道）：提供真实共上样通道时校准 `scDblFinder` 二分类双细胞判定 `qc_doublet_call`（未记录物理通道时仅输出连续分数）；<br>• **测序平台列**（跨平台队列区分 UMI 与非 UMI 计数）；<br>• **实验批次列**（如 `batch`）：用于批次内 `3-MAD` 筛查与整合评估。<br>*单样本无上述列可直接运行；也可在终端分屏交互界面 `scVerity TUI` 中用自然语言确认或修改。* |

---

## 3. 输出结果规范（Output）

| 输出文件 / 查询命令 | 内容与下游用途 |
| :--- | :--- |
| `annotated.h5ad` | 100% 保留原始计数、全部输入细胞及原有 `.obs`/`.var`/`.layers`/`.obsm`，在 `adata.obs` 新增 **16 列标准字段**（并在 `adata.uns["scverity_export"]` 记录溯源哈希与过渡态汇总）：<br>• **终审细胞身份**（3 列）：`final_reviewed_cl`（`CL:XXXXXXX`）、`final_reviewed_label`（标准名称）、`annotation_status`（`confirmed` 已确认单一身份 / `unresolved` 连续过渡态或待定）；<br>• **前序阶段溯源**（2 列）：`provider_top1_cl`（`scManifold` Top-1 初始先验编号）、`stage2_tentative_cl`（Stage 2 初判编号）；<br>• **多尺度 Leiden 分簇**（3 列）：`scverity_leiden_coarser`、`scverity_leiden_selected`、`scverity_leiden_finer`;<br>• **四维单细胞质控**（8 列）：`qc_outlier_3mad`、`qc_decontx_contamination`、`qc_doublet_score`、`qc_doublet_percentile`、`qc_doublet_call`、`qc_doublet_status`、`qc_doublet_scope`、`qc_technical_class`。 |
| `analysis/review/decision-tree.html` | 单文件交互式网页报告，可视化浏览各簇特异标志基因、供者一致性、质控分布与拆合簇依据。 |
| `inspection.json`<br>（`scverity tui clusters / cluster <簇号>`） | 逐簇完整保存实测标志物、质控统计及 `judgment_basis`（Stage 1 统计摘要、Stage 2 初判、Stage 3 终审判词与簇内单细胞 `member_adjudications` 原文）。 |
| `analysis/review/unresolved-hypotheses.json`<br>（`scverity tui hypotheses`） | 结构化列出连续过渡态、周期遮蔽与近缘争议细胞群的解剖相容竞争 `Cell Ontology` 选项、排他支持基因与细胞数，可在 `scVerity TUI` 中裁决。 |
| `trajectory.json`<br>（`scverity tui trajectory`） | 按时间顺序完整记录 Stage 0–3 全部生信计算步骤、`Split/Merge` 试改统计与模型请求账本。 |
