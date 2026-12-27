# 输入输出规范与三阶段工作流程

## 1. 输入数据规范（Input `.h5ad`）

`scVerity` 直接接收单个标准 `AnnData`（`.h5ad`）文件，**无需预先做文库归一化、高变基因筛选、批次整合、降维或聚类**（任何已有的旧细胞类型注释列都会在准入阶段被自动屏蔽，不参与推断）：

| 输入组成部分 | 是否必需 | 生物信息学要求与自动识别机制 |
| :--- | :---: | :--- |
| **原始整数计数矩阵** | **必需** | 未经 `log1p` 变换的**非负整数 UMI 计数**（液滴/微孔/组合索引平台）或**基因水平整数 Read 计数**（`Smart-seq2` 全长平台），`>= 50` 个单细胞且覆盖全转录组基因（`>= 1,200` 个内源 RNA 基因）。可存放在 `adata.X`、`adata.raw.X` 或 `adata.layers["counts" / "raw_counts" / ...]` 任意层，Stage 0 自动扫描定位并剥离混存的 `ADT/HTO`、ATAC Peaks 或 `ERCC` 通道。 |
| **人类基因标识符（`adata.var`）** | **必需** | 支持标准 **HGNC 基因符号**（如 `PTPRC`、`EPCAM`、`MYL2`）或 **Ensembl 基因 ID**（`ENSG00000167286`，自动去除 `.version` 版本后缀或 `GRCh38_` 参考基因组前缀并无损映射为 HGNC 符号）；基因名可位于 `adata.var_names` 或 `adata.var["feature_name" / "gene_symbol"]` 列。 |
| **细胞级实验设计列（`adata.obs`）** | 推荐提供 | 自动按列嵌套关系（`capture ⊂ sample ⊂ donor`）映射为 5 类标准实验设计角色：<br>• **`donor`（供者/个体）**：用于 `>= 3` 名供者的配对 `edgeR-QLF`、拆合簇跨供者复现检验与下游伪批量聚合；<br>• **`sample`（生物标本/活检样本）**：用于样本级污染评估与探索性分层；<br>• **`capture`（微流控物理捕获通道 / `10x` GEM well）**：提供真实物理上样通道时，`scDblFinder` 校准输出二分类 `qc_doublet_call`（缺失物理通道时仅输出连续分数 `score_only`，不伪造二值阈值）；<br>• **`panel`（跨平台建库技术层）**：在混合 `10x` 与 `Smart-seq2` 等跨平台队列中分层区分 UMI 与非 UMI 测定体制；<br>• **`author_batch`（实验处理批次）**：用于批次内 `3-MAD` 离群筛查与过校正受控的批次整合。<br>*（单样本无上述列也可直接运行；任何已有 `cell_type` / `cluster` 注释列会自动盲态隔离不参与推断。）* |

---

## 2. 三阶段闭环分析流程

在单细胞分析中，质控、聚类分辨率与细胞定名彼此依赖：未知细胞身份前按统一阈值硬删低 UMI、高应激或高线粒体细胞，极易误删静息淋巴细胞、酶解应激软骨细胞或正常高代谢心肌细胞。`scVerity` 在核转录组归一化空间建图，但所有差异统计与质控判据均回到**原始整数计数矩阵**执行，且**全程不删除任何输入细胞**。

```{figure} ../_static/figures/three-stage-architecture-zh.svg
:name: fig-zh-ch02-arch
:width: 96%
:align: center

`scVerity` 三阶段闭环架构：自动完成 `.h5ad` 计数层校验与 `scManifold` 流形先验投影后，依次执行跨供者差异统计与摘要（Stage 1）、解剖相容的初始细胞本体判定（Stage 2），以及四维非破坏性质控、近缘亚型对比与局部拆合簇复核（Stage 3）。
```

1. **数据准入与参考先验（Stage 0）**：校验原始整数计数与基因符号，依据实质细胞多基因共表达锚点与 `.obs` 列结构识别组织器官、测序平台及供者/批次层级，并由预训练混合曲率流形模型 `scManifold` 计算单细胞在 `Cell Ontology` 上的先验概率分布。
2. **核转录组归一化与跨供者统计摘要（Stage 1）**：使用细胞核（非线粒体 `non-MT`）总 UMI 执行 `SCTransform v2` 建模以消除高线粒体稀释效应，屏蔽急性酶解应激基因对高变基因的干扰，并在评估批次整合必要性后选定多分辨率 Leiden 基准分簇；随后回到原始计数计算 `COSG` 特异标志基因与供者配对 `edgeR-QLF` / `fgsea` 差异统计，生成簇级生物学证据摘要。

```{figure} ../_static/figures/tutorial_multiscale_and_scib.png
:name: fig-zh-ch02-multiscale
:width: 98%
:align: center

多分辨率聚类与批次整合过校正保护：系统同步保存粗、基准与细三套 Leiden 分簇，并在强制去批次可能抹平稀有亚群边界时自动保留未失真邻域图。
```

3. **解剖相容的初始本体判定（Stage 2）**：综合跨供者差异表达证据、器官解剖相容范围与流形参考先验，输出簇与单细胞的初始 `Cell Ontology` 类型（`stage2_tentative_cl`），并将近缘亚型竞争、双谱系共表达或参考未覆盖谱系显式移交第三阶段。
4. **四维非破坏性质控、局部拆合簇与过渡态识别（Stage 3）**：
   - **四维非破坏性质控**：联合批次内 `3-MAD`（自动保护具完整核基因复杂度的高线粒体实质细胞）、`DecontX`（环境游离 RNA 定量剥离）、`scDblFinder`（双细胞评分）与 `UCell`（即刻早期/热休克应激评分）排查技术伪影；
   - **近缘对比与局部拆合簇**：对内部存在互斥谱系程序的混合簇执行局部拆分（Split）并在独立供者上检验复现性，同时在簇内单细胞粒度召回嵌于大簇内的超稀有群体；
   - **连续过渡态标记**：对真实分化连续体或有丝分裂周期遮蔽群，标记为 `annotation_status = "unresolved"` 并输出结构化竞争身份假设。

---

## 3. 输出结果规范（Output Artifacts）

分析完成后，输出目录包含无损增强的 `.h5ad` 数据集与配套质控/注释报告：

| 输出文件 / 检索入口 | 详细内容与下游用途 |
| :--- | :--- |
| **`annotated.h5ad`** | **100% 保留原始计数矩阵、全部输入细胞与原有 `.obs`/`.var`/`.layers`/`.obsm`**，在 `adata.obs` 新增 **16 列**标准字段（并在 `adata.uns["scverity_export"]` 写入校验哈希与过渡态汇总）：<br>• **终审细胞身份（3 列）**：`final_reviewed_cl`（标准 `CL:XXXXXXX` 编号）、`final_reviewed_label`（标准细胞类型名）、`annotation_status`（`confirmed` 已确认单一身份 / `unresolved` 连续过渡态或待定）；<br>• **前序阶段溯源（2 列）**：`provider_top1_cl`（流形先验）、`stage2_tentative_cl`（Stage 2 初判）；<br>• **初始多尺度分簇（3 列）**：`scverity_leiden_coarser`、`scverity_leiden_selected`、`scverity_leiden_finer`；<br>• **单细胞质控指标（8 列）**：`qc_outlier_3mad`、`qc_decontx_contamination`、`qc_doublet_score`、`qc_doublet_percentile`、`qc_doublet_call`（有验证物理通道时为布尔值，否则置空）、`qc_doublet_status`（`observed` / `score_only` / `unavailable`）、`qc_doublet_scope`、`qc_technical_class`。 |
| **`analysis/review/decision-tree.html`** | 单文件交互式网页报告，可视化浏览每个细胞簇的特异标志基因、供者一致性、质控分布与拆合簇依据。 |
| **`inspection.json`**<br>（`scverity tui clusters / cluster <id>`） | 逐簇记录从 Stage 1 统计摘要、Stage 2 初判到 Stage 3 终审结论及簇内单细胞修正的完整生物学依据。 |
| **`analysis/review/unresolved-hypotheses.json`**<br>（`scverity tui hypotheses`） | 结构化列出连续分化过渡态与增殖遮蔽细胞群的竞争 `Cell Ontology` 选项、排他支持标志物与细胞数，支持在 `scVerity TUI` 中一键二次裁决或结合 `scverity pseudobulk` 衔接下游伪批量差异表达。 |
