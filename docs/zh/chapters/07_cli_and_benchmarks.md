# 命令行参考与多数据集评测

## 常用子命令

| 子命令 | 功能说明 |
| :--- | :--- |
| `scverity annotate` | 标准端到端注释流程：读取 `.h5ad`、完成元数据标准化、邻域建图、三阶段注释并导出 `annotated.h5ad` 与 `decision-tree.html`。 |
| `scverity parse-h5ad` / `normalize-h5ad` | 扫描非标准格式 `.h5ad` 的计数层、基因名与样本列，并结合人工修改输出标准化 `study.json`。 |
| `scverity h5ad` | 使用已确认的 `--study study.json` 运行三阶段注释。 |
| `scverity qc` / `decontx` / `doublet` / `contrast` | 独立运行 MAD 离群筛查、`--mode stress`（`UCell` 解离应激评估）、`DecontX`、`scDblFinder` 或两群配对差异对比。 |
| `scverity inspect` / `check` / `trace` / `score` | 离线查看各簇证据摘要、校验细胞计数完整性、重新生成决策树网页，或基于独立参考标签计算 `Cell Ontology` 得分。 |
| `scverity export-h5ad` / `pseudobulk` | 将注释与质控结果写入 `.h5ad` 副本，或按 `供者 × 细胞类型` 聚合原始整数伪批量计数矩阵。 |
| `scverity doctor` / `assets` / `init-config` | 检查运行环境、管理参考权重与数据集（`status/link/pull`）、初始化接口配置。 |

## `annotated.h5ad` 新增 `.obs` 列说明

工具不会修改输入 `.h5ad` 的原始计数矩阵，仅在导出的 `annotated.h5ad` 的 `adata.obs` 中增加以下 16 列：

| 类别 | `.obs` 列名 | 说明 |
| :--- | :--- | :--- |
| **多分辨率聚类** | `scverity_leiden_coarser` / `selected` / `finer` | 第一阶段保存的粗、基准与细分辨率 Leiden 聚类编号。 |
| **各阶段细胞注释** | `provider_top1_cl`、`stage2_tentative_cl`、`final_reviewed_cl`、`final_reviewed_label`、`annotation_status` | 依次为流形参考先验最高概率 `CL` 编号、第二阶段初始 `CL` 编号、第三阶段最终 `CL` 编号与细胞类型名称，以及确认状态（`confirmed` / `unresolved`）。 |
| **质控指标** | `qc_outlier_3mad`、`qc_decontx_contamination`、`qc_doublet_score` / `percentile` / `call` / `status` / `scope`、`qc_technical_class` | 批次内 `3-MAD` 离群标记、`DecontX` 环境游离 RNA 比例估计、`scDblFinder` 双细胞评分及综合质控分类。 |

## 8 个人类公开单细胞数据集评测

为评估不同器官与细胞规模下的注释表现，我们在 8 个人类公开单细胞数据集（共 862,119 个细胞）上使用同一默认命令 `scverity annotate` 运行，并在注释完成后按 `Cell Ontology` 有向 `is_a` 层级规则离线评分（预测标签与参考标签一致或为其合法细化亚型记为正确，泛化为祖先节点或落入其他分支记为错误）：

```{figure} ../_static/figures/tutorial_main8_benchmark.png
:name: fig-zh-ch07-benchmark
:width: 100%
:align: center

8 个人类单细胞数据集（共 862,119 个细胞）上的 `Cell Ontology` 评测结果：（左）各数据集在流形参考先验、第二阶段初始注释与第三阶段细化后的出现类别 Macro-F1；（右）8 个数据集的等权平均方向准确率与 Macro-F1。
```

| 数据集 | 组织类型 | 细胞数 | 簇数 (`S1→S3`) | 流形参考先验 ACC / Macro-F1 | 第二阶段 ACC / Macro-F1 | 第三阶段 ACC / Macro-F1 |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: |
| `baron` | 成人胰岛 | 8,569 | `14 → 14` | 90.94% / 70.31% | 92.24% / 74.51% | **95.15% / 93.37%** |
| `gse249684_thymus` | 人类胸腺 | 37,369 | `13 → 15` | 7.47% / 18.14% | 7.45% / 17.99% | **63.83% / 49.30%** |
| `lung` | 人类肺脏 | 65,847 | `16 → 17` | 79.07% / 61.49% | 75.70% / 59.53% | **81.56% / 67.61%** |
| `prostate_apostolov_2024` | 前列腺 | 68,233 | `9 → 11` | 63.86% / 64.99% | 64.19% / 63.98% | **71.02% / 74.23%** |
| `small_intestine` | 小肠黏膜 | 89,849 | `25 → 24` | 68.81% / 71.93% | 70.39% / 74.74% | **70.98% / 75.88%** |
| `spleen` | 人类脾脏 | 105,038 | `31 → 32` | 64.61% / 65.15% | 64.73% / 65.10% | **71.24% / 71.12%** |
| `gse179994` | 非小细胞肺癌 T 细胞 | 118,362 | `11 → 13` | 68.91% / 40.15% | 69.22% / 38.27% | **69.54% / 43.47%** |
| `gse156728` | 泛癌浸润 T 细胞 | 368,852 | `34 → 43` | 62.75% / 44.73% | 61.56% / 46.36% | **62.32% / 54.97%** |
| **8 数据集等权平均** | — | **862,119** | — | **63.30% / 54.61%** | **63.19% / 55.06%** | **73.20% / 66.24%** |
