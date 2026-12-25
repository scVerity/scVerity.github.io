# 7. CLI 命令与多队列评测参考

```{figure} ../_static/figures/tutorial_main8_benchmark.png
:name: fig-zh-ch07-benchmark
:width: 100%
:align: center

**图 7.1 · 8 个人类单细胞队列（862,119 细胞）无预设端到端评测**：（A）各队列从流形先验（`P0 Provider V3`）→ `Stage 2` → `Stage 3` 的冻结 `Cell Ontology` Macro-F1 变化；（B）8 队列等权平均得分对比（同一底层大模型下，自由写脚本 Agent 基线总耗时 9.19 小时，得分 `61.1% / 53.6%`；`scVerity` Stage 3 得分 `73.2% / 66.2%`）。
```

## 7.1 常用 CLI 子命令

| 子命令 | 说明 |
| :--- | :--- |
| `scverity annotate` | **默认全流程入口**：异构 `.h5ad` 盲态转标 → 受控去批次 → `Provider V3` → Stage 1–3 → 离线对账与 `annotated.h5ad` 导出（可选 `--reference` 冻结后评分）。 |
| `scverity parse-h5ad` / `normalize-h5ad` | 分步探测非标 `.h5ad` 元信息并结合人工覆写生成标准 `study.json`。 |
| `scverity h5ad` | 传入确认后的 `--study study.json` 运行三阶段流程。 |
| `scverity qc` / `decontx` / `doublet` / `contrast` | 独立运行分层 MAD 质控、`--mode stress`（`UCell` 应激诊断）、`DecontX`、`scDblFinder` 或两群原始计数配对对比。 |
| `scverity inspect` / `check` / `trace` / `score` | 离线只读查询簇证据、核验细胞计数守恒、重建 `decision-tree.html` 及计算 `Cell Ontology` `is_a` 得分。 |
| `scverity export-h5ad` / `pseudobulk` | 将注释与 QC 列写回 `.h5ad` 副本，或按 `供者 × 确认身份` 导出原始整数伪批量矩阵。 |
| `scverity doctor` / `assets` / `init-config` | 环境自检、外部资产管理（`status/link/pull`）及模型配置目录生成。 |

## 7.2 `annotated.h5ad` 新增 `.obs` 字段（16 列）

| 类别 | 列名 | 含义 |
| :--- | :--- | :--- |
| **多尺度分区（3 列）** | `scverity_leiden_coarser` / `selected` / `finer` | Stage 1 保留的粗、基准、细三套 Leiden 分簇编号。 |
| **三阶段身份（5 列）** | `provider_top1_cl`、`stage2_tentative_cl`、`final_reviewed_cl`、`final_reviewed_label`、`annotation_status` | 流形先验 top-1 `CL`、Stage 2 初判 `CL`、Stage 3 终审 `CL` 与名称，以及状态（`confirmed` / `unresolved`）。 |
| **技术质控（8 列）** | `qc_outlier_3mad`、`qc_decontx_contamination`、`qc_doublet_score` / `percentile` / `call` / `status` / `scope`、`qc_technical_class` | 批次内 `3-MAD` 标记、`DecontX` 背景比例、`scDblFinder` 读数（缺物理捕获通道时为 `score_only`）及综合质控类别。 |

## 7.3 8 个人类队列评测明细

评分遵循冻结 `Cell Ontology`（`cl.obo`）有向规则：与真值相同（`EXACT`）或沿 `is_a` 更细（`REFINEMENT`）记对，退化为祖先（`OVER_GENERAL`）或错支（`WRONG`）记错。8 个队列均使用无 `--study` 预设的同一命令运行，双路径细胞计数偏差均为 `0`：

| 队列 | 自动识别组织 | 细胞数 | 分簇 (`S1→S3`) | `Provider` ACC / Macro-F1 | `Stage 2` ACC / Macro-F1 | `Stage 3` ACC / Macro-F1 |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: |
| `baron`（成人胰岛） | `pancreas` | 8,569 | `14 → 14` | 90.94% / 70.31% | 92.24% / 74.51% | **95.15% / 93.37%** |
| `gse249684_thymus`（胸腺） | `thymus` | 37,369 | `13 → 15` | 7.47% / 18.14% | 7.45% / 17.99% | **63.83% / 49.30%** |
| `lung`（肺脏） | `lung` | 65,847 | `16 → 17` | 79.07% / 61.49% | 75.70% / 59.53% | **81.56% / 67.61%** |
| `prostate_apostolov_2024`（前列腺） | `prostate gland` | 68,233 | `9 → 11` | 63.86% / 64.99% | 64.19% / 63.98% | **71.02% / 74.23%** |
| `small_intestine`（小肠） | `small intestine` | 89,849 | `25 → 24` | 68.81% / 71.93% | 70.39% / 74.74% | **70.98% / 75.88%** |
| `spleen`（脾脏） | `spleen` | 105,038 | `31 → 32` | 64.61% / 65.15% | 64.73% / 65.10% | **71.24% / 71.12%** |
| `gse179994`（肺癌 T 细胞） | `human primary tissue` | 118,362 | `11 → 13` | 68.91% / 40.15% | 69.22% / 38.27% | **69.54% / 43.47%** |
| `gse156728`（泛癌 T 细胞） | `multi-organ` | 368,852 | `34 → 43` | 62.75% / 44.73% | 61.56% / 46.36% | **62.32% / 54.97%** |
| **8 队列等权平均** | — | **862,119** | — | **63.30% / 54.61%** | **63.19% / 55.06%** | **73.20% / 66.24%** |
