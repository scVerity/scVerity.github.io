# 第 7 章 · CLI 命令参考、输出字段规范与 86 万细胞基准评测

本章提供 `scverity` 命令行工具的完整子命令速查、`annotated.h5ad` 新增的 16 个标准列规范，以及在 **8 个人类真实单细胞队列（共 862,119 个工作细胞）** 上的零预设端到端评测结果。

```{figure} ../_static/figures/tutorial_main8_benchmark.png
:name: fig-zh-ch07-benchmark
:width: 100%
:align: center

**图 7.1 · 8 个人类真实队列（862,119 细胞）零预设端到端 `Cell Ontology` 评测结果**：（A）各队列从连续流形先验（`P0 Geodesic Provider V3`）→ 双尺度初判（`Stage 2`）→ 三阶段闭环复核（`Stage 3`）的冻结 Macro-F1 递进轨迹，柱顶标注 `Stage 3` 较 `Provider` 的净增益（百分点数 `pp`）；（B）8 队列等权平均准确率（Ontology ACC）与 Macro-F1 汇总，对比使用同一大模型的自由写脚本 Agent 基线（耗时 9.19 小时），`scVerity` 三阶段闭环分别领先 **+12.14 pp ACC** 与 **+12.68 pp Macro-F1**。
```

---

## 7.1 `scverity` CLI 子命令全景速查

| 命令分类 | 子命令 | 核心职责说明 |
| :--- | :--- | :--- |
| **端到端主入口** | **`scverity annotate`** | **单命令零干预全流程**：任意异构 `.h5ad` → Stage 0 盲态标准化 → `scIB` 守卫去批次 → `P0 Provider V3` → Stage 1–3 闭环 → 离线双路径对账与 `annotated.h5ad` 导出（可选 `--reference` 冻结后评分）。 |
| **端到端主入口** | **`scverity h5ad`** / **`run`** | `h5ad` 支持传入人工审阅后的显式 `--study study.json`；`run` 从已完成准入的 `case.json` 启动 Stage 1–3。 |
| **Stage 0 准入** | **`parse-h5ad`** / **`normalize-h5ad`** / **`admit`** | 自动探测原始整数计数层、基因体系、器官（`UBERON`）与分层嵌套列，结合可选人工修订输出标准 `study.json` 与盲态计数轴。 |
| **分阶段与专项 QC** | **`describe`** / **`summarize`** / **`decide`** / **`review`** | 模块化独立运行 Stage 1 几何建图与配对统计、竞争假设摘要、Stage 2 初判与 Stage 3 闭环复核。 |
| **分阶段与专项 QC** | **`qc`** / **`decontx`** / **`doublet`** / **`contrast`** | 独立运行分层 MAD 筛查、`--mode stress`（`UCell` 解离应激解耦）、`DecontX` 环境 RNA 剥离、`scDblFinder` 双细胞评分或指定两群精确对比。 |
| **离线审计与下游** | **`inspect`** / **`check`** / **`trace`** / **`score`** | **零网络调用**：只读查询逐簇证据流、核验协议与双路径守恒、重建 `decision-tree.html`、以及冻结 `Cell Ontology` `is_a` 评分。 |
| **离线审计与下游** | **`export-h5ad`** / **`pseudobulk`** | 无损写回 16 列注释 `.h5ad` 副本；或按确认身份与供者层导出原始整数计数伪批量 `.h5ad`。 |
| **环境与资产** | **`doctor`** / **`assets`** / **`init-config`** | 全栈 Python/R/资产自检、Hugging Face 资产拉取或软链（`status/link/pull`）及推理配置初始化。 |

---

## 7.2 `annotated.h5ad` 标准输出字段规范（16 列）

`scverity` 绝不篡改原始输入表达矩阵，仅在导出的 `annotated.h5ad` `.obs` 中追加以下 16 个结构化字段：

| 字段组 | 标准列名 | 生物信息学含义 |
| :--- | :--- | :--- |
| **多尺度分区（3 列）** | `scverity_leiden_coarser`<br>`scverity_leiden_selected`<br>`scverity_leiden_finer` | Stage 1 多分辨率扫描保留的粗粒度、稳定性优选基准粒度与细粒度 Leiden 分簇编号。 |
| **三阶段身份演进（5 列）** | `provider_top1_cl`<br>`stage2_tentative_cl`<br>`final_reviewed_cl`<br>`final_reviewed_label`<br>`annotation_status` | 预训练流形 `P0 Provider V3` top-1 `CL`、Stage 2 暂定 `CL`、Stage 3 终审 `CL` 与可读生物学名称，以及确认状态（`confirmed` / `unresolved`）。 |
| **四维非破坏性质控（8 列）** | `qc_outlier_3mad`<br>`qc_decontx_contamination`<br>`qc_doublet_score`<br>`qc_doublet_percentile`<br>`qc_doublet_call`<br>`qc_doublet_status`<br>`qc_doublet_scope`<br>`qc_technical_class` | 批次内 `3-MAD` 离群标记、`DecontX` 环境游离 RNA 渗漏率、`scDblFinder` 分值/分位数/判定/状态（`observed` 或缺物理通道时 `score_only`）/分层域，以及综合技术分类（`clean_retained`、`ambient_rna_elevated`、`low_rna_outlier_retained` 等）。 |

---

## 7.3 8 个人类队列（862,119 细胞）单命令零预设基准明细表

全案遵循冻结 `Cell Ontology`（`cl.obo`）有向层级判定：预测与真值一致（`EXACT`）或沿 `is_a` 更细（`REFINEMENT`）记对，退化为泛化祖先（`OVER_GENERAL`）或错支（`WRONG`）记错；全部 8 个队列均由同一条零 `--study` 预设命令运行，双路径守恒偏差全部为 **0**：

| 队列 | 盲态识别组织 | 工作细胞数 | 分簇 (`S1→S3`) | `P0 Provider` ACC / Macro-F1 | `Stage 2` ACC / Macro-F1 | `Stage 3` ACC / Macro-F1 | `Stage 3` Macro-F1 净增益 |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: | :---: |
| **`baron`**（成人胰岛） | `pancreas` | 8,569 | `14 → 14` | 90.94% / 70.31% | 92.24% / 74.51% | **95.15% / 93.37%** | **+23.06 pp** |
| **`gse249684_thymus`**（人类胸腺） | `thymus` | 37,369 | `13 → 15` | 7.47% / 18.14% | 7.45% / 17.99% | **63.83% / 49.30%** | **+31.17 pp** |
| **`lung`**（人类肺脏图谱） | `lung` | 65,847 | `16 → 17` | 79.07% / 61.49% | 75.70% / 59.53% | **81.56% / 67.61%** | **+6.13 pp** |
| **`prostate_apostolov_2024`**（前列腺） | `prostate gland` | 68,233 | `9 → 11` | 63.86% / 64.99% | 64.19% / 63.98% | **71.02% / 74.23%** | **+9.24 pp** |
| **`small_intestine`**（人类小肠） | `small intestine` | 89,849 | `25 → 24` | 68.81% / 71.93% | 70.39% / 74.74% | **70.98% / 75.88%** | **+3.95 pp** |
| **`spleen`**（人类脾脏） | `spleen` | 105,038 | `31 → 32` | 64.61% / 65.15% | 64.73% / 65.10% | **71.24% / 71.12%** | **+5.97 pp** |
| **`gse179994`**（非小细胞肺癌 T 细胞） | `human primary tissue` | 118,362 | `11 → 13` | 68.91% / 40.15% | 69.22% / 38.27% | **69.54% / 43.47%** | **+3.32 pp** |
| **`gse156728`**（泛癌浸润 T 细胞） | `multi-organ` | 368,852 | `34 → 43` | 62.75% / 44.73% | 61.56% / 46.36% | **62.32% / 54.97%** | **+10.24 pp** |
| **8 队列等权平均（Main8）** | **跨器官汇总** | **862,119** | — | **63.30% / 54.61%** | **63.19% / 55.06%** | **73.20% / 66.24%** | **+11.63 pp** |
