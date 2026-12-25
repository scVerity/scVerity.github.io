# 第 7 章 · CLI 命令参考、输出数据结构与多队列基准评测

本章汇总 `scverity` 命令行工具的核心子命令契约、无损导出的 `annotated.h5ad` 标准字段规范，以及在 **8 个人类真实单细胞队列（共 862,119 个工作细胞）** 上的零预设端到端评测结果。

---

## 7.1 `scverity` CLI 子命令全景速查

`scverity` 提供**单命令零干预入口**（适合常规生产注释）与**模块化分步子命令**（适合人工核验元信息、独立运行专项 QC 或离线复核决策树）：

### 一、端到端主流程命令

| 子命令 | 典型调用示例 | 功能职责 |
| :--- | :--- | :--- |
| **`scverity annotate`** | `scverity annotate input.h5ad --cluster-workers 8 --output ./run` | **单命令零干预全链路入口**：自动串联 Stage 0 盲态标准化、`scIB` 守卫去批次、`P0 Provider V3` 推理、Stage 1–3 闭环注释、离线双路径对账与 `annotated.h5ad` 导出。若附加 `--reference ref.tsv`，则在结果冻结后离线计算 `Cell Ontology` 得分。 |
| **`scverity h5ad`** | `scverity h5ad input.h5ad --study study.json --integration auto --output ./run` | **显式配置全流程入口**：适用于已在分步模式下由人工审阅或修订过 `study.json` 的场景。 |
| **`scverity run`** | `scverity run --case ./run/admission/case.json --output ./run/analysis` | 从已完成盲态准入的 `case.json` 启动 Stage 1–3 闭环分析。 |

### 二、Stage 0 异构 `.h5ad` 解析与准入子命令

| 子命令 | 功能职责 |
| :--- | :--- |
| **`scverity parse-h5ad`** | 只读扫描任意 `.h5ad`，自动探测原始整数计数层（`X` / `layers/*` / `raw.X`）、基因 ID 体系（Symbol / Ensembl）、物种、解剖器官（`UBERON`）、测序平台与 `.obs` 分层嵌套关系。 |
| **`scverity normalize-h5ad`** | 将非标 `.h5ad` 与可选的人工元信息覆盖项转换为标准 `study.json` 与规范化计数矩阵包。 |
| **`scverity admit --draft`** | 零副作用预检计数矩阵合法性、供者/批次嵌套结构与潜在背景 RNA 渗漏风险。 |

### 三、模块化生信计算、专项质控与离线审计子命令

| 子命令 | 功能职责 |
| :--- | :--- |
| **`scverity describe` / `summarize` / `decide` / `review`** | 分别独立执行 Stage 1 几何建图与配对统计表征、Stage 1 竞争假设摘要、Stage 2 双尺度暂定初判、以及 Stage 3 闭环复核。 |
| **`scverity qc`** | 支持 `--table`（快速分层 MAD 离群筛查）、`--analysis DIR`（完整多维生物学质控诊断）及 **`--analysis DIR --mode stress`**（基于 `UCell` 的即刻早期与热休克解离应激专项量化及内源谱系保留率核验）。 |
| **`scverity decontx` / `doublet` / `contrast`** | 离线独立运行 `DecontX` 环境游离 RNA 定量、物理通道感知的 `scDblFinder` 双细胞评分，或指定两群/亚群间的精确原始计数差异表达对比。 |
| **`scverity inspect` / `check` / `trace`** | **零网络调用离线审计**：`inspect` 只读汇总跨阶段簇流转与证据；`check` 校验协议合法性与双路径细胞守恒；`trace` 从已发布复核结果离线重建交互式 `decision-tree.html`。 |
| **`scverity score`** | 在冻结的 `Cell Ontology`（`cl.obo`）真值轴上离线计算层级方向准确率与出现真值类的 Macro-F1（支持 `--rna-state` 按应激状态分层统计）。 |
| **`scverity export-h5ad` / `pseudobulk`** | `export-h5ad` 将三阶段注释与质控列无损写回原始 `.h5ad` 副本；`pseudobulk` 按最终确认身份与供者采样层导出原始整数计数伪批量 `.h5ad`，直接对接下游疾病条件差异分析。 |
| **`scverity doctor` / `assets` / `init-config`** | 全栈环境自检、外部模型与队列资产管理（`status` / `link` / `pull`）及 LLM 推理配置目录初始化。 |

---

## 7.2 输出目录结构与 `annotated.h5ad` 标准字段规范

一次完整的 `scverity annotate` 运行产出如下标准化目录树：

```text
run/
├── annotated.h5ad                     # 无损写回 16 个标准聚类/注释/QC 列的最终 AnnData
├── pipeline-summary.json              # 全链路运行元数据、整合决策、守恒对账与可选评测总表
├── inspection.json                    # 只读跨阶段流转、防泄露收据与逐簇证据总览
├── intake/
│   ├── study.json                     # Stage 0 推断并标准化的研究元信息
│   └── intake-receipt.json            # 计数层定位与基因轴转换收据
├── admission/
│   ├── case.json                      # 32-hex 盲态工作轴契约
│   ├── retrieval-source-exclusion.json# 知识检索防同源泄露审计记录
│   └── provider/bundle/               # P0 测地线流形 Provider V3 逐细胞预测与几何特征
├── analysis/
│   ├── evidence.json                  # Stage 1 多尺度聚类、COSG 与供者配对 edgeR-QLF/fgsea 证据
│   ├── geometry.npz                   # SCTransform v2 PCA 与 UMAP 嵌入坐标
│   ├── stress-qc/                     # UCell 解离应激逐细胞评分 (stress.tsv.gz) 与诊断摘要
│   ├── decision/                      # Stage 2 簇级与单细胞级暂定 Cell Ontology 初判
│   └── review/
│       ├── review.json                # Stage 3 最终裁决、未决根因与完整证据判词
│       ├── cell-annotations.csv.gz    # 逐细胞最终 CL 身份与决策来源
│       ├── membership-crosswalk.json  # Stage 1 -> Stage 3 分簇与成员交叉映射矩阵
│       └── decision-tree.html         # 独立可交互的可视化决策树审计报告
└── check/
    └── review-summary.json            # 离线协议核验与双路径守恒对账收据
```

### `annotated.h5ad` 新增 `.obs` 标准列（共 16 列）

导出文件完整保留用户输入 `.h5ad` 的原始表达矩阵与既有 `.obs` 元数据，并新增以下 16 个规范字段：

| 字段类别 | 列名 | 类型与含义说明 |
| :--- | :--- | :--- |
| **多尺度拓扑分区**（3 列） | `scverity_leiden_coarser`<br>`scverity_leiden_selected`<br>`scverity_leiden_finer` | Stage 1 多分辨率扫描保留的粗粒度、稳定性优选基准粒度与细粒度 Leiden 簇编号，便于在 `Scanpy` 中跨尺度对照。 |
| **三阶段身份演进**（5 列） | `provider_top1_cl`<br>`stage2_tentative_cl`<br>`final_reviewed_cl`<br>`final_reviewed_label`<br>`annotation_status` | 依次记录预训练流形 `P0 Provider V3` 最高后验 `CL` ID、Stage 2 暂定初判 `CL` ID、Stage 3 复核冻结后的最终 `CL` ID 与可读生物学名称，以及确认状态（`confirmed` / `unresolved`）。 |
| **四维非破坏性质控**（8 列） | `qc_outlier_3mad`<br>`qc_decontx_contamination`<br>`qc_doublet_score`<br>`qc_doublet_percentile`<br>`qc_doublet_call`<br>`qc_doublet_status`<br>`qc_doublet_scope`<br>`qc_technical_class` | 依次记录批次内 `3-MAD` 离群标记、`DecontX` 环境游离 RNA 比例估计（`0–1`）、`scDblFinder` 双细胞分值/分位数/判定/执行状态（含物理通道时 `observed`，缺物理通道时 `score_only`）/分层作用域，以及综合技术质控归类（如 `clean_retained`、`ambient_rna_elevated`、`low_rna_outlier_retained`）。 |

---

## 7.3 评测准则与 8 个人类单细胞队列零预设基准

### 冻结 `Cell Ontology` 有向层级评分准则

不同文献作者对同一细胞群体的命名粒度存在天然差异（例如作者标注为泛化的 `T cell (CL:0000084)`，而注释系统细化识别为 `CD8-positive, alpha-beta T cell (CL:0000625)`）。为避免字面字符串比对惩罚合理的亚型细化，`scVerity` 全案采用冻结 `Cell Ontology`（`cl.obo`）有向评价准则：

- **方向判定记对（Correct）**：预测 `CL` 节点与真值 `CL` 节点**完全一致（`EXACT`）**，或沿本体 `is_a` 有向边成为真值的**合法生物学细化子孙（`REFINEMENT`）**；
- **方向判定记错（Incorrect）**：预测退化为真值的**泛化祖先（`OVER_GENERAL`）**，或落入**错误谱系分支（`WRONG`）**；
- **核心汇总指标**：同时报告全细胞总体准确率（**Ontology ACC**）与按队列中所有出现真值类等权平均的 **Macro-F1**（防止大群掩盖稀有细胞类别的漏判）。全部真值表在 Stage 0–3 推断期间物理隔离，仅在结果冻结后由离线 `score` 模块打开计分。

### 8 个人类队列（862,119 细胞）单命令零预设基准表

以下结果全部由**同一条无数据集特定规则、无 `--study` 手工预设、零人工干预**的生产命令（`scverity annotate <input.h5ad> --cluster-workers 6 --output <out_dir>`）端到端产出，所有队列的双路径细胞守恒偏差均为 **0**（`dual_path_discrepancies = 0`）：

| 队列名称 | 盲态识别组织 | 工作细胞数 | 分簇演进 (`S1→S3`) | `P0 Provider` ACC / Macro-F1 | `Stage 2` ACC / Macro-F1 | `Stage 3` ACC / Macro-F1 | `Stage 3` 较 `Provider` Macro-F1 增益 |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: | :---: |
| **`baron`**（成人胰岛，4 供者 12 文库） | `pancreas` | 8,569 | `14 → 14` | 90.94% / 70.31% | 92.24% / 74.51% | **95.15% / 93.37%** | **+23.06 pp** |
| **`gse249684_thymus`**（人类胸腺发育与上皮） | `thymus` | 37,369 | `13 → 15` | 7.47% / 18.14% | 7.45% / 17.99% | **63.83% / 49.30%** | **+31.17 pp** |
| **`lung`**（人类肺脏图谱） | `lung` | 65,847 | `16 → 17` | 79.07% / 61.49% | 75.70% / 59.53% | **81.56% / 67.61%** | **+6.13 pp** |
| **`prostate_apostolov_2024`**（前列腺队列） | `prostate gland` | 68,233 | `9 → 11` | 63.86% / 64.99% | 64.19% / 63.98% | **71.02% / 74.23%** | **+9.24 pp** |
| **`small_intestine`**（人类小肠黏膜图谱） | `small intestine` | 89,849 | `25 → 24` | 68.81% / 71.93% | 70.39% / 74.74% | **70.98% / 75.88%** | **+3.95 pp** |
| **`spleen`**（人类脾脏免疫图谱） | `spleen` | 105,038 | `31 → 32` | 64.61% / 65.15% | 64.73% / 65.10% | **71.24% / 71.12%** | **+5.97 pp** |
| **`gse179994`**（肺癌免疫治疗 T 细胞队列） | `human primary tissue` | 118,362 | `11 → 13` | 68.91% / 40.15% | 69.22% / 38.27% | **69.54% / 43.47%** | **+3.32 pp** |
| **`gse156728`**（泛癌浸润 T 细胞跨器官图谱） | `multi-organ` | 368,852 | `34 → 43` | 62.75% / 44.73% | 61.56% / 46.36% | **62.32% / 54.97%** | **+10.24 pp** |
| **8 队列等权平均（Main8 Summary）** | **跨器官 8 队列** | **862,119** | — | **63.30% / 54.61%** | **63.19% / 55.06%** | **73.20% / 66.24%** | **+11.63 pp** |

```{note}
**结果解读要点**：
1. **分布外（OOD）组织与胸腺微环境纠偏**：在预训练覆盖度较低的胸腺队列（`gse249684_thymus`）中，仅依赖静态流形分类器时准确率仅为 7.47%；经过 Stage 1 跨供者定量表征与 Stage 3 近缘选簇对比、局部拆合后，准确率跃升至 **63.83%**（Macro-F1 **+31.17 pp**）。
2. **百细胞级稀有亚群召回**：在成人胰岛（`baron`）与泛癌 T 细胞（`gse156728`）等队列中，总体细胞准确率在 Stage 2 已较高，而 Stage 3 通过单细胞级成员细化与受控试拆，显著拉升对低频细胞类型的识别能力（`baron` Macro-F1 从 70.31% 提升至 **93.37%**）。
3. **对比自由写脚本 Agent 基线**：在同一底层大模型（`DeepSeek-V4.1-Flash`）与同一 `Cell Ontology` 评分轴下，搭载主流单细胞注释 Skill 的自由写脚本 Agent 基线在 8 队列上总耗时 **9.19 小时**，等权平均得分 `61.06% ACC / 53.56% Macro-F1`；`scVerity` 三阶段闭环框架以数量级更短的确定性生信计算开销取得了 **+12.14 pp ACC / +12.68 pp Macro-F1** 的全面领先。
```
