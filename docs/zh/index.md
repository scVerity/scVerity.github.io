# scVerity

`scVerity` 是面向**人类全身各组织与器官单细胞/单核转录组（scRNA-seq / snRNA-seq）**的闭环细胞类型鉴定与质控系统。它以完成空液滴过滤的原始整数计数 `.h5ad` 为输入，将全部细胞统一锚定至国际标准 **`Cell Ontology`（`CL`）** 细胞本体层级树，结合内置的人类跨器官预训练全转录组单细胞参考分类模型 **`scManifold`**（基于大规模人类多组织单细胞图谱预训练，为每个单细胞提供初始 `Cell Ontology` 概率先验）、跨供者差异表达统计与四维非破坏性质控，在剥离环境游离 RNA、双细胞、胶原酶解离应激与高线粒体稀释混杂的同时精准鉴定常见谱系、超稀有亚群与预训练参考词表未覆盖的组织特异细胞类型，在 9 个人类公开基准数据集（89.7 万细胞）上全面优于 7 种主流单细胞注释工具。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:width: 92%
:align: center

`scVerity` 三阶段闭环流程：Stage 1 提取跨供者差异统计并生成证据摘要；Stage 2 给出解剖相容的初始 `Cell Ontology` 细胞类型并标记疑难边界；Stage 3 执行非破坏性质控、近缘亚型定量对比与局部拆簇/合簇微调，导出保留原始计数的 `annotated.h5ad` 与可视化报告。
```

## 适用范围与输入输出概览

| 维度 | 生物信息学规范与范围 |
| :--- | :--- |
| **适用物种与组织** | **人类（*Homo sapiens*）全身 15 大器官系统（57 类标准解剖本体 `UBERON` 组织）**，涵盖健康稳态、胚胎/儿童发育、实体瘤/炎症疾病队列与体外类器官（支持人源肿瘤异种移植 `PDX` 人鼠嵌合样本自动提取纯人源细胞；兼容 `scManifold` 参考词表覆盖的 `201` 类规范 `CL` 细胞类型与参考未覆盖的组织特异谱系）。 |
| **测序模态与平台** | **scRNA-seq** 与 **snRNA-seq**（含 `10x Multiome` / `CITE-seq` 自动剥离非 RNA 特征后的纯基因表达矩阵 GEX）；覆盖液滴微流控、微孔阵列、分池组合索引与全长孔板 **5 大类 25 种单细胞建库平台**及跨平台整合队列。 |
| **标准输入（Input）** | 单个已完成空液滴过滤的 `.h5ad`（`>= 50` 个单细胞，全转录组基因轴）：含**未经 `log1p` 缩放的原始非负整数 UMI / Read 计数矩阵**（位于 `X`、`raw.X` 或 `layers/*`）与人类 **HGNC 基因符号或 Ensembl ID（`ENSG...`）**；可选供者、生物样本、微流控物理捕获通道、测序平台/建库化学与实验处理批次列（无需重命名原有列名，无需预做归一化或聚类）。 |
| **标准输出（Output）** | **100% 保留原始计数与全部输入细胞的 `annotated.h5ad`**（在 `adata.obs` 新增标准 `Cell Ontology` 编号/名称、多尺度 Leiden 分簇、批次内 `3-MAD`［3 倍中位数绝对偏差］离群标记、`DecontX` 环境污染比例、`scDblFinder` 双细胞指标及终审状态 `confirmed`［已确认单一谱系］/ `unresolved`［连续过渡态或待定］共 16 列，并在 `adata.uns["scverity_export"]` 记录溯源信息）+ **交互式网页报告 `decision-tree.html`** + **逐簇三阶段判断依据与连续过渡态假设**。 |

## 快速开始

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 1. 一键安装与快速上手
:link: chapters/03_installation
:link-type: doc

一条安装脚本自动配置 Python/R 环境与预训练模型（自动识别 GPU / CPU），2 分钟跑通首个示例数据。
:::

:::{grid-item-card} 2. 批处理与 TUI 交互界面
:link: chapters/04b_interactive_cli
:link-type: doc

既可用 `scverity annotate` 一键完成后台批处理，也可进入终端分屏交互界面 `scVerity TUI` 用自然语言确认元信息与问答标志基因。
:::

:::{grid-item-card} 3. 三个端到端实战教程
:link: chapters/04_case1_baron_islets
:link-type: doc

跟着命令行完整跑通成人胰岛（稀有细胞召回）、关节半月板（重度酶解应激与过渡态）和成人心脏（高线粒体组织亚群拆分）。
:::

:::{grid-item-card} 4. Scanpy 下游分析与 9 数据集评测
:link: tutorials/06_custom_h5ad_and_scanpy
:link-type: doc

无缝读取 `annotated.h5ad` 开展细胞筛选与伪批量构建，并查看 9 个人类公开数据集 × 7 种主流方法的联合准确率与 Macro-F1 对比。
:::

::::

```{toctree}
:maxdepth: 2
:hidden:
:caption: 背景、范围与规范

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 安装与交互

chapters/03_installation
chapters/04b_interactive_cli
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 实战教程

chapters/04_case1_baron_islets
chapters/05_case2_meniscus_stress
chapters/05b_case3_heart_high_mt
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 下游分析

tutorials/06_custom_h5ad_and_scanpy
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 基准评测与命令速查

chapters/07_cli_and_benchmarks
```
