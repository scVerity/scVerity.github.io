# scVerity 文档与教程

`scVerity` 是面向人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的细胞类型注释工具。它以原始整数 UMI 计数矩阵为输入，结合预训练流形参考模型 `scManifold`、`Cell Ontology` 细胞本体与跨供者差异表达统计，通过三阶段迭代分析输出标准化的 `.h5ad` 注释结果与决策树报告。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:width: 94%
:align: center

`scVerity` 注释流程概览：先在初始聚类上统计跨供者一致的差异表达（第一阶段）并给出初始细胞身份（第二阶段），再评估环境游离 RNA、解离应激与近缘亚型差异，按需调整局部分簇边界（第三阶段）。
```

## 基本用法：非交互式与交互式 CLI

```bash
# 1. 检查运行环境与 Hugging Face 参考资产
scverity doctor --strict

# 2A. 非交互式 CLI（单命令全自动批处理）
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort

# 2B. 交互式 CLI（阶段 0 元信息确认/自然语言修改 + 阶段 3 簇级问答与未决假设裁定）
scverity delm ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort-delm
```

输出目录中的 `annotated.h5ad` 可直接用 `Scanpy` 读取；`analysis/review/decision-tree.html` 记录了各细胞群的标志基因证据与质控过程。

## 章节导航

- **方法概述**
  - [研究背景](chapters/01_motivation.md) — 连续流形分布与离散生物学属性建模，以及与常用注释方法的比较。
  - [三阶段注释流程](chapters/02_components.md) — 数据标准化、跨供者差异统计、初始注释与第三阶段迭代质控和分簇微调。
- **安装与基础教程**
  - [安装与参考数据准备](chapters/03_installation.md) — 使用 `gh` 部署 Python / R 运行环境，并从 Hugging Face 获取预训练流形权重与细胞本体数据。
  - [成人胰岛单细胞注释教程（非交互式 CLI）](tutorials/04_pancreas_quickstart.ipynb) — 使用 `scverity annotate` 从 `.h5ad` 输入完整运行注释流程，查看聚类、标志基因气泡图与评估结果。
  - [交互式 CLI：元信息确认、簇级问答与假设裁定](chapters/04b_interactive_cli.md) — 使用 `scverity delm` 在终端审查修正非标 `.h5ad` 元信息、交互查询各簇标志物与质控证据，并迭代裁定过渡态假设。
- **进阶与下游分析**
  - [自定义元数据与质控分析](tutorials/05_stage3_qc_and_boundaries.ipynb) — 分步指定非标 `.h5ad` 元数据、检查环境游离 RNA 与解离应激、对比近缘亚型与稀有细胞。
  - [Scanpy 下游筛选与伪批量构建](tutorials/06_custom_h5ad_and_scanpy.ipynb) — 基于质控指标筛选细胞并聚合供者级伪批量计数矩阵。
- **参考**
  - [命令行参考与多数据集评测](chapters/07_cli_and_benchmarks.md) — 非交互/交互子命令参数、`.obs` 输出列说明、9 个公开单细胞数据集评测与 6 个严格隔离外部泛化数据集验证结果。

```{toctree}
:maxdepth: 2
:hidden:
:caption: 方法概述

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 安装与基础教程

chapters/03_installation
tutorials/04_pancreas_quickstart
chapters/04b_interactive_cli
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 进阶与下游分析

tutorials/05_stage3_qc_and_boundaries
tutorials/06_custom_h5ad_and_scanpy
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 参考

chapters/07_cli_and_benchmarks
```
