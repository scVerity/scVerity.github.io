# scVerity 文档与教程

`scVerity` 是面向人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的细胞类型注释工具。它以原始整数 UMI 计数矩阵为输入，结合预训练流形参考先验、`Cell Ontology` 细胞本体与跨供者差异表达统计，通过三阶段迭代分析输出标准化的 `.h5ad` 注释结果与决策树报告。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:width: 94%
:align: center

`scVerity` 注释流程概览：先在初始聚类上统计跨供者一致的差异表达（第一阶段）并给出初始细胞身份（第二阶段），再评估环境游离 RNA、解离应激与近缘亚型差异，按需调整局部分簇边界（第三阶段）。
```

## 基本用法

```bash
# 检查运行环境与参考数据
scverity doctor --strict

# 对输入 .h5ad 运行完整注释流程
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort
```

输出目录中的 `annotated.h5ad` 可直接用 `Scanpy` 读取；`analysis/review/decision-tree.html` 记录了各细胞群的标志基因证据与质控过程。

## 章节导航

- **方法概述**
  - [研究背景](chapters/01_motivation.md) — 连续流形分布与离散生物学属性建模，以及与常用注释方法的比较。
  - [三阶段注释流程](chapters/02_components.md) — 数据标准化、跨供者差异统计、初始注释与第三阶段迭代质控和分簇微调。
- **安装与基础教程**
  - [安装与参考数据准备](chapters/03_installation.md) — 配置 Python / R 环境并下载预训练流形权重与细胞本体数据。
  - [成人胰岛单细胞注释教程](tutorials/04_pancreas_quickstart.ipynb) — 从 `.h5ad` 输入开始完整运行一次注释流程，查看聚类、标志基因气泡图与评估结果。
- **进阶与下游分析**
  - [自定义元数据与质控分析](tutorials/05_stage3_qc_and_boundaries.ipynb) — 处理非标准格式 `.h5ad`、检查环境 RNA 与解离应激、对比近缘亚型与稀有细胞。
  - [Scanpy 下游筛选与伪批量构建](tutorials/06_custom_h5ad_and_scanpy.ipynb) — 基于质控指标筛选细胞并聚合供者级伪批量计数矩阵。
- **参考**
  - [命令行参考与多数据集评测](chapters/07_cli_and_benchmarks.md) — 子命令参数、`.obs` 输出列说明及 8 个人类单细胞数据集评测结果。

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
