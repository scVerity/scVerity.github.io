# scVerity 文档与教程

`scVerity` 是面向人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的细胞类型注释工具。它以原始整数 UMI 计数 `.h5ad` 文件为输入，结合预训练流形参考模型 `scManifold`、`Cell Ontology` 细胞本体与跨供者差异表达统计，通过三阶段迭代分析区分核心细胞谱系、生理功能状态与实验干扰（环境游离 RNA、双细胞与酶解应激），输出保留原始计数的 `annotated.h5ad` 与决策树报告。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:width: 94%
:align: center

`scVerity` 注释流程概览：先在初始聚类上统计跨供者一致的差异表达（第一阶段）并给出初始细胞身份（第二阶段），再评估环境游离 RNA、解离应激与近缘亚型差异，按需调整局部分簇边界（第三阶段）。
```

## 基本用法

完成[安装与一次接口配置](chapters/03_installation.md)后，可直接在 Linux 服务器终端或本地电脑运行以下两种模式：

```bash
# 1. 检查 Python / R 运行环境、接口配置与参考文件是否就绪
scverity doctor --strict

# 2A. 自动批处理模式（一条命令全程运行并导出 annotated.h5ad）
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort

# 2B. 交互式分析模式（开始前核对或修改实验元数据，完成后按细胞簇查标志基因、质控指标与过渡态细胞群）
scverity delm ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort-interactive
```

输出目录中的 `annotated.h5ad` 可直接用 `Scanpy` 读取；在无浏览器的远程服务器上运行 `scverity delm clusters --output ./runs/cohort` 即可在终端查看全部细胞簇注释表，也可下载 `analysis/review/decision-tree.html` 在浏览器中查看各群标志基因证据与质控记录。

## 章节导航

- **方法概述**
  - [研究背景](chapters/01_motivation.md) — 连续流形分布与离散生物学属性建模，以及与常用注释方法的比较。
  - [三阶段注释流程](chapters/02_components.md) — 数据检查、跨供者差异统计、初始注释与第三阶段迭代质控和分簇微调。
- **安装与基础教程**
  - [从零安装与配置指南](chapters/03_installation.md) — 在 Linux 服务器（含无图形界面服务器）或 macOS 上准备 `conda` / `gh`、安装运行环境、下载 Hugging Face 参考模型并完成一次性 API 配置。
  - [成人胰岛单细胞注释教程](tutorials/04_pancreas_quickstart.ipynb) — 使用 `scverity annotate` 从 `.h5ad` 输入完整运行注释流程，查看聚类、标志基因气泡图与评估结果。
  - [交互式分析教程](chapters/04b_interactive_cli.md) — 使用 `scverity delm` 在终端核对修正 `.h5ad` 元信息、按细胞簇查询特异标志基因与质控指标，并复核连续分化过渡态细胞群。
- **进阶与下游分析**
  - [自定义元数据与质控分析](tutorials/05_stage3_qc_and_boundaries.ipynb) — 在脚本中分步指定自定义 `.h5ad` 列名、检查环境游离 RNA 与解离应激、对比近缘亚型与稀有细胞。
  - [Scanpy 下游筛选与伪批量构建](tutorials/06_custom_h5ad_and_scanpy.ipynb) — 基于质控指标筛选细胞并聚合供者级伪批量计数矩阵。
- **参考**
  - [命令行参考与多数据集评测](chapters/07_cli_and_benchmarks.md) — 常用子命令参数、`.obs` 输出列说明、9 个人类公开单细胞数据集评测与 6 个独立外部数据集泛化测试结果。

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
