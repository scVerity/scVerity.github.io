# scVerity

`scVerity` 是面向人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的闭环细胞类型注释工具。直接输入原始整数 UMI 计数 `.h5ad` 文件，系统即可结合预训练流形参考模型 `scManifold`、跨供者差异表达统计与质控建模，在排除环境游离 RNA、双细胞、酶解应激与高线粒体稀释干扰的同时精准召回稀有亚群，在 9 个公开基准数据集（89.7 万细胞）上显著优于 7 种主流注释工具。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:width: 92%
:align: center

`scVerity` 三阶段闭环流程：Stage 1 提取跨供者差异统计并生成证据摘要；Stage 2 给出初始 `Cell Ontology` 细胞类型并标记疑难边界；Stage 3 执行非破坏性质控、近缘亚型对比与局部拆簇/合簇微调，导出保留原始计数的 `annotated.h5ad` 与可视化报告。
```

## 快速开始

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 1. 一键安装与快速上手
:link: chapters/03_installation
:link-type: doc

一条安装脚本自动配置 Python/R 环境与预训练模型（自动识别 GPU / CPU），2 分钟跑通首个示例数据。
:::

:::{grid-item-card} 2. 批处理与 TUI 对话框
:link: chapters/04b_interactive_cli
:link-type: doc

既可用 `scverity annotate` 一键完成后台批处理，也可进入 `scVerity TUI` 分屏对话框用自然语言确认元信息与问答标志基因。
:::

:::{grid-item-card} 3. 三个端到端实战教程
:link: chapters/04_case1_baron_islets
:link-type: doc

跟着命令行完整跑通成人胰岛（稀有细胞召回）、关节半月板（重度酶解应激与过渡态）和成人心脏（高线粒体组织亚群拆分）。
:::

:::{grid-item-card} 4. Scanpy 下游分析与基准评测
:link: tutorials/06_custom_h5ad_and_scanpy
:link-type: doc

无缝读取 `annotated.h5ad` 开展细胞筛选与伪批量构建，并查看 9 个数据集 × 7 种主流方法的横向对比。
:::

::::

```{toctree}
:maxdepth: 2
:hidden:
:caption: 方法简介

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
