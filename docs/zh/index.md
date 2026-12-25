# scVerity 使用教程

`scVerity` 用于人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的细胞身份注释。系统基于原始整数 UMI 计数矩阵，结合预训练连续流形先验、`Cell Ontology` 知识约束与跨供者统计检验，分三阶段输出带多层注释与技术质控标签的 `.h5ad` 及决策树报告（`decision-tree.html`）。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:width: 96%
:align: center

**三阶段细胞身份推断流程**：Stage 1 在初始分群上统计跨供者可复现的表达信号；Stage 2 给出簇主身份与逐细胞初判；Stage 3 检验环境 RNA、解离应激与近缘亚型差异，按需执行局部试拆或试合（未达跨供者统计门控则回退），最终按证据覆盖范围分层输出。
```

## 快速运行

```bash
# 1. 检查 Python / R 环境与模型资产
scverity doctor --strict

# 2. 输入任意含原始整数计数的 .h5ad，完整运行全流程
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort

# 3. 只读查看逐簇证据与细胞计数对账
scverity inspect --analysis ./runs/cohort/analysis --review ./runs/cohort/analysis/review
```

## 教程目录

建议先阅读前两章了解方法设计，再按第 3–4 章**先完整跑通一次标准流程**，随后在第 5–6 章按需开展非标元信息修订、专项质控诊断与下游伪批量分析：

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 一、研究背景与三阶段框架
:link: chapters/01_motivation
:link-type: doc

连续流形与离散生物学属性建模动机，主流注释方法对比，以及 Stage 0–3 各阶段统计设计。
:::

:::{grid-item-card} 二、环境安装与数据准备
:link: chapters/03_installation
:link-type: doc

配置隔离的 Python / R 生信环境，拉取或软链预训练流形权重、`Cell Ontology` 与示例队列。
:::

:::{grid-item-card} 三、完整流程运行（先跑通全系统）
:link: tutorials/04_pancreas_quickstart
:link-type: doc

以成人胰岛多供者队列（8,569 细胞）为例，一条命令从 `.h5ad` 跑到最终 `annotated.h5ad` 并查看全套结果图。
:::

:::{grid-item-card} 四、个性化分析与下游衔接
:link: tutorials/05_stage3_qc_and_boundaries
:link-type: doc

在跑通标准流程后，按需定制异构 `.h5ad` 元信息、运行解离应激等专项 QC，并构建下游伪批量矩阵。
:::

::::

```{toctree}
:maxdepth: 2
:hidden:
:caption: 背景与框架

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 安装与完整运行

chapters/03_installation
tutorials/04_pancreas_quickstart
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 个性化与下游分析

tutorials/05_stage3_qc_and_boundaries
tutorials/06_custom_h5ad_and_scanpy
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 命令与评测参考

chapters/07_cli_and_benchmarks
```
