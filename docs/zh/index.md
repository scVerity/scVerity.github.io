# scVerity：面向开放世界的单细胞三阶段闭环注释框架

> **语言版本 / Language Edition**：当前为 **中文版** · [🌐 Click here for the English Edition (`/en/`)](https://scverity.github.io/en/)（任意页面右上角均可一键切换对应中英章节）

`scVerity` 是一套面向人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的**开放世界三阶段闭环细胞身份注释系统**。系统以**连续分化流形局部几何关系**与**离散生物学属性组合约束**为双核动机，从原始整数 UMI 计数矩阵出发，打通**盲态元信息标准化（Stage 0）→ 受控去批次与跨供者定量表征（Stage 1）→ 簇与单细胞双尺度暂定初判（Stage 2）→ 非破坏性多维质控、近缘选簇对比与事务性拆合复核（Stage 3）**的完整闭环，无损输出 16 列标准注释 `.h5ad` 与交互式证据溯源决策树。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:width: 98%
:align: center

**图 0.1 · scVerity 三阶段闭环推理总览**：先在初始稳定分群上执行跨供者可比定量测量（Stage 1）与簇/单细胞双尺度初判（Stage 2）；进入复核阶段（Stage 3）后优先剥离环境游离 RNA、解离应激等技术混杂并核查近缘/稀有争议成员，仅在满足跨供者定量门控时采纳局部试拆或试合（未达标自动回滚），最终实现零丢细胞的分层交付。
```

## 三行命令快速上手

安装并挂载外部资产后，无需手工编写 `study.json` 或预设特定数据集规则，一条命令即可对任意含原始整数 UMI 计数的 `.h5ad` 完成端到端盲态注释：

```bash
# 1. 全栈 Python / R 生信环境与模型资产自检
scverity doctor --strict

# 2. 单命令零干预全链路注释（Stage 0 盲态转标 -> Stage 1-3 闭环 -> 离线审计与 H5AD 导出）
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort

# 3. 零网络调用只读查询逐簇证据链与双路径细胞守恒对账
scverity inspect --analysis ./runs/cohort/analysis --review ./runs/cohort/analysis/review
```

## 教程篇章导航

本站点采用 `scverse` / `Scanpy Tutorials` 官方同款 **Sphinx Book Theme + MyST-NB** 文档模板构建，全部实战教程均由真实人类单细胞队列预执行的 Jupyter Notebook 原生渲染：

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 第一部分 · 开放世界动机与三阶段架构
:link: chapters/01_motivation
:link-type: doc

围绕“细胞身份应建模为连续流形还是离散属性组合”展开，对比四类主流单细胞注释范式，详解 `scVerity` 三阶段闭环架构与六大生物信息学组件。
:::

:::{grid-item-card} 第二部分 · 环境部署与模型资产配置
:link: chapters/03_installation
:link-type: doc

一键构建隔离的 Python 3.11 与 R 4.3（`SCTransform v2`、`edgeR`、`DecontX`、`scDblFinder`、`UCell`）环境，并挂载 Hugging Face 预训练流形模型与参考知识库。
:::

:::{grid-item-card} 第三部分 · 图文实战教程（Jupyter Notebooks）
:link: tutorials/04_pancreas_quickstart
:link-type: doc

基于真实成人胰岛多供者图谱（8,569 细胞，12 文库）演练零干预注释、Stage 3 非破坏性质控与 `UCell` 应激解耦、十细胞级稀有谱系挽回及异构 `.h5ad` 伪批量分析。
:::

:::{grid-item-card} 第四部分 · CLI 命令参考与 86 万细胞基准
:link: chapters/07_cli_and_benchmarks
:link-type: doc

查阅全套 CLI 子命令、导出 `.h5ad` 16 列标准规范，以及在 8 个人类队列（862,119 细胞）上的零预设冻结 `Cell Ontology` 评测结果。
:::

::::

```{toctree}
:maxdepth: 2
:hidden:
:caption: 一、科学动机与框架设计

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 二、安装部署与资产配置

chapters/03_installation
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 三、实战教程 (Notebooks)

tutorials/04_pancreas_quickstart
tutorials/05_stage3_qc_and_boundaries
tutorials/06_custom_h5ad_and_scanpy
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 四、命令参考与基准评测

chapters/07_cli_and_benchmarks
```
