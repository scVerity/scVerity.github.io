# scVerity：面向开放世界的单细胞三阶段闭环注释框架

`scVerity` 是一套面向人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的**开放世界三阶段闭环细胞身份注释系统**。系统以**连续分化流形局部几何关系**与**离散生物学属性组合约束**为双核动机，从原始整数 UMI 计数矩阵出发，打通**盲态元信息标准化（Stage 0）→ 受控去批次与跨供者定量表征（Stage 1）→ 簇与单细胞双尺度暂定初判（Stage 2）→ 非破坏性多维质控、近缘选簇对比与事务性拆合复核（Stage 3）**的完整闭环，无损输出带多层注释与质控标签的 `.h5ad` 及可交互溯源的决策树报告。

```{figure} _static/figures/annotation-inference.svg
:name: fig-overview-workflow
:width: 96%
:align: center

**scVerity 三阶段闭环推理概览**：双通道高召回提名（预训练测地线流形先验 `P0 Provider V3` + 解剖约束知识图谱 `KG407` / `Cell Ontology`）输入至跨供者定量表征（Stage 1）与双尺度初判（Stage 2），并在第三阶段（Stage 3）经非破坏性四维质控、同超谱系近缘对比、单细胞稀有亚群细化及事务性局部拆合回环完成审计与冻结发布。
```

## 三行命令快速体验

安装完成后，无需手工编写 `study.json` 或配置特定数据集规则，一条命令即可对任意含原始整数 UMI 计数的 `.h5ad` 完成端到端盲态注释：

```bash
# 1. 环境与外部模型资产自检
scverity doctor --strict

# 2. 单命令零干预全链路注释（Stage 0 盲态转标 -> Stage 1-3 闭环 -> 离线审计与 H5AD 导出）
scverity annotate ./cohort.h5ad --cluster-workers 8 --output ./runs/cohort

# 3. 只读查看簇级证据流转与双路径细胞守恒对账
scverity inspect --analysis ./runs/cohort/analysis --review ./runs/cohort/analysis/review
```

## 教程导航

本教程采用 `scverse` / `Scanpy Tutorials` 同款 **Sphinx Book Theme + MyST-NB** 文档架构组织，所有实战章节均基于真实人类单细胞队列的预执行 Jupyter Notebook 构建：

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 第一部分 · 动机与三阶段架构
:link: chapters/01_motivation
:link-type: doc

从“细胞身份是连续流形还是离散属性组合”这一核心科学问题出发，剖析四类主流注释范式的局限，阐述 `scVerity` 三阶段闭环框架与六大生信组件。
:::

:::{grid-item-card} 第二部分 · 环境部署与资产挂载
:link: chapters/03_installation
:link-type: doc

一键构建隔离的 Python / R（`SCTransform`、`edgeR`、`DecontX`、`scDblFinder`、`UCell`）运行环境，并从 Hugging Face 拉取预训练流形模型与参考图谱。
:::

:::{grid-item-card} 第三部分 · 交互式实战教程（Jupyter Notebooks）
:link: tutorials/04_pancreas_quickstart
:link-type: doc

完整演练成人胰岛图谱（8,569 细胞，4 供者 12 文库）单命令零干预注释、Stage 3 非破坏性质控与 `UCell` 解离应激解耦、以及非标 `.h5ad` 转标与下游伪批量分析。
:::

:::{grid-item-card} 第四部分 · CLI 参考与多队列基准
:link: chapters/07_cli_and_benchmarks
:link-type: doc

查阅 `scverity` 子命令参数契约、导出 `.h5ad` 的标准列定义，以及在 8 个人类真实队列（862,119 细胞）上的零预设冻结 `Cell Ontology` 评测结果。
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
