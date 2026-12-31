# scVerity

`scVerity` 是面向人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的细胞类型注释与单细胞质控工具。它在构建局部表达近邻图的同时回到原始整数计数矩阵检验跨供体特异标志基因，将细胞身份映射至标准 Cell Ontology（CL）层级，并在保留全部输入细胞的 `annotated.h5ad` 中分开记录细胞谱系、多尺度分簇与单细胞技术质控指标。

```bash
scverity annotate query.h5ad --output runs/query
scverity tui clusters --output runs/query
```

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:alt: scVerity 三阶段细胞类型注释与分簇细化流程图
:width: 92%
:align: center

`scVerity` 三阶段分析流程：Stage 1 构建校正应激与线粒体干扰的近邻图并统计跨供体标志基因；Stage 2 给出解剖相容的初始 Cell Ontology 注释；Stage 3 评估单细胞质控指标、鉴别近缘与低频亚群，并对混合簇或过分簇在原始计数上复验局部拆分与合并。
```

## 输入与输出概览

- **适用物种与组织**：人类（*Homo sapiens*）15 个器官系统、57 类 UBERON 解剖组织，支持从人源肿瘤异种移植（PDX）嵌合样本中自动提取人源细胞（适用边界见[设计原理与适用范围](chapters/01_motivation.md)）。
- **测序模态与平台**：scRNA-seq 与 snRNA-seq（自动分离 10x Multiome 或 CITE-seq 中的 RNA 计数矩阵），兼容液滴微流控、微孔阵列、分池组合索引及 Smart-seq2/3 等建库平台。
- **输入文件要求**：单个已完成空液滴过滤的 `.h5ad` 文件（至少 50 个细胞），包含未经对数变换的非负整数 UMI / Read 计数与人类 HGNC 基因符号或 Ensembl ID，无需预先执行归一化、批次整合或聚类。
- **主要输出结果**：保留原始计数与全部细胞的 `annotated.h5ad`（写入 16 列标准注释、多尺度分簇与单细胞质控字段）、`decision-tree.html` 交互式报告，以及待复核的连续过渡态细胞群清单（字段定义见[三阶段工作流与数据规范](chapters/02_components.md)）。

## 文档导航

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 安装与快速上手
:link: chapters/03_installation
:link-type: doc

通过安装脚本自动配置独立的 Python/R 运行环境与预训练参考权重，使用示例骨髓数据集完成首次注释。
:::

:::{grid-item-card} 批处理与交互式 TUI
:link: chapters/04b_interactive_cli
:link-type: doc

了解后台批处理模式与终端分屏界面 `scVerity TUI`，支持实验元数据核对、标志基因查询及过渡态亚群交互复核。
:::

:::{grid-item-card} 真实数据集实战案例
:link: chapters/04_case1_baron_islets
:link-type: doc

复现成人胰岛、膝关节半月板与跨平台成人心脏三组公开数据分析，涵盖环境游离 RNA、解离应激与高线粒体心肌质控场景。
:::

:::{grid-item-card} Scanpy 下游衔接与基准评测
:link: tutorials/06_custom_h5ad_and_scanpy
:link-type: doc

在 AnnData / Scanpy 工作流中按质控字段筛选细胞、聚合供体级 pseudobulk 计数矩阵，并查看 9 个公开数据集的多基线对比结果。
:::

::::

## 代码仓库与引用

- **GitHub 源码仓库**：[`HorizonGazer/scVerity`](https://github.com/HorizonGazer/scVerity) —— 托管 `scverity` 命令行工具、`scVerity TUI` 交互终端、跨平台环境安装脚本（`scripts/install.sh`）、本地 `scManifold` 参考推理与单细胞质控模块，以及经人工审查的基准标签映射表（`configs/benchmark/label_mapping.csv`）。
- **预训练权重与公开数据集（Hugging Face）**：[`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets) —— 托管预训练 `scManifold` 参考权重、编译版 Cell Ontology 本体资源，以及教程案例与多基线评测使用的公开人类 `.h5ad` 数据集。

若在单细胞转录组数据分析或方法学对比中使用了 `scVerity`，请引用本项目的 GitHub 代码仓库：

```bibtex
@software{scverity2026,
  title  = {scVerity: Three-Stage Cell-Type Annotation and Cell-Level Quality Control for Human Single-Cell Transcriptomics},
  author = {{scVerity Contributors}},
  year   = {2026},
  url    = {https://github.com/HorizonGazer/scVerity},
  note   = {GitHub repository: https://github.com/HorizonGazer/scVerity; Documentation: https://scverity.github.io/}
}
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 快速开始

安装与快速上手 <chapters/03_installation>
批处理与交互式 TUI <chapters/04b_interactive_cli>
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 实战教程

成人胰岛（Baron） <chapters/04_case1_baron_islets>
关节半月板（Fu） <chapters/05_case2_meniscus_stress>
成人心脏（Tabula Sapiens） <chapters/05b_case3_heart_high_mt>
Scanpy 下游与 Pseudobulk <tutorials/06_custom_h5ad_and_scanpy>
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 方法与数据规范

设计原理与适用范围 <chapters/01_motivation>
工作流与数据规范 <chapters/02_components>
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 基准评测

公开数据集评测 <chapters/07_cli_and_benchmarks>
```
