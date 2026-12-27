# scVerity

`scVerity` 是面向**人类跨器官单细胞与单核转录组**（scRNA-seq / snRNA-seq）的三阶段闭环细胞类型鉴定与质控系统。它在**连续表达流形图谱**上保持细胞间的局部生物学相似性，在**离散命名层面**沿谱系、解剖微环境、发育阶段与生理状态构成的笛卡尔属性基空间正交分解单细胞表型（并与实验技术混杂解耦），将全部细胞锚定至国际标准 `Cell Ontology`（`CL`）层级树，在 9 个人类公开基准数据集（`897,081` 个细胞）上全面优于 7 种主流单细胞注释工具。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:alt: scVerity 三阶段闭环细胞身份推断总览图
:width: 92%
:align: center

`scVerity` 三阶段闭环流程：Stage 1 提取跨供者差异统计摘要；Stage 2 给出解剖相容的初始 `Cell Ontology` 类型；Stage 3 执行四维非破坏性质控、近缘亚型对比与局部拆合簇，输出无损 `annotated.h5ad` 与交互式报告。
```

## 系统速览

| 维度 | 核心规范 |
| :--- | :--- |
| **物种与组织** | 人类（*Homo sapiens*）全身 15 大器官系统、57 类 `UBERON` 解剖组织（支持 `PDX` 人鼠嵌合样本自动提取纯人源细胞；详见[背景、核心动机与适用范围](chapters/01_motivation.md)）。 |
| **模态与平台** | scRNA-seq 与 snRNA-seq（含 `10x Multiome` / `CITE-seq` 纯 RNA 矩阵），兼容液滴、微孔、组合索引与 `Smart-seq2/3` 等 5 大类 25 种平台。 |
| **输入文件** | 单个 `.h5ad`（`>= 50` 细胞），含未经 `log1p` 缩放的原始非负整数计数与人类 HGNC 基因符号或 Ensembl ID，无需预做归一化或聚类。 |
| **输出结果** | 100% 保留原始计数与全部细胞的 `annotated.h5ad`（新增 16 列标准注释与质控字段）+ `decision-tree.html` 网页报告 + 逐簇原始判断依据与过渡态假设（详见[架构与输入输出规范](chapters/02_components.md)）。 |

## 快速导航

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 1. 安装配置与快速上手
:link: chapters/03_installation
:link-type: doc

一条脚本自动配置 Python/R 环境与预训练模型（自动识别 GPU / CPU），附全新隔离环境真实终端输出。
:::

:::{grid-item-card} 2. 批处理与 TUI 交互界面
:link: chapters/04b_interactive_cli
:link-type: doc

查看真实终端捕获的 `scVerity TUI` 分屏交互看板、自然语言元数据修订、标志物问答与过渡态假设。
:::

:::{grid-item-card} 3. 三个端到端实战案例（原始未删改记录）
:link: chapters/04_case1_baron_islets
:link-type: doc

按真实命令复现成人胰岛、关节半月板与成人心脏，完整呈现未删改的 `study.json`、三阶段判词 JSON、假设与调用轨迹。
:::

:::{grid-item-card} 4. Scanpy 下游衔接与 9 数据集评测
:link: tutorials/06_custom_h5ad_and_scanpy
:link-type: doc

在 `Scanpy` 中直接筛选细胞与构建伪批量矩阵，并查看 9 个人类公开数据集 × 7 种对比方法的联合评测。
:::

::::

```{toctree}
:maxdepth: 2
:hidden:
:caption: 背景、架构与规范

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 安装与运行模式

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
:caption: 基准评测

chapters/07_cli_and_benchmarks
```
