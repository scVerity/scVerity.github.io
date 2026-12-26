# scVerity 文档与教程

`scVerity` 是面向人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的细胞类型注释系统。它以原始整数 UMI 计数 `.h5ad` 文件为输入，结合预训练流形参考模型 `scManifold`、`Cell Ontology` 细胞本体与跨供者差异表达统计，通过带反馈回环的三阶段分析区分核心细胞谱系、生理功能状态与实验混杂（环境游离 RNA、双细胞、酶解解离应激及生理性高线粒体负荷），同时完整输出每个细胞簇的三阶段 **AI 判断依据**、**可证伪未决/过渡态竞争假设** 与 **全链路真实调用轨迹**。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:width: 94%
:align: center

`scVerity` 三阶段闭环注释流程概览：先在核转录组归一化邻域图与原始整数计数上统计跨供者一致的差异表达（Stage 1）并给出初始细胞身份（Stage 2），再围绕待核实生物学疑问评估环境游离 RNA、解离应激、生理性高线粒体保护与近缘亚型对比，按需微调分簇边界并抛出未决竞争假设（Stage 3）。
```

## 基本用法

完成[从零安装与一次接口配置](chapters/03_installation.md)后，可直接在无图形界面的远程 Linux 服务器终端或本地电脑运行以下两种模式：

```bash
# 1. 自检 Python / R 生信运行环境、接口配置与外部参考资产
scverity doctor --strict

# 2A. 自动批处理模式（一条命令端到端运行，导出 annotated.h5ad、AI 判断依据、未决假设与调用轨迹）
scverity annotate ./cohort.h5ad --cluster-workers 16 --output ./runs/cohort

# 2B. 交互式分析模式（进入 scVerity TUI 分屏看板 + Agent 对话框，自然语言确认元数据、查看进度并问答簇证据）
scverity tui ./cohort.h5ad --cluster-workers 16 --output ./runs/cohort-interactive
```

运行完成后，`annotated.h5ad` 可直接由 `Scanpy` 读取；在终端可执行 `scverity tui clusters`、`scverity tui cluster <簇号>`、`scverity tui hypotheses` 与 `scverity tui trajectory` 查看全部细胞簇三阶段 AI 判断依据、未决过渡态假设与真实调用轨迹，也可打开 `analysis/review/decision-tree.html` 浏览交互式决策树报告。

## 章节导航

- **方法概述**
  - [研究背景](chapters/01_motivation.md) — 连续流形分布与离散生物学属性建模，以及与线性单细胞注释流程的比较。
  - [三阶段注释流程](chapters/02_components.md) — 原始计数与核转录组归一化、自适应批次整合评估、三阶段迭代质控与边界微调，以及三项可审计输出（AI 判断依据、未决假设与调用轨迹）。
- **安装与交互式分析**
  - [从零安装与配置指南](chapters/03_installation.md) — 在远程 Linux 服务器或 macOS 上准备 `conda` / `gh`、构建独立 Python/R 生信环境、拉取 Hugging Face 参考资产并完成一次性模型 API 配置。
  - [交互式分析教程（`scVerity TUI` Agent 对话框）](chapters/04b_interactive_cli.md) — 在 `scVerity TUI` 分屏对话框内用自然语言确认 `.h5ad` 元信息、实时观察三阶段进度、问答细胞簇判断依据与复核未决过渡态假设。
- **三大代表性端到端实战案例**
  - [案例一：Baron 成人胰岛（常规注释与超稀有细胞召回）](tutorials/04_pancreas_quickstart.ipynb) — 在高外分泌背景渗漏下端到端召回仅十余个细胞的施万细胞与胰岛 $\varepsilon$ 细胞，完整展示三阶段 AI 判断依据、未决假设与真实调用轨迹。
  - [案例二：关节半月板（酶解解离应激去混杂与连续过渡态假设）](tutorials/05_stage3_qc_and_boundaries.ipynb) — 在重度胶原酶消化引起的即刻早期与热休克应激下不删细胞找回未覆盖软骨谱系，并将周细胞–血管平滑肌连续体、单核–巨噬连续体与增殖遮蔽群作为可证伪假设抛出。
  - [案例三：成人心脏（高线粒体实质组织核文库归一化与跨平台腔室解析）](chapters/05b_case3_heart_high_mt.md) — 在线粒体转录本占比高达 40%–75% 且横跨 `10x 3' v3` 与 `Smart-seq2` 双平台的成人心脏队列上，通过核转录组归一化、核复杂度匹配保护与腔室特异转录因子（`IRX4`/`HEY2`）协同解析心肌与血管内皮亚群。
- **下游分析与参考**
  - [Scanpy 下游筛选与伪批量构建](tutorials/06_custom_h5ad_and_scanpy.ipynb) — 基于注释确认状态与环境 RNA 指标筛选细胞并聚合供者级原始整数伪批量计数矩阵。
  - [命令行参考与三大案例端到端汇总](chapters/07_cli_and_benchmarks.md) — 常用子命令参数、`.obs` 输出列、三项可审计输出文件规范及三大代表性案例同快照评测与轨迹对照总表。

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
:caption: 安装与交互式分析

chapters/03_installation
chapters/04b_interactive_cli
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 三大代表性端到端案例

tutorials/04_pancreas_quickstart
tutorials/05_stage3_qc_and_boundaries
chapters/05b_case3_heart_high_mt
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 下游分析与参考

tutorials/06_custom_h5ad_and_scanpy
chapters/07_cli_and_benchmarks
```
