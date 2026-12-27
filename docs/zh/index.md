# scVerity 文档与教程

`scVerity` 是面向人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的闭环细胞类型注释系统。它以原始整数 UMI 计数 `.h5ad` 为输入，结合混合曲率乘积流形参考分类器 `scManifold`、`Cell Ontology` 细胞本体与跨供者差异表达统计，通过带反馈回环的三阶段流程区分核心细胞谱系、生理代谢状态与技术伪影（环境游离 RNA、双细胞、酶解应激与高线粒体稀释），并输出保留原始计数的 `annotated.h5ad` 以及逐簇三阶段 **AI 判断依据**、**未决可证伪竞争假设** 与 **全链路真实调用轨迹**。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:width: 94%
:align: center

`scVerity` 三阶段闭环流程：Stage 1 在核转录组（`non-MT`）归一化邻域图与原始整数计数上提取跨供者一致统计证据并生成生物学摘要，Stage 2 给出解剖相容的暂定注释与待核实疑问，Stage 3 执行非破坏性质控、近缘定量对比与带留出供者验证的局部分合簇回环，最终冻结发布注释并向专家抛出未决/过渡态竞争假设。
```

## 文档结构导览（部署、系统自主运行、事后检验与下游分析严格分离）

本教程将**跨设备环境部署**、**系统单命令自主运行过程**、**冻结后独立质量/真值检验**、**用户下游 Scanpy 分析**以及 **9 数据集多基线横向评测**严格划分为五个独立部分：

1. **第一部分：方法原理**
   - [研究背景](chapters/01_motivation.md) — 连续转录组流形与离散细胞本体建模。
   - [三阶段闭环架构](chapters/02_components.md) — 核转录组归一化、酶解应激去混杂、四维非破坏性质控、回环分合簇与三项可审计输出。
2. **第二部分：跨平台环境配置、从零部署与运行模式（已通过全新空环境 + 纯 CPU 实测）**
   - [跨设备从零部署指南](chapters/03_installation.md) — 针对 **Windows 10/11 (WSL2 Ubuntu)**、**无 NVIDIA GPU 的纯 CPU 机器**、**macOS (Apple Silicon / Intel)** 与 **无 `sudo` 远程 Linux 服务器** 的分平台零假设部署步骤、一次性 API 配置及全新隔离环境纯 CPU 端到端验收实录。
   - [批处理与 `scVerity TUI` 对话框模式](chapters/04b_interactive_cli.md) — `scverity annotate` 自动批处理与 `scVerity TUI` 分屏实时看板 + Agent 自然语言对话框操作指南。
3. **第三部分：三大代表性案例全流程剖析（逐阶段 AI 摘要演进 + 事后独立检验）**
   - [案例一：Baron 成人胰岛（高分泌背景与超稀有细胞召回）](chapters/04_case1_baron_islets.md)
   - [案例二：关节半月板（重度酶解应激去混杂、闭环拆簇与连续过渡态假设）](chapters/05_case2_meniscus_stress.md)
   - [案例三：成人心脏（40%–75% 生理高线粒体核归一化、三次闭环拆簇与跨平台腔室解析）](chapters/05b_case3_heart_high_mt.md)
4. **第四部分：用户下游生信分析（独立于 `scVerity` 系统自主运行）**
   - [下游 Scanpy 子集筛选与供者伪批量构建](tutorials/06_custom_h5ad_and_scanpy.ipynb) — 在拿到 `scVerity` 导出的 `annotated.h5ad` 后，由用户在 Python / `Scanpy` 中开展的后续筛选与伪批量聚合。
5. **第五部分：命令行参考与 9 数据集多基线评测**
   - [CLI 参考与 9 数据集 7 基线横向评测](chapters/07_cli_and_benchmarks.md) — 全子命令、16 列 `.obs` 与三项审计 JSON 规范，以及在 **9 个人类公开单细胞数据集（`897,081` 细胞）** 上与 `DSH`、`SingleR`、`CellTypist`、`SCimilarity`、`CASSIA`、`mLLMCelltype` 的完整对比。

```{toctree}
:maxdepth: 2
:hidden:
:caption: 一、方法原理

chapters/01_motivation
chapters/02_components
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 二、跨设备部署与运行模式

chapters/03_installation
chapters/04b_interactive_cli
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 三、三大代表性案例剖析

chapters/04_case1_baron_islets
chapters/05_case2_meniscus_stress
chapters/05b_case3_heart_high_mt
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 四、用户下游生信分析

tutorials/06_custom_h5ad_and_scanpy
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 五、参考与 9 数据集多基线评测

chapters/07_cli_and_benchmarks
```
