# scVerity 使用教程

`scVerity` 是面向人类单细胞与单核转录组（scRNA-seq / snRNA-seq）的细胞类型注释工具。输入一个包含原始整数 UMI 计数的 `.h5ad` 文件，`scVerity` 会结合预训练流形参考模型 `scManifold`、`Cell Ontology` 细胞本体与跨供者差异表达统计，通过三阶段闭环核查排除环境游离 RNA、双细胞、酶解应激与高线粒体占比的干扰，输出保留原始计数的 `annotated.h5ad` 与每个细胞簇的判断依据。

```{figure} _static/figures/annotation-inference.svg
:name: fig-zh-overview
:width: 92%
:align: center

`scVerity` 三阶段工作流：Stage 1 提取跨供者统计证据并生成生物学摘要；Stage 2 给出初始细胞本体注释并标记疑难问题；Stage 3 执行质控排查、近缘亚型对比与局部分合簇微调，导出最终注释与过渡态候选假设。
```

## 快速导航

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} 1. 安装与环境配置
:link: chapters/03_installation
:link-type: doc

支持 Windows 10/11 (WSL2)、无 GPU 纯 CPU 机器、macOS 与远程无 `sudo` Linux 服务器的一键部署与 API 配置。
:::

:::{grid-item-card} 2. 批处理与 TUI 对话框模式
:link: chapters/04b_interactive_cli
:link-type: doc

了解单命令自动运行 `scverity annotate`，以及在 `scVerity TUI` 分屏对话框中用自然语言确认元信息与问答标志基因。
:::

:::{grid-item-card} 3. 三个典型实战案例
:link: chapters/04_case1_baron_islets
:link-type: doc

通过成人胰岛（稀有细胞召回）、关节半月板（重度酶解应激与过渡态）和成人心脏（高线粒体组织拆簇）逐步拆解三阶段运行过程。
:::

:::{grid-item-card} 4. Scanpy 下游衔接与多基线评测
:link: tutorials/06_custom_h5ad_and_scanpy
:link-type: doc

读取 `annotated.h5ad` 开展子集筛选与供者伪批量构建，并查看 9 个公开数据集（89.7 万细胞）与 7 种主流基线方法的对比。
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
:caption: 安装与运行方式

chapters/03_installation
chapters/04b_interactive_cli
```

```{toctree}
:maxdepth: 2
:hidden:
:caption: 实战案例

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
:caption: 命令参考与基准评测

chapters/07_cli_and_benchmarks
```
