# 第 1 章 · 研究动机：开放世界中的连续流形与离散细胞身份

单细胞转录组学使研究者得以在百万细胞尺度解析人体器官、肿瘤微环境与发育谱系。然而，随着跨研究整合与临床复杂队列成为常态，单细胞身份注释（cell identity annotation）始终面临一个核心科学问题：**细胞类型究竟应被建模为连续流形上的概率分布，还是离散生物学属性的组合？**

```{figure} ../_static/figures/motivation-manifold-attributes-zh.svg
:name: fig-zh-ch01-motivation
:width: 100%
:align: center

**图 1.1 · 开放世界单细胞身份的双层建模动机**：（A）Waddington 表观遗传景观视角下，终末稳态谱系表现为陡峭谷底的紧凑高密度概率云团（渠化，Canalization），而发育与免疫活化状态表现为平缓谷地的宽泛连续过渡云团（可塑性，Plasticity）；（B）开放世界组织异质性超出了任何单一封闭词表的覆盖范围，需要沿核心谱系、解剖微环境、成熟阶段、叠加功能程序与解离应激/技术轴构成的离散属性笛卡尔积空间做可验证推理。
```

---

## 1.1 核心科学张力：连续概率云团 vs. 离散属性笛卡尔积

如 [图 1.1](#fig-zh-ch01-motivation) 所示，单细胞的真实转录表型同时具备**连续几何渐变**与**离散程序组合**两面性：

1. **连续视角——连续分化流形提供细胞局部几何关系**
   传统细胞类型并非完全割裂的孤立盒子，而是基因表达连续流形（continuous manifold）中的高密度概率分布区域（cell clouds）：
   - **稳态渠化（Canalization → 紧凑云团）**：受核心主控转录因子锁定的终末分化谱系（如胰岛 $\beta$ 细胞、外分泌腺泡细胞）在流形上形成边界陡峭的紧凑云团；
   - **表型可塑性（Plasticity → 宽泛云团）**：处于发育分化轨迹、黏膜组织驻留适应或慢性耗竭梯度的细胞呈现连续过渡分布，强行施加封闭硬分类会人为割裂连续的生物学局部邻域关系。

2. **离散组合视角——属性笛卡尔积揭示开放世界多样性与异质性**
   现实临床组织与疾病微环境中的群体异质性是任何静态通用词表无法穷举的（open-world heterogeneity）。一个单细胞的观测转录组本质上由五个正交或半正交的属性维度共同组合而成：
   - **核心谱系起源**（如内分泌胰岛、髓系单核-巨噬、T/NK 淋巴细胞、神经嵴源施万细胞）；
   - **组织与解剖微环境**（如胰岛内分泌部、胸腺皮髓质、肠道隐窝-绒毛轴、膝关节滑膜界面）；
   - **发育与成熟阶段**（如干祖前体、静息幼稚态、中央/效应记忆态）；
   - **叠加生理功能程序**（如细胞周期增殖 `MKI67+`、I 型干扰素响应、缺氧糖酵解重编程）；
   - **实验解离应激与技术混杂轴**（如胶原酶温育诱导的即刻早期基因 `FOS/JUN` 与热休克蛋白 `HSPA1A` 爆发、高丰度环境游离 RNA 渗漏、微流控共捕获双细胞）。

```{admonition} scVerity 的两点核心设计动机
:class: important

1. **利用连续变化提供细胞局部关系**：通过百万级人类单细胞图谱预训练的测地线流形模型（`P0 Provider V3`）捕捉细胞间局部几何邻近性与连续分化关系，为每个单细胞提供高召回先验提名；
2. **承认部分离散以揭示多样性与异质性**：结合 `Cell Ontology`（`cl.obo`）有向本体、解剖学约束（`Uberon`）与三阶段跨供者统计推理探索属性组合空间，将**核心细胞谱系身份**与**叠加功能/应激状态**及**技术混杂伪影**显式解耦。
```

---

## 1.2 从封闭分类到可验证闭环推理：四类主流范式对比

下表总结了当前单细胞注释领域四类代表性范式在开放世界场景下的能力边界，以及 `scVerity` **现行三阶段闭环框架**的核心优势：

| 主流范式 | 代表方法 | 开放世界场景下的核心瓶颈 | `scVerity` 三阶段闭环优势 |
| :--- | :--- | :--- | :--- |
| **无监督聚类 + 人工 Marker 解读** | Scanpy / Seurat 手工流程 | 高度依赖个人经验且耗时；单一固定聚类分辨率难以同时兼顾主群稳健性与十细胞级稀有谱系（如施万细胞、$\varepsilon$ 细胞）。 | `Stage 1` 多分辨率稳定性扫描 + 供者配对 `edgeR-QLF` 定量表征；`Stage 3` 按定量门控执行局部试拆/试合与单细胞级成员细化。 |
| **参考数据集相似性迁移** | `SingleR`、`Azimuth` | 受限于参考图谱的封闭标签词表；跨器官或跨疾病迁移时无法拆解“核心谱系”与“微环境/应激叠加态”。 | 预训练连续流形捕捉跨器官局部邻域关系，配合 `Cell Ontology` `is_a` 层级与解剖部位约束探索属性组合。 |
| **监督流形/深度学习分类器** | `CellTypist`、`SCimilarity` | 封闭词表静态黑箱预测：面对分布外（OOD）组织（如胸腺上皮）、高环境游离 RNA（`INS`/`PRSS1` 渗漏）或酶解应激时无本地反证机制。 | 将测地线流形模型降级为**双通道高召回提名器**之一；一切候选身份均须通过本地原始整数计数的跨供者差异表达核验。 |
| **单步 Prompt 或自由脚本 Agent** | `GPTCelltype`、`CASSIA`、自由写脚本 Agent | 单步 Prompt 仅看簇均值 top 基因，极易把双细胞或 `FOS/JUN` 应激簇误判为新亚型；无约束自由写脚本 Agent 耗时数小时且缺细胞守恒契约。 | **Stage 1 定量表征 → Stage 2 双尺度初判 → Stage 3 非破坏性质控、近缘对比与事务性回滚**，兼具高吞吐、零丢细胞对账与完整决策树溯源。 |

---

## 1.3 为什么采用“三阶段带回环”架构而非线性流水线？

单细胞注释中存在三个相互耦合的环节：**技术质控（QC）**、**分簇粒度（Partition）** 与 **生物学身份命名（Identity）**。单向线性流程（先硬阈值删细胞 → 固定分辨率聚一次类 → 逐簇打标签）在真实复杂队列中极易陷入两难：

- **未知身份前做硬阈值 QC 会误伤真实低 RNA 或高应激谱系**：静息幼稚 T 细胞、毛细血管内皮天然总 UMI 偏低，而实体瘤/软骨/胰岛酶解样本中真实实质细胞常伴随强烈 `FOS/JUN` 激活；
- **未知近缘竞争关系前固定分簇边界会导致欠分与过分并存**：仅占 `0.15%` 的神经嵴施万细胞可能嵌在间质簇边缘，而高丰度外分泌大群则可能因供者深度差异被切碎。

因此，`scVerity` 以**单细胞为注释单位、聚类簇为共享统计证据单位、独立供者为生物学复现单位**，构建了 **Stage 0 → Stage 1 → Stage 2 → Stage 3（含局部拆合重测回环）** 的三阶段闭环框架（详见第 2 章）。

---

## 参考文献

1. Shen, Y., et al. (2026). *The cell cloud: Aligning systems biology concepts with new single-cell technologies*. **PLOS Biology**, 24(2), e3003645.
2. He, F., et al. (2025). *TCellAlign: Cross-study T-cell Population Alignment with Nomenclature-Guided Multi-Agent Workflow*. **bioRxiv**, 2025.07.24.
3. Choudhary, S., & Satija, R. (2022). *Comparison and evaluation of statistical error models for scRNA-seq* (`SCTransform v2`). **Genome Biology**, 23, 27.
4. Yang, S., et al. (2020). *Decontamination of ambient RNA in single-cell RNA-seq with DecontX*. **Genome Biology**, 21, 57.
5. Germain, P.-L., et al. (2021). *Doublet identification in single-cell sequencing data using scDblFinder*. **F1000Research**, 10, 979.
6. Andreatta, M., & Carmona, S. J. (2021). *UCell: Robust and scalable single-cell gene signature scoring*. **Computational and Structural Biotechnology Journal**, 19, 3796–3798.
