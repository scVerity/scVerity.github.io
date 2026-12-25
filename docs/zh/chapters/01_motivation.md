# 1. 研究背景与动机

单细胞转录组注释面临一个基本问题：**细胞类型应当按连续流形建模，还是按离散类别划分？**

```{figure} ../_static/figures/motivation-manifold-attributes-zh.svg
:name: fig-zh-ch01-motivation
:width: 100%
:align: center

**图 1.1 · 连续流形分布与离散生物学属性空间**：（A）Waddington 表观遗传景观下，终末稳态细胞对应陡峭谷底的紧凑高密度云团（Canalization），发育与免疫活化状态对应平缓谷地的宽泛连续云团（Plasticity）；（B）跨组织与疾病微环境中的细胞异质性可拆解为谱系起源、解剖部位、成熟阶段、叠加功能程序与实验应激/技术因素的组合空间。
```

## 1.1 连续局部关系与离散属性组合

1. **连续视角提供细胞局部邻域关系**：在基因表达流形中，传统细胞类型对应高密度概率分布区域，而非彼此孤立的离散盒子。利用大规模单细胞图谱预训练的流形空间，可以保留细胞之间的局部几何邻近性与分化渐变关系，避免早期硬分类切断过渡态或吞没十余个细胞的稀有群体。
2. **离散属性组合刻画开放世界异质性**：真实临床与多器官样本常包含现有固定词表未覆盖的细胞状态。将观测转录组拆解为**核心谱系身份**、**解剖微环境**、**叠加生理程序（如增殖 `MKI67+`、干扰素响应）**以及**获取过程引入的应激或技术偏差（如胶原酶诱导的 `FOS/JUN`、环境游离 RNA、双细胞）**，才能在开放世界场景下给出可解释的注释。

## 1.2 主流单细胞注释方法对比

| 方法范式 | 代表工具 | 主要局限 | `scVerity` 的处理方式 |
| :--- | :--- | :--- | :--- |
| **无监督聚类 + 手工查 Marker** | Scanpy / Seurat 常规流程 | 依赖人工逐簇比对文献；单一聚类分辨率难以兼顾主群稳定与极低频稀有细胞。 | `Stage 1` 多分辨率稳定性扫描与供者配对 `edgeR-QLF` 统计；`Stage 3` 按统计门控做局部拆合与单细胞成员重判。 |
| **参考集相似性迁移** | `SingleR`、`Azimuth` | 受限于单一参考集的封闭词表，跨组织或疾病微环境时易受叠加状态干扰。 | 流形局部邻域先验结合 `Cell Ontology`（`cl.obo`）层级与 `Uberon` 解剖约束。 |
| **监督深度学习分类器** | `CellTypist`、`SCimilarity` | 静态前向预测，遇到分布外（OOD）组织、高环境游离 RNA 或解离应激时缺少本地反证机制。 | 将预训练流形模型作为高召回候选提名器之一，所有候选须经本地原始整数计数的跨供者差异表达检验。 |
| **单步 Prompt 或自由写脚本 Agent** | `GPTCelltype`、`CASSIA` 等 | 仅看簇均值 top 基因易将双细胞或应激簇误判为新亚型；自由写脚本耗时数小时且缺乏统一的细胞计数对账。 | 固定统计工具链（Stage 1 测量 → Stage 2 初判 → Stage 3 质控、近缘对比与回退复核），保证计算可重复且不丢细胞。 |

## 参考文献

1. Shen, Y., et al. (2026). *The cell cloud: Aligning systems biology concepts with new single-cell technologies*. **PLOS Biology**, 24(2), e3003645.
2. He, F., et al. (2025). *TCellAlign: Cross-study T-cell Population Alignment with Nomenclature-Guided Multi-Agent Workflow*. **bioRxiv**, 2025.07.24.
3. Choudhary, S., & Satija, R. (2022). *Comparison and evaluation of statistical error models for scRNA-seq* (`SCTransform v2`). **Genome Biology**, 23, 27.
4. Yang, S., et al. (2020). *Decontamination of ambient RNA in single-cell RNA-seq with DecontX*. **Genome Biology**, 21, 57.
5. Germain, P.-L., et al. (2021). *Doublet identification in single-cell sequencing data using scDblFinder*. **F1000Research**, 10, 979.
6. Andreatta, M., & Carmona, S. J. (2021). *UCell: Robust and scalable single-cell gene signature scoring*. **CSBJ**, 19, 3796–3798.
