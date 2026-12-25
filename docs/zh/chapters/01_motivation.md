# 研究背景

在单细胞转录组分析中，细胞类型注释通常需要权衡两种视角：**细胞状态在表达空间中的连续变化**与**生物学命名所需的离散分类**。

```{figure} ../_static/figures/motivation-manifold-attributes-zh.svg
:name: fig-zh-ch01-motivation
:width: 98%
:align: center

连续流形分布与生物学属性分解：（A）Waddington 表观遗传景观下，终末分化群体形成高密度紧凑分布，而发育分化或免疫活化细胞呈现连续过渡分布；（B）单细胞观测表达谱同时受核心谱系、解剖微环境、成熟阶段、生理程序及实验应激/技术噪声影响。
```

## 连续流形与离散属性

1. **利用连续流形刻画局部邻域关系**：在基因表达流形上，经典细胞类型对应高密度分布区，但发育前体、组织适应或免疫活化细胞往往在相邻状态间连续过渡。通过大规模单细胞图谱预训练的流形参考模型，可以保留细胞间的局部几何距离，为包括十余个细胞的低频群体提供候选参考，而不必在早期做僵硬切分。
2. **拆解生物学属性与技术混杂**：跨器官或疾病样本中的转录差异并不都代表新的细胞类型。同一谱系在不同解剖部位、细胞周期（`MKI67+`）、干扰素刺激，或胶原酶解离应激（`FOS/JUN`）、环境游离 RNA 沾染下会呈现显著表达偏移。将**核心细胞谱系**与**功能状态、技术混杂**分开评估，才能避免把应激簇或双细胞误判为新亚型。

## 常用注释方法比较

| 方法类别 | 代表工具 | 常见局限 | `scVerity` 的做法 |
| :--- | :--- | :--- | :--- |
| **无监督聚类 + 手工查标志基因** | Scanpy / Seurat 常规流程 | 耗时且依赖人工经验；单一聚类分辨率常使大群过分而极低频群体被邻近簇合并。 | 第一阶段评估多分辨率聚类稳定性并做供者配对 `edgeR-QLF` 检验；第三阶段按跨供者统计结果微调分簇或单细胞归属。 |
| **参考数据集相似性映射** | `SingleR`、`Azimuth` | 受限于单一参考数据集的已知标签，跨组织或疾病微环境时易受状态基因干扰。 | 结合预训练流形邻域先验、`Cell Ontology` 层级关系与组织解剖学范围筛选候选类型。 |
| **监督分类模型** | `CellTypist`、`SCimilarity` | 直接输出静态分类结果；遇到训练集未充分覆盖的组织（如胸腺上皮）或高环境游离 RNA 时缺乏本地表达核验。 | 将流形参考模型输出作为候选先验，最终身份须由本地原始整数计数上的差异表达与排他标志基因验证。 |
| **基于大语言模型的注释工具** | `GPTCelltype`、`CASSIA` 等 | 仅输入簇平均高表达基因时，易受环境 RNA、双细胞或解离应激基因误导。 | 所有定量指标由确定性生信工具（`SCTransform v2`、`edgeR`、`DecontX`、`scDblFinder`、`UCell`）计算，在第三阶段显式排查技术混杂后再定名。 |

## 参考文献

1. Shen, Y., et al. (2026). *The cell cloud: Aligning systems biology concepts with new single-cell technologies*. **PLOS Biology**, 24(2), e3003645.
2. He, F., et al. (2025). *TCellAlign: Cross-study T-cell Population Alignment with Nomenclature-Guided Multi-Agent Workflow*. **bioRxiv**, 2025.07.24.
3. Heumos, L., et al. (2023). *Best practices for single-cell analysis across modalities*. **Nature Reviews Genetics**, 24, 550–572.
4. Choudhary, S., & Satija, R. (2022). *Comparison and evaluation of statistical error models for scRNA-seq*. **Genome Biology**, 23, 27.
5. Yang, S., et al. (2020). *Decontamination of ambient RNA in single-cell RNA-seq with DecontX*. **Genome Biology**, 21, 57.
6. Germain, P.-L., et al. (2021). *Doublet identification in single-cell sequencing data using scDblFinder*. **F1000Research**, 10, 979.
7. Andreatta, M., & Carmona, S. J. (2021). *UCell: Robust and scalable single-cell gene signature scoring*. **CSBJ**, 19, 3796–3798.
