# 研究背景与适用范围

## 1. 生物学背景与核心问题

在人类单细胞与单核转录组（scRNA-seq / snRNA-seq）研究中，准确的细胞类型鉴定需要同时应对两层挑战：

1. **连续转录状态与标准化离散命名的统一**：在基因表达空间中，终末分化谱系呈现高密度分布，而发育前体、组织驻留适应、免疫效应活化或有丝分裂增殖（`MKI67+`）往往形成连续过渡梯度；不同研究习惯使用自由文本命名，导致跨队列整合与下游比较困难。`scVerity` 将所有细胞身份统一映射至国际标准 **`Cell Ontology`（`CL`）** 有向无环层级树，既保证跨器官术语规范一致，又允许在证据不足以细分窄亚型时稳健停留在准确的父级谱系或标记为连续过渡态。
2. **核心谱系信号与实验制备技术混杂的解耦**：真实组织悬液中的转录差异并不都代表新的细胞类型——高分泌实质细胞释放的**环境游离 RNA（ambient soup）**、液滴共捕获产生的**双细胞（doublets）**、组织胶原酶消化诱导的**即刻早期与热休克应激（`FOS/JUN/HSPA1A`）**，以及心肌、肾小管、肝实质等高代谢细胞**高达 40%–75% 的生理性线粒体转录本占比**，都会严重干扰静态分类器或常规聚类定名。

```{figure} ../_static/figures/motivation-manifold-attributes-zh.svg
:name: fig-zh-ch01-motivation
:width: 96%
:align: center

连续流形分布与单细胞观测属性分解：（A）终末分化群体形成高密度分布区，而发育分化或免疫活化细胞呈现连续过渡分布；（B）单细胞观测表达谱同时受核心谱系、解剖微环境、成熟阶段、生理程序及实验应激/技术噪声影响。
```

## 2. 系统适用范围与技术边界

在使用 `scVerity` 前，请对照下表确认待分析数据的生物信息学适用边界（下表中 **`scManifold`** 指 `scVerity` 内置的人类跨器官预训练全转录组单细胞参考分类模型，覆盖 `28,231` 个人类基因与 `201` 类规范 `Cell Ontology` 细胞类型；**数据准入环节［Stage 0］**指正式注释前的自动化计数层与元数据检验步骤）：

| 维度 | 支持范围（In-Scope） | 边界与不适用情形（Out-of-Scope） |
| :--- | :--- | :--- |
| **物种与嵌合样本** | • **人类（*Homo sapiens*，`NCBITaxon:9606`）**原生全栈支持（`scManifold` 参考模型、人类文献标志基因库、MSigDB 通路集与 `UBERON` 标准解剖本体约束均针对人类基因组构建）；<br>• **人源肿瘤异种移植（`PDX`）与人鼠嵌合样本**：检测到人源（`ENSG`/`GRCh38_`）与鼠源（`ENSMUSG`/`mm10_`）特征共存时，数据准入环节（Stage 0）自动提取人类 UMI 占比 `>= 90%` 的纯人源单细胞并剥离鼠源特征列后进入标准注释。 | 不支持纯小鼠、大鼠、非人灵长类（猕猴 `MAMU-*`）、斑马鱼、果蝇等非人类物种直接注释（数据准入环节会依据 Ensembl 前缀、MHC 基因座与线粒体命名自动识别并拦截，防止跨物种张冠李戴）。 |
| **人类组织器官与生理/疾病场景** | **覆盖人类全身 15 大器官系统（57 类 `UBERON` 解剖组织）**：<br>• 血液与免疫造血（外周血 `PBMC`/全血/脐带血、成人与胎儿骨髓、胸腺、脾脏、淋巴结、扁桃体）<br>• 呼吸、心血管与泌尿（肺实质、气管/鼻黏膜、肺泡灌洗液 `BALF`、胸水；心脏各腔室/瓣膜与大血管；肾皮质/髓质与膀胱）<br>• 消化道与肝胆胰（口腔/唾液腺、食管、胃、小肠、结肠/直肠、腹水；肝脏、胆道、外分泌胰腺与胰岛）<br>• 神经、感觉与内分泌（大脑皮层/海马/小脑、脊髓、周围神经、脑脊液 `CSF`；视网膜/角膜、内耳；甲状腺、肾上腺、垂体）<br>• 生殖、母胎、皮肤与肌肉骨骼（前列腺、睾丸、乳腺、卵巢、子宫内膜、胎盘/蜕膜、胚胎发育组织、皮肤、骨骼肌、脂肪、关节软骨/半月板/滑膜）<br>• **临床与体外体系**：健康稳态、胚胎/儿童发育、**实体瘤浸润微环境**、多器官图谱与体外类器官/`iPSC` 分化体系；既支持 `scManifold` 原生覆盖的 **`201` 类规范 `Cell Ontology` 细胞类型**，也能通过本地原始计数差异统计与标志基因库鉴定**预训练参考词表未覆盖的组织特异细胞类型**（如关节软骨细胞、心房/心室心肌亚型）。 | 肿瘤活检中可准确鉴定上皮起源谱系及基质/免疫微环境亚群，但仅凭体细胞拷贝数变异（CNV）或融合基因界定的恶性非整倍体亚克隆划分，需在下游配合专门工具（如 `inferCNV` / `Numbat`）联合分析。 |
| **测序模态与建库平台** | • **单细胞全细胞转录组（scRNA-seq）**与**单细胞核转录组（snRNA-seq）**（自动由低线粒体 + 高核滞留 `MALAT1/NEAT1` 三联指标识别单核悬液）；<br>• **多组学共测数据的 RNA 表达矩阵（GEX）**：输入 `10x Multiome`（RNA + 染色质开放 ATAC 峰值）、`CITE-seq / Cell Hashing`（RNA + 表面蛋白抗体标签 `ADT` / 样本哈希标签 `HTO`）或含 `ERCC` 外源对照的 `.h5ad` 时，数据准入环节自动剥离非 RNA 特征，避免污染总 UMI 分母；<br>• **5 大类 25 种单细胞建库平台**：液滴微流控（`10x Chromium 3' v1–v4 GEM-X`、`10x 5' v1–v3`、`10x Flex FFPE`、`inDrop`、`Drop-seq`、`华大 DNBelab C4`、`PIPseq`）、微孔阵列（`BD Rhapsody WTA`、`Seq-Well`、`Microwell-seq`、`新格元 GEXSCOPE`）、分池组合索引（`Parse Evercode`、`ScaleBio`、`sci-RNA-seq3 / SPLiT-seq`）、孔板全长/UMI（`Smart-seq2` 非 UMI 基因整数 Read 计数、`Smart-seq3`、`CEL-Seq2 / MARS-seq`），以及**跨平台整合队列**。 | • **自动拦截非转录组矩阵**：纯染色质开放峰值矩阵（`scATAC-seq` peaks）与纯表面蛋白/流式矩阵（`ADT`）；<br>• **自动拦截空间混合点与小靶向面板**：多细胞混合的空间转录组点阵（如未解卷积 `Visium` / `Slide-seq` spot）及 `< 1,200` 个靶基因的原位空间/扩增子小面板（如靶向 `Xenium`/`MERFISH`/`CosMx` 面板，基因数不足以支撑全转录组先验与排他通路检验）；<br>• **自动拦截非单细胞矩阵**：样本级 `Bulk RNA-seq`、预聚合伪批量矩阵或 `< 50` 个细胞的极小样本。 |
| **上游预处理要求与样本规模** | • 输入须为已完成比对定量与**空液滴初步过滤（cell calling，如 Cell Ranger `filtered_feature_bc_matrix` 或 STARsolo 过滤矩阵）**的细胞级**原始非负整数计数**（若误传入 `> 15 万` 条码的未过滤原始液滴矩阵，准入环节会提示并支持按 `UMI >= 200 & 检出基因 >= 100` 预筛空液滴）；<br>• 支持 **`>= 50` 细胞的单样本**至**数十万细胞的多供者、多中心临床大队列**（`>= 3` 名供者自动启用配对 `edgeR-QLF` 与留出供者验证；单供者自动使用 `COSG` 余弦特异标志基因评分与单细胞排他共表达统计）。 | **严格拦截仅含 `log1p`、CPM/TPM 或 Z-score / Pearson 残差浮点数而丢失原始整数计数（或由 `log1p` 反向取指数伪造计数）的 `.h5ad`**——`SCTransform v2`、`edgeR-QLF`、`DecontX` 与 `scDblFinder` 均建立在离散整数计数分布之上。 |

## 3. 与常用单细胞注释方法的比较

| 方法类别 | 代表工具 | 常见局限 | `scVerity` 的机制 |
| :--- | :--- | :--- | :--- |
| **无监督聚类 + 人工查基因** | Scanpy / Seurat 常规流程 | 耗时且依赖主观经验；单一聚类分辨率常使大群过分而 `< 0.2%` 稀有细胞被邻近大簇吞没。 | Stage 1 扫描多分辨率稳定性并做供者配对 `edgeR-QLF`；Stage 3 按跨供者统计局部拆合簇并在单细胞粒度召回稀有亚群。 |
| **参考转录组相似性映射** | `SingleR`、`Azimuth` | 受限于单一参考集标签，跨组织或疾病微环境易受应激与状态基因干扰。 | 结合大规模跨器官参考先验、`Cell Ontology` 层级关系与器官解剖相容约束动态提名候选。 |
| **静态监督分类 / 基础模型** | `CellTypist`、`SCimilarity` | 单次前向输出静态分类；遇到参考词表未覆盖组织或高环境游离 RNA 时缺乏本地核验纠错。 | 参考模型仅作为候选先验，最终定名必须在本地原始整数计数上通过排他标志基因与跨供者统计验证。 |
| **通用大模型提示词注释** | `GPTCelltype`、`CASSIA`、`mLLMCelltype` | 仅向 LLM 输入簇平均 Top 基因，易将环境汤液、双细胞或 `FOS/JUN` 解离应激误判为新亚型。 | 所有定量指标由确定性 Python/R 生信工具（`SCTransform v2`、`edgeR`、`DecontX`、`scDblFinder`、`UCell`）计算，在 Stage 3 显式排除技术混杂后再定名。 |

## 参考文献

1. Shen, Y., et al. (2026). *The cell cloud: Aligning systems biology concepts with new single-cell technologies*. **PLOS Biology**, 24(2), e3003645.
2. Heumos, L., et al. (2023). *Best practices for single-cell analysis across modalities*. **Nature Reviews Genetics**, 24, 550–572.
3. Choudhary, S., & Satija, R. (2022). *Comparison and evaluation of statistical error models for scRNA-seq*. **Genome Biology**, 23, 27.
4. Yang, S., et al. (2020). *Decontamination of ambient RNA in single-cell RNA-seq with DecontX*. **Genome Biology**, 21, 57.
5. Germain, P.-L., et al. (2021). *Doublet identification in single-cell sequencing data using scDblFinder*. **F1000Research**, 10, 979.
6. Andreatta, M., & Carmona, S. J. (2021). *UCell: Robust and scalable single-cell gene signature scoring*. **CSBJ**, 19, 3796–3798.
