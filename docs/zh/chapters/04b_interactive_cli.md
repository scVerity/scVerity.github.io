# 交互式分析教程

上一节演示了全自动批处理命令 `scverity annotate`。在实际课题中，不同来源的 `.h5ad` 文件常带有自定义的样本列名、Ensembl 基因编号或不同的计数层；同时在注释完成后，研究者往往希望在终端直接查看各细胞簇的特异标志基因，追问某一簇的质控情况，或对处于**连续分化过渡态**、**有丝分裂增殖期**的细胞群人工拍板命名。

`scVerity` 为此提供了终端交互式分析命令 **`scverity delm`**（分析会话自动保存在本地输出目录中，即使 SSH 意外断开也可随时恢复）。

## 1. 自动批处理与交互式分析对比

| 运行方式 | 命令 | 适用场景 | 过程说明 |
| :--- | :--- | :--- | :--- |
| **自动批处理模式** | `scverity annotate <input.h5ad> --output <dir>` | 服务器后台运行、多数据集批量注释 | 全程自动完成数据检查、批次效应评估、三阶段注释与 `annotated.h5ad` 导出，无需人工值守。 |
| **交互式分析模式** | `scverity delm <input.h5ad> --output <dir>`<br>（或 `scverity annotate <input.h5ad> --output <dir> -i`） | 首次探索新数据集、核对实验元数据、复核疑难亚群与过渡态细胞 | **开始前**在终端展示自动识别的组织、平台与供者/批次列供确认或修改；**完成后**在终端展示全部细胞簇结果表，支持按簇查证据、自然语言问答与过渡态取舍。 |

---

## 2. 第一步交互：核对与修改 `.h5ad` 实验元数据

下面以安装时随参考文件一并下载的人类骨髓测试数据集 `quickstart_cohort_B_ensembl.h5ad`（420 个细胞 × 6,000 个 Ensembl 基因 ID，`.obs` 中供者与通道列名为非标准的 `subject_no` 和 `channel_no`）为例启动交互分析：

```bash
# 若安装时指定了 --target /path/to/scverity-runtime，请将 .scverity-runtime 替换为该目录
scverity delm .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --cluster-workers 8 \
  --output ./runs/bonemarrow-interactive
```

程序首先扫描 `.h5ad` 中的整数计数矩阵，将 Ensembl ID 映射为 HGNC 基因符号，根据高表达特征转录本推断组织来源（骨髓 `bone marrow`），并在终端展示识别结果：

```text
============================================================================
[scVerity · Checkpoint 1] 实验元数据与计数矩阵确认
============================================================================
  数据集标识 (dataset_id) : quickstart_cohort_b_ensembl
  矩阵规模 & 计数层       : 420 cells × 6,000 features  [counts=X]
  悬液类型 (suspension)   : scRNA-seq
  物种 (species)          : human
  组织/器官 (tissue)      : bone marrow  (hematopoietic bone marrow)
  测序平台 (platform)     : unspecified single-cell RNA-seq  [single-cell RNA counts]
  生理/疾病状态(condition): unspecified
  发育阶段 & 制备         : unspecified | precalled single-cell RNA sequencing suspension
  基因符号轴 (gene_column): var_names (__index__)
  实验设计列映射 (columns): donor=subject_no, sample=None, capture=None, author_batch=channel_no, panel=None
  可选 obs 设计列         : subject_no, channel_no
----------------------------------------------------------------------------
  操作提示：直接回车或输入 `confirm` 确认并开始分析；`set tissue="..." donor=...` 修改字段；
            或直接输入自然语言说明修改（如："这是人胰腺胰岛 10x 3v3 数据，供者列为 donor"）；
            `/obs` 查看全部样本列，`/quit` 保存当前进度退出。
============================================================================
```

在提示符后，你可以输入 `/obs` 查看 `.obs` 中各列的取值数量，用 `set platform_id=10x_3v3` 修改字段，或**直接输入一句自然语言**补充实验背景（如果 `.h5ad` 中原本带有旧的细胞类型注释列，系统会自动将其隔离，避免干扰重新注释）：

```text
[DeLM · Stage 0] > /obs
  - subject_no               levels=    9
  - channel_no               levels=    4

[DeLM · Stage 0] > 这是人骨髓 10x 3v3 单细胞数据
  ...
  组织/器官 (tissue)      : bone marrow  (hematopoietic bone marrow)
  测序平台 (platform)     : 10x  [3v3]
  实验设计列映射 (columns): donor=subject_no, sample=None, capture=None, author_batch=channel_no, panel=None

[DeLM · Stage 0] > confirm
```

输入 `confirm`（或直接按回车）后，程序自动依次执行 `scManifold` 流形参考投影、第一阶段邻域建图与跨供者差异表达、第二阶段初始注释以及第三阶段靶向质控与近缘亚型比较。

---

## 3. 第二步交互：查看细胞簇结果、追问生信证据与复核过渡态

第三阶段分析结束后，终端直接输出全部细胞簇的注释汇总表以及尚存多种生物学解释的待复核细胞群假设：

```text
========================================================================================
全部细胞簇演进总表 (共 8 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
4               76  confirmed   precursor B cell (CL:0000817)         YBX3, ZEB2, CD37, TAF1D, SNHG7
0               74  confirmed   hematopoietic precursor cell (CL:000  SRGN, TSPO, RNASE2, LYZ, S100A4
2               68  confirmed   monocyte (CL:0000576)                 CYBA, VIM, S100A11, SH3BGRL3, TYROBP
3               56  confirmed   erythroid lineage cell (CL:0000764)   DEK, RAN, SUMO2, EEF1D, HMGN2
6               51  confirmed   erythrocyte (CL:0000232)              TRIM58, PHOSPHO1, RNF10, DCAF12, ARL4A
1               46  confirmed   monocyte (CL:0000576)                 S100A4, S100A6, TYROBP, S100A11, S100A9
7               39  confirmed   precursor B cell (CL:0000817)         CCDC167, PHGDH, RANBP1, SAE1, ASF1B
5               10  confirmed   megakaryocyte (CL:0000556)            ARPC2, ATP5MC2, TAGLN2, LDHB, SRGN
========================================================================================

====================================================================================
[DeLM · Stage 3 Open Hypotheses] 共 3 项可证伪未决/过渡态假设 (覆盖 37 个细胞)
------------------------------------------------------------------------------------
  * HYP-001-b_cell_plasmablast_different [transitional_continuum] clusters=4,7 cells=14
    问题: Transitional continuum between B cell and antibody secreting cell within lymphocyte of B lineage?
    证据: 14 clean singlets co-express multi-gene B cell (CL:0000236) and antibody secreting cell (CL:0000946)
          programs at balanced activity within single-cell UMI budget (shared parent CL:0000945).
      - H1: B cell (CL:0000236) [markers: MS4A1, CD19, BANK1, CD79B]
      - H2: antibody secreting cell (CL:0000946) [markers: MZB1, JCHAIN, SDC1, XBP1]
      - H3: lymphocyte of B lineage (CL:0000945) [shared_parent_continuum]
  * HYP-002-mitotic_cell_cycle_masked_fi [proliferation_state_masked] clusters=0,2 cells=14
    问题: Active mitotic cell-cycle program masking fine lineage subtype commitment?
  * HYP-003-member_pair_6 [member_identity_dispute] clusters=1 cells=9
    问题: Resolve member dispute (CL:0002396 vs CL:0002057) in cluster 1?
====================================================================================
```

可以看到，骨髓发育中常见的三类生物学现象被清晰列出，而不是被强行打上单一确定标签：
- **`HYP-001`（连续分化过渡态）**：14 个单细胞同时均衡表达成熟 B 细胞基因（`MS4A1`、`CD19`、`CD79B`）与抗体分泌细胞基因（`MZB1`、`JCHAIN`、`XBP1`）；
- **`HYP-002`（细胞周期掩蔽亚型）**：14 个处于活跃有丝分裂期（`MKI67`、`TOP2A`、`CDK1`）的髓系前体细胞，增殖转录程序占主导而细粒度分支标志物尚不特异；
- **`HYP-003`（近缘亚型边界竞争）**：簇 1 内 9 个单核细胞在经典单核（`CL:0002057`）与非经典单核（`CL:0002396`）之间差异较弱。

此时你可以在提示符下继续进行三类操作：

1. **查看任意细胞簇的完整证据**：输入 `cluster 0` 查看第 0 簇的详细标志基因检出率、供者一致性与质控统计。
2. **用自然语言追问数据集实测结果**：直接输入生信问题，例如：
   - `简要总结当前各细胞簇的标志基因与质控情况`
   - `簇 1 和簇 2 同为单核细胞，它们在特异基因上有什么差别？`
   系统会严格依据本次分析得到的 `COSG`、`edgeR` 与离群/环境 RNA/双细胞实测数值作答。
3. **对过渡态或争议亚群做出取舍并更新 `.h5ad`**：
   - 指定某一具体分支：`resolve HYP-003 H2 CD14 与 VCAN 在主要供者中检出率更高`
   - 将连续分化过渡态保守归为共同上位谱系：`resolve HYP-001 parent B 细胞向浆母细胞连续分化过渡，归为 B 系淋巴细胞 (CL:0000945)`
   - 触发补充配对差异检验：`resolve HYP-003 measure 补充簇内配对深度匹配检验`
   - 输入 `apply` 生成更新后的注释文件（`annotated-iter1.h5ad`，原 `annotated.h5ad` 仍完整保留），或输入 `finish` 结束并退出。若中途退出，随时执行 `scverity delm --output ./runs/bonemarrow-interactive` 即可继续。

---

## 4. 在无交互脚本或服务器命令行中分步查询

即使你最初是用 `scverity annotate` 自动跑完的结果，也可以直接在远程服务器终端运行以下子命令查询细胞簇、提问或更新过渡态判定，无需进入交互循环：

```bash
# 查看已完成分析目录中的全部细胞簇汇总表与某个簇的详细证据
scverity delm clusters --output ./runs/bonemarrow-interactive
scverity delm cluster 0 --output ./runs/bonemarrow-interactive

# 查看待复核的过渡态/争议亚群假设，或直接提问
scverity delm hypotheses --output ./runs/bonemarrow-interactive
scverity delm ask "总结单核细胞簇与造血前体簇的排他标志基因" --output ./runs/bonemarrow-interactive

# 应用专家判定并导出新一版 annotated-iter1.h5ad
scverity delm resolve --output ./runs/bonemarrow-interactive \
  --verdict "HYP-001=parent:连续分化过渡态归为共同上位谱系 CL:0000945"
```
