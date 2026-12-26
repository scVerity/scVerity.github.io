# 交互式 CLI：元信息确认、簇级问答与假设裁定

上一节演示了非交互式单命令 `scverity annotate`。在实际研究中，用户拿到的 `.h5ad` 往往采用各异的列名、Ensembl 基因编号或自定义计数层，并且在第三阶段完成后希望针对特定细胞簇追问标志基因证据，或对**连续分化过渡态**与**增殖状态掩蔽亚群**做出领域专家裁定。

为此，`scVerity` 基于内嵌 `DeLM SharedContext` 共享黑板提供了**交互式 CLI（`scverity delm`）**。

## 1. 两种 CLI 模式对比

| 模式 | 启动命令 | 适用场景 | 核心行为 |
| :--- | :--- | :--- | :--- |
| **非交互式批处理** | `scverity annotate <input.h5ad> --output <dir>`<br>（或 `scverity delm <input.h5ad> --auto --output <dir>`） | 服务器后台作业、多队列批量注释 | 全程无需人工干预，自动完成非标 `.h5ad` 标准化、去批次检验、三阶段注释与 `.h5ad` 导出。 |
| **交互式双检查点会话** | `scverity delm <input.h5ad> --output <dir>`<br>（或 `scverity annotate <input.h5ad> --output <dir> -i`） | 探索性单细胞分析、非标元信息核对、过渡态专家复核 | 在 **阶段 0（元信息确认）** 与 **阶段 3（簇级问答与未决假设裁定）** 自动挂起供用户审查和交互；未配置环境变量时引导终端输入接口。 |

---

## 2. 阶段 0 检查点：非标 `.h5ad` 元信息自动识别与交互修订

下面以随核心资产附带的非标准人类骨髓示例数据集 `quickstart_cohort_B_ensembl.h5ad`（420 个细胞 × 6,000 个 Ensembl 基因 ID，`.obs` 列名为非标准的 `subject_no` 与 `channel_no`）为例启动交互式会话：

```bash
scverity delm .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --cluster-workers 8 \
  --output ./runs/bonemarrow-delm
```

程序首先扫描计数层、自动将 Ensembl ID 映射为 HGNC 基因符号、由实质特征转录本共表达识别组织来源，并在 **Checkpoint 1** 展示标准化草案：

```text
============================================================================
[DeLM · Checkpoint 1] Stage 0 .h5ad 元信息标准化与盲态准入确认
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
  操作提示：直接回车或输入 `confirm` 确认推进；`set tissue="..." donor=...` 修改字段；
            或直接输入自然语言说明修改（如："这是人胰腺胰岛 10x 3v3 数据，供体列为 donor"）；
            `/board` 查看 DeLM 共享黑板，`/quit` 保存挂起状态退出。
============================================================================
```

在 `[DeLM · Stage 0] >` 提示符下，既可用 `/obs` 查看候选列、用 `set platform_id=10x_3v3` 精确修改，也可以**直接输入自然语言**补充实验信息（若输入试图把带细胞类型标签的列映射为设计列，盲态隔离机制会自动拦截）：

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

输入 `confirm`（或直接按回车）后，系统自动完成盲态条码投影、`scManifold` 流形先验推理及第一至第三阶段闭环分析，并将每一步实测记录写入 `<output>/delm/context.sqlite`。

---

## 3. 阶段 3 检查点：细胞簇标志物问答与过渡态假设裁定

第三阶段收敛后，终端自动进入 **Checkpoint 2**，打印全部细胞簇的三阶段注释汇总表及所有可证伪的未决/过渡态生物学假设：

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
      - H1: B cell (CL:0000236) [commit_pole_a] [markers: MS4A1, CD19, BANK1, CD79B]
      - H2: antibody secreting cell (CL:0000946) [commit_pole_b] [markers: MZB1, JCHAIN, SDC1, XBP1]
      - H3: lymphocyte of B lineage (CL:0000945) [shared_parent_continuum]
  * HYP-002-mitotic_cell_cycle_masked_fi [proliferation_state_masked] clusters=0,2 cells=14
    问题: Active mitotic cell-cycle program masking fine lineage subtype commitment?
  * HYP-003-member_pair_6 [member_identity_dispute] clusters=1 cells=9
    问题: Resolve member dispute (CL:0002396 vs CL:0002057) in cluster 1?
====================================================================================
```

在 `[DeLM · Stage 3] >` 提示符下，可执行以下交互操作：

1. **查看单簇证据与黑板事实流**：输入 `cluster 0` 查看第 0 簇的完整 `COSG` 特异基因、配对供者统计与质控指标；输入 `board` 与 `expand <id>` 查看任意阶段的原始结构化记录。
2. **基于实测数据的自然语言问答**：直接输入生信问题（例如 `简要总结当前各细胞簇的标志基因与质控情况` 或 `为什么簇 4 和簇 7 中有 14 个细胞被标为过渡态？`），回答严格锚定当前数据集的 `COSG`、`edgeR` 与 `3-MAD/DecontX/scDblFinder` 实测值。
3. **裁定未决或过渡态假设并生成新迭代**：
   - 选定具体竞争分支：`resolve HYP-003 H2 CD14 与 VCAN 在主供者群体中一致富集`
   - 对无离散边界的连续分化过渡态保守归并至共同上位谱系：`resolve HYP-001 parent B 细胞向浆母细胞连续分化过渡，归并至 B 系淋巴细胞`
   - 触发补充配对统计复核：`resolve HYP-003 measure 触发簇内深度匹配配对检验`
   - 输入 `apply` 发布不可变的新一轮迭代目录（`review-iter1/` 与 `annotated-iter1.h5ad`），或输入 `finish` 完成导出并退出（随时可通过 `scverity delm --output ./runs/bonemarrow-delm` 恢复会话）。

---

## 4. 面向脚本与多 Agent 协同的原子子命令

除交互式终端 REPL 外，`scverity delm` 还将所有动作拆分为幂等的原子 CLI 子命令，方便在 Shell 脚本或编码智能体（如 `Codex` / `Claude Code`）中分步编排：

```bash
# 1. 初始化会话并生成阶段 0 元信息草案
scverity delm init ./custom.h5ad --output ./runs/session1

# 2. 通过结构化键值对或自然语言修订元信息并确认
scverity delm meta --output ./runs/session1 \
  --ask "这是人骨髓 10x 3v3 单细胞数据" \
  --set donor=subject_no \
  --confirm

# 3. 执行阶段 1–3 分析
scverity delm continue --output ./runs/session1

# 4. 查询黑板、细胞簇详情、未决假设或进行自然语言问答
scverity delm board --output ./runs/session1
scverity delm clusters --output ./runs/session1
scverity delm cluster 0 --output ./runs/session1
scverity delm hypotheses --output ./runs/session1
scverity delm ask "总结单核细胞簇与造血前体簇的排他标志基因" --output ./runs/session1

# 5. 提交专家假设裁定并导出新一轮注释结果
scverity delm resolve --output ./runs/session1 \
  --verdict "HYP-001=parent:连续分化过渡态保守归并至共同上位类 CL:0000945"
```
