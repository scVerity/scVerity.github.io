# 批处理与交互式 TUI

`scVerity` 提供批处理命令行与终端交互界面两种运行方式，二者调用相同的三阶段注释流程并生成一致的输出目录结构：

| 运行方式 | 启动命令 | 适用场景 |
| :--- | :--- | :--- |
| **批处理模式** | `scverity annotate data.h5ad --output runs/out` | 服务器后台批量作业，无需人工交互即可输出 `annotated.h5ad` 与 `decision-tree.html`。 |
| **交互式 `scVerity TUI`** | `scverity tui data.h5ad --output runs/out`<br>（或 `scverity annotate ... -i`） | 终端分屏交互界面（Terminal User Interface），左侧为支持多轮流式问答的 Agent 对话框、右侧为阶段任务进度面板，适合核对实验设计列、查询单簇标志基因与质控读数以及复核连续过渡态亚群。 |

## 1. `scVerity TUI` 交互分析流程

以人类骨髓示例数据启动交互会话：

```bash
scverity tui .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/bonemarrow-interactive
```

```{figure} ../_static/figures/tutorial_tui_screencast_zh.webp
:name: fig-zh-tui-screencast
:alt: scVerity TUI 终端分屏交互录屏：阶段 0 元数据核对、自然语言问答修改、阶段 3 细胞簇总览、单簇定量卡片与多轮跨簇差异基因问答
:width: 98%
:align: center

`scVerity TUI` 终端实机操作录屏：依次演示阶段 0 计数层与 Ensembl 基因符号对齐检测、自由提问与自然语言修订元数据、阶段 3 细胞簇总览与 `Ctrl+B` 全宽表格、`cluster 0` 单簇定量证据卡片，以及围绕近缘髓系细胞簇（*RNASE2*/*MPO* vs *VCAN*/*FPR1*）的多轮上下文追问。
```

### 第一步：核对与修改实验元数据（Checkpoint 1）

启动后，系统自动扫描 `.h5ad` 中的整数计数层、基因标识符格式与 `adata.obs` 候选列，并在 **Checkpoint 1** 展示实验元数据摘要、UMI 与检出基因分位数及实质细胞共表达推断依据：

```text
 scVerity TUI  |  bonemarrow-interactive  |  焦点:对话区 · 滚轮/↑↓/PgUp翻页 · Tab切焦点 · Ctrl+B看板 · /help · /finish
 * Intake Agent                                                                             │scVerity TUI · 等待确认元数据 (Waiting for
   ====================================================================================     │you)
   [scVerity · Checkpoint 1] 实验元数据与计数矩阵确认                                       │---------------------------------------------
   ====================================================================================     │Agents
     数据集标识 (dataset_id) : quickstart_cohort_b_ensembl                                  │  Agent 1 · Intake: Waiting for you
     矩阵规模 & 选定计数层   : 420 cells × 6,000 features  [counts=X]                       │  Agent 2 · Analyst: Idle
     表达矩阵质控摘要        : 候选层: X (raw_integer_counts) | 中位 UMI=6,230 | 中位检出   │  Agent 3 · Decision: Idle
     基因=1,554 | MT基因=13                                                                 │  Agent 4 · Reviewer: Idle
     悬液类型 (suspension)   : scRNA-seq                                                    │---------------------------------------------
     物种 (species)          : human                                                        │Task queue (done 1 · active 0 · queued 0)
     组织/器官 (tissue)      : bone marrow  (hematopoietic bone marrow)                     │  [ok] #1b1aea stage0:inspect_h5ad [附件]
     测序平台 (platform)     : unspecified single-cell RNA-seq  [single-cell RNA counts]    │---------------------------------------------
     生理/疾病状态(condition): unspecified                                                  │Stage findings (1)
     发育阶段 & 制备         : unspecified | precalled single-cell RNA sequencing           │  - [a8abe1] intake [附件]: Stage 0 proposal
     suspension                                                                             │    ready: tissue=bone marrow,
     基因符号轴 (gene_column): var_names (__index__)  [检测到 6,000 个 Ensembl ID → 自动对  │    platform=unspecified single-cell RNA-seq,
     齐 5,993 个 HGNC 基因符号]                                                             │    counts=X, columns={'donor': 'subject_no'}
     实验设计列映射 (columns):                                                              │
       • donor(供者)=subject_no  |  sample(样本)=None  |  author_batch(批次)=None           │
       • capture(物理捕获通道)=None  |  panel(跨平台技术层)=None                            │
     可选 obs 设计列详情 (共 2 列):                                                         │
       - subject_no (9 类取值 · 示例: SUBJ_08, SUBJ_09, SUBJ_07)                            │
       - channel_no (4 类取值 · 示例: CH_3, CH_1, CH_2)                                     │
   ====================================================================================     │
┌─ Agent 对话框 (支持多轮自然对话或指令，Enter 发送 · 空框时 ↑↓ 翻页) ───────────────────────────────────────────────────────────────────┐
```

在底部输入框可以直接用自然语言询问各 `.obs` 列的取值含义（提问本身不会修改元数据），也可以通过 `set` 键值对或自然语言补充实验设计信息。例如输入 `"把测序平台改成 10x 3v3，供体列用 subject_no"` 并回车，界面会即时校验并刷新 `platform="10x"`（`chemistry="3v3"`）与 `donor="subject_no"`；确认无误后按回车（或说明“确认开始”）即在后台异步启动 Stage 1–3 计算，运行期间仍可随时在对话框查询当前阶段进展：

:::{dropdown} 查看自然语言更新元数据后的终端画面
```text
   ====================================================================================
   [scVerity · Checkpoint 1] 实验元数据与计数矩阵确认
   ====================================================================================
     数据集标识 (dataset_id) : quickstart_cohort_b_ensembl
     矩阵规模 & 选定计数层   : 420 cells × 6,000 features  [counts=X]
     表达矩阵质控摘要        : 候选层: X (raw_integer_counts) | 中位 UMI=6,230 | 中位检出基因=1,554 | MT基因=13
     悬液类型 (suspension)   : scRNA-seq
     物种 (species)          : human
     组织/器官 (tissue)      : bone marrow  (hematopoietic bone marrow)
     测序平台 (platform)     : 10x  [3v3]
     基因符号轴 (gene_column): var_names (__index__)  [检测到 6,000 个 Ensembl ID → 自动对齐 5,993 个 HGNC 基因符号]
     实验设计列映射 (columns):
       • donor(供者)=subject_no  |  sample(样本)=None  |  author_batch(批次)=None
       • capture(物理捕获通道)=None  |  panel(跨平台技术层)=None
     已应用人工修订          : {"platform_id": "10x_3v3", "columns": {"donor": "subject_no"}}
   ====================================================================================
   确认无误可直接按 Enter（或说“确认开始”）启动分析。
```
:::

### 第二步：查看细胞簇注释表与待复核过渡态假设（Checkpoint 2）

Stage 3 完成并写出 `annotated.h5ad` 后，界面自动锚定在细胞数质控账本总览与细胞簇注释汇总表顶部（支持鼠标滚轮、空输入框 `↑ / ↓` 或 `PgUp / PgDn` 翻页，按 `Ctrl+B` 可切换全宽单行对齐表），并在表后列出待复核的连续过渡态与边界亚群假设：

```text
========================================================================================================
全部细胞簇演进总表 (共 12 簇)
--------------------------------------------------------------------------------------------------------
Cluster    Cells  Donors  Status      Final Identity (CL ID)                      Top COSG Markers
--------------------------------------------------------------------------------------------------------
6             51       9  confirmed   myeloid leukocyte (CL:0000766)              SLC2A3, NCF1, LITAF, SLC44A2, ZFP36L1
0             46       8  confirmed   classical monocyte (CL:0000860)             RNASE2, CSTA, LY86, RAB32, VAMP8
10            41       7  confirmed   precursor B cell (CL:0000817)               RPA3, RANBP1, PGAM1, IDH2, DNAJC9
2             41       6  confirmed   classical monocyte (CL:0000860)             CD52, CD68, PLP2, CTSH, CD14
8             41       8  confirmed   erythrocyte (CL:0000232)                    GABARAP, ADIPOR1, ATP6V0C, TRIM58, GLUL
11            37       7  confirmed   B cell (CL:0000236)                         NFKBID, NUFIP2, CD81, KLF2, INTS6
4             37       7  confirmed   erythroblast (CL:0000765)                   RAN, HSF1, EEF1D, ANP32E, NUCKS1
5             37       7  confirmed   precursor B cell (CL:0000817)               GABARAP, UQCRHL, ATP6V0C, ITGA4, MEF2C
1             33       8  confirmed   hematopoietic precursor cell (CL:0008001)   ATP5MC2, ZFAS1, VAMP8, EEF1B2, ARHGDIB
9             29       6  confirmed   erythroid lineage cell (CL:0000764)         RAN, ATP5IF1, SUMO2, SRI, ERH
3             17       5  confirmed   tissue-resident macrophage (CL:0000864)     RGS10, CSF1R, PCBD1, CD68, MICOS10
7             10       4  confirmed   megakaryocyte (CL:0000556)                  PDLIM1, SERPINB1, TGFB1, SRGN, CMTM6
========================================================================================================
```

```text
====================================================================================
[scVerity · Stage 3 Open Hypotheses] 共 3 项可证伪未决/过渡态假设 (覆盖 38 个细胞)
------------------------------------------------------------------------------------
  * HYP-001-b_cell_plasmablast_different [transitional_continuum] clusters=10,11,5 cells=14
    问题: Transitional continuum between B cell and antibody secreting cell within lymphocyte of B lineage?
    证据: 14 clean singlets co-express multi-gene B cell (CL:0000236) and antibody secreting cell (CL:0000946) programs at balanced activity within single-cell UMI budget (shared parent lymphocyte of B lineage, CL:0000945).
      - H1: B cell (CL:0000236) [commit_pole_a] [markers: MS4A1, CD19, BANK1, CD79B]
      - H2: antibody secreting cell (CL:0000946) [commit_pole_b] [markers: MZB1, JCHAIN, SDC1, XBP1]
      - H3: lymphocyte of B lineage (CL:0000945) [shared_parent_continuum] [markers: MS4A1, CD19, BANK1, CD79B, MZB1]
  * HYP-002-mitotic_cell_cycle_masked_fi [proliferation_state_masked] clusters=0,1,3,6 cells=14
    问题: Active mitotic cell-cycle program masking fine lineage subtype commitment?
    证据: 14 actively proliferating singlets express S/G2/M mitotic core transcripts while lacking unambiguous single-branch fine subtype markers across classical monocyte, plasmacytoid dendritic cell, human, bone marrow macrophage.
      - H1: classical monocyte (CL:0000860) [commit_fine_subtype]
      - H2: plasmacytoid dendritic cell, human (CL:0001058) [commit_fine_subtype]
      - H3: bone marrow macrophage (CL:0002476) [commit_fine_subtype]
      - H4: CD141-positive myeloid dendritic cell (CL:0002394) [commit_fine_subtype]
      - H5: plasmacytoid dendritic cell (CL:0000784) [state_masked_parent_lineage] [markers: MKI67, TOP2A, CDK1, UBE2C, BIRC5]
  * HYP-003-member_pair_4 [member_identity_dispute] clusters=0,2,6 cells=12
    问题: Resolve member dispute (CL:0000860 vs CL:0000559) in cluster 0?
    证据: Promonocyte is favored by VCAN with retained MPO/AZU1, but classical monocytes can also co-express these genes and the within-parent neutrophil-granule comparison is too small and mixed to establish the precursor identity.
      - H1: classical monocyte (CL:0000860) [retain_current_provisional]
      - H2: promonocyte (CL:0000559) [adopt_challenger_subtype]
------------------------------------------------------------------------------------
  裁定命令示例：`resolve HYP-001 H1 经典谱系标志基因跨供体显著占优`
                `resolve HYP-001 parent 连续分化过渡谱系无离散边界，退回共同上位类`
                `resolve HYP-001 measure 触发补充供体配对差异表达与专家顾问复核`
====================================================================================
```

这三项待复核条目分别对应单细胞注释中常见的三类模糊边界：
- **连续分化过渡态**（`HYP-001`，`transitional_continuum`）：在 B 淋巴谱系（`CL:0000945`）内同时表达成熟 B 细胞基因（*MS4A1*、*CD19*、*BANK1*、*CD79B*）与浆母细胞抗体分泌程序（*MZB1*、*JCHAIN*、*SDC1*、*XBP1*）的质控达标单细胞；
- **细胞周期状态掩蔽**（`HYP-002`，`proliferation_state_masked`）：处于活跃 S/G2/M 期（高表达 *MKI67*、*TOP2A*、*CDK1*、*UBE2C*、*BIRC5*）、细粒度髓系亚型特异受体尚不显著的增殖细胞；
- **近缘前体边界亚群**（`HYP-003`，`member_identity_dispute`）：簇 0 中位于经典单核细胞（`CL:0000860`）与前单核细胞（`CL:0000559`）转录边界的细胞子集。

### 第三步：单簇证据卡片、多轮流式问答与交互确认

在 `scVerity TUI` 对话框内可以直接输入 `cluster 0` 查看结构化单簇定量证据卡片（涵盖阶段溯源、同超谱系近邻 COSG 对比、`scManifold` 参考流形先验及 3-MAD / DecontX / `scDblFinder` 质控），也可以围绕多个细胞簇连续追问（系统自动保留多轮对话上下文并按需对比两簇直接差异表达基因与分合簇检验记录），或通过命令行子命令在脚本中调用：

```bash
# 查看指定细胞簇的结构化定量证据卡片
scverity tui cluster 0 --output ./runs/bonemarrow-interactive

# 基于持久化对话上下文连续查询单簇质控与跨簇差异标志基因
scverity tui ask --output ./runs/bonemarrow-interactive "簇 0 的特异标志基因与质控情况如何？"
scverity tui ask --output ./runs/bonemarrow-interactive "那它和簇 2 为什么没有合并？主要差在哪些基因？"

# 在 TUI 对话框内确认将连续过渡态保留在共同父级谱系并导出更新后的 h5ad：
# resolve HYP-001 parent 连续分化过渡谱系无离散边界，保留共同父级谱系
# apply
```

## 2. 常用 CLI 子命令速查

| 命令 | 说明 |
| :--- | :--- |
| `scverity annotate <input.h5ad> --output <dir>` | 批处理运行三阶段注释流程，输出 `annotated.h5ad` 与 `decision-tree.html`（附加 `-i` 可进入 `scVerity TUI`）。 |
| `scverity tui [<input.h5ad>] --output <dir>` | 启动 `scVerity TUI` 分屏交互界面；SSH 断开后仅传入 `--output <dir>` 即可恢复已有会话与历史对话记录。 |
| `scverity tui clusters \| cluster <id> \| hypotheses` | 在标准终端直接打印细胞簇注释汇总表、单簇结构化证据卡片或待复核假设清单。 |
| `scverity tui ask --output <dir> "<问题>"` | 基于当前运行目录的实测统计、跨簇对比与历史对话上下文进行交互问答。 |
| `scverity init-config -i` / `doctor --strict` / `assets pull` | 配置模型接口、检查 Python/R 环境与参考资产完整性、按需拉取公开测试数据集（如 `--cohort baron`）。 |
| `scverity pseudobulk` / `score` | 按 `供体 × 细胞类型` 聚合原始整数 pseudobulk 计数矩阵，或通过 `--cohort <id>` 基于唯一审查映射表（`configs/benchmark/label_mapping.csv`）对照 `--reference` 计算 ACC 与 Macro-F1。 |
