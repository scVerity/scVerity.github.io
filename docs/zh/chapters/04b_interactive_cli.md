# 批处理与交互式 TUI

`scVerity` 提供批处理命令行与终端交互界面两种运行方式，二者调用相同的三阶段注释流程并生成一致的输出目录结构：

| 运行方式 | 启动命令 | 适用场景 |
| :--- | :--- | :--- |
| **批处理模式** | `scverity annotate data.h5ad --output runs/out` | 服务器后台批量作业，无需人工交互即可输出 `annotated.h5ad` 与 `decision-tree.html`。 |
| **交互式 `scVerity TUI`** | `scverity tui data.h5ad --output runs/out`<br>（或 `scverity annotate ... -i`） | 终端分屏交互界面（Terminal User Interface），左侧为元数据确认与问答对话框、右侧为阶段任务进度面板，适合核对实验设计列、查询簇标志基因及复核连续过渡态亚群。 |

## 1. `scVerity TUI` 交互分析流程

以人类骨髓示例数据启动交互会话：

```bash
scverity tui .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/bonemarrow-interactive
```

### 第一步：核对与修改实验元数据（Checkpoint 1）

启动后，系统自动扫描 `.h5ad` 中的整数计数层、基因标识符格式与 `adata.obs` 候选列，并在 **Checkpoint 1** 展示实验元数据摘要（下方为 140×42 终端实测画面）：

```text
 scVerity TUI · 交互式单细胞分析对话框  |  工作目录: bonemarrow-interactive  |  Ctrl+B 切换看板 · PgUp/PgDn 翻页 · /finish 完成
 ● Intake Agent                                                                     │scVerity TUI · 等待确认元数据 (Waiting for you)
   ============================================================================     │──────────────────────────────────────────────────────
   [scVerity · Checkpoint 1] 实验元数据与计数矩阵确认                               │Agents
   ============================================================================     │  Agent 1 · Intake: Waiting for you
     数据集标识 (dataset_id) : quickstart_cohort_b_ensembl                          │  Agent 2 · Analyst: Idle
     矩阵规模 & 计数层: 420 cells × 6,000 features  [counts=X]                      │  Agent 3 · Decision: Idle
     悬液类型 (suspension)   : scRNA-seq                                            │  Agent 4 · Reviewer: Idle
     物种 (species)          : human                                                │──────────────────────────────────────────────────────
     组织/器官 (tissue): bone marrow  (hematopoietic bone marrow)                   │Task queue (done 1 · active 0 · queued 0)
     测序平台 (platform)     : unspecified single-cell RNA-seq  [single-cell RNA co │  ✓ #ff9545 stage0:inspect_h5ad
   unts]                                                                            │──────────────────────────────────────────────────────
     生理/疾病状态(condition): unspecified                                          │Stage findings (1)
     发育阶段 & 制备         : unspecified | precalled single-cell RNA sequencing s │  [29c356] intake: Stage 0 proposal ready: tissue=bon…
   uspension                                                                        │
     基因符号轴 (gene_column): var_names (__index__)                                │
     实验设计列映射 (columns): donor(供者)=subject_no, sample(样本)=None, capture(  │
   物理捕获通道)=None, author_batch(实验批次)=None, panel(跨平台技术层)=None        │
     可选 obs 设计列         : subject_no, channel_no                               │
   ----------------------------------------------------------------------------     │
     操作提示：直接回车或输入 `confirm` 确认并开始分析；`set tissue="..." donor=... │
   ` 修改字段；                                                                     │
               或直接输入自然语言说明修改（如："这是人胰腺胰岛 10x 3v3 数据，供者列 │
   为 donor"）；                                                                    │
               `/obs` 查看全部样本列，`/quit` 保存当前进度退出。                    │
   ============================================================================     │
   请直接在下方对话框回复：                                                         │
     • 直接按 Enter（或输入“确认 / 开始”）启动三阶段单细胞注释；                    │
     • 或直接用自然语言修改元信息（例如：“这是成人心脏 10x 单细胞数据，供者列用 don │
┌─ Agent 对话框 (输入自然语言或指令，Enter 发送) ────────────────────────────────────────────────────────────────────────────────────────┐
```

在底部输入框可以通过 `set` 键值对或自然语言补充实验信息。例如输入 `"这是人骨髓 10x 3v3 单细胞数据，确认按 subject_no 作为供者列"` 并回车，界面会即时更新 `platform="10x 3' v3"` 与 `donor="subject_no"`；再次按回车即在后台异步启动 Stage 1–3 计算（分析运行期间底部输入框仍可随时查询进度）：

:::{dropdown} 查看自然语言更新元数据后的终端画面
```text
 scVerity TUI · 交互式单细胞分析对话框  |  工作目录: bonemarrow-interactive  |  Ctrl+B 切换看板 · PgUp/PgDn 翻页 · /finish 完成
 ● Intake Agent                                                                     │scVerity TUI · 等待确认元数据 (Waiting for you)
   已根据你的说明更新元数据（{'tissue': 'bone marrow', 'platform': "10x 3' v3", 'ch │──────────────────────────────────────────────────────
   emistry': "10x 3' v3", 'donor': 'subject_no'}）：                                │Agents
   ============================================================================     │  Agent 1 · Intake: Done
   [scVerity · Checkpoint 1] 实验元数据与计数矩阵确认                               │  Agent 2 · Analyst: Idle
   ============================================================================     │  Agent 3 · Decision: Idle
     数据集标识 (dataset_id) : quickstart_cohort_b_ensembl                          │  Agent 4 · Reviewer: Idle
     矩阵规模 & 计数层       : 420 cells × 6,000 features  [counts=X]               │──────────────────────────────────────────────────────
     悬液类型 (suspension)   : scRNA-seq                                            │Task queue (done 1 · active 0 · queued 0)
     物种 (species)          : human                                                │  ✓ #ff9545 stage0:inspect_h5ad
     组织/器官 (tissue)      : bone marrow  (hematopoietic bone marrow)             │──────────────────────────────────────────────────────
     测序平台 (platform)     : 10x 3' v3  [10x 3' v3]                               │Stage findings (2)
     生理/疾病状态(condition): unspecified                                          │  [29c356] intake: Stage 0 proposal ready: tissue=bon…
     发育阶段 & 制备         : unspecified | precalled single-cell RNA sequencing s │  [3b381b] user: Updated Stage 0 metadata overrides: …
   uspension                                                                        │
     基因符号轴 (gene_column): var_names (__index__)                                │
     实验设计列映射 (columns): donor(供者)=subject_no, sample(样本)=None, capture(  │
   物理捕获通道)=None, author_batch(实验批次)=None, panel(跨平台技术层)=None        │
     可选 obs 设计列         : subject_no, channel_no                               │
   ----------------------------------------------------------------------------     │
     操作提示：直接回车或输入 `confirm` 确认并开始分析；`set tissue="..." donor=... │
   ` 修改字段；                                                                     │
               或直接输入自然语言说明修改（如："这是人胰腺胰岛 10x 3v3 数据，供者列 │
   为 donor"）；                                                                    │
               `/obs` 查看全部样本列，`/quit` 保存当前进度退出。                    │
   ============================================================================     │
   确认无误请直接按 Enter（或输入“确认”）开始分析。                                 │
┌─ Agent 对话框 (输入自然语言或指令，Enter 发送) ────────────────────────────────────────────────────────────────────────────────────────┐
```
:::

### 第二步：查看细胞簇注释表与待复核过渡态假设（Checkpoint 2）

Stage 3 完成并写出 `annotated.h5ad` 后，界面自动输出细胞簇注释汇总表以及标记出的待复核过渡态与边界亚群假设：

```text
========================================================================================
全部细胞簇演进总表 (共 12 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
6               51  confirmed   myeloid leukocyte (CL:0000766)        SLC2A3, NCF1, LITAF, SLC44A2, ZFP36L1
0               46  confirmed   classical monocyte (CL:0000860)       RNASE2, CSTA, LY86, RAB32, VAMP8
10              41  confirmed   precursor B cell (CL:0000817)         RPA3, RANBP1, PGAM1, IDH2, DNAJC9
2               41  confirmed   classical monocyte (CL:0000860)       CD52, CD68, PLP2, CTSH, CD14
8               41  confirmed   erythrocyte (CL:0000232)              GABARAP, ADIPOR1, ATP6V0C, TRIM58, GLUL
11              37  confirmed   B cell (CL:0000236)                   NFKBID, NUFIP2, CD81, KLF2, INTS6
4               37  confirmed   erythroblast (CL:0000765)             RAN, HSF1, EEF1D, ANP32E, NUCKS1
5               37  confirmed   precursor B cell (CL:0000817)         GABARAP, UQCRHL, ATP6V0C, ITGA4, MEF2C
1               33  confirmed   hematopoietic precursor cell (CL:000  ATP5MC2, ZFAS1, VAMP8, EEF1B2, ARHGDIB
9               29  confirmed   erythroid lineage cell (CL:0000764)   RAN, ATP5IF1, SUMO2, SRI, ERH
3               17  confirmed   tissue-resident macrophage (CL:00008  RGS10, CSF1R, PCBD1, CD68, MICOS10
7               10  confirmed   megakaryocyte (CL:0000556)            PDLIM1, SERPINB1, TGFB1, SRGN, CMTM6
========================================================================================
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

### 第三步：基于实测证据问答与交互确认

分析完成后，既可以通过 `scverity tui ask` 查询特定细胞簇的差异标志基因与质控指标，也可以在 TUI 对话框中通过 `resolve` + `apply` 将专家复核结论写入新的迭代注释文件：

```bash
# 查询任意细胞簇的特异标志基因与质控统计
scverity tui ask --output ./runs/bonemarrow-interactive "簇 0 的特异标志基因与质控情况如何？"

# 在 TUI 对话框内确认将连续过渡态保留在共同父级谱系并导出更新后的 h5ad：
# resolve HYP-001 parent 连续分化过渡谱系无离散边界，保留共同父级谱系
# apply
```

## 2. 常用 CLI 子命令速查

| 命令 | 说明 |
| :--- | :--- |
| `scverity annotate <input.h5ad> --output <dir>` | 批处理运行三阶段注释流程，输出 `annotated.h5ad` 与 `decision-tree.html`（附加 `-i` 可进入 `scVerity TUI`）。 |
| `scverity tui [<input.h5ad>] --output <dir>` | 启动 `scVerity TUI` 分屏交互界面；SSH 断开后仅传入 `--output <dir>` 即可恢复已有会话。 |
| `scverity tui clusters \| hypotheses` | 在标准终端直接打印细胞簇注释汇总表或待复核假设清单。 |
| `scverity tui ask --output <dir> "<问题>"` | 基于当前运行目录的实测统计与质控结果进行问答查询。 |
| `scverity init-config -i` / `doctor --strict` / `assets pull` | 配置模型接口、检查 Python/R 环境与参考资产完整性、按需拉取公开测试数据集（如 `--cohort baron`）。 |
| `scverity pseudobulk` / `score` | 按 `供体 × 细胞类型` 聚合原始整数 pseudobulk 计数矩阵，或对照外部 `--reference` 计算 Cell Ontology 层级评测指标。 |
