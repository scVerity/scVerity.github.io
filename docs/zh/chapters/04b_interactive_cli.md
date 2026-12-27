# 交互式分析教程（在 `scVerity TUI` Agent 对话框内完成全流程）

完成上一节的跨平台环境部署与纯 CPU 冒烟验证后，`scVerity` 提供两种运行模式：全自动无人值守批处理命令 `scverity annotate` 与分屏交互式命令 `scverity tui`。在实际课题中，不同来源的 `.h5ad` 文件常带有自定义的样本列名、Ensembl 基因编号或不同的计数层；同时在分析过程中与完成后，研究者往往希望**直接进入 Agent 内部的对话框**，用自然语言确认实验信息、实时观察各阶段分析进度、追问某一细胞簇的特异标志基因与质控指标，或对处于**连续分化过渡态**、**有丝分裂增殖期**的细胞群拍板命名。

运行 **`scverity tui`**（等价于 `scverity annotate -i`），即可直接在任意 Linux 服务器 SSH 终端或本地终端进入分屏交互界面（**左侧/下方为 Agent 自然语言对话框 + 右侧/上方为实时多阶段协同进度看板**）。会话状态自动保存在输出目录中，即使远程 SSH 意外断开也可随时恢复。

## 1. 自动批处理与 `scVerity TUI` 交互对话框对比

| 运行方式 | 启动命令 | 适用场景 | 交互形态 |
| :--- | :--- | :--- | :--- |
| **自动批处理模式** | `scverity annotate <input.h5ad> --output <dir>` | 服务器后台批处理、多数据集自动注释 | 全程自动完成数据检查、批次效应评估、三阶段注释与 `annotated.h5ad` 导出，无需人工值守。 |
| **`scVerity TUI` 对话框模式** | `scverity tui <input.h5ad> --output <dir>`<br>（或 `scverity annotate <input.h5ad> --output <dir> -i`） | 首次探索新数据集、核对实验元数据、实时查看分析进度与问答疑难亚群 | 打开分屏 **Agent 对话框 + 实时进度看板**；第一至第三阶段在后台线程运行，底部对话框全程不卡死，随时可用自然语言交流。 |

---

## 2. 启动 `scVerity TUI` 分屏对话框

下面以随参考文件一并下载的人类骨髓测试数据集 `quickstart_cohort_B_ensembl.h5ad`（420 个细胞 × 6,000 个 Ensembl 基因 ID，`.obs` 中供者与通道列名为 `subject_no` 和 `channel_no`）为例：

```bash
# 若安装时指定了 --target /path/to/scverity-runtime，请将 .scverity-runtime 替换为该目录
scverity tui .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --cluster-workers 8 \
  --output ./runs/bonemarrow-interactive
```

执行后，终端立即进入 `scVerity TUI` 分屏界面（终端宽度 `>= 110` 列时左右分屏，窄屏自动切换为上下分屏；按 `Ctrl+B` 或输入 `/hide`、`/status` 可随时收起或展开右侧进度看板）：

```text
 scVerity TUI · 交互式单细胞分析对话框  |  工作目录: bonemarrow-interactive  |  Ctrl+B 切换看板 · /finish 完成
 ● Intake Agent                                           │ scVerity TUI · 等待确认元数据 (Waiting for you)
   [scVerity · Checkpoint 1] 实验元数据与计数矩阵确认       │ ──────────────────────────────────────────────
     数据集标识 : quickstart_cohort_b_ensembl               │ Agents
     矩阵规模   : 420 cells × 6,000 features [counts=X]   │   Agent 1 · Intake: Waiting for you
     悬液类型   : scRNA-seq | 物种: human                  │   Agent 2 · Analyst: Idle
     组织/器官  : bone marrow (hematopoietic bone marrow) │   Agent 3 · Decision: Idle
     测序平台   : unspecified single-cell RNA-seq         │   Agent 4 · Reviewer: Idle
     实验设计列 : donor=subject_no, author_batch=channel_no│ ──────────────────────────────────────────────
                                                          │ Task queue (done 1 · active 0 · queued 0)
   请直接在下方对话框回复：                                  │   ✓ #1 Stage 0 H5AD inspection & design scan
     • 直接按 Enter（或输入“确认”）启动三阶段单细胞注释；     │ ──────────────────────────────────────────────
     • 或直接用自然语言修改元信息。                          │ Stage findings (1)
                                                          │   [1] intake: Inspected 420 cells × 6,000 genes
┌─ Agent 对话框 (输入自然语言或指令，Enter 发送) ──────────────────────────────────────────────────────────┐
│> 这是人骨髓 10x 3v3 单细胞数据，确认按 subject_no 作为供者列                                              │
└──────────────────────────────────────────────────────────────────────────────────────────────────────────┘
```

### 第一步：在对话框内用自然语言确认或修改实验元信息

无需记忆命令行参数——直接在底部的 **Agent 对话框** 输入一句自然语言（如 `"这是人骨髓 10x 3v3 单细胞数据"`），`Intake Agent` 会即时更新元数据卡片（若 `.h5ad` 中带有历史注释列，系统会自动排除在推断输入之外，防止干扰重新注释）。核对无误后直接按 `Enter`（或输入 `"确认"`）：

- 第一至第三阶段（`scManifold` 参考先验投影 → 跨供者差异表达与标志基因提取 → 初始细胞类型判定 → 第三阶段质控、近缘亚型对比与分簇微调）立即在**后台工作线程**启动；
- 右侧/上方的 **实时进度看板** 自动刷新四个阶段 Agent 的当前工作状态与已完成任务队列，**底部对话框全程保持可输入状态**，不会冻结终端。

### 第二步：在对话框内问答细胞簇标志基因、质控指标与复核过渡态细胞群

当后台完成第三阶段分析并导出 `annotated.h5ad` 后，`Reviewer Agent` 会自动在对话流中推送全部细胞簇注释汇总表与待复核生物学假设：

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

[scVerity · Stage 3 Open Hypotheses] 共 3 项可证伪未决/过渡态假设 (覆盖 37 个细胞)
  * HYP-001-b_cell_plasmablast_different [transitional_continuum] clusters=4,7 cells=14
      - H1: B cell (CL:0000236) [markers: MS4A1, CD19, BANK1, CD79B]
      - H2: antibody secreting cell (CL:0000946) [markers: MZB1, JCHAIN, SDC1, XBP1]
      - H3: lymphocyte of B lineage (CL:0000945) [连续分化过渡谱系共同上位类型]
  * HYP-002-mitotic_cell_cycle_masked_fi [proliferation_state_masked] clusters=0,2 cells=14
  * HYP-003-member_pair_6 [member_identity_dispute] clusters=1 cells=9
```

此时你依然停留在同一个 **Agent 对话框** 中，可以继续输入任意问题或复核意见：

- **自然语言追问生信证据**：直接输入 `"比较单核细胞簇 1 和簇 2 的特异标志基因与线粒体占比差异"` 或 `"簇 0 的环境游离 RNA 和双细胞评分高吗？"`，Agent 会严格依据本数据集的实测统计量作答；
- **查看单簇详细报告与三阶段 AI 判断依据**：输入 `cluster 0` 查看第 0 簇的完整 `COSG` 特异度评分、供者分布、质控读数及 Stage 1 $\to$ Stage 2 $\to$ Stage 3 的 AI 判词链（`judgment_basis`）；输入 `trajectory` 查看全流程生信步骤与大模型调用账本；
- **对连续过渡态或增殖期细胞群做出专家裁定并更新 `.h5ad`**：
  - 将连续分化过渡群归入共同上位谱系：`resolve HYP-001 parent 连续 B 细胞向浆母细胞分化过渡态，归入 B 谱系淋巴细胞`
  - 采纳某一具体亚型：`resolve HYP-003 H2 跨供者一致富集 CD14 与 VCAN`
  - 输入 `apply` 立即生成更新后的 `annotated-iter1.h5ad`（原始 `annotated.h5ad` 保留不变），或输入 `/finish` 保存退出。后续随时执行 `scverity tui --output ./runs/bonemarrow-interactive` 即可重新打开该对话框。

---

## 3. 在脚本或终端快速查询已完成的结果目录

对于任何已运行完成的输出目录（包括 `scverity annotate` 自动批处理生成的目录），除运行 `scverity tui --output <目录>` 进入交互对话框外，也可直接用单条命令打印汇总表或提问：

```bash
scverity tui clusters --output ./runs/bonemarrow-interactive
scverity tui cluster 0 --output ./runs/bonemarrow-interactive
scverity tui hypotheses --output ./runs/bonemarrow-interactive
scverity tui trajectory --output ./runs/bonemarrow-interactive
scverity tui ask "比较两个单核细胞簇的排他性标志基因表达" --output ./runs/bonemarrow-interactive
```
