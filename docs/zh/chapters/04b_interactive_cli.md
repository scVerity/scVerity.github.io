# 命令行批处理与 `scVerity TUI` 交互界面

`scVerity` 提供两种运行方式，底层三阶段算法与输出结果完全一致，可按场景自由选择：

| 模式 | 命令 | 适用场景 |
| :--- | :--- | :--- |
| **一键自动批处理** | `scverity annotate data.h5ad --output runs/out` | 服务器后台批量运行，无需人工值守，一键输出 `annotated.h5ad` 与网页报告。 |
| **`scVerity TUI` 终端交互界面** | `scverity tui data.h5ad --output runs/out`<br>（或 `scverity annotate ... -i`） | **终端分屏交互界面（Terminal User Interface）**：同屏展示**实时多阶段进度看板**与 **Agent 自然语言对话框**，适合首次探索新数据集、确认实验元数据与对话式追问标志基因。 |

## 在 `scVerity TUI` 对话框中交互分析

以自带的骨髓测试数据为例启动交互界面：

```bash
scverity tui .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/bonemarrow-interactive
```

终端会打开左右（或上下）分屏界面——右侧实时刷新各阶段任务看板，左侧底部为自然语言对话框：

```text
 scVerity TUI · 交互式单细胞分析对话框  |  工作目录: bonemarrow-interactive  |  Ctrl+B 切换看板 · /finish 完成
 ● Intake Agent                                           │ scVerity TUI · 等待确认元数据
   [Checkpoint 1] 实验元数据与计数矩阵确认                  │ ──────────────────────────────────────────────
     矩阵规模   : 420 cells × 6,000 features [counts=X]   │ Agents
     组织/器官  : bone marrow                             │   Agent 1 · Intake: Waiting for you
     实验设计列 : 供者=subject_no, 实验批次=channel_no     │   Agent 2–4 · Analyst / Decision / Reviewer
┌─ Agent 对话框 (输入自然语言或指令，Enter 发送) ──────────────────────────────────────────────────────────┐
│> 这是人骨髓 10x 3v3 单细胞数据，确认按 subject_no 作为供者列                                              │
└──────────────────────────────────────────────────────────────────────────────────────────────────────────┘
```

1. **自然语言修改或确认元信息**：系统自动将原表中的 `subject_no` 识别为供者列、`channel_no` 识别为实验批次列；直接按 `Enter` 即可启动，也可直接输入中文补充或修改（如 `"这是成人心脏 10x 数据，供者列是 donor_id"`）。启动后三阶段在后台线程运行，底部对话框全程可正常输入。
2. **对话式追问标志基因与裁决过渡态细胞群**：分析完成后，可直接在对话框提问（如 `"比较两个单核细胞簇的特异标志基因和线粒体占比"`），输入 `cluster 0` 查看单簇三阶段判断依据；对于处于连续分化过渡态而被标为 `unresolved`（区别于已确认单一身份的 `confirmed`）的细胞群，系统会分配假设编号（如 `HYP-001`），可用 `resolve HYP-001 parent` 一键归入共同上位谱系并导出更新后的 `.h5ad`。

## 终端单行查询命令

对任何已跑完的输出目录，无需进入全屏界面也可直接用单行命令查看结果或提问：

```bash
scverity tui clusters --output ./runs/bonemarrow-interactive      # 查看全部细胞簇汇总表
scverity tui cluster 0 --output ./runs/bonemarrow-interactive     # 查看单个簇的三阶段推理依据
scverity tui hypotheses --output ./runs/bonemarrow-interactive    # 查看过渡态/待确认细胞群假设
scverity tui ask "簇 0 的环境 RNA 污染高吗？" --output ./runs/bonemarrow-interactive
```
