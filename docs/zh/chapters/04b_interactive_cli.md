# 批处理、`scVerity TUI` 交互与命令速查

`scVerity` 提供两种运行入口，底层三阶段算法与输出结果完全一致：

| 运行模式 | 启动命令 | 适用场景 |
| :--- | :--- | :--- |
| **自动批处理** | `scverity annotate data.h5ad --output runs/out` | 服务器后台无人值守批量分析，一键产出 `annotated.h5ad` 与网页报告。 |
| **`scVerity TUI` 交互界面** | `scverity tui data.h5ad --output runs/out`<br>（或 `scverity annotate ... -i`） | **终端分屏交互界面**（Terminal User Interface）：同屏展示实时阶段进度看板与 Agent 自然语言对话框，适合首次核对实验元数据与交互追问疑难亚群。 |

## 1. 在 `scVerity TUI` 对话框中交互分析

```bash
scverity tui .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/bonemarrow-interactive
```

终端分屏界面右侧实时刷新多阶段进度看板，左侧底部为自然语言对话框：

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

- **确认或自然语言修改元数据**：直接按 `Enter` 采用自动识别结果启动，或输入中文修改（如 `"这是成人心脏 10x 数据，供者列是 donor_id"`）；启动后计算在后台线程执行，底部对话框随时响应。
- **追问标志基因与裁决过渡态假设**：完成后可直接提问（如 `"比较两个单核细胞簇的特异标志基因与环境污染"`），输入 `cluster 0` 查看单簇三阶段依据，或对标为 `unresolved`（连续分化过渡态或待定竞争身份，区别于已确认单一身份的 `confirmed`）的假设（如 `HYP-001`）执行 `resolve HYP-001 parent` 更新导出 `.h5ad`。

## 2. 常用命令速查

| 命令 | 功能说明 |
| :--- | :--- |
| `scverity annotate <input.h5ad> --output <dir>` | 非交互式一键完成三阶段注释并导出 `annotated.h5ad` 与 `decision-tree.html`（加 `-i` 进入 `scVerity TUI`）。 |
| `scverity tui [<input.h5ad>] --output <dir>` | 打开 `scVerity TUI` 分屏交互对话框（若 SSH 断连，仅传 `--output <dir>` 即可重连会话）。 |
| `scverity tui clusters \| cluster <id> \| hypotheses \| ask "..."` | 在普通终端单行打印簇汇总表、单簇三阶段依据、过渡态假设列表或用自然语言追问已完成目录。 |
| `scverity init-config -i` / `doctor --strict` / `assets pull` | 保存模型 API 配置、自检 Python/R 环境与参考文件、按需下载公开评测数据集（如 `--cohort baron`）。 |
| `scverity pseudobulk` / `score` | 按 `供者 × 细胞类型` 聚合原始整数伪批量计数矩阵，或对照外部 `reference.tsv` 计算评估指标。 |
