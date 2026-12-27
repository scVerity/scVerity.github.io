# Batch CLI, `scVerity TUI` & Command Reference

`scVerity` provides two interfaces backed by the exact same three-stage annotation engine:

| Running Mode | Command | Best For |
| :--- | :--- | :--- |
| **Unattended Batch CLI** | `scverity annotate data.h5ad --output runs/out` | Automated server runs; executes end-to-end without prompts and writes `annotated.h5ad` + `decision-tree.html`. |
| **`scVerity TUI` Dialog** | `scverity tui data.h5ad --output runs/out`<br>(or `scverity annotate ... -i`) | **Split-pane Terminal User Interface** (`scVerity TUI`): pairs a live stage progress board with an Agent natural-language dialog box over SSH or locally. |

## 1. Interactive Analysis Inside `scVerity TUI`

```bash
scverity tui .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/bonemarrow-interactive
```

The terminal displays a live stage progress board alongside an interactive Agent dialog box:

```text
 scVerity TUI · Interactive Single-Cell Dialog  |  workdir: bonemarrow-interactive  |  Ctrl+B toggle board
 ● Intake Agent                                           │ scVerity TUI · Waiting for confirmation
   [Checkpoint 1] Count Matrix & Study Metadata           │ ──────────────────────────────────────────────
     Matrix     : 420 cells × 6,000 features [counts=X]   │ Agents
     Tissue     : bone marrow                             │   Agent 1 · Intake: Waiting for you
     Columns    : donor=subject_no, batch=channel_no      │   Agent 2–4 · Analyst / Decision / Reviewer
┌─ Agent Dialog (Type natural language or commands, press Enter) ──────────────────────────────────────────┐
│> Human bone marrow 10x 3' v3 dataset, use subject_no as donor                                            │
└──────────────────────────────────────────────────────────────────────────────────────────────────────────┘
```

- **Confirm or adjust metadata**: Press `Enter` to start immediately, or type plain language (e.g., `"Adult heart 10x data, donor column is donor_id"`). Stages 1–3 run asynchronously so the dialog stays responsive.
- **Query markers & adjudicate transitional states**: Ask follow-up questions (`"Compare markers and ambient RNA between monocyte clusters"`), run `cluster 0` to view three-stage rationales, or resolve populations flagged `unresolved` (transitional continua or tied identities, vs. `confirmed` single-lineage calls; indexed as `HYP-001`, etc.) via `resolve HYP-001 parent`.

## 2. CLI Quick Reference

| Command | Description |
| :--- | :--- |
| `scverity annotate <input.h5ad> --output <dir>` | Run unattended three-stage annotation and export `annotated.h5ad` + `decision-tree.html` (add `-i` for `scVerity TUI`). |
| `scverity tui [<input.h5ad>] --output <dir>` | Launch the `scVerity TUI` split-pane dialog (pass `--output <dir>` alone to resume after SSH disconnect). |
| `scverity tui clusters \| cluster <id> \| hypotheses \| ask "..."` | Print cluster tables, single-cluster rationales, transitional hypotheses, or ask natural-language questions from the shell. |
| `scverity init-config -i` / `doctor --strict` / `assets pull` | Save API configuration, check Python/R environment health, or download benchmark cohorts (e.g., `--cohort baron`). |
| `scverity pseudobulk` / `score` | Aggregate `donor × cell-type` raw integer pseudobulk matrices, or evaluate against an external `reference.tsv`. |
