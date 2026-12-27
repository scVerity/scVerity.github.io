# Batch CLI & `scVerity TUI` Interactive Interface

`scVerity` offers two ways to run the exact same three-stage annotation workflow:

| Mode | Command | Best For |
| :--- | :--- | :--- |
| **Unattended Batch CLI** | `scverity annotate data.h5ad --output runs/out` | Automated server jobs; runs end-to-end without prompts and writes `annotated.h5ad` + `decision-tree.html`. |
| **`scVerity TUI` Dialog** | `scverity tui data.h5ad --output runs/out`<br>(or `scverity annotate ... -i`) | **Split-pane Terminal User Interface (`scVerity TUI`)**: pairs a **live multi-stage progress board** with an **Agent natural-language dialog box** for confirming metadata and querying cluster markers interactively over SSH or locally. |

## Working Inside `scVerity TUI`

Launch an interactive session on the bundled bone-marrow sample:

```bash
scverity tui .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/bonemarrow-interactive
```

The terminal opens a split-pane view with a live stage progress board alongside an interactive Agent dialog box:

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

1. **Confirm or adjust study metadata**: `scVerity` automatically detects `subject_no` as the donor column and `channel_no` as the processing batch column. Press `Enter` to start immediately, or type plain language (e.g., `"Adult heart 10x data, donor column is donor_id"`). Stages 1–3 execute asynchronously so the dialog box stays responsive.
2. **Query markers and resolve transitional states**: Once finished, ask questions directly (e.g., `"Compare markers and ambient RNA between monocyte clusters"`), type `cluster 0` to inspect a cluster's three-stage rationale, or adjudicate populations flagged `unresolved` (genuine biological transition continua or tied competing identities, as opposed to `confirmed` single-lineage calls; indexed as `HYP-001`, etc.) via `resolve HYP-001 parent` to write an updated `.h5ad`.

## One-Line Terminal Queries

You can also inspect any completed run directory directly from the shell:

```bash
scverity tui clusters --output ./runs/bonemarrow-interactive      # Print final cluster table
scverity tui cluster 0 --output ./runs/bonemarrow-interactive     # Inspect one cluster's 3-stage rationale
scverity tui hypotheses --output ./runs/bonemarrow-interactive    # List transitional / open hypotheses
scverity tui ask "Which markers distinguish cluster 0?" --output ./runs/bonemarrow-interactive
```
