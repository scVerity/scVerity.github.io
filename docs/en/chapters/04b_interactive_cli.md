# Interactive Agent Dialog Guide (`scVerity TUI`)

Once your environment passes the deployment & CPU smoke checks in the previous chapter, `scVerity` provides two execution modes: unattended batch processing (`scverity annotate`) and the split-pane interactive dialog (`scverity tui`). When exploring a new `.h5ad` dataset with custom metadata columns or Ensembl gene IDs, researchers often prefer to **work directly inside an interactive Agent dialog box**—confirming or adjusting study metadata in plain language, watching a live stage progress board while Stages 1–3 run asynchronously, querying cluster markers and QC statistics, and adjudicating **continuous developmental transitions** or **mitotic precursors**.

Running **`scVerity TUI`** (`scverity tui`, equivalent to `scverity annotate -i`) opens a split-pane interactive interface directly in any remote Linux SSH terminal or local macOS terminal (**Agent Conversation & Input Dialog Box + Live Multi-Agent Progress Board**). Session state is saved automatically to `--output` so you can reconnect at any time if an SSH connection drops.

## 1. Batch Processing vs. `scVerity TUI` Interactive Dialog

| Mode | Command | Typical Use Case | Interaction Style |
| :--- | :--- | :--- | :--- |
| **Unattended Batch Mode** | `scverity annotate <input.h5ad> --output <dir>` | Headless server jobs, multi-cohort batch processing | Runs data inspection, batch evaluation, 3-stage annotation, and `annotated.h5ad` export end-to-end without prompts. |
| **`scVerity TUI` Dialog Mode** | `scverity tui <input.h5ad> --output <dir>`<br>(or `scverity annotate <input.h5ad> --output <dir> -i`) | First-time dataset onboarding, metadata verification, live progress & cluster Q&A | Opens the split-pane **Agent Dialog Box + Live Progress Board**; Stages 1–3 execute on a background thread so the dialog prompt stays live throughout. |

---

## 2. Launching the `scVerity TUI` Split-Screen Dialog

Let us launch an interactive session on the bundled human bone-marrow dataset `quickstart_cohort_B_ensembl.h5ad` (420 cells × 6,000 Ensembl gene IDs with non-standard `subject_no` and `channel_no` columns in `.obs`):

```bash
# If you installed with --target /path/to/scverity-runtime, replace .scverity-runtime with that path
scverity tui .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --cluster-workers 8 \
  --output ./runs/bonemarrow-interactive
```

The terminal immediately opens the `scVerity TUI` split-pane view (side-by-side on terminals `>= 110` columns wide, or stacked on narrower terminals; press `Ctrl+B` or type `/hide` / `/status` at any time to hide or reopen the live progress board):

```text
 scVerity TUI · Interactive Single-Cell Dialog  |  Run: bonemarrow-interactive  |  Ctrl+B Toggle Board · /finish Done
 ● Intake Agent                                           │ scVerity TUI · Waiting for you
   [scVerity · Checkpoint 1] Study Metadata & Matrix      │ ──────────────────────────────────────────────
     Dataset ID  : quickstart_cohort_b_ensembl            │ Agents
     Matrix      : 420 cells × 6,000 features [counts=X]  │   Agent 1 · Intake: Waiting for you
     Suspension  : scRNA-seq | Species: human             │   Agent 2 · Analyst: Idle
     Tissue      : bone marrow (hematopoietic bone marrow)│   Agent 3 · Decision: Idle
     Platform    : unspecified single-cell RNA-seq        │   Agent 4 · Reviewer: Idle
     Design cols : donor=subject_no, author_batch=channel_no│ ──────────────────────────────────────────────
                                                          │ Task queue (done 1 · active 0 · queued 0)
   Reply directly in the dialog box below:                │   ✓ #1 Stage 0 H5AD inspection & design scan
     • Press Enter (or type "confirm") to start analysis; │ ──────────────────────────────────────────────
     • Or describe any metadata change in plain language. │ Stage findings (1)
                                                          │   [1] intake: Inspected 420 cells × 6,000 genes
┌─ Agent Dialog Box (Type natural language or commands, press Enter to send) ─────────────────────────────┐
│> This is human bone marrow 10x 3' v3 single-cell RNA-seq; use subject_no as donor                       │
└──────────────────────────────────────────────────────────────────────────────────────────────────────────┘
```

### Step 1: Confirm or Adjust Study Metadata in Plain Language

Type plain-language instructions directly into the bottom **Agent Dialog Box** (for example, `"This is human bone marrow 10x 3v3 single-cell data"`). The `Intake Agent` updates the metadata card immediately while keeping any pre-existing cell-type label columns isolated from inference. Press `Enter` (or type `confirm`) to begin:

- Stages 1–3 (`scManifold` reference projection → cross-donor differential expression and marker extraction → initial cell-type assignment → Stage 3 QC, sibling contrasts, and local partition refinement) start immediately on a **background worker thread**;
- The **Live Progress Board** updates agent states, task progress, and stage findings automatically in place while **your bottom dialog input box stays active and unlocked**.

### Step 2: Query Cluster Markers, QC Metrics, and Transitional Populations in the Same Dialog

As soon as Stage 3 finishes and exports `annotated.h5ad`, the `Reviewer Agent` posts the annotated cluster summary and any open transitional-state hypotheses directly into the conversation stream:

```text
========================================================================================
Cluster Progression Summary (8 clusters)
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

[scVerity · Stage 3 Open Hypotheses] 3 items (covering 37 cells)
  * HYP-001-b_cell_plasmablast_different [transitional_continuum] clusters=4,7 cells=14
      - H1: B cell (CL:0000236) [markers: MS4A1, CD19, BANK1, CD79B]
      - H2: antibody secreting cell (CL:0000946) [markers: MZB1, JCHAIN, SDC1, XBP1]
      - H3: lymphocyte of B lineage (CL:0000945) [shared parent continuum]
  * HYP-002-mitotic_cell_cycle_masked_fi [proliferation_state_masked] clusters=0,2 cells=14
  * HYP-003-member_pair_6 [member_identity_dispute] clusters=1 cells=9
```

Staying in the exact same **Agent Dialog Box**, you can:

- **Ask bioinformatics questions in natural language**: e.g., `"Compare specific markers and mitochondrial fractions between monocyte clusters 1 and 2"` or `"Do any clusters show elevated ambient RNA or doublet scores?"`—all answers are strictly grounded in the dataset's measured statistics;
- **Inspect single-cluster details and three-stage AI judgment basis**: type `cluster 0` for full `COSG` specificity scores, donor coverage, QC metrics, and the Stage 1 $\to$ Stage 2 $\to$ Stage 3 AI rationale chain (`judgment_basis`), or type `trajectory` to inspect the full execution trace and token ledger;
- **Adjudicate transitional or contested populations and export an updated `.h5ad`**:
  - Assign a continuous differentiation trajectory to its shared parent lineage: `resolve HYP-001 parent Continuous B-to-plasmablast transition; assign to lymphocyte of B lineage`
  - Select a competing subtype: `resolve HYP-003 H2 Consistent CD14 and VCAN enrichment across donors`
  - Type `apply` to write `annotated-iter1.h5ad` (preserving the initial `annotated.h5ad`), or `/finish` to save and exit. Reopen any saved session later with `scverity tui --output ./runs/bonemarrow-interactive`.

---

## 3. Quick One-Line Queries on Any Completed Run Directory

For any completed run directory (including unattended `scverity annotate` outputs), in addition to reopening the full dialog via `scverity tui --output <dir>`, you can query cluster summaries or ask grounded questions directly:

```bash
scverity tui clusters --output ./runs/bonemarrow-interactive
scverity tui cluster 0 --output ./runs/bonemarrow-interactive
scverity tui hypotheses --output ./runs/bonemarrow-interactive
scverity tui trajectory --output ./runs/bonemarrow-interactive
scverity tui ask "Compare exclusionary markers between the two monocyte clusters" --output ./runs/bonemarrow-interactive
```
