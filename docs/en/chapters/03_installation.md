# One-Command Installation & Quickstart

`scVerity` ships a unified installer (`scripts/install.sh`) for Linux servers, macOS, and Windows WSL2 Ubuntu terminals. Running a single command automatically detects your OS and CPU/GPU hardware (configuring multi-core CPU inference automatically if no NVIDIA GPU is present), builds isolated Python 3.11 and R 4.4 environments, and downloads pretrained weights for **`scManifold`** (`scVerity`'s pan-organ human whole-transcriptome reference classifier) alongside the **`Cell Ontology`** reference files.

:::{dropdown} Need Conda/Mamba or GitHub CLI (gh) first? Click for 4-line user-space install
No `sudo` privileges are required:

```bash
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh" && mamba install -y -c conda-forge gh
gh auth login
```
:::

## 1. Clone and Run the One-Line Installer

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity
bash scripts/install.sh --link-bin --pull-assets
```

> *Tip*: On shared clusters with tight `$HOME` quotas, add `--target /path/to/scratch/scverity-runtime` to place environments and assets on a larger volume.

Ensure `~/.local/bin` is on your `PATH` (add to `~/.bashrc` or `~/.zshrc` to persist):

```bash
export PATH="$HOME/.local/bin:$PATH"
```

## 2. Save Your Model API Endpoint Once

All count normalization, differential expression, and QC models run locally—**raw count matrices are never uploaded**. Configure any OpenAI-compatible API endpoint (e.g., DeepSeek `https://api.deepseek.com/v1` with `deepseek-chat`, OpenAI, or local `vLLM`) once:

```bash
scverity init-config -i
```

## 3. Run Your First Annotation in 2 Minutes

Verify the installation with `doctor --strict`, annotate the bundled 420-cell human bone-marrow dataset (Ensembl gene IDs + custom `subject_no` donor column), and print the cluster summary table via `scverity tui clusters`:

```bash
scverity doctor --strict

scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/quickstart

scverity tui clusters --output ./runs/quickstart
```

You will see the resolved 12-cluster bone-marrow summary table below—where `Status` indicates `confirmed` (verified single `Cell Ontology` lineage) vs. `unresolved` (transitional continuum or tied competing identity), and `Top COSG Markers` lists cluster-specific marker genes ranked on raw counts by `COSG` cosine marker specificity scoring (alongside `./runs/quickstart/annotated.h5ad` and `analysis/review/decision-tree.html`):

```text
========================================================================================
Final Cluster Summary Table (12 clusters)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
6               51  confirmed   hematopoietic cell (CL:0000988)       SLC2A3, NCF1, LITAF, SLC44A2, ZFP36L1
0               46  confirmed   neutrophil (CL:0000775)               MPO, RANBP1, AZU1, NUDT1, NUCB2
10              41  confirmed   plasmablast (CL:0000980)              RPA3, RANBP1, PGAM1, IDH2, DNAJC9
2               41  confirmed   classical monocyte (CL:0000860)       IFITM2, NCF2, FPR1, ATP6V0C, S100A12
8               41  confirmed   erythrocyte (CL:0000232)              GABARAP, ADIPOR1, ATP6V0C, TRIM58, GLUL
11              37  confirmed   B cell (CL:0000236)                   KLF2, MYADM, NFKBID, YBX3, CREBRF
4               37  confirmed   erythroblast (CL:0000765)             RAN, HSF1, EEF1D, ANP32E, NUCKS1
5               37  confirmed   pro-B cell (CL:0000826)               CD79B, VPREB3, RCSD1, HLA-C, SSBP2
1               33  unresolved  hematopoietic precursor cell (CL:000  SRGN, PRSS57, MPO, MS4A3, PLAC8
9               29  confirmed   erythroblast (CL:0000765)             RAN, ATP5IF1, SUMO2, SRI, ERH
3               17  confirmed   tissue-resident macrophage (CL:00008  CD59, DNPH1, TSPAN4, PRDX4, TCEAL4
7               10  confirmed   megakaryocyte (CL:0000556)            PDLIM1, SERPINB1, TGFB1, SRGN, CMTM6
========================================================================================
```
