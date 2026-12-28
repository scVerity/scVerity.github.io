# Installation, API Setup & Quickstart

Run one unified installer (`scripts/install.sh`) on Linux servers, macOS, or Windows WSL2 Ubuntu terminals to auto-detect CPU/GPU hardware (configuring multi-core CPU inference automatically when no NVIDIA GPU is present), build isolated Python 3.11 and R 4.4 environments from scratch, and download pretrained reference weights and `Cell Ontology` files.

:::{dropdown} Need Conda/Mamba or GitHub CLI (gh) first? Click for 4-line user-space install
No `sudo` privileges required:

```bash
curl -fsSL --connect-timeout 8 -o Miniforge3.sh "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh" \
  || curl -fsSL -o Miniforge3.sh "https://mirrors.tuna.tsinghua.edu.cn/github-release/conda-forge/miniforge/LatestRelease/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh" && conda activate && "$HOME/miniforge3/bin/conda" init && mamba install -y -c conda-forge gh git
gh auth login
```
:::

## 1. Clone and Run the One-Line Installer

On shared clusters with small `$HOME` quotas, append `--target /path/to/scratch/scverity-runtime` to store environments and weights on a larger volume:

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity
bash scripts/install.sh --link-bin --pull-assets
export PATH="$HOME/.local/bin:$PATH"   # Add to ~/.bashrc or ~/.zshrc to persist
```

## 2. Configure Your Model API Once & Verify Health

All normalization, differential expression, and QC count models execute locally—**raw count matrices are never uploaded**. Save any OpenAI-compatible API endpoint once (`~/.config/scverity/llm`, `0600` permissions, e.g., DeepSeek `https://api.deepseek.com/v1` + `deepseek-chat`, OpenAI, or local `vLLM`) and run `scverity doctor --strict`:

```bash
scverity init-config -i
scverity doctor --strict
```

Once every runtime and reference check reports `[OK]` (exit code `0`), your installation is ready.

## 3. Run Your First Annotation in 2 Minutes

Annotate the bundled 420-cell human bone-marrow Ensembl-ID dataset and print the cluster summary table:

```bash
scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/quickstart

scverity tui clusters --output ./runs/quickstart
```

Terminal output from `scverity tui clusters --output ./runs/quickstart` (listing cell counts, `confirmed` vs. `unresolved` status, `Cell Ontology` IDs, and top 5 specific markers):

```text
========================================================================================
全部细胞簇演进总表 (共 12 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
6               51  confirmed   myeloid leukocyte (CL:0000766)        SLC2A3, NCF1, LITAF, SLC44A2, ZFP36L1
0               46  confirmed   classical monocyte (CL:0000860)       RNASE2, CSTA, LY86, RAB32, VAMP8
10              41  confirmed   precursor B cell (CL:0000817)         CCDC167, SAE1, ANP32E, IDH2, PHGDH
2               41  confirmed   classical monocyte (CL:0000860)       CD52, CD68, PLP2, CTSH, CD14
8               41  confirmed   erythrocyte (CL:0000232)              GABARAP, ADIPOR1, ATP6V0C, TRIM58, GLUL
11              37  confirmed   precursor B cell (CL:0000817)         NFKBID, NUFIP2, CD81, KLF2, INTS6
4               37  confirmed   erythroid lineage cell (CL:0000764)   RAN, HSF1, EEF1D, ANP32E, NUCKS1
5               37  confirmed   precursor B cell (CL:0000817)         GABARAP, UQCRHL, ATP6V0C, ITGA4, MEF2C
1               33  confirmed   hematopoietic precursor cell (CL:000  ATP5MC2, ZFAS1, VAMP8, EEF1B2, ARHGDIB
9               29  confirmed   erythroid lineage cell (CL:0000764)   RAN, ATP5IF1, SUMO2, SRI, ERH
3               17  confirmed   tissue-resident macrophage (CL:00008  RGS10, CSF1R, PCBD1, CD68, MICOS10
7               10  confirmed   megakaryocyte (CL:0000556)            PDLIM1, SERPINB1, TGFB1, SRGN, CMTM6
========================================================================================
```
