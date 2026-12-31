# Installation & Quickstart

Run `scripts/install.sh` on Linux servers, macOS, or Windows WSL2 (Ubuntu) to detect available GPU/CPU hardware (automatically configuring multi-core CPU inference when no NVIDIA GPU is present), create isolated Python 3.11 and R 4.4 environments, and download pretrained reference weights and Cell Ontology resources.

:::{dropdown} Need Conda/Mamba or GitHub CLI (gh) first? Expand user-space bootstrap commands
No `sudo` privileges are required:

```bash
curl -fsSL --connect-timeout 8 -o Miniforge3.sh "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh" \
  || curl -fsSL -o Miniforge3.sh "https://mirrors.tuna.tsinghua.edu.cn/github-release/conda-forge/miniforge/LatestRelease/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh" && conda activate && "$HOME/miniforge3/bin/conda" init && mamba install -y -c conda-forge gh git
gh auth login
```
:::

## 1. Install Runtime Environments and Reference Assets

Clone the [`HorizonGazer/scVerity`](https://github.com/HorizonGazer/scVerity) repository and execute the installer. On shared HPC systems with small `$HOME` quotas, append `--target /path/to/scratch/scverity-runtime` to place environments and weights on a scratch or data volume:

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity
bash scripts/install.sh --link-bin --pull-assets
export PATH="$HOME/.local/bin:$PATH"   # Add to ~/.bashrc or ~/.zshrc to persist
```

## 2. Configure an LLM Endpoint and Check Environment Health

Normalization, differential expression, and cell-level QC models all run locally—raw single-cell count matrices are never sent over the network. Configure any OpenAI-compatible API endpoint once with `scverity init-config -i` (saved under `~/.config/scverity/llm` with `0600` permissions; supports DeepSeek `https://api.deepseek.com/v1` + `deepseek-chat`, OpenAI, or a self-hosted vLLM server), then verify the installation with `scverity doctor --strict`:

```bash
scverity init-config -i
scverity doctor --strict
```

When all runtime and asset checks print `[OK]` and exit with status 0, setup is complete.

## 3. Run the Bundled Sample Dataset

Annotate the bundled 420-cell human bone-marrow dataset (indexed by Ensembl gene IDs) and inspect the cluster summary table:

```bash
scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/quickstart

scverity tui clusters --output ./runs/quickstart
```

`scverity tui clusters --output ./runs/quickstart` prints the per-cluster cell counts, confirmation status (`confirmed` vs. `unresolved`), canonical Cell Ontology labels and IDs, and the top 5 COSG-ranked specific marker genes computed on raw counts (note: the top title line in captured CLI tables reflects the default bilingual banner):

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
