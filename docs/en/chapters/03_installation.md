# Installation & Setup

`scVerity` runs Python 3.11 (`scanpy`, `igraph`, `leidenalg`, `torch`) alongside R 4.4 / Bioconductor packages (`sctransform`, `edgeR`, `fgsea`, `decontX`, `scDblFinder`). The installer creates isolated environments so your existing Python and R libraries remain untouched.

## 1. Platform & Hardware Guide

An NVIDIA GPU is optional—machines without a GPU automatically run `scManifold` in multi-core CPU mode:

| Platform / Hardware | Recommended Setup | Memory & Disk | Notes |
| :--- | :--- | :--- | :--- |
| **Windows 10 / 11** | Run inside **WSL2 (Ubuntu 22.04 / 24.04)** | `>= 16 GB` WSL2 RAM; `>= 20 GB` disk | Clone inside your native WSL2 home directory (`~/scVerity`), avoiding `/mnt/c/` or paths with spaces. |
| **CPU-Only Laptop or Server** | Pass `--no-gpu-provider` (skips 2.5 GB CUDA packages) | `>= 16–32 GB` RAM; `>= 15 GB` disk | Runs automatically on CPU with no extra runtime flags. |
| **macOS (Apple Silicon & Intel)** | Native Terminal with `--no-gpu-provider` | `>= 16–32 GB` RAM; `>= 18 GB` disk | Isolates R libraries cleanly from `~/Library/R`. |
| **Linux Server with NVIDIA GPU** | Native shell (no `sudo` required) | `>= 32 GB` RAM; `>= 25 GB` disk | Use `--target /path/to/scratch/scverity-runtime` if `$HOME` quota is small. |

---

## 2. Install Conda/Mamba and GitHub CLI

Skip to **Section 3** if `conda` (or `mamba`) and `gh` are already available:

::::{tab-set}

:::{tab-item} Windows 10 / 11 (WSL2)
**Step 1**: Open PowerShell as Administrator and install WSL2 Ubuntu (reboot if prompted):

```powershell
wsl --install -d Ubuntu-24.04
```

*Optional*: Grant WSL2 24 GB RAM on a 32 GB Windows machine:

```powershell
"[wsl2]`nmemory=24GB`nswap=8GB" | Set-Content -Encoding UTF8 "$env:USERPROFILE\.wslconfig"
wsl --shutdown
```

**Step 2**: Open **Ubuntu 24.04** and install build tools + Miniforge:

```bash
sudo apt-get update && sudo apt-get install -y curl git ca-certificates build-essential
cd ~
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
bash Miniforge3-Linux-x86_64.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init bash
mamba install -y -c conda-forge gh
```
:::

:::{tab-item} Headless Linux (No sudo)
```bash
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init bash
mamba install -y -c conda-forge gh
```
:::

:::{tab-item} macOS
```bash
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-$(uname -m).sh"
bash "Miniforge3-MacOSX-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init zsh
mamba install -y -c conda-forge gh
```
:::

::::

Authenticate GitHub CLI (`gh auth login`, using either the 8-digit browser device code or a Personal Access Token):

```bash
gh auth login
```

---

## 3. Install `scVerity` and Reference Models

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity

# CPU-only machines / Windows WSL2 / macOS:
bash scripts/install.sh --no-gpu-provider --link-bin --pull-assets

# Linux servers with an NVIDIA GPU (omit --no-gpu-provider; add --target <dir> for scratch disks):
# bash scripts/install.sh --link-bin --pull-assets
```

Add `~/.local/bin` to `PATH`:

```bash
# Linux / WSL2 (bash)
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc && source ~/.bashrc

# macOS (zsh)
# echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.zshrc && source ~/.zshrc
```

---

## 4. Configure Your Model API Endpoint Once

All count normalization, differential statistics, and QC models run locally—**raw count matrices are never uploaded**. Configure any OpenAI-compatible API endpoint (DeepSeek, OpenAI, or local `vLLM`) once:

```bash
scverity init-config -i
```

---

## 5. Verify Installation with a 2-Minute Test Run

Check your Python/R runtime and downloaded reference files:

```bash
scverity doctor --strict
```

Expected output (CPU environment):

```text
scVerity runtime check (data_root: ~/scVerity/.scverity-runtime)
  [Python 3.11.18] OK | Provider device: CPU
  [R runtime]   OK (~/scVerity/.scverity-runtime/environments/managed/r-runtime/bin/Rscript)
  [External assets]
    - cl_obo            [OK      ] ~/scVerity/.scverity-runtime/models/manifold/cl.obo
    - provider_v3       [OK      ] ~/scVerity/.scverity-runtime/models/manifold/scmanifold_full39.pt
    - provider_genes    [OK      ] ~/scVerity/.scverity-runtime/models/manifold/gene_order.tsv
    - provider_classes  [OK      ] ~/scVerity/.scverity-runtime/models/manifold/class_labels.tsv
    - kg407             [OK      ] ~/scVerity/.scverity-runtime/data/reference/kg-curated-407/receipt.json
    - msigdb_hallmark   [OK      ] ~/scVerity/.scverity-runtime/data/reference/gene-sets/msigdb_v2026.1_h.all.v2026.1.Hs.symbols.gmt
    - sample_h5ad       [OK      ] ~/scVerity/.scverity-runtime/data/sample-h5ad
    - cohort_h5ad       [OPTIONAL] data/cohorts/
```

Run a quick 2-minute end-to-end test on the bundled 420-cell bone-marrow sample:

```bash
scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --cluster-workers 4 \
  --output ./runs/smoke-test

scverity tui clusters --output ./runs/smoke-test
```

To download the three case-tutorial datasets locally:

```bash
scverity assets pull --hf-repo HorizonGazer/scVerity-assets \
  --cohort baron --cohort meniscus --cohort heart
```
