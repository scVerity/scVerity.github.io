# Multi-Platform From-Scratch Deployment Guide (Windows WSL2 / CPU-Only / macOS / Headless Linux)

This chapter is **completely separate from the biological case studies**. It provides zero-assumption installation instructions across operating systems and hardware profiles, verified against a **real clean-room from-scratch build (`env -i`, zero pre-existing environment variables, `CUDA_VISIBLE_DEVICES=""` CPU-only mode) and end-to-end `scverity annotate` smoke execution**.

---

## 1. Device & Operating System Compatibility Matrix

`scVerity` combines Python 3.11 (`anndata`, `scanpy`, `igraph`, `leidenalg`, `torch`) with POSIX R 4.4 / Bioconductor statistical packages (`sctransform`, `glmGamPoi`, `edgeR`, `fgsea`, `decontX`, `scDblFinder`). Use the row matching your machine:

| Hardware / OS Profile | Supported Deployment Path | Works Without an NVIDIA GPU? | Recommended RAM & Disk | Important Notes |
| :--- | :--- | :---: | :--- | :--- |
| **Windows 10 / 11 Desktop or Laptop** | **Run inside WSL2 (Ubuntu 22.04 / 24.04)**<br>(Native `cmd.exe`, PowerShell, and Git Bash are rejected upfront with clear guidance) | **Yes** (runs FP32 `scManifold` on CPU automatically) | `>= 16 GB` WSL2 RAM (`32 GB` recommended for `>30k` cells); `>= 20 GB` free disk | **Clone and run inside your native WSL2 Linux home directory (`~/scVerity`)**, not `/mnt/c/Users/...` or paths containing spaces (if cloned under `/mnt/c/` or a spaced path, `install.sh` automatically relocates `.scverity-runtime` to `~/.local/share/scverity-runtime`). |
| **CPU-Only Linux Server, Cloud VM, or Laptop (No GPU)** | Native execution with `--no-gpu-provider` (skips the 2.5 GB CUDA environment download) | **Yes** (uses CPU PyTorch FP32/FP64 manifold inference with `<= 2048`-cell slabs to keep peak RAM low) | `>= 16–32 GB` RAM; `>= 15 GB` disk | No extra runtime flags needed; prefix `CUDA_VISIBLE_DEVICES=""` if a broken `nvidia-smi` stub exists on the host. |
| **macOS (Apple Silicon M1–M4 `arm64` & Intel `x86_64`)** | Native execution (selects `arm64` vs. Intel `x86_64` PyTorch wheels automatically and builds `decontX` inside an isolated R library) | **Yes** (runs exact multi-core CPU FP32/FP64 inference because hyperbolic Lorentz geodesic layers require `float64` + sparse CSR ops) | `>= 16–32 GB` unified memory; `>= 18 GB` disk | Strictly isolates `R_LIBS_USER` from `~/Library/R` and disables unsafe R `fork` workers on macOS. |
| **Headless Linux Compute Server with NVIDIA GPU (No `sudo`)** | Native execution (supports both Ampere+ A100/RTX 30/40 `bfloat16` and pre-Ampere V100/T4/RTX 20 `float32`, plus multi-GPU `CUDA_VISIBLE_DEVICES=0,1`) | Uses CUDA automatically when available | `>= 32 GB` RAM; `>= 25 GB` disk | On shared clusters with tight `$HOME` quotas, pass `--target /path/to/large_disk/scverity-runtime` (path without spaces). |

---

## 2. Step 1: Prepare Base Prerequisites by Platform (`conda`/`mamba` & `gh`)

Select the tab matching your machine:

::::{tab-set}

:::{tab-item} Windows 10 / 11 (WSL2 Ubuntu Setup From Zero)
**1. Install WSL2 Ubuntu 24.04**  
Open **Windows PowerShell as Administrator** and run:

```powershell
wsl --install -d Ubuntu-24.04
```

(Reboot if prompted, then launch **Ubuntu 24.04** from the Start menu and create your Linux username/password.)

**2. (Recommended) Configure WSL2 Memory Limit**  
By default, Windows caps WSL2 at 50% of host RAM. On a 32 GB Windows machine, grant WSL2 24 GB in PowerShell:

```powershell
@"
[wsl2]
memory=24GB
swap=8GB
"@ | Set-Content -Encoding UTF8 "$env:USERPROFILE\.wslconfig"
wsl --shutdown
```

Reopen the **Ubuntu 24.04** terminal, install basic build tools, and install Miniforge + GitHub CLI `gh` inside your Linux home `~`:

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

:::{tab-item} Headless Linux Server (No sudo / No Browser)
Install Miniforge (`conda` + `mamba` 2.x) and `gh` directly in user space without root privileges:

```bash
conda --version && gh --version  # Skip to Section 3 if both already print versions

curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init bash
mamba install -y -c conda-forge gh
```
:::

:::{tab-item} macOS (Apple Silicon M1–M4 / Intel)
In macOS Terminal (`zsh`):

```bash
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-$(uname -m).sh"
bash "Miniforge3-MacOSX-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init zsh
mamba install -y -c conda-forge gh
```
:::

::::

### Authenticate GitHub CLI (`gh auth login`)

```bash
gh auth login
```

Select **`GitHub.com`** $\to$ **`HTTPS`** $\to$ **`Y`**, then either use the 8-character device code at `https://github.com/login/device` from any phone/laptop browser or paste a Personal Access Token (`repo` scope).

---

## 3. Step 2: Build Isolated Python / R Environments & Pull Reference Assets

`scripts/install.sh` works across `mamba 2.x`, `conda`, and `micromamba`, builds isolated Python 3.11 and R 4.4 environments, and downloads `scmanifold_full39.pt`, `cl.obo`, `gene_order.tsv`, `class_labels.tsv`, curated markers, MSigDB gene sets, and bundled 420-cell smoke-test `.h5ad` files from [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets) (automatically falling back to `https://hf-mirror.com` if `huggingface.co` is blocked):

::::{tab-set}

:::{tab-item} CPU-Only Machine / Windows WSL2 / macOS
Pass `--no-gpu-provider` to skip the 2.5 GB CUDA environment and bind CPU PyTorch automatically:

```bash
cd ~
gh repo clone HorizonGazer/scVerity
cd scVerity

bash scripts/install.sh --no-gpu-provider --link-bin --pull-assets
```
:::

:::{tab-item} Linux Workstation or Cluster Node with NVIDIA GPU
```bash
gh repo clone HorizonGazer/scVerity
cd scVerity

# Default runtime directory (.scverity-runtime):
bash scripts/install.sh --link-bin --pull-assets

# Or place environments & assets (~12 GB) on a large scratch/data volume (path without spaces):
# bash scripts/install.sh --target /data/your_lab/scverity-runtime --link-bin --pull-assets
```
:::

::::

Add `~/.local/bin` to `PATH`:

```bash
# Linux / Windows WSL2 (bash):
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc && source ~/.bashrc

# macOS (zsh):
# echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.zshrc && source ~/.zshrc
```

---

## 4. Step 3: Save Your Model API Endpoint Once

All count normalization, batch integration, differential expression, and QC models run locally in Python and R—**raw count matrices are never uploaded**. Configure any OpenAI-compatible Chat Completions endpoint (DeepSeek, OpenAI, or local `vLLM`) once into `~/.config/scverity/llm` (`0600` user-only permissions):

```bash
scverity init-config -i
```

---

## 5. Step 4: Strict Health Check & Clean-Room CPU-Only Smoke Verification

Before running on research cohorts, execute these two commands to verify your installation end-to-end:

### 5.1 Run `scverity doctor --strict`

```bash
scverity doctor --strict
```

Verbatim output from a **clean-room fresh build (`env -i`, zero inherited env vars, `CUDA_VISIBLE_DEVICES=""` CPU-only mode; `Fresh install.sh completed in 405.52s`)**:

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

### 5.2 Run a Full End-to-End CPU Smoke Test on the Bundled 420-Cell Ensembl Cohort (~2 min on CPU)

`--pull-assets` includes `quickstart_cohort_B_ensembl.h5ad` (420 cells × 6,000 Ensembl IDs with custom `subject_no` donor column), exercising Stage 0 Ensembl-to-HGNC mapping, CPU FP32 `scManifold` projection, R `SCTransform v2` / `edgeR` / `fgsea` / `DecontX` / `scDblFinder`, and LLM API connectivity:

```bash
scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --cluster-workers 4 \
  --output ./runs/smoke-test

scverity tui clusters --output ./runs/smoke-test
scverity tui trajectory --output ./runs/smoke-test
```

> **Verified Clean-Room CPU-Only Receipt**: Executed in the freshly built clean-room environment with `CUDA_VISIBLE_DEVICES=""` (`provider/command.json` verified `--device cpu --batch-size 1024`), `CPU-only annotate completed in 117.18s` (`12 → 12` clusters, `420 / 420` cells retained, `0` dual-path discrepancies, `11/11` `HTTP 200` requests across `29` trajectory steps).

### 5.3 Pull the Three Canonical Case Datasets (Optional)

To reproduce the three canonical case studies in Part III locally:

```bash
scverity assets pull --hf-repo HorizonGazer/scVerity-assets \
  --cohort baron --cohort meniscus --cohort heart
```
