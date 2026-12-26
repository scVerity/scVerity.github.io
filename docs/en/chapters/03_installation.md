# Step-by-Step Installation & Setup

This guide walks through installing and configuring `scVerity` from scratch on either a **remote Linux compute server** (headless, without `sudo` root privileges) or a **macOS / Linux workstation**.

At least `32 GB` of RAM and `25 GB` of free disk space are recommended (an NVIDIA GPU automatically enables CUDA-accelerated manifold projection, while CPU-only servers and laptops run automatically in FP32 CPU mode).

---

## 1. Prerequisites (`conda` / `mamba` and GitHub CLI `gh`)

Check whether `conda` (or `mamba`) and `gh` are already available in your terminal:

```bash
conda --version
gh --version
```

- If both commands print a version and `gh auth status` shows you are logged into GitHub, skip directly to **Section 2**.
- On a fresh Linux server or workstation without `conda` or `gh`, install both into your user directory without `sudo`:

### 1.1 Install Miniforge (`conda` + `mamba`)

```bash
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"

# Initialize conda for future shells (use `conda init zsh` on macOS default Terminal)
conda init bash
```

### 1.2 Install and Authenticate GitHub CLI (`gh`)

```bash
mamba install -y -c conda-forge gh
gh auth login
```

```{admonition} Authenticating gh on a headless remote Linux server (no desktop browser)
:class: tip

When prompted by `gh auth login`:
1. `What account do you want to log into?` → **`GitHub.com`**
2. `What is your preferred protocol for Git operations?` → **`HTTPS`**
3. `Authenticate Git with your GitHub credentials?` → **`Y`**
4. `How would you like to authenticate GitHub CLI?` → Choose either option:
   - **One-time device code**: select `Login with a web browser`, then open `https://github.com/login/device` on any phone or laptop browser and enter the 8-character code printed in your server terminal;
   - **Personal Access Token**: select `Paste an authentication token` and paste a GitHub token (`Settings → Developer settings → Personal access tokens`) with `repo` scope.
```

---

## 2. Clone Repository and Build Python / R Environments

`scripts/install.sh` creates isolated Python 3.11 and R 4.4 bioinformatics environments (`anndata`, `scanpy`, `sctransform`, `glmGamPoi`, `edgeR`, `fgsea`, `decontX`, `scDblFinder`, and `xgboost`) without modifying system packages, and downloads the pretrained `scManifold` reference weights and `Cell Ontology` files from Hugging Face ([`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets)):

::::{tab-set}

:::{tab-item} Standard Install (Default Directory)
```bash
gh repo clone HorizonGazer/scVerity
cd scVerity

# Build Python / R environments, symlink ~/.local/bin/scverity, and pull core reference files
bash scripts/install.sh --link-bin --pull-assets
```
:::

:::{tab-item} Shared Linux Server with Limited $HOME Quota
On university or institutional clusters where `/home` has a small quota, use `--target` to place the Conda/R environments and reference files (~10–15 GB) on a larger data volume:

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity

bash scripts/install.sh \
  --target /path/to/large_disk/scverity-runtime \
  --link-bin \
  --pull-assets
```
:::

::::

Add `~/.local/bin` to your `PATH` so `scverity` can be run from any working directory:

```bash
# Linux server (bash):
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc
source ~/.bashrc

# macOS default shell (zsh):
# echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.zshrc && source ~/.zshrc
```

---

## 3. Download the Tutorial Dataset or Link Shared Reference Files

`--pull-assets` downloads the core `scManifold` checkpoint (`scmanifold_full39.pt`), `cl.obo`, the curated marker database, and small quickstart `.h5ad` files (if direct access to `huggingface.co` is blocked on your server, `scVerity` automatically falls back to `https://hf-mirror.com` without extra proxy settings).

To run the three canonical end-to-end case studies in this tutorial (Baron pancreatic islets, articular meniscus, and adult human heart), pull all three cohorts or just the quickstart islet dataset:

::::{tab-set}

:::{tab-item} Pull All Three Canonical Case Datasets (Recommended)
```bash
scverity assets pull --hf-repo HorizonGazer/scVerity-assets \
  --cohort baron --cohort meniscus --cohort heart
```
:::

:::{tab-item} Pull Quickstart Case Only (baron)
```bash
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron
```
:::

:::{tab-item} Link Existing Shared Directory
If a shared lab volume already holds `scVerity-assets`, link it directly instead of downloading again:

```bash
scverity assets link /path/to/shared/scverity-assets
scverity assets status
```
:::

::::

---

## 4. Configure Model API Endpoint Once and Verify Setup

All count normalization, batch integration checks, differential expression, and QC models run locally in Python and R—**raw expression matrices are never uploaded to external servers**. An OpenAI-compatible Chat Completions API is used only to synthesize local statistical summaries across Stages 1–3.

Any OpenAI-compatible provider is supported (such as **DeepSeek**, **OpenAI**, or an institutional / local **`vLLM`** server).

### 4.1 Save Your API Configuration Once

Running `scverity init-config` stores your configuration under `~/.config/scverity/llm` with `0600` user-only permissions, so **future SSH logins and working directories use it automatically without re-exporting environment variables**:

::::{tab-set}

:::{tab-item} Interactive Terminal Setup (Recommended)
```bash
scverity init-config -i
```
Enter the three values when prompted:
- **DeepSeek official API example**:
  - Endpoint URL: `https://api.deepseek.com/v1`
  - Model name: `deepseek-chat`
  - API Key: paste your DeepSeek key (input is hidden)
- **OpenAI official API example**:
  - Endpoint URL: `https://api.openai.com/v1`
  - Model name: `gpt-4.1-mini` (or `gpt-4o`)
  - API Key: paste your OpenAI key
- **Custom gateway or local `vLLM` server**:
  - Provide your gateway's `https://<host>/v1` URL, model name, and key.
:::

:::{tab-item} Non-Interactive Setup (Scripts)
```bash
export SCVERITY_LLM_ENDPOINT="https://api.deepseek.com/v1"
export SCVERITY_LLM_MODEL="deepseek-chat"
export OPENAI_API_KEY="<YOUR_API_KEY>"

# Save persistently to ~/.config/scverity/llm
scverity init-config
```
:::

::::

### 4.2 Run Environment Health Check

Verify that Python, R bioinformatics packages, compute device, and reference files all report `[OK]`:

```bash
scverity doctor --strict
```

```text
scVerity runtime check (data_root: /path/to/scVerity/.scverity-runtime)
  [Python 3.11.18] OK | Provider device: CUDA
  [R runtime]   OK (.../environments/managed/r-runtime/bin/Rscript)
  [External assets]
    - cl_obo            [OK      ] .../models/manifold/cl.obo
    - provider_v3       [OK      ] .../models/manifold/scmanifold_full39.pt
    - provider_genes    [OK      ] .../models/manifold/gene_order.tsv
    - kg407             [OK      ] .../data/reference/kg-curated-407/receipt.json
    - msigdb_hallmark   [OK      ] .../data/reference/gene-sets/msigdb_v2026.1_h.all.v2026.1.Hs.symbols.gmt
    - sample_h5ad       [OK      ] .../data/sample-h5ad
    - cohort_h5ad       [OK      ] .../data/cohorts
```

---

## 5. Input `.h5ad` Checklist for Your Own Data

Before running `scVerity` on your own dataset, check three items:

1. **Raw non-negative integer UMI / read counts**: stored in `adata.X`, `adata.raw.X`, or any `adata.layers[...]` slot (such as `layers["counts"]`); `scVerity` locates the raw count matrix automatically.
2. **Human gene identifiers**: standard **HGNC gene symbols** (`CD3D`, `INS`) or **Ensembl IDs** (`ENSG00000167286`, converted automatically) in `adata.var_names` or an `adata.var` column.
3. **Single-sample or multi-donor cohorts**: donor, sample, or batch columns in `adata.obs` are detected automatically for donor-paired differential statistics; single-sample datasets also run directly.

Once `scverity doctor --strict` succeeds, continue to the human pancreatic islet tutorial.
