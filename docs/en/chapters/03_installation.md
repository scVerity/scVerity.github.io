# Installation & Reference Files

`scVerity` provides a one-command installation script that builds isolated Python 3.11 and R bioinformatics environments (`anndata`, `scanpy`, `sctransform`, `glmGamPoi`, `edgeR`, `fgsea`, `decontX`, `scDblFinder`, and `xgboost`). Pretrained `scManifold` weights (`scmanifold_full39.pt`), `Cell Ontology` reference files, and public benchmark `.h5ad` cohorts are hosted on Hugging Face at [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets).

## 1. One-Command Deployment via `gh`

A Linux (`x86_64` / `aarch64`) or macOS (Apple Silicon / Intel) machine with `>= 32 GB` RAM and `>= 25 GB` free disk space is recommended (install [`gh`](https://cli.github.com/) and [Miniforge](https://github.com/conda-forge/miniforge) / `mamba` / `conda` beforehand; an NVIDIA GPU automatically accelerates manifold projection, while CPU-only hosts run seamlessly in FP32):

::::{tab-set}

:::{tab-item} GitHub CLI (gh)
```bash
gh repo clone HorizonGazer/scVerity
cd scVerity

# Build Python / R environments, symlink scverity into ~/.local/bin, and pull core reference files
bash scripts/install.sh --link-bin --pull-assets
```
:::

:::{tab-item} git clone
```bash
git clone https://github.com/HorizonGazer/scVerity.git
cd scVerity

# Optional: store environments and Hugging Face assets on a dedicated data volume
export SCVERITY_DATA_ROOT=/path/to/scverity-runtime

bash scripts/install.sh --link-bin --pull-assets
```
:::

::::

## 2. Download Datasets and Pretrained Weights from Hugging Face

`--pull-assets` downloads the core `scManifold` checkpoint (`models/manifold/scmanifold_full39.pt`), `cl.obo`, the curated `KG407` marker database, and quickstart `.h5ad` samples (`data/sample-h5ad/`). To download the human pancreatic islet dataset (`baron`) for the next chapter or all 9 benchmark cohorts:

::::{tab-set}

:::{tab-item} Hugging Face Hub
```bash
# Download the pancreatic islet tutorial cohort (baron)
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron

# Or download all 9 public benchmark cohorts (~5.3 GB)
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --include-cohorts
```
:::

:::{tab-item} Mirror Endpoint
```bash
# scVerity automatically falls back to hf-mirror.com when direct access is unavailable
HF_ENDPOINT=https://hf-mirror.com scverity assets pull \
  --hf-repo HorizonGazer/scVerity-assets \
  --cohort baron
```
:::

:::{tab-item} Local Shared Directory
```bash
scverity assets link /path/to/shared/scverity-assets
scverity assets status
```
:::

::::

## 3. Configure Model Endpoint and Verify Setup

All statistical tests, batch integration guards, and quality-control models run locally in Python and R. Configure an OpenAI-compatible Chat Completions endpoint for evidence synthesis across Stages 1–3 (either a full `/v1/chat/completions` URL or a `/v1` base URL is accepted):

```bash
export SCVERITY_LLM_ENDPOINT="https://api.example.com/v1/chat/completions"
export SCVERITY_LLM_MODEL="DeepSeek-V4.1-Flash"
export OPENAI_API_KEY="<YOUR_API_KEY>"

# Optional: generate a reusable config directory (annotate and delm also auto-read the env vars above)
scverity init-config --output-dir ./configs/llm

# Verify Python, R packages, compute device, and reference files
scverity doctor --strict
```

Expected output from a healthy installation:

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

Once every item reports `[OK]`, proceed to the non-interactive or interactive annotation tutorials.
