# Installation & Reference Files

`scVerity` provides an installation script that builds isolated Python 3.11 and R 4.3 environments (including `anndata`, `scanpy`, `sctransform`, `edgeR`, `fgsea`, `celda::decontX`, `scDblFinder`, and `UCell`). Pretrained manifold reference weights and `Cell Ontology` files are hosted on Hugging Face.

## 1. Install Python and R Environments

A Linux (`x86_64`) or macOS machine with `>= 32 GB` RAM and `>= 25 GB` free disk space is recommended (an NVIDIA GPU is optional and speeds up manifold projection on `> 100k`-cell datasets):

```bash
git clone https://github.com/HorizonGazer/scVerity.git
cd scVerity

# Optional: store environments and reference files on a dedicated data volume
export SCVERITY_RUNTIME_HOME=/path/to/scverity-runtime

# Build Python / R environments, add scverity to PATH, and download core reference files
bash scripts/install.sh --link-bin --pull-assets
```

## 2. Download Reference Weights and Tutorial Dataset

Download the human pancreatic islet dataset (`baron`) used in the next tutorial:

::::{tab-set}

:::{tab-item} Hugging Face Hub
```bash
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron
```
:::

:::{tab-item} Mirror Endpoint
```bash
HF_ENDPOINT=https://hf-mirror.com scverity assets pull   --hf-repo HorizonGazer/scVerity-assets   --cohort baron
```
:::

:::{tab-item} Local Shared Directory
```bash
scverity assets link /path/to/shared/scverity-assets
scverity assets status
```
:::

::::

## 3. Configure Model Endpoint and Check Environment

All statistical tests run locally in Python and R; configure an OpenAI-compatible Chat Completions endpoint for structured evidence synthesis across Stages 1–3:

```bash
export SCVERITY_LLM_BASE_URL="https://api.example.com/v1"
export SCVERITY_LLM_MODEL="DeepSeek-V4.1-Flash"
export OPENAI_API_KEY="<YOUR_API_KEY>"

scverity init-config   --output-dir ./configs/llm   --base-url "${SCVERITY_LLM_BASE_URL}"   --model "${SCVERITY_LLM_MODEL}"

# Check Python, R packages, and reference files
scverity doctor --strict
```

Once `scverity doctor --strict` reports all checks passing, continue to the human pancreatic islet tutorial.
