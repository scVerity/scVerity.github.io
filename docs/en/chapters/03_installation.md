# 3. Installation & Data Preparation

The `scVerity` CLI is distributed via Git, while pretrained manifold weights (`P0 Provider V3`), `Cell Ontology` (`cl.obo`), `KG407` markers, and tutorial cohorts are hosted on Hugging Face ([Figure 3.1](#fig-en-ch03-runtime)).

```{figure} ../_static/figures/runtime-environment-en.svg
:name: fig-en-ch03-runtime
:width: 98%
:align: center

**Figure 3.1 · Runtime Environments and Asset Layout**: `scverity` coordinates an isolated Python 3.11 environment (`agent`) and an R 4.3 / PyTorch environment (`bio / provider`).
```

## 3.1 Install Python and R Environments

A Linux (`x86_64`) or macOS machine with `>= 32 GB` RAM and `>= 25 GB` free disk space is recommended (an NVIDIA GPU is optional and accelerates `> 100k`-cell cohorts):

```bash
git clone https://github.com/HorizonGazer/scVerity.git
cd scVerity

# Optional: place environments and asset caches on a data volume
export SCVERITY_RUNTIME_HOME=/path/to/large_disk/scverity-runtime

# Build Python 3.11 + R 4.3 environments, link binary, and pull core assets
bash scripts/install.sh --link-bin --pull-assets
```

## 3.2 Pull or Link Model Assets and Example Cohort

::::{tab-set}

:::{tab-item} Pull from Hugging Face
```bash
# Pull core assets (p0_geodesic_full39.pt + KG407 + cl.obo) and the Baron islet cohort
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron
```
:::

:::{tab-item} Pull via Mirror
```bash
HF_ENDPOINT=https://hf-mirror.com scverity assets pull   --hf-repo HorizonGazer/scVerity-assets   --cohort baron
```
:::

:::{tab-item} Symlink Shared Directory
```bash
scverity assets link /path/to/shared/scverity-assets
scverity assets status
```
:::

::::

## 3.3 Configure Reasoning Endpoint and Verify Setup

All numerical statistics run locally in Python/R; any OpenAI-compatible API endpoint can be configured for schema-constrained reasoning:

```bash
export SCVERITY_LLM_BASE_URL="https://api.example.com/v1"
export SCVERITY_LLM_MODEL="DeepSeek-V4.1-Flash"
export OPENAI_API_KEY="<YOUR_API_KEY>"

scverity init-config   --output-dir ./configs/llm   --base-url "${SCVERITY_LLM_BASE_URL}"   --model "${SCVERITY_LLM_MODEL}"

scverity doctor --strict
```

Once `scverity doctor --strict` reports `OK`, proceed to Chapter 4 to run the complete pipeline end-to-end.
