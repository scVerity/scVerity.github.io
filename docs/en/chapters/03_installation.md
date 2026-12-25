# Chapter 3 · Installation, External Asset Mounting, and LLM Configuration

`scVerity` decouples its lightweight Git CLI codebase from heavy pretrained weights and knowledge indices: the repository contains pure code and reproducible environment manifests, whereas the pretrained geodesic manifold checkpoint (`P0 Provider V3`), `Cell Ontology` (`cl.obo`), `KG407` marker database, and benchmark cohorts are distributed via Hugging Face ([Figure 3.1](#fig-en-ch03-runtime)).

```{figure} ../_static/figures/runtime-environment-en.svg
:name: fig-en-ch03-runtime
:width: 98%
:align: center

**Figure 3.1 · Isolated Runtime Environments and Hugging Face Asset Topology**: The unified `scverity` CLI coordinates an isolated Python 3.11 orchestration environment (`agent`) and an R 4.3 biostatistics / PyTorch manifold environment (`bio / provider`), mounting external checkpoints and ontologies via on-demand pull or zero-copy symlinks.
```

---

## 3.1 System & Hardware Recommendations

| Resource | Baseline (`< 50,000` cells) | Recommended (`100k – 400k` cell atlases) |
| :--- | :--- | :--- |
| **Operating System** | Linux (`x86_64`) or macOS (`arm64` / `x86_64`) | Linux (`x86_64`, Ubuntu 20.04+ / Rocky 8+) |
| **CPU & Memory** | 8 CPU cores · 32 GB RAM | 16–32 CPU cores · 64–128 GB RAM |
| **GPU Acceleration** | Optional (`Provider V3` supports CPU inference) | NVIDIA GPU (`>= 8 GB` VRAM; sub-minute 100k-cell manifold forward pass) |
| **Disk Space** | `>= 25 GB` free space | `>= 50 GB` SSD (configurable via `SCVERITY_RUNTIME_HOME`) |

---

## 3.2 One-Command Python & R Environment Installation

Clone the repository and run `scripts/install.sh` to build the isolated Python 3.11 and R 4.3 (`sctransform`, `edgeR`, `fgsea`, `celda::decontX`, `scDblFinder`, `UCell`) environments and link the `scverity` executable:

```bash
# 1. Clone the CLI repository
git clone https://github.com/HorizonGazer/scVerity.git
cd scVerity

# (Optional) Redirect runtime environments and caches to a high-capacity data volume
export SCVERITY_RUNTIME_HOME=/path/to/large_disk/scverity-runtime

# 2. Build isolated Python/R environments, link binary, and pull core model/ontology assets
bash scripts/install.sh --link-bin --pull-assets
```

---

## 3.3 Pull or Link Pretrained Manifold Weights & Tutorial Cohorts

::::{tab-set}

:::{tab-item} Option A: Pull from Hugging Face Hub
```bash
# Pull core runtime assets (p0_geodesic_full39.pt + KG407 + cl.obo)
scverity assets pull --hf-repo HorizonGazer/scVerity-assets

# Pull the human pancreatic islet benchmark cohort (baron) used in Chapters 4–5
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron
```
:::

:::{tab-item} Option B: Pull via HF Mirror Endpoint
```bash
HF_ENDPOINT=https://hf-mirror.com scverity assets pull   --hf-repo HorizonGazer/scVerity-assets   --cohort baron
```
:::

:::{tab-item} Option C: Zero-Copy Link to Shared Cluster Storage
```bash
scverity assets link /path/to/shared/scverity-assets
scverity assets status
```
:::

::::

---

## 3.4 Configure Schema-Constrained LLM Endpoint & Run `doctor`

All numerical statistics in Stages 1–3 are computed deterministically by local Python/R tools; any OpenAI-compatible Chat Completions endpoint can serve as the structured reasoning backend:

```bash
export SCVERITY_LLM_BASE_URL="https://api.example.com/v1"
export SCVERITY_LLM_MODEL="DeepSeek-V4.1-Flash"
export OPENAI_API_KEY="<YOUR_API_KEY>"

# Initialize Stage 1/2/3 config files bound to the active Cell Ontology release
scverity init-config   --output-dir ./configs/llm   --base-url "${SCVERITY_LLM_BASE_URL}"   --model "${SCVERITY_LLM_MODEL}"

# Verify Python, R biostatistics packages, Provider V3 SHA-256, and cl.obo
scverity doctor --strict
```
