# 安装与参考数据准备

`scVerity` 通过安装脚本在本地自动创建隔离的 Python 3.11 与 R 生信运行环境（包含 `anndata`、`scanpy`、`sctransform`、`glmGamPoi`、`edgeR`、`fgsea`、`decontX`、`scDblFinder` 与 `xgboost`），大型预训练流形参考权重（`scmanifold_full39.pt`）、`Cell Ontology` 本体与公开基准 `.h5ad` 数据集统一托管在 Hugging Face [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets)。

## 1. 使用 `gh` 一键部署运行环境

建议在 Linux (`x86_64` / `aarch64`) 或 macOS（Apple Silicon / Intel）上预留 `>= 32 GB` 内存与 `>= 25 GB` 磁盘空间（需预先安装 [`gh`](https://cli.github.com/) 与 [Miniforge](https://github.com/conda-forge/miniforge) / `mamba` / `conda`；有 NVIDIA GPU 时自动启用 CUDA 加速流形投影，无 GPU 时自动使用 CPU FP32 推理）：

::::{tab-set}

:::{tab-item} 使用 GitHub CLI (gh)
```bash
gh repo clone HorizonGazer/scVerity
cd scVerity

# 自动构建 Python / R 运行环境、软链 scverity 至 ~/.local/bin 并拉取核心模型与参考库
bash scripts/install.sh --link-bin --pull-assets
```
:::

:::{tab-item} 使用 git clone
```bash
git clone https://github.com/HorizonGazer/scVerity.git
cd scVerity

# 可选：指定大容量数据盘存放运行环境与 Hugging Face 资产
export SCVERITY_DATA_ROOT=/path/to/scverity-runtime

bash scripts/install.sh --link-bin --pull-assets
```
:::

::::

## 2. 从 Hugging Face 获取数据集与参考权重

`--pull-assets` 已默认下载 `scManifold` 流形权重（`models/manifold/scmanifold_full39.pt`）、`cl.obo`、`KG407` 标志基因库与快速测试 `.h5ad`（`data/sample-h5ad/`）。如需运行下一章的成人胰岛教程或复现 9 个公开基准队列，可按需拉取：

::::{tab-set}

:::{tab-item} 从 Hugging Face 按需拉取
```bash
# 仅下载成人胰岛教程数据集 (baron)
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron

# 或一次性下载全部 9 个公开评测数据集（约 5.3 GB）
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --include-cohorts
```
:::

:::{tab-item} 国内镜像加速
```bash
# 默认在直连受限时会自动回退 hf-mirror.com，也可显式指定
HF_ENDPOINT=https://hf-mirror.com scverity assets pull \
  --hf-repo HorizonGazer/scVerity-assets \
  --cohort baron
```
:::

:::{tab-item} 挂载本地共享目录
```bash
scverity assets link /path/to/shared/scverity-assets
scverity assets status
```
:::

::::

## 3. 配置模型接口与环境自检

所有差异统计、去批次与质控计算均在本地 Python / R 完成；此外需通过环境变量配置一个兼容 OpenAI Chat Completions 协议的模型接口用于三阶段证据综合（支持传入完整 `/v1/chat/completions` 地址或 `/v1` 基础地址）：

```bash
export SCVERITY_LLM_ENDPOINT="https://api.example.com/v1/chat/completions"
export SCVERITY_LLM_MODEL="DeepSeek-V4.1-Flash"
export OPENAI_API_KEY="<YOUR_API_KEY>"

# 可选：显式生成持久化配置目录（不执行此步时，scverity annotate / delm 也会自动读取上述环境变量）
scverity init-config --output-dir ./configs/llm

# 严格校验 Python、R 生信依赖包与外部参考资产完整性
scverity doctor --strict
```

实测自检通过输出如下：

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

自检全部显示 `[OK]` 后，即可进入下一章运行非交互式或交互式单细胞注释教程。
