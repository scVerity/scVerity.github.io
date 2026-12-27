# 安装与环境配置

`scVerity` 同时调用 Python 3.11（`scanpy`、`igraph`、`leidenalg`、`torch`）与 R 4.4 生信统计包（`sctransform`、`edgeR`、`fgsea`、`decontX`、`scDblFinder`）。一键安装脚本会自动创建独立的运行环境，不会影响你机器上已有的 Python 或 R 包。

## 1. 不同设备的运行方式

没有 NVIDIA GPU 的电脑或服务器也可以直接运行（流形先验会自动切换为多核 CPU 模式）：

| 设备与系统 | 推荐安装方式 | 内存与磁盘建议 | 注意事项 |
| :--- | :--- | :--- | :--- |
| **Windows 10 / 11** | 在 **WSL2 (Ubuntu 22.04 / 24.04)** 内安装运行 | WSL2 分配 `>= 16 GB` 内存；磁盘 `>= 20 GB` | 请克隆在 WSL2 的 Linux 主目录（如 `~/scVerity`），避免放在 `/mnt/c/` 挂载盘或含空格路径。 |
| **无 GPU 的纯 CPU 服务器或个人电脑** | 安装时加 `--no-gpu-provider`（省去 2.5 GB CUDA 包下载） | `>= 16–32 GB` 内存；磁盘 `>= 15 GB` | 运行时无需额外参数，自动使用 CPU 推理。 |
| **macOS (Apple Silicon / Intel)** | 原生终端直接运行（加 `--no-gpu-provider`） | `>= 16–32 GB` 内存；磁盘 `>= 18 GB` | 自动隔离 R 包目录，不会读取或污染本机 `~/Library/R`。 |
| **带 NVIDIA GPU 的远程 Linux 服务器** | 原生直接运行（无需 `sudo` 管理员权限） | `>= 32 GB` 内存；磁盘 `>= 25 GB` | 若集群 `$HOME` 空间有限，可用 `--target /数据盘路径/scverity-runtime` 指定安装位置。 |

---

## 2. 准备 Conda/Mamba 与 GitHub CLI

如果你的机器上已经安装了 `conda`（或 `mamba`）和 `gh`，可直接跳到 **第 3 节**；否则请按你使用的系统执行：

::::{tab-set}

:::{tab-item} Windows 10 / 11 (WSL2)
**第一步**：以管理员身份打开 PowerShell，安装 WSL2 Ubuntu（如提示重启请先重启电脑）：

```powershell
wsl --install -d Ubuntu-24.04
```

*可选*：Windows 默认只给 WSL2 分配一半物理内存。若电脑有 32 GB 内存，可在 PowerShell 中为 WSL2 分配 24 GB：

```powershell
"[wsl2]`nmemory=24GB`nswap=8GB" | Set-Content -Encoding UTF8 "$env:USERPROFILE\.wslconfig"
wsl --shutdown
```

**第二步**：打开开始菜单中的 **Ubuntu 24.04** 终端，安装基础工具与 Miniforge：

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

:::{tab-item} Linux 服务器（无需 sudo）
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

随后登录 GitHub CLI（在无浏览器的远程服务器上，可按终端提示复制 8 位验证码到手机/本地浏览器打开 `https://github.com/login/device` 授权，或直接粘贴 GitHub Token）：

```bash
gh auth login
```

---

## 3. 一键安装 `scVerity` 与参考模型

克隆仓库并运行 `scripts/install.sh`（会自动构建 Python / R 环境，并从 Hugging Face 下载预训练模型、细胞本体库与 420 细胞测试数据；国内网络受限时会自动切换至 `hf-mirror.com` 与清华 PyPI 镜像）：

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity

# 无 GPU 电脑 / Windows WSL2 / macOS：
bash scripts/install.sh --no-gpu-provider --link-bin --pull-assets

# 有 NVIDIA GPU 的 Linux 服务器（去掉 --no-gpu-provider 即可；也可用 --target 指定大容量数据盘）：
# bash scripts/install.sh --link-bin --pull-assets
```

将 `~/.local/bin` 加入 `PATH`，以便在任意目录下直接输入 `scverity`：

```bash
# Linux / WSL2 (bash)
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc && source ~/.bashrc

# macOS (zsh)
# echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.zshrc && source ~/.zshrc
```

---

## 4. 配置大模型 API（只需一次）

所有表达矩阵归一化、差异统计与质控计算均在本地完成，**不会上传原始单细胞表达矩阵**；大模型 API 仅用于综合统计摘要。支持 DeepSeek、OpenAI、硅基流动、阿里云百炼或本地 `vLLM` 等任意兼容 OpenAI 接口的服务：

```bash
scverity init-config -i
```

按提示依次输入接口地址（如 DeepSeek 填 `https://api.deepseek.com/v1`）、模型名（如 `deepseek-chat`）和 API Key，配置会以仅本人可读权限保存在 `~/.config/scverity/llm`。

---

## 5. 验证安装与 2 分钟快速测试

运行 `doctor` 检查环境与模型文件是否齐全：

```bash
scverity doctor --strict
```

正常输出示例（CPU 环境）：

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

接着用随安装下载的 420 细胞骨髓小数据跑一次完整测试（纯 CPU 约 2 分钟）：

```bash
scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --cluster-workers 4 \
  --output ./runs/smoke-test

# 查看生成的细胞簇注释表
scverity tui clusters --output ./runs/smoke-test
```

若能正常打印出各簇的 `Cell Ontology` 细胞类型与细胞数，说明环境与 API 已全部就绪。如需在本地复现后续三个实战案例的数据集，可按需下载：

```bash
scverity assets pull --hf-repo HorizonGazer/scVerity-assets \
  --cohort baron --cohort meniscus --cohort heart
```
