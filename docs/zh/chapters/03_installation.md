# 跨设备从零配置与部署指南（Windows WSL2 / 无 GPU 纯 CPU / macOS / Linux 服务器）

本章**完全独立于具体案例分析**，针对不同操作系统与硬件条件提供零前提的部署方案，并附上在**全新空目录、零预设环境变量、禁用 GPU（`CUDA_VISIBLE_DEVICES=""`）条件下从零构建环境并端到端跑通 `scverity annotate` 的实测验收记录**。

---

## 1. 设备与操作系统支持矩阵（部署前必读）

`scVerity` 同时依赖 Python 3.11（`anndata`、`scanpy`、`igraph`、`leidenalg`、`torch`）与 POSIX R 4.4 / Bioconductor 生信统计包（`sctransform`、`glmGamPoi`、`edgeR`、`fgsea`、`decontX`、`scDblFinder`）。不同设备的适配方式如下：

| 你的设备类型 | 支持方式 | 无 NVIDIA GPU 能否运行？ | 内存与磁盘建议 | 关键注意事项 |
| :--- | :--- | :---: | :--- | :--- |
| **Windows 10 / 11 台式机或笔记本** | **通过 WSL2 (Ubuntu 22.04 / 24.04) 运行**<br>（不支持原生 `cmd` / PowerShell / Git Bash） | **完全支持**（默认自动使用 CPU FP32 运行流形先验） | 分配 WSL2 内存 `>= 16 GB`（3 万细胞以上建议 `32 GB`）；磁盘 `>= 20 GB` | **务必在 WSL2 Ubuntu 的 Linux 主目录（如 `~/scVerity`）克隆与运行**，不要放在 `/mnt/c/Users/...` Windows 挂载盘或含空格路径（安装脚本检测到 `/mnt/c/` 或空格路径也会自动将运行环境迁移至 `~/.local/share/scverity-runtime`）。 |
| **无 GPU 的纯 CPU Linux 服务器 / 云主机 / 个人电脑** | 原生直接运行（加 `--no-gpu-provider` 跳过 2.5 GB CUDA 环境下载） | **完全支持**（自动绑定轻量 CPU 版 PyTorch FP32/FP64 流形推理，分块大小自动收紧至 `<= 2048` 控制内存峰值） | `>= 16–32 GB` RAM；磁盘 `>= 15 GB` | 运行时无需任何额外参数；若机器装有损坏或不可用的 `nvidia-smi` 驱动，加 `CUDA_VISIBLE_DEVICES=""` 即可强制走纯 CPU。 |
| **macOS (Apple Silicon M1–M4 `arm64` / Intel `x86_64`)** | 原生直接运行（自动区分 `arm64` 与 Intel `x86_64` PyTorch 轮子并隔离编译 `decontX`） | **完全支持**（因双曲流形测地线层需 `float64` 与稀疏 CSR 算子，macOS 自动走多核 CPU FP32/FP64 精确计算） | `>= 16–32 GB` 统一内存；磁盘 `>= 18 GB` | 安装脚本严格隔离 R 包目录（`R_LIBS_USER`），不会污染或读取本机 `~/Library/R` 中已有 R 包，并自动关闭 macOS 上不安全的 R `fork` 多进程。 |
| **有 NVIDIA GPU 的远程无 `sudo` Linux 计算节点** | 原生直接运行（自动检测可用 GPU，同时兼容 Ampere+ A100/RTX 30/40 `bfloat16` 与 V100/T4/RTX 20 `float32`） | 有 GPU 自动启用 CUDA 加速；多卡节点支持 `CUDA_VISIBLE_DEVICES=0,1` 自动择优 | `>= 32 GB` RAM；磁盘 `>= 25 GB` | 若高校/集群 `$HOME` 配额较小（如 `< 20 GB`），务必在 `install.sh` 中加 `--target /大容量数据盘路径/scverity-runtime`。 |

---

## 2. 第一步：分设备准备基础环境（Windows WSL2 / Linux / macOS）

请根据你当前使用的设备切换到对应标签页执行：

::::{tab-set}

:::{tab-item} Windows 10 / 11 用户（WSL2 Ubuntu 从零配置）
**1. 启用并安装 WSL2 Ubuntu 24.04**  
以**管理员身份**打开 Windows PowerShell，执行：

```powershell
wsl --install -d Ubuntu-24.04
```

（首次安装如提示重启电脑，重启后在开始菜单打开 **Ubuntu 24.04** 终端并设置 Linux 用户名与密码。）

**2. （强烈建议）为 WSL2 分配充足内存**  
Windows 默认仅允许 WSL2 使用物理内存的 50%（16 GB 电脑仅 8 GB）。若你的电脑有 32 GB 内存，在 Windows PowerShell 中执行以下命令为 WSL2 分配 24 GB 内存：

```powershell
@"
[wsl2]
memory=24GB
swap=8GB
"@ | Set-Content -Encoding UTF8 "$env:USERPROFILE\.wslconfig"
wsl --shutdown
```

随后重新打开 **Ubuntu 24.04** 终端，安装基础编译与解压工具，并在 **Linux 原生目录 `~`** 下安装 Miniforge 与 GitHub CLI `gh`：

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

:::{tab-item} 远程 Linux 服务器（无 sudo / 无图形界面）
无需管理员权限，直接在个人目录（或大容量数据盘）安装 Miniforge（内置 `conda` 与 `mamba` 2.x）及 `gh`：

```bash
conda --version && gh --version  # 若两者均已安装可直接跳至第 3 节

curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init bash
mamba install -y -c conda-forge gh
```
:::

:::{tab-item} macOS（Apple Silicon M1–M4 / Intel）
打开 macOS 终端（默认 Shell 为 `zsh`）：

```bash
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-$(uname -m).sh"
bash "Miniforge3-MacOSX-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init zsh
mamba install -y -c conda-forge gh
```
:::

::::

### 登录 GitHub CLI（`gh auth login`，支持无浏览器远程服务器）

```bash
gh auth login
```

- 依次选择 **`GitHub.com`** $\to$ **`HTTPS`** $\to$ **`Y`**；
- 在无浏览器的远程服务器或 WSL2 终端中，可选择 `Login with a web browser` 获取 8 位一次性设备码，在手机或本地电脑打开 `https://github.com/login/device` 输入设备码授权；或选择 `Paste an authentication token` 粘贴具有 `repo` 权限的 GitHub Token。

---

## 3. 第二步：一键克隆并构建隔离的 Python / R 环境与下载参考模型

`scripts/install.sh` 会自动兼容 `mamba 2.x`、`conda` 与 `micromamba`，构建与系统原有包完全隔离的 Python 3.11 环境和 R 4.4 生信环境，并从 Hugging Face [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets) 拉取 `scmanifold_full39.pt`、`cl.obo`、`gene_order.tsv`、`class_labels.tsv`、文献标志物库、通路集与自带的 420 细胞快速冒烟测试数据（国内网络无法直连 `huggingface.co` 时会自动切换至 `https://hf-mirror.com` 镜像重试）：

::::{tab-set}

:::{tab-item} 无 GPU 纯 CPU 设备 / Windows WSL2 / macOS
加上 `--no-gpu-provider` 可跳过 2.5 GB 的 CUDA 专用环境下载，直接使用轻量 CPU 版流形推理：

```bash
cd ~
gh repo clone HorizonGazer/scVerity
cd scVerity

bash scripts/install.sh --no-gpu-provider --link-bin --pull-assets
```
:::

:::{tab-item} 有 NVIDIA GPU 的 Linux 工作站或计算节点
```bash
gh repo clone HorizonGazer/scVerity
cd scVerity

# 若个人 $HOME 空间充足：
bash scripts/install.sh --link-bin --pull-assets

# 若集群 $HOME 有容量配额，请用 --target 指定大容量数据盘目录（路径不要包含空格）：
# bash scripts/install.sh --target /data/your_lab/scverity-runtime --link-bin --pull-assets
```
:::

::::

将 `~/.local/bin` 加入 `PATH`，以便在任意工作目录直接输入 `scverity` 调用：

```bash
# Linux / Windows WSL2 (bash):
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc && source ~/.bashrc

# macOS (zsh):
# echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.zshrc && source ~/.zshrc
```

---

## 4. 第三步：一次性配置大模型 API 接口

所有计数矩阵归一化、批次整合、`edgeR-QLF` 差异表达与质控计算均在本地离线执行，**原始单细胞计数矩阵绝不外发**；大模型 API 仅用于合成三阶段局部统计摘要。支持任何兼容 OpenAI Chat Completions 协议的接口（DeepSeek 官方 API、OpenAI、硅基流动、阿里云百炼或本地 `vLLM`）：

```bash
# 交互式配置（以 0600 仅本人可读权限持久化保存至 ~/.config/scverity/llm，后续重连 SSH 自动生效）
scverity init-config -i
```

（若在自动化脚本中配置，也可设置环境变量 `SCVERITY_LLM_ENDPOINT`、`SCVERITY_LLM_MODEL`、`OPENAI_API_KEY` 后运行 `scverity init-config`。）

---

## 5. 第四步：部署自检与全新环境纯 CPU 冒烟实测（确保部署 100% 可运行）

在正式分析课题数据前，请依次执行以下**两条验收命令**确认环境与接口均正常工作：

### 5.1 严格环境与参考文件自检（`scverity doctor --strict`）

```bash
scverity doctor --strict
```

以下为在**全新空目录 + `env -i` 零预设环境变量 + `CUDA_VISIBLE_DEVICES=""` 纯 CPU 模式**下运行 `install.sh --no-gpu-provider --pull-assets --link-bin`（实测总装机 + 下载耗时 `Fresh install.sh completed in 405.52s`）后的真实 `scverity doctor --strict` 输出：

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

### 5.2 用自带的 420 细胞 Ensembl 测试集跑通一次完整端到端流程（纯 CPU 仅需约 2 分钟）

`--pull-assets` 已自动下载 `quickstart_cohort_B_ensembl.h5ad`（420 个细胞 × 6,000 个 Ensembl 基因 ID，非标供者列 `subject_no`）。无需 GPU，直接运行以下命令即可完整测试 Stage 0 准入、纯 CPU `scManifold` 流形投影、R `SCTransform v2` / `edgeR` / `fgsea` / `DecontX` / `scDblFinder` 与大模型 API 连通性：

```bash
# 在无 GPU 机器上自动使用 CPU；在有 GPU 机器上若想强制测试纯 CPU 也可前缀 CUDA_VISIBLE_DEVICES=""
scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --cluster-workers 4 \
  --output ./runs/smoke-test

# 查看生成的 12 个细胞簇注释汇总表与全链路调用轨迹
scverity tui clusters --output ./runs/smoke-test
scverity tui trajectory --output ./runs/smoke-test
```

> **全新空环境纯 CPU 实测验收收据**：在全新隔离环境中以 `CUDA_VISIBLE_DEVICES=""`（`provider/command.json` 实测绑定 `--device cpu --batch-size 1024`）运行上述命令，`CPU-only annotate completed in 117.18s` 即一次无中断完成（`12 → 12` 簇，保留 `420 / 420` 细胞，双路径偏差 `0`，`11/11` 次 `HTTP 200`，共 `29` 步调用轨迹）。

### 5.3 按需下载第三部分三大代表性案例数据

冒烟验证通过后，如需在本地复现第三部分的三大实战案例（Baron 成人胰岛、关节半月板、成人心脏），可按需拉取：

```bash
scverity assets pull --hf-repo HorizonGazer/scVerity-assets \
  --cohort baron --cohort meniscus --cohort heart
```
