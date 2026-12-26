# 从零安装与配置指南

本章从零说明如何在**远程 Linux 计算服务器**（无图形界面、无管理员 `sudo` 权限）或个人 **macOS / Linux 电脑**上完成 `scVerity` 的环境搭建、参考模型下载与一次性接口配置。

建议预留 `>= 32 GB` 内存与 `>= 25 GB` 可用磁盘空间（有 NVIDIA GPU 时自动启用 CUDA 加速流形投影；无 GPU 的纯 CPU 服务器或笔记本会自动使用 CPU 运行）。

---

## 1. 准备基础软件（`conda` / `mamba` 与 GitHub CLI `gh`）

首先在终端检查当前机器是否已安装 `conda`（或 `mamba`）以及 `gh`：

```bash
conda --version
gh --version
```

- 如果两条命令都能正常输出版本号，且已通过 `gh auth status` 登录过 GitHub，请直接跳到 **第 2 节**。
- 如果机器上尚未安装（例如新分配的 Linux 计算节点），无需管理员权限即可按下面两步安装到个人目录下：

### 1.1 安装 Miniforge（提供 `conda` 与 `mamba`）

```bash
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"

# 将 conda 初始化写入终端配置文件（Linux 默认 bash；macOS 默认终端请改为 conda init zsh）
conda init bash
```

### 1.2 安装并登录 GitHub CLI（`gh`）

```bash
mamba install -y -c conda-forge gh
gh auth login
```

```{admonition} 在无浏览器的远程 Linux 服务器上如何完成 gh auth login？
:class: tip

运行 `gh auth login` 后，按键盘方向键依次选择：
1. `What account do you want to log into?` → 选择 **`GitHub.com`**
2. `What is your preferred protocol for Git operations?` → 选择 **`HTTPS`**
3. `Authenticate Git with your GitHub credentials?` → 输入 **`Y`**
4. `How would you like to authenticate GitHub CLI?` → 任选其一：
   - **方式一（手机或本地电脑扫码/输验证码）**：选择 `Login with a web browser`，终端会显示一串 8 位一次性验证码（如 `ABCD-1234`），在自己手机或电脑浏览器打开 `https://github.com/login/device` 输入该验证码即可完成服务器授权；
   - **方式二（粘贴令牌）**：选择 `Paste an authentication token`，粘贴在 GitHub 网页 `Settings → Developer settings → Personal access tokens` 生成的带 `repo` 权限的 Token。
```

---

## 2. 下载代码并安装 Python / R 生信运行环境

`scVerity` 会自动创建独立的 Python 3.11 环境与 R 4.4 生信环境（包含 `anndata`、`scanpy`、`sctransform`、`glmGamPoi`、`edgeR`、`fgsea`、`decontX`、`scDblFinder` 与 `xgboost`），不会污染系统原有的 Python 或 R 包，并从 Hugging Face [`HorizonGazer/scVerity-assets`](https://huggingface.co/datasets/HorizonGazer/scVerity-assets) 下载预训练流形模型与 `Cell Ontology` 参考文件：

::::{tab-set}

:::{tab-item} 标准安装（默认目录）
```bash
gh repo clone HorizonGazer/scVerity
cd scVerity

# 自动构建 Python / R 环境、创建 ~/.local/bin/scverity 软链并下载核心参考模型
bash scripts/install.sh --link-bin --pull-assets
```
:::

:::{tab-item} Linux 服务器指定大容量数据盘（推荐集群用户）
在高校或机构共享服务器上，个人主目录（`$HOME`）往往有容量限制（如 10–20 GB）。可通过 `--target` 将环境与参考数据（约 10–15 GB）安装到大容量数据盘目录：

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

安装完成后，将 `~/.local/bin` 加入 `PATH`，以便在服务器任意数据目录下都能直接输入 `scverity` 调用：

```bash
# Linux 服务器 (bash)：
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc
source ~/.bashrc

# 若使用 macOS 默认终端 (zsh)：
# echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.zshrc && source ~/.zshrc
```

---

## 3. 下载教程数据集或复用共享参考文件

上一步的 `--pull-assets` 已经下载好运行所需的预训练 `scManifold` 权重（`scmanifold_full39.pt`）、`cl.obo` 细胞本体、标志基因参考库和小型测试数据（当国内服务器无法直连 `huggingface.co` 时，程序会自动切换到 `https://hf-mirror.com` 镜像下载，无需手动配置网络代理）。

若要运行后续章节的三大代表性实战案例（Baron 成人胰岛、关节半月板与成人心脏），可按需下载单个或全部三个案例数据集：

::::{tab-set}

:::{tab-item} 下载三大代表性教程案例 (推荐)
```bash
scverity assets pull --hf-repo HorizonGazer/scVerity-assets \
  --cohort baron --cohort meniscus --cohort heart
```
:::

:::{tab-item} 仅下载快速入门案例 (baron)
```bash
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron
```
:::

:::{tab-item} 挂载课题组已下载的共享目录
如果同一台服务器上的共享路径已经存有下载好的 `scVerity-assets` 文件，可直接建立软链而无需重复下载：

```bash
scverity assets link /path/to/shared/scverity-assets
scverity assets status
```
:::

::::

---

## 4. 配置大模型 API 接口（只需配置一次）与环境自检

`scVerity` 中所有的表达矩阵标准化、批次整合评估、差异表达与质控模型均在本地 Python 与 R 中完成，**原始单细胞表达矩阵不会上传到外部服务器**；大模型接口仅用于在三个阶段阅读本地统计摘要并生成结构化生物学判断。

支持任何兼容 OpenAI Chat Completions 协议的服务（包括 **DeepSeek 官方接口**、**OpenAI**、**硅基流动**、**阿里云百炼** 或本地服务器部署的 **`vLLM`**）。

### 4.1 保存模型接口配置

在终端运行交互式配置命令，配置会以 `0600`（仅当前用户可读）权限保存在 `~/.config/scverity/llm`，**后续断开重连 SSH 或切换工作目录都无需再次配置**：

::::{tab-set}

:::{tab-item} 交互式配置（推荐）
```bash
scverity init-config -i
```
按终端提示依次输入三项即可：
- **使用 DeepSeek 官方接口时**：
  - 接口地址：`https://api.deepseek.com/v1`
  - 模型名称：`deepseek-chat`
  - API Key：粘贴你的 DeepSeek API Key（输入过程不回显字符）
- **使用 OpenAI 官方接口时**：
  - 接口地址：`https://api.openai.com/v1`
  - 模型名称：`gpt-4.1-mini`（或 `gpt-4o`）
  - API Key：粘贴你的 OpenAI API Key
- **使用第三方平台或本机 `vLLM` 时**：
  - 填入该平台提供的 `https://<域名>/v1` 地址、模型名称与 API Key。
:::

:::{tab-item} 非交互命令行配置（适合脚本）
```bash
export SCVERITY_LLM_ENDPOINT="https://api.deepseek.com/v1"
export SCVERITY_LLM_MODEL="deepseek-chat"
export OPENAI_API_KEY="<你的_API_KEY>"

# 将配置持久化保存至 ~/.config/scverity/llm
scverity init-config
```
:::

::::

### 4.2 运行环境与参考文件自检

运行 `--strict` 自检命令确认所有依赖项均显示 `[OK]`：

```bash
scverity doctor --strict
```

正常输出示例：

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

## 5. 自有 `.h5ad` 输入文件格式说明

在分析你自己的数据前，只需确认 `.h5ad` 文件满足以下三点：

1. **包含未经对数变换的原始非负整数 UMI / read 计数矩阵**：存放在 `adata.X`、`adata.raw.X` 或 `adata.layers`（如 `layers["counts"]`、`layers["raw_counts"]`）任意位置均可，程序会自动扫描定位。
2. **人类基因标识符**：`adata.var_names` 或 `adata.var` 列中包含标准 **HGNC 基因符号**（如 `CD3D`、`INS`）或 **Ensembl ID**（如 `ENSG00000167286`，会自动映射为基因符号）。
3. **单样本或多样本均可**：`adata.obs` 中若有供者（如 `donor`、`patient_id`）、样本或测序批次列会自动识别用于跨供者配对统计；单样本数据也可直接运行。

自检通过后，即可进入下一章运行完整的成人胰岛单细胞注释教程。
