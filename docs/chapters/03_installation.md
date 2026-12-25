# 第 3 章 · 环境部署、外部资产挂载与模型接口配置

`scVerity` 将代码仓库与大体积预训练权重、知识库索引彻底解耦：纯 CLI 代码库通过 Git 轻量分发，而预训练测地线流形模型（`P0 Provider V3`）、`Cell Ontology`（`cl.obo`）、知识图谱（`KG407`）及评测队列统一托管于 Hugging Face 数据资产库，并通过一键脚本构建互不污染的 Python 与 R 生信运行环境。

---

## 3.1 系统与硬件建议

| 资源项 | 最低配置（中小型队列 `< 50,000` 细胞） | 推荐配置（十万至四十万细胞大型图谱） |
| :--- | :--- | :--- |
| **操作系统** | Linux (`x86_64`) 或 macOS (`arm64` / `x86_64`) | Linux (`x86_64`, Ubuntu 20.04+ / Rocky 8+) |
| **CPU 与内存** | 8 核 CPU · 32 GB RAM | 16–32 核 CPU · 64–128 GB RAM |
| **GPU 加速** | 可选（`Provider V3` 支持纯 CPU 推理） | NVIDIA GPU（`>= 8 GB` 显存，秒级完成十万细胞流形前向推理） |
| **磁盘空间** | `>= 25 GB` 可用空间（含 Conda Python/R 环境与模型资产） | `>= 50 GB` 高速 SSD（建议将数据缓存置于大容量数据盘） |

---

## 3.2 一键安装 Python 与 R 生信运行环境

克隆仓库后，执行 `scripts/install.sh` 即可在 `.scverity-runtime/`（或由 `SCVERITY_RUNTIME_HOME` 指定的数据盘路径）下自动创建两个隔离环境：

- **`agent` 环境（Python 3.11）**：承载 `scverity` CLI、`anndata`、`scanpy`、`harmonypy`、`cosg`、`h5py` 与审计计分引擎；
- **`bio` / `provider` 环境（R 4.3 + PyTorch）**：承载 `sctransform`（v2）、`edgeR`、`fgsea`、`celda::decontX`、`scDblFinder`、`UCell`、`leidenalg` 以及 `Provider V3` 流形模型推理依赖。

```bash
# 1. 克隆代码仓库
git clone https://github.com/HorizonGazer/scVerity.git
cd scVerity

# （可选）若系统根目录空间有限，将运行时环境与资产目录指向大容量数据盘
export SCVERITY_RUNTIME_HOME=/path/to/large_disk/scverity-runtime

# 2. 一键构建隔离环境、注册全局命令并拉取核心模型与知识库资产
bash scripts/install.sh --link-bin --pull-assets
```

```{tip}
若希望分步控制环境构建与资产下载，可先执行 `bash scripts/install.sh --link-bin` 完成软件环境编译，随后按 3.3 节按需拉取或软链已有资产目录。
```

---

## 3.3 下载或挂载预训练流形模型与参考资产

`scVerity` 运行所需的预训练权重（默认使用 `p0_geodesic_full39.pt`）、`cl.obo` 与 `KG407` 知识索引托管在 Hugging Face（`HorizonGazer/scVerity-assets`）。你可以根据网络环境选择直接拉取、镜像拉取或本地目录零拷贝挂载：

::::{tab-set}

:::{tab-item} 方式 A：从 Hugging Face 拉取（推荐）
```bash
# 拉取核心运行时资产（P0 Provider V3 权重 + KG407 + Cell Ontology cl.obo）
scverity assets pull --hf-repo HorizonGazer/scVerity-assets

# 按需拉取本教程第 4-5 章使用的成人胰岛基准队列（baron）
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron

# （可选）一次性拉取全部 8 个主评测队列
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --include-cohorts
```
:::

:::{tab-item} 方式 B：国内网络使用 HF 镜像加速
```bash
# 通过环境变量指定 Hugging Face 镜像端点后拉取
HF_ENDPOINT=https://hf-mirror.com scverity assets pull   --hf-repo HorizonGazer/scVerity-assets   --cohort baron
```
:::

:::{tab-item} 方式 C：挂载服务器已有的共享资产目录
```bash
# 在多人共享集群上零拷贝软链已下载好的资产目录
scverity assets link /path/to/shared/scverity-assets

# 查看各项资产（Provider 权重 SHA-256、cl.obo、KG407）就绪状态
scverity assets status
```
:::

::::

---

## 3.4 配置三阶段推理模型接口（`init-config`）

Stage 1（`summarize`）、Stage 2（`decide`）与 Stage 3（`review`）使用兼容 OpenAI Chat Completions 协议的大语言模型接口执行结构化生物统计推理（所有数值统计均由本地确定性 Python/R 工具产出，LLM 仅接收脱敏定量证据并输出受 Schema 约束的推理动作）。

通过环境变量配置你自己的 API 端点与密钥，并运行 `scverity init-config` 生成绑定当前 `cl.obo` 版本的配置目录：

```bash
export SCVERITY_LLM_BASE_URL="https://api.example.com/v1"
export SCVERITY_LLM_MODEL="DeepSeek-V4.1-Flash"   # 或其他兼容 OpenAI 协议的高性价比推理模型
export OPENAI_API_KEY="<YOUR_API_KEY>"

# 生成标准配置目录（包含 summary.json、decision.json、review.json 及预算锁配置）
scverity init-config   --output-dir ./configs/llm   --base-url "${SCVERITY_LLM_BASE_URL}"   --model "${SCVERITY_LLM_MODEL}"
```

```{warning}
请妥善保管自己的 `OPENAI_API_KEY`（建议通过环境变量或受限权限的本地密钥文件注入，切勿提交到公开 Git 仓库）。当直接运行 `scverity annotate` 时，若环境变量已配置，CLI 会在输出目录下自动完成配置初始化。
```

---

## 3.5 运行 `scverity doctor` 执行全栈健康检查

在正式运行教程前，使用 `doctor --strict` 一键核验 Python 包、R 生信依赖、流形分类器权重完整性与 `Cell Ontology` 图谱状态：

```bash
scverity doctor --strict
```

当终端输出各项检查均为 `OK`（包括 `SCTransform`、`edgeR`、`fgsea`、`decontX`、`scDblFinder`、`UCell`、`Provider V3 checkpoint` 与 `cl.obo`）时，即可进入第 4 章开始端到端实战。
