# 第 3 章 · 环境部署、外部资产挂载与模型接口配置

`scVerity` 采用**轻量级 CLI 代码库与大体积模型/图谱资产解耦**的工程设计：代码仓库仅包含纯文本源码与环境清单，而预训练测地线流形模型（`P0 Provider V3`）、`Cell Ontology`（`cl.obo`）、知识图谱（`KG407`）与评测队列统一托管在 Hugging Face 数据资产库（[图 3.1](#fig-zh-ch03-runtime)）。

```{figure} ../_static/figures/runtime-environment-zh.svg
:name: fig-zh-ch03-runtime
:width: 98%
:align: center

**图 3.1 · scVerity 隔离运行时环境与外部资产拓扑**：统一 CLI 入口自动调度 Python 3.11 协调/图谱环境（`agent`）与 R 4.3 生信统计及 PyTorch 流形推理环境（`bio / provider`），并通过零拷贝软链或按需拉取挂载 Hugging Face 模型与本体资产。
```

---

## 3.1 系统与硬件配置建议

| 资源项 | 基础配置（`< 50,000` 细胞常规队列） | 推荐配置（十万至四十万细胞大型队列） |
| :--- | :--- | :--- |
| **操作系统** | Linux (`x86_64`) 或 macOS (`arm64` / `x86_64`) | Linux (`x86_64`, Ubuntu 20.04+ / Rocky 8+) |
| **CPU 与内存** | 8 核 CPU · 32 GB RAM | 16–32 核 CPU · 64–128 GB RAM |
| **GPU 加速** | 可选（`Provider V3` 支持纯 CPU 推理） | NVIDIA GPU（`>= 8 GB` 显存，秒级完成十万细胞流形前向推理） |
| **磁盘空间** | `>= 25 GB` 可用空间 | `>= 50 GB` 高速数据盘（可通过 `SCVERITY_RUNTIME_HOME` 指定位置） |

---

## 3.2 一键构建 Python 与 R 生信运行环境

克隆仓库后运行 `scripts/install.sh`，即可自动构建隔离的 Python 3.11 与 R 4.3（含 `sctransform`、`edgeR`、`fgsea`、`celda::decontX`、`scDblFinder`、`UCell`）环境并注册 `scverity` 命令：

```bash
# 1. 克隆代码仓库
git clone https://github.com/HorizonGazer/scVerity.git
cd scVerity

# （可选）将运行时环境与大体积缓存目录指向大容量数据盘
export SCVERITY_RUNTIME_HOME=/path/to/large_disk/scverity-runtime

# 2. 一键安装双环境、注册命令并拉取核心模型与知识库资产
bash scripts/install.sh --link-bin --pull-assets
```

---

## 3.3 拉取或软链预训练流形模型与评测队列资产

::::{tab-set}

:::{tab-item} 方式 A：从 Hugging Face 官方源拉取
```bash
# 拉取核心运行时资产（p0_geodesic_full39.pt + KG407 + cl.obo）
scverity assets pull --hf-repo HorizonGazer/scVerity-assets

# 按需拉取第 4–5 章实战使用的成人胰岛队列（baron）
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron
```
:::

:::{tab-item} 方式 B：国内网络使用 HF 镜像加速
```bash
HF_ENDPOINT=https://hf-mirror.com scverity assets pull   --hf-repo HorizonGazer/scVerity-assets   --cohort baron
```
:::

:::{tab-item} 方式 C：零拷贝挂载服务器共享资产目录
```bash
scverity assets link /path/to/shared/scverity-assets
scverity assets status
```
:::

::::

---

## 3.4 配置三阶段结构化推理接口与健康自检

Stage 1–3 中的所有统计数值均由本地确定性 Python / R 工具计算，大语言模型（支持任何兼容 OpenAI Chat Completions 协议的模型服务）仅在 Schema 约束下读取脱敏统计摘要并输出可验证的推理动作：

```bash
export SCVERITY_LLM_BASE_URL="https://api.example.com/v1"
export SCVERITY_LLM_MODEL="DeepSeek-V4.1-Flash"
export OPENAI_API_KEY="<YOUR_API_KEY>"

# 生成绑定当前 Cell Ontology 版本的推理配置目录
scverity init-config   --output-dir ./configs/llm   --base-url "${SCVERITY_LLM_BASE_URL}"   --model "${SCVERITY_LLM_MODEL}"

# 全栈环境与资产完整性自检
scverity doctor --strict
```

当 `scverity doctor --strict` 全部输出 `OK` 后，即可进入第 4 章实战 Notebook。
