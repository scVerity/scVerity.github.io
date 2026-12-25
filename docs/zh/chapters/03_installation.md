# 3. 环境安装与数据准备

`scVerity` 代码仓库通过 Git 分发，预训练流形模型（`P0 Provider V3`）、`Cell Ontology`（`cl.obo`）、`KG407` 标志库与示例数据集托管在 Hugging Face（[图 3.1](#fig-zh-ch03-runtime)）。

```{figure} ../_static/figures/runtime-environment-zh.svg
:name: fig-zh-ch03-runtime
:width: 98%
:align: center

**图 3.1 · 运行时环境与模型资产结构**：`scverity` CLI 统一调度隔离的 Python 3.11 环境（`agent`）与 R 4.3 / PyTorch 环境（`bio / provider`）。
```

## 3.1 安装 Python 与 R 运行环境

推荐在 Linux (`x86_64`) 或 macOS 上准备 `>= 32 GB` 内存与 `>= 25 GB` 磁盘空间（十万细胞以上队列建议配备 NVIDIA GPU）：

```bash
git clone https://github.com/HorizonGazer/scVerity.git
cd scVerity

# 可选：将运行时环境与数据缓存放到大容量数据盘
export SCVERITY_RUNTIME_HOME=/path/to/large_disk/scverity-runtime

# 构建 Python 3.11 与 R 4.3 环境、注册命令并拉取核心模型资产
bash scripts/install.sh --link-bin --pull-assets
```

## 3.2 下载或软链模型与示例队列

::::{tab-set}

:::{tab-item} Hugging Face 拉取
```bash
# 拉取核心资产（p0_geodesic_full39.pt + KG407 + cl.obo）与第 4 章胰岛示例队列
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron
```
:::

:::{tab-item} 国内镜像拉取
```bash
HF_ENDPOINT=https://hf-mirror.com scverity assets pull   --hf-repo HorizonGazer/scVerity-assets   --cohort baron
```
:::

:::{tab-item} 挂载本地已有资产目录
```bash
scverity assets link /path/to/shared/scverity-assets
scverity assets status
```
:::

::::

## 3.3 配置推理接口与环境自检

所有统计计算均在本地 Python / R 中完成，兼容 OpenAI 协议的模型接口仅负责在固定 Schema 下做证据推理：

```bash
export SCVERITY_LLM_BASE_URL="https://api.example.com/v1"
export SCVERITY_LLM_MODEL="DeepSeek-V4.1-Flash"
export OPENAI_API_KEY="<YOUR_API_KEY>"

scverity init-config   --output-dir ./configs/llm   --base-url "${SCVERITY_LLM_BASE_URL}"   --model "${SCVERITY_LLM_MODEL}"

# 检查 Python、R 生信包、模型权重与 cl.obo 状态
scverity doctor --strict
```

全部检查显示 `OK` 后，即可进入第 4 章完整运行示例队列。
