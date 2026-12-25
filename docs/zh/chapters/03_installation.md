# 安装与参考数据准备

`scVerity` 通过安装脚本在本地创建独立的 Python 3.11 与 R 4.3 运行环境（包含 `anndata`、`scanpy`、`sctransform`、`edgeR`、`fgsea`、`celda::decontX`、`scDblFinder` 与 `UCell`），预训练流形参考权重与 `Cell Ontology` 参考库托管在 Hugging Face。

## 1. 安装运行环境

建议在 Linux (`x86_64`) 或 macOS 系统上预留 `>= 32 GB` 内存与 `>= 25 GB` 磁盘空间（分析十万细胞以上规模数据集时建议使用 NVIDIA GPU 加速流形参考计算）：

```bash
git clone https://github.com/HorizonGazer/scVerity.git
cd scVerity

# 可选：指定大容量磁盘路径存放环境与参考数据缓存
export SCVERITY_RUNTIME_HOME=/path/to/scverity-runtime

# 创建 Python / R 环境、注册 scverity 命令并下载核心参考文件
bash scripts/install.sh --link-bin --pull-assets
```

## 2. 获取参考权重与教程示例数据

除了核心流形权重与细胞本体文件外，可按需拉取下一章教程使用的成人胰岛单细胞数据集（`baron`）：

::::{tab-set}

:::{tab-item} 从 Hugging Face 下载
```bash
scverity assets pull --hf-repo HorizonGazer/scVerity-assets --cohort baron
```
:::

:::{tab-item} 使用国内镜像下载
```bash
HF_ENDPOINT=https://hf-mirror.com scverity assets pull   --hf-repo HorizonGazer/scVerity-assets   --cohort baron
```
:::

:::{tab-item} 链接本地已有目录
```bash
scverity assets link /path/to/shared/scverity-assets
scverity assets status
```
:::

::::

## 3. 配置模型接口与环境检查

流程中的统计检验均由本地 Python / R 完成，此外需配置一个兼容 OpenAI Chat Completions 协议的模型接口用于证据综合与阶段推理：

```bash
export SCVERITY_LLM_BASE_URL="https://api.example.com/v1"
export SCVERITY_LLM_MODEL="DeepSeek-V4.1-Flash"
export OPENAI_API_KEY="<YOUR_API_KEY>"

scverity init-config   --output-dir ./configs/llm   --base-url "${SCVERITY_LLM_BASE_URL}"   --model "${SCVERITY_LLM_MODEL}"

# 验证 Python、R 依赖包与参考文件完整性
scverity doctor --strict
```

检查全部通过后，即可进入下一章运行完整的胰岛单细胞注释教程。
