# 安装配置与快速上手

在 Linux 服务器、macOS 或 Windows WSL2 Ubuntu 终端中执行同一条安装脚本，即可自动识别 GPU / CPU 环境（无 NVIDIA GPU 时自动配置多核 CPU 模式），从零创建独立的 Python 3.11 与 R 4.4 生信环境，并下载预训练参考模型与 `Cell Ontology` 本体文件。

:::{dropdown} 机器尚未安装 Conda/Mamba 或 GitHub CLI (gh)？点此展开 4 行免 sudo 安装命令
```bash
curl -fsSL --connect-timeout 8 -o Miniforge3.sh "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh" \
  || curl -fsSL -o Miniforge3.sh "https://mirrors.tuna.tsinghua.edu.cn/github-release/conda-forge/miniforge/LatestRelease/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh" && conda activate && "$HOME/miniforge3/bin/conda" init && mamba install -y -c conda-forge gh git
gh auth login
```
:::

## 1. 一键安装环境与参考模型

克隆仓库并执行安装脚本（国内网络受限时自动切换镜像源；若集群 `$HOME` 配额较小，可追加 `--target /数据盘路径/scverity-runtime`）：

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity
bash scripts/install.sh --link-bin --pull-assets
export PATH="$HOME/.local/bin:$PATH"   # 写入 ~/.bashrc 或 ~/.zshrc 长期生效
```

## 2. 配置模型 API 并自检环境（仅需一次）

所有表达矩阵归一化、差异统计与质控计算均在本地完成，**不上传原始单细胞表达矩阵**。运行 `scverity init-config -i` 保存任意兼容 OpenAI 接口的模型服务（如 DeepSeek `https://api.deepseek.com/v1` + `deepseek-chat`、OpenAI 或本地 `vLLM`，配置以 `0600` 权限保存在 `~/.config/scverity/llm`），随后运行 `scverity doctor --strict` 确认 Python、R 运行时与参考资产全部就绪：

```bash
scverity init-config -i
scverity doctor --strict
```

当终端各项检查均显示 `[OK]` 且退出码为 `0` 时，运行环境即配置完成。

## 3. 两分钟跑通首个示例数据

使用随安装下载的 420 细胞人类骨髓 Ensembl ID 示例数据运行批处理注释，并打印细胞簇汇总表：

```bash
scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/quickstart

scverity tui clusters --output ./runs/quickstart
```

`scverity tui clusters --output ./runs/quickstart` 终端输出（`Status = confirmed` 表示已确认单一 `Cell Ontology` 身份，`Top COSG Markers` 为原始计数上特异度最高的前 5 个标志基因）：

```text
========================================================================================
全部细胞簇演进总表 (共 12 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
6               51  confirmed   myeloid leukocyte (CL:0000766)        SLC2A3, NCF1, LITAF, SLC44A2, ZFP36L1
0               46  confirmed   classical monocyte (CL:0000860)       RNASE2, CSTA, LY86, RAB32, VAMP8
10              41  confirmed   precursor B cell (CL:0000817)         CCDC167, SAE1, ANP32E, IDH2, PHGDH
2               41  confirmed   classical monocyte (CL:0000860)       CD52, CD68, PLP2, CTSH, CD14
8               41  confirmed   erythrocyte (CL:0000232)              GABARAP, ADIPOR1, ATP6V0C, TRIM58, GLUL
11              37  confirmed   precursor B cell (CL:0000817)         NFKBID, NUFIP2, CD81, KLF2, INTS6
4               37  confirmed   erythroid lineage cell (CL:0000764)   RAN, HSF1, EEF1D, ANP32E, NUCKS1
5               37  confirmed   precursor B cell (CL:0000817)         GABARAP, UQCRHL, ATP6V0C, ITGA4, MEF2C
1               33  confirmed   hematopoietic precursor cell (CL:000  ATP5MC2, ZFAS1, VAMP8, EEF1B2, ARHGDIB
9               29  confirmed   erythroid lineage cell (CL:0000764)   RAN, ATP5IF1, SUMO2, SRI, ERH
3               17  confirmed   tissue-resident macrophage (CL:00008  RGS10, CSF1R, PCBD1, CD68, MICOS10
7               10  confirmed   megakaryocyte (CL:0000556)            PDLIM1, SERPINB1, TGFB1, SRGN, CMTM6
========================================================================================
```
