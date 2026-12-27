# 安装配置与快速上手

在 Linux 服务器、macOS 或 Windows WSL2 Ubuntu 终端中执行同一条安装脚本，即可自动识别 GPU / CPU 环境（无 NVIDIA GPU 自动配置多核 CPU 模式），构建独立的 Python 3.11 与 R 4.4 生信环境，并下载内置跨器官预训练参考分类模型 `scManifold` 权重与 `Cell Ontology` 本体文件。

:::{dropdown} 机器尚未安装 Conda/Mamba 或 GitHub CLI (gh)？点此展开 4 行安装命令
无需管理员 `sudo` 权限：

```bash
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh" && mamba install -y -c conda-forge gh
gh auth login
```
:::

## 1. 一键安装环境与参考模型

克隆仓库并执行安装脚本（国内网络受限时自动切换镜像源下载；若集群 `$HOME` 配额较小，可追加 `--target /数据盘路径/scverity-runtime`）：

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity
bash scripts/install.sh --link-bin --pull-assets
export PATH="$HOME/.local/bin:$PATH"   # 写入 ~/.bashrc 或 ~/.zshrc 长期生效
```

## 2. 配置模型 API（仅需一次）

所有表达矩阵归一化、差异统计与质控计算均在本地完成，**不上传原始单细胞表达矩阵**。运行以下命令保存任意兼容 OpenAI 接口的模型服务（如 DeepSeek `https://api.deepseek.com/v1` + `deepseek-chat`、OpenAI 或本地 `vLLM`，配置以 `0600` 权限持久保存在 `~/.config/scverity/llm`）：

```bash
scverity init-config -i
```

## 3. 两分钟跑通首个示例数据

先自检环境，再用随安装下载的 420 细胞人类骨髓示例数据跑通完整流程，并通过终端查询入口 `scverity tui clusters` 打印各簇结果：

```bash
scverity doctor --strict

scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/quickstart

scverity tui clusters --output ./runs/quickstart
```

下方汇总表中，`Status` 区分 `confirmed`（已确认单一 `Cell Ontology` 身份）与 `unresolved`（连续过渡态或待定身份），`Top COSG Markers` 为原始计数上按 `COSG`（余弦特异标志基因评分）排出的代表基因，输出目录 `./runs/quickstart/` 中同时生成了 `annotated.h5ad` 与 `analysis/review/decision-tree.html`：

```text
========================================================================================
全部细胞簇演进总表 (共 12 簇)
----------------------------------------------------------------------------------------
Cluster      Cells  Status      Final Identity (CL ID)                Top COSG Markers
----------------------------------------------------------------------------------------
6               51  confirmed   hematopoietic cell (CL:0000988)       SLC2A3, NCF1, LITAF, SLC44A2, ZFP36L1
0               46  confirmed   neutrophil (CL:0000775)               MPO, RANBP1, AZU1, NUDT1, NUCB2
10              41  confirmed   plasmablast (CL:0000980)              RPA3, RANBP1, PGAM1, IDH2, DNAJC9
2               41  confirmed   classical monocyte (CL:0000860)       IFITM2, NCF2, FPR1, ATP6V0C, S100A12
8               41  confirmed   erythrocyte (CL:0000232)              GABARAP, ADIPOR1, ATP6V0C, TRIM58, GLUL
11              37  confirmed   B cell (CL:0000236)                   KLF2, MYADM, NFKBID, YBX3, CREBRF
4               37  confirmed   erythroblast (CL:0000765)             RAN, HSF1, EEF1D, ANP32E, NUCKS1
5               37  confirmed   pro-B cell (CL:0000826)               CD79B, VPREB3, RCSD1, HLA-C, SSBP2
1               33  unresolved  hematopoietic precursor cell (CL:000  SRGN, PRSS57, MPO, MS4A3, PLAC8
9               29  confirmed   erythroblast (CL:0000765)             RAN, ATP5IF1, SUMO2, SRI, ERH
3               17  confirmed   tissue-resident macrophage (CL:00008  CD59, DNPH1, TSPAN4, PRDX4, TCEAL4
7               10  confirmed   megakaryocyte (CL:0000556)            PDLIM1, SERPINB1, TGFB1, SRGN, CMTM6
========================================================================================
```
