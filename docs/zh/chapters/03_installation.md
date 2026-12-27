# 一键安装与快速上手

`scVerity` 提供统一的自动安装脚本 `scripts/install.sh`：在 Linux 服务器、macOS（以及 Windows 下的 WSL2 Ubuntu 终端）中执行同一条命令，脚本就会自动识别系统架构与 GPU / CPU 环境（没有 NVIDIA GPU 也会自动配置多核 CPU 模式），创建独立的 Python 3.11 与 R 4.4 生信环境，并下载内置的人类跨器官预训练单细胞参考分类模型 **`scManifold`** 权重与 **`Cell Ontology`** 细胞本体库。

:::{dropdown} 机器上尚未安装 Conda/Mamba 或 GitHub CLI (gh)？点此展开 4 行安装命令
无需管理员 `sudo` 权限，在终端执行以下命令即可在个人目录安装 Miniforge 与 `gh` 并完成登录：

```bash
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh" && mamba install -y -c conda-forge gh
gh auth login
```
:::

## 1. 一键安装环境与预训练模型

克隆仓库并执行一键安装脚本（国内网络受限时会自动切换至镜像源下载）：

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity
bash scripts/install.sh --link-bin --pull-assets
```

> *提示*：如果集群 `$HOME` 配额较小，可加上 `--target /数据盘路径/scverity-runtime` 将环境和模型放到大容量目录。

安装完成后，把 `~/.local/bin` 加入 `PATH`（写入 `~/.bashrc` 或 `~/.zshrc` 后长期生效）：

```bash
export PATH="$HOME/.local/bin:$PATH"
```

## 2. 配置大模型 API（只需一次）

所有表达矩阵归一化、差异统计与质控建模均在本地运行，**不会上传原始单细胞表达矩阵**。运行以下命令保存任意兼容 OpenAI 接口的模型服务（如 DeepSeek `https://api.deepseek.com/v1` + `deepseek-chat`、OpenAI 或本地 `vLLM`）：

```bash
scverity init-config -i
```

## 3. 两分钟跑通首个示例数据

先检查环境与参考文件是否就绪，再用随安装下载的 420 细胞骨髓示例数据（含 Ensembl 基因 ID 与自定义供者列 `subject_no`）跑通一次完整注释，并用终端查询接口 `scverity tui clusters` 打印结果汇总表：

```bash
scverity doctor --strict

scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/quickstart

scverity tui clusters --output ./runs/quickstart
```

终端将输出如下 12 个细胞簇的注释结果表——其中 `Status` 列为终审确认状态（`confirmed` 表示多源证据确认的单一 `Cell Ontology` 身份，`unresolved` 表示连续分化过渡态或竞争身份待定群），`Top COSG Markers` 为在原始计数上按 `COSG`（余弦空间特异性标志基因算法）筛选出的各簇代表标志基因（输出目录 `./runs/quickstart/` 中同时生成了 `annotated.h5ad` 与 `analysis/review/decision-tree.html`）：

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
