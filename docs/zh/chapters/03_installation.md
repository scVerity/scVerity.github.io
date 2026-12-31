# 安装与快速上手

在 Linux 服务器、macOS 或 Windows WSL2（Ubuntu）终端中运行仓库自带的 `scripts/install.sh`，即可自动检测 GPU / CPU 硬件（无 NVIDIA GPU 时自动配置多核 CPU 推理），创建隔离的 Python 3.11 与 R 4.4 环境，并拉取预训练参考模型与 Cell Ontology 本体资源。

:::{dropdown} 尚未安装 Conda/Mamba 或 GitHub CLI (gh)？展开免 sudo 用户态安装步骤
```bash
curl -fsSL --connect-timeout 8 -o Miniforge3.sh "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh" \
  || curl -fsSL -o Miniforge3.sh "https://mirrors.tuna.tsinghua.edu.cn/github-release/conda-forge/miniforge/LatestRelease/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh" && conda activate && "$HOME/miniforge3/bin/conda" init && mamba install -y -c conda-forge gh git
gh auth login
```
:::

## 1. 安装运行环境与参考资源

克隆 [`HorizonGazer/scVerity`](https://github.com/HorizonGazer/scVerity) 仓库并执行安装脚本。国内网络访问受限时脚本会自动回退至镜像源；若共享集群的 `$HOME` 目录配额有限，可附加 `--target /数据盘路径/scverity-runtime` 将环境与模型权重存放至数据盘：

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity
bash scripts/install.sh --link-bin --pull-assets
export PATH="$HOME/.local/bin:$PATH"   # 建议写入 ~/.bashrc 或 ~/.zshrc
```

## 2. 配置模型接口与环境自检

归一化、差异表达统计与单细胞质控均在本地计算，原始单细胞计数矩阵不会外发。首次使用时运行 `scverity init-config -i` 配置任意兼容 OpenAI 接口的模型服务（例如 DeepSeek `https://api.deepseek.com/v1` + `deepseek-chat`、OpenAI 或本地部署的 vLLM 服务；凭据以 `0600` 权限保存在 `~/.config/scverity/llm`），随后通过 `scverity doctor --strict` 检查运行依赖：

```bash
scverity init-config -i
scverity doctor --strict
```

当各项检查均显示 `[OK]` 且退出码为 0 时，安装即已完成。

## 3. 运行示例数据

使用随资产包拉取的人类骨髓示例数据（420 个细胞，Ensembl 基因 ID）执行批处理注释，并在终端查看细胞簇注释汇总表：

```bash
scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/quickstart

scverity tui clusters --output ./runs/quickstart
```

`scverity tui clusters --output ./runs/quickstart` 输出结果如下（其中 `Status = confirmed` 表示标志基因与质控检验支持单一 Cell Ontology 类型，`Top COSG Markers` 列出在原始计数上特异度最高的前 5 个标志基因）：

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
