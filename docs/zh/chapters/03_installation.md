# 安装配置与快速上手

在 Linux 服务器、macOS 或 Windows WSL2 Ubuntu 终端中执行同一条安装脚本，即可自动识别 GPU / CPU 环境（无 NVIDIA GPU 自动配置多核 CPU 模式），从零构建独立的 Python 3.11 与 R 4.4 生信环境，并下载内置跨器官预训练参考分类模型 `scManifold` 权重与 `Cell Ontology` 本体文件。以下终端输出均采自全新零继承隔离环境的真实运行记录（未做任何删减或改写）。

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

克隆仓库并执行安装脚本（国内网络受限时自动测速切换镜像源；若集群 `$HOME` 配额较小，可追加 `--target /数据盘路径/scverity-runtime`）：

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity
bash scripts/install.sh --link-bin --pull-assets
export PATH="$HOME/.local/bin:$PATH"   # 写入 ~/.bashrc 或 ~/.zshrc 长期生效
```

## 2. 配置模型 API 并自检环境（仅需一次）

所有表达矩阵归一化、差异统计与质控计算均在本地完成，**不上传原始单细胞表达矩阵**。运行 `scverity init-config -i` 保存任意兼容 OpenAI 接口的模型服务（如 DeepSeek `https://api.deepseek.com/v1` + `deepseek-chat`、OpenAI 或本地 `vLLM`，配置以 `0600` 权限保存在 `~/.config/scverity/llm`），随后运行 `scverity doctor --strict` 自检：

```bash
scverity init-config -i
scverity doctor --strict
```

真实终端自检输出（其中 `provider_v3` 对应 `scManifold` 权重 `scmanifold_full39.pt`，`kg407` 对应内置文献标志基因参考库）：

```text
scVerity runtime check (data_root: /workspace/scVerity/.scverity-runtime)
  [Python 3.11.18] OK | Provider device: CUDA
  [R runtime]   OK (/workspace/scVerity/.scverity-runtime/environments/managed/r-runtime/bin/Rscript)
  [External assets]
    - cl_obo            [OK      ] /workspace/scVerity/.scverity-runtime/models/manifold/cl.obo
    - provider_v3       [OK      ] /workspace/scVerity/.scverity-runtime/models/manifold/scmanifold_full39.pt
    - provider_genes    [OK      ] /workspace/scVerity/.scverity-runtime/models/manifold/gene_order.tsv
    - provider_classes  [OK      ] /workspace/scVerity/.scverity-runtime/models/manifold/class_labels.tsv
    - kg407             [OK      ] /workspace/scVerity/.scverity-runtime/data/reference/kg-curated-407/receipt.json
    - msigdb_hallmark   [OK      ] /workspace/scVerity/.scverity-runtime/data/reference/gene-sets/msigdb_v2026.1_h.all.v2026.1.Hs.symbols.gmt
    - sample_h5ad       [OK      ] /workspace/scVerity/.scverity-runtime/data/sample-h5ad
    - cohort_h5ad       [OPTIONAL] data/cohorts/
```

## 3. 两分钟跑通首个示例数据

使用随安装下载的 420 细胞人类骨髓 Ensembl ID 示例数据运行全链路批处理，并打印细胞簇注释汇总表：

```bash
scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/quickstart

scverity tui clusters --output ./runs/quickstart
```

`scverity annotate` 真实终端输出（前 3 行为盲态计数投影与本地 `scManifold` 推理提示，第 4 行为文献标志基因检索汇总，末 5 行为落盘产物路径）：

```text
Projecting precalled RNA: counts and intrinsic metadata only
Verified 420 working cells; preparing native Provider
Starting one native Provider export
知识库与本次表达共同支持 2/12 个群的候选，其中 2 个群在多位供者中方向一致。候选仍需鉴别。 另有 8 个群未列候选。共同检出的细胞太少，或不同供者间的变化方向缺少一致支持。 另有 2 个群未列候选。本群或其余细胞太少，无法比较标记组合。
/workspace/scVerity/runs/quickstart/analysis/review/review.json
/workspace/scVerity/runs/quickstart/check/review-summary.json
/workspace/scVerity/runs/quickstart/result.json
/workspace/scVerity/runs/quickstart/annotated.h5ad
/workspace/scVerity/runs/quickstart/inspection.json
```

`scverity tui clusters --output ./runs/quickstart` 真实终端输出（`Status = confirmed` 表示已确认单一 `Cell Ontology` 身份，`Top COSG Markers` 为原始计数上按 `COSG` 余弦特异度排出的前 5 个标志基因）：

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
