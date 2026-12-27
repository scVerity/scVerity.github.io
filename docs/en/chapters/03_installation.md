# Installation, API Setup & Quickstart

Run one unified installer (`scripts/install.sh`) on Linux servers, macOS, or Windows WSL2 Ubuntu terminals to auto-detect CPU/GPU hardware (configuring multi-core CPU inference automatically when no NVIDIA GPU is present), build isolated Python 3.11 and R 4.4 environments from scratch, and download pretrained weights for `scManifold` (`scVerity`'s pan-organ human reference classifier) and `Cell Ontology`. All terminal outputs below are verbatim captures from a fresh clean-room installation.

:::{dropdown} Need Conda/Mamba or GitHub CLI (gh) first? Click for 4-line user-space install
No `sudo` privileges required:

```bash
curl -fsSL -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh" && mamba install -y -c conda-forge gh
gh auth login
```
:::

## 1. Clone and Run the One-Line Installer

On shared clusters with small `$HOME` quotas, append `--target /path/to/scratch/scverity-runtime` to store environments and weights on a larger volume:

```bash
gh repo clone HorizonGazer/scVerity
cd scVerity
bash scripts/install.sh --link-bin --pull-assets
export PATH="$HOME/.local/bin:$PATH"   # Add to ~/.bashrc or ~/.zshrc to persist
```

## 2. Configure Your Model API Once & Verify Health

All normalization, differential expression, and QC count models execute locally—**raw count matrices are never uploaded**. Save any OpenAI-compatible API endpoint once (`~/.config/scverity/llm`, `0600` permissions) and run `scverity doctor --strict`:

```bash
scverity init-config -i
scverity doctor --strict
```

Verbatim `scverity doctor --strict` output (`provider_v3` points to `scmanifold_full39.pt`, and `kg407` points to the curated human marker index):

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

## 3. Run Your First Annotation in 2 Minutes

Annotate the bundled 420-cell human bone-marrow Ensembl-ID dataset and print the cluster summary table:

```bash
scverity annotate .scverity-runtime/data/sample-h5ad/quickstart_cohort_B_ensembl.h5ad \
  --output ./runs/quickstart

scverity tui clusters --output ./runs/quickstart
```

Verbatim `scverity annotate` terminal output (note: the CLI emits one bilingual summary line from the local marker retrieval check alongside the 5 resolved artifact paths):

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

Verbatim `scverity tui clusters --output ./runs/quickstart` output (the CLI prints the bilingual table header exactly as shown below, listing cell counts, `confirmed` vs. `unresolved` status, `Cell Ontology` IDs, and top 5 raw-count `COSG` markers):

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
