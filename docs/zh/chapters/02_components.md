# 2. 三阶段闭环框架

在单细胞分析中，质控阈值、分簇粒度与细胞身份判断相互依赖：未知身份前按全局低 UMI 或高应激硬删细胞容易误删静息淋巴细胞、内皮细胞或解离应激实质细胞；未知竞争谱系前固定单一聚类分辨率则容易同时出现主群过分与稀有群漏分。

`scVerity` 以**单细胞为注释单位、聚类簇为共享证据单位、独立供者为复现单位**，采用带回环的三阶段架构（[图 2.1](#fig-zh-ch02-arch)）。降维与去批次仅用于构图，所有差异表达、污染估计与身份复核均在原始整数 UMI 计数上完成。

```{figure} ../_static/figures/three-stage-architecture-zh.svg
:name: fig-zh-ch02-arch
:width: 100%
:align: center

**图 2.1 · scVerity 系统架构**：Stage 0 完成异构 `.h5ad` 标准化与盲态投影；流形分类器 `P0 Provider V3` 与知识库 `KG407` 提供候选提名；Stage 1–3 依次完成跨供者定量表征、双尺度初判以及带回退机制的质控、近缘对比与局部拆合复核。
```

## 2.1 各阶段职责与主要产物

| 阶段 | CLI 子命令 | 主要计算内容 | 核心输出 |
| :--- | :--- | :--- | :--- |
| **Stage 0 · 准入与转标** | `parse-h5ad` / `normalize-h5ad` / `admit` | 定位非负整数 UMI 层；Ensembl 转 HGNC 符号；剥离作者标签列；由高丰度实质基因推断器官与 `donor/sample/batch` 嵌套关系。 | `intake/study.json`、`admission/counts.h5ad` |
| **先验层 · 双通道提名** | `Provider V3` + `KG407` | `P0 Provider V3`（28,231 基因 → 201 `CL` 类）输出逐细胞流形后验；`KG407` 与 `cl.obo` 检索解剖兼容的正负标志面板（自动屏蔽同源文献）。 | `admission/provider/bundle/`、`retrieval-profiles.json` |
| **Stage 1 · 建图与定量统计** | `describe` + `summarize` | `scIB` 守卫受控 `Harmony`；`SCTransform v2` 建图与多尺度稳定 Leiden；原始计数 `COSG`、供者配对伪批量 `edgeR-QLF` 与 `fgsea`。 | `analysis/evidence.json`、`geometry.npz`、`report.json` |
| **Stage 2 · 双尺度初判** | `decide` | 对齐簇级跨供者统计与逐细胞后验/标志表达，给出每簇与每细胞的暂定 `CL` ID，标记竞争近缘簇与潜在稀有亚群。 | `analysis/decision/decision.json`、`cell-annotations.csv.gz` |
| **Stage 3 · 复核与局部拆合** | `review`（调用 `qc` / `decontx` / `doublet` / `contrast`） | 非破坏性四维质控、同超谱系近缘选簇对比、单细胞级稀有成员改判，以及带统计门控的局部试拆（Split）/试合（Merge）。 | `analysis/review/review.json`、`decision-tree.html` |
| **对账与导出** | `check` + `inspect` + `export-h5ad` | 核验工作细胞轴与决策树叶节点计数一致（`discrepancy = 0`），向 `.h5ad` 副本写入 16 列标准聚类、注释与质控字段。 | `annotated.h5ad`、`inspection.json` |

## 2.2 Stage 1 受控去批次与多尺度分区

无条件强行整合多供者数据容易抹平低频稀有亚群。`--integration auto` 在拟合候选 `Harmony` 后同时评估批次混合度（局部总变差 `local_tv`）与核心生物学程序邻域保真度（`worst_program_bio_delta`）：一旦生物学保真度下降超出阈值，即回退保留 `SCTransform v2` 基线流形（[图 2.2](#fig-zh-ch02-multiscale)）。

```{figure} ../_static/figures/tutorial_multiscale_and_scib.png
:name: fig-zh-ch02-multiscale
:width: 100%
:align: center

**图 2.2 · 多尺度 Leiden 分区与 `scIB` 过度校正守卫（成人胰岛队列）**：（A–C）同步保存粗粒度（12 簇）、稳定性优选基准粒度（14 簇）与细粒度（15 簇）分区；（D）候选 `Harmony` 虽降低了 `local_tv`（`0.614 → 0.401`），但造成最差生物学程序保真度下降（`-0.0204`），触发守卫保留基线流形。
```

## 2.3 Stage 3 质控与分簇调整规则

Stage 3 不做盲目的全局硬删细胞，而是针对 Stage 2 暴露的具体争议执行三类检验：

1. **四维非破坏性质控**：
   - **分层 `3-MAD`**：在捕获批次内标记极低 UMI/基因数离群细胞并默认保留（`low_rna_outlier_retained`），结合标志基因区分天然低 RNA 细胞与碎片；
   - **`DecontX`**：估计每个细胞的局部环境游离 RNA 比例，检验跨谱系共检出信号在去污染后是否消失；
   - **`scDblFinder`**：存在物理捕获通道列时按通道模拟双细胞；缺少物理通道列时仅记录 `score_only` 分位数而不做硬删；
   - **`UCell` 应激评分**：量化即刻早期（`FOS/JUN`）与热休克（`HSPA1A`）模块活性，并检查剔除应激基因后的内源谱系转录本保留率。
2. **近缘选簇对比与单细胞成员重判**：对竞争近缘亚型的簇直接做原始计数配对对比；对嵌在大簇内部但具备明确排他标志的少量细胞（如 10–30 个细胞的施万细胞或胰岛 $\varepsilon$ 细胞），直接在单细胞层改判。
3. **局部试拆与试合门控**：
   - **试拆（Split）**：要求子群差异跨独立供者复现，且核心区分程序满足 `AUC >= 0.70`、检出率差值 `>= 10 pp`；若仅切出单供者批次或纯应激梯度则自动回滚；
   - **试合（Merge）**：要求相邻同身份簇在 `>= 3` 名供者上满足 `±10 pp` 双单侧等效检验（TOST）且残余差异 `AUC < 0.64`。
