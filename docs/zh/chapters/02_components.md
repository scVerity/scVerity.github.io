# 第 2 章 · 三阶段闭环架构与六大生物信息学组件

承接第 1 章提出的双层科学动机，`scVerity` 现行框架由 **Stage 0 盲态准入**与 **Stage 1–3 闭环推理引擎**共六大生物信息学组件构成（[图 2.1](#fig-zh-ch02-arch)）。全系统严格遵循一条定量生信准则：**方差稳定化变换与批次整合仅用于构建拓扑邻域图，而所有差异表达检验、环境污染剥离与细胞身份终审均回到未变形的原始整数 UMI 计数矩阵上执行。**

```{figure} ../_static/figures/three-stage-architecture-zh.svg
:name: fig-zh-ch02-arch
:width: 100%
:align: center

**图 2.1 · scVerity 现行三阶段闭环系统架构图**：从异构 `.h5ad` 盲态准入（Stage 0）与双通道高召回提名出发，依次经过受控去批次与供者配对定量表征（Stage 1）、簇与单细胞双尺度暂定初判（Stage 2），进入假设驱动的非破坏性质控、近缘选簇对比与事务性局部拆合复核（Stage 3），任何未达跨供者定量门控的结构试改自动回滚。
```

---

## 2.1 各阶段输入、生信职责与核心产物总表

| 阶段 | CLI 入口 | 核心输入 | 生物信息学方法与核心职责 | 标准输出产物 |
| :--- | :--- | :--- | :--- | :--- |
| **Stage 0 · 盲态准入** | `parse-h5ad` / `normalize-h5ad` / `admit` | 任意 `.h5ad`（`X`、`layers/*` 或 `raw.X`；Symbol 或 `ENSG`） | 验证非负整数 UMI 计数；Ensembl 映射至 HGNC 符号；剥离作者标签；由高丰度实质转录本推断器官（`UBERON`）及 `donor/sample/batch` 嵌套；32-hex 盲态条码投影。 | `intake/study.json`、`admission/counts.h5ad` |
| **先验层 · 双通道提名** | `Provider V3` + `KG407` | 盲态整数计数矩阵 + 解剖部位先验 | **连续流形通道**：预训练测地线流形 `P0 Provider V3` 输出 201 个规范 `CL` 类的逐细胞局部后验；**离散知识通道**：无同源泄露过滤后的 `KG407`、`cl.obo` 与 `Uberon` 候选面板。 | `admission/provider/bundle/`、`retrieval-profiles.json` |
| **Stage 1 · 定量表征** | `describe` + `summarize` | 盲态计数矩阵 + 供者/批次列 + 双通道提名 | `scIB` 过度校正守卫受控 `Harmony`；`SCTransform v2` + PCA/UMAP + 多尺度稳定 Leiden；原始计数 `COSG` + 供者内配对伪批量 `edgeR-QLF` + `fgsea` 生成正负标志证据与竞争假设。 | `analysis/evidence.json`、`geometry.npz`、`report.json` |
| **Stage 2 · 双尺度初判** | `decide` | `analysis/report.json` + 逐条码局部证据 | 联合簇级跨供者统计与单细胞后验/标志检出，给出每簇及每细胞的暂定 `CL` 身份，显式暴露近缘竞争簇、疑似双细胞与簇内稀有亚群线索。 | `analysis/decision/decision.json`、`cell-annotations.csv.gz` |
| **Stage 3 · 闭环复核** | `review`（调度 `qc` / `decontx` / `doublet` / `contrast`） | Stage 1/2 证据轴 + 原始整数计数 | 四维非破坏性质控（`3-MAD`、`DecontX`、`scDblFinder`、`UCell` 应激）；同超谱系近缘选簇对比；单细胞稀有成员细化；定量门控局部试拆（Split）/试合（Merge）与自动回滚。 | `analysis/review/review.json`、`decision-tree.html` |
| **离线审计与导出** | `check` + `inspect` + `export-h5ad` | Stage 1–3 产物 + 原始 `.h5ad` | 双路径独立细胞守恒对账（零静默丢细胞）；无损写回 16 列标准 `.obs` 字段；若有冻结参考真值表，离线计算 `Cell Ontology` `is_a` 得分。 | `annotated.h5ad`、`inspection.json`、`pipeline-summary.json` |

---

## 2.2 组件一与二：Stage 0 防泄露盲态准入与双通道提名先验

1. **异构 `.h5ad` 自动转标与防泄露屏障**：Stage 0 自动识别隐藏在 `layers/raw_umi` 或 `raw.X` 中的真实非负整数 UMI 矩阵，将 Ensembl 基因 ID 标准化为权威 HGNC 基因符号；同时**物理剥离全部作者注释列**、单向散列细胞条码，并在检索 `KG407` 知识库时自动剔除与输入队列同源的文献记录（`author_labels_read = false`），杜绝评测数据泄露。
2. **连续流形 `P0 Provider V3` + 离散本体 `KG407` 互补提名**：
   - `P0 Provider V3` 在百万级跨器官人类单细胞图谱（28,231 基因 → 201 个标准 `Cell Ontology` 类）上经测地线流形对齐与组件消融精简训练而成，擅长在十细胞级极低频尺度上捕捉稀有谱系（如神经嵴源施万细胞、胰岛 $\varepsilon$ 细胞）的局部邻域信号；
   - `KG407` 与 `cl.obo` 提供解剖学兼容的正向核心标志与**互斥排他标志（negative markers）**，为后续统计证伪提供明确靶标。

---

## 2.3 组件三：`scIB` 守卫受控去批次、多尺度拓扑与供者配对统计（Stage 1）

盲目对所有多供者队列执行强批次校正极易抹平稀有细胞亚群（over-correction）。如 [图 2.2](#fig-zh-ch02-multiscale) 所示，Stage 1 通过两项机制保障流形拓扑既稳健又不损伤细粒度生物学差异：

```{figure} ../_static/figures/tutorial_multiscale_and_scib.png
:name: fig-zh-ch02-multiscale
:width: 100%
:align: center

**图 2.2 · Stage 1 多尺度 Leiden 拓扑保留与 `scIB` 过度校正守卫实测（成人胰岛队列）**：（A–C）在 `SCTransform v2` 残差主成分流形上同步评估粗粒度（`coarser`）、多随机种子稳定性优选基准粒度（`selected`，14 簇）与细粒度（`finer`）分区；（D）`--integration auto` 定量评估候选 `Harmony` 整合：尽管批次局部总变差（`local_tv`）由 `0.614` 降至 `0.401`，但检测到最差核心生物学程序邻域保真度发生退化（`worst_program_bio_delta = -0.0204`），自动触发 `retained_baseline_overcorrection_guard` 保留未受损基线流形。
```

在选定的基准分簇上，Stage 1 回到**原始整数 UMI 计数矩阵**执行三路互补定量表征：
- **`COSG` 余弦空间特异性标志排序**：快速锁定簇特异表达转录本；
- **供者内配对伪批量 `edgeR-QLF` 检验**：按 `donor × cluster` 聚合原始计数并控制供者个体效应，验证候选标志基因是否在独立供者间可重复富集；
- **`fgsea` 通路富集**：定量区分细胞周期增殖、干扰素刺激、代谢状态与解离应激轴。

---

## 2.4 组件四与五：双尺度初判（Stage 2）与闭环复核（Stage 3）

Stage 2（`decide`）在不改动分簇边界的前提下融合簇级跨供者统计与单细胞局部证据，输出暂定 `CL` 初判并标记所有边界争议；Stage 3（`review`）则按需启动三类闭环证据检验：

1. **四维非破坏性分层质控**：
   - **批次内分层 `3-MAD` 低 RNA 保护**：将低 UMI 离群细胞标为 `low_rna_outlier_retained` 而非一刀切删除，保留天然低 RNA 的静息淋巴细胞与血管内皮；
   - **`DecontX` 环境游离 RNA 剥离**：量化外分泌酶（`PRSS1`）、胰岛素（`INS`）或免疫球蛋白（`IGKC`）跨簇背景沾染；
   - **物理通道感知的 `scDblFinder`**：仅在存在真实微流控捕获通道时输出二值双细胞判定，缺物理通道时自动降级为 `score_only` 探索分值；
   - **`UCell` 无参秩次解离应激解耦**：量化即刻早期（`FOS/JUN`）与热休克（`HSPA1A`）模块分值，核验剔除应激基因后的内源谱系核心 RNA 保留率。
2. **同超谱系近缘选簇对比与单细胞级成员细化**：在两个竞争亚型簇之间直接运行原始计数配对对比（消除远缘大群的背景稀释），并对嵌在主簇内部但具备强排他转录因子的十细胞级稀有群体直接执行单细胞条码级重判。
3. **带定量门控与自动回滚的局部试拆（Split）与试合（Merge）**：
   - **试拆门控**：子群差异须跨供者复现，且核心区分程序满足 `AUC >= 0.70`、阳性检出率差值 `>= 10 pp`；若仅切出单供者批次或纯 `FOS/JUN` 应激梯度则立即回滚；
   - **试合门控**：相邻同身份簇须在 `>= 3` 名独立供者上满足 `±10 pp` 双单侧等效性检验（TOST）且残余差异 `AUC < 0.64`，方可合并。

---

## 2.5 组件六：离线双路径细胞守恒对账与可溯源交付

流程冻结前，`scverity check` 与 `inspect` 从**准入工作细胞轴**与**决策树叶节点流转轴**执行独立双路径核算（`total_discrepancies == 0`），确保无任何单细胞被静默丢弃或重复统计，最终无损导出 16 列标准 `annotated.h5ad` 与交互式可视化证据树 `decision-tree.html`。
