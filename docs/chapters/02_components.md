# 第 2 章 · 系统架构与六大生物信息学组件

承接第 1 章提出的“连续流形局部几何 + 离散生物学属性约束”设计原则，`scVerity` 的现行架构由 **Stage 0 盲态准入**与 **Stage 1–3 闭环推理引擎**共六大生物信息学模块组成。全流程遵循一条铁律：**降维建图与批次整合服务于拓扑邻域发现，而一切差异表达、环境污染剥离与细胞身份裁决均严格回到未变形的原始整数 UMI 计数矩阵上执行。**

---

## 2.1 全流程阶段契约总览

| 阶段 | CLI 对应入口 | 核心输入 | 生物信息学方法与决策职责 | 核心产物 |
| :--- | :--- | :--- | :--- | :--- |
| **Stage 0 · 盲态准入与标准化** | `parse-h5ad` / `normalize-h5ad` / `admit` | 任意异构 `.h5ad`（`X`、`layers/*` 或 `raw.X`，Gene Symbol 或 Ensembl ID） | 校验非负整数 UMI 矩阵；剥离全部作者注释列防止标签泄露；基于高丰度实质转录本锚点推断器官（`UBERON`）与 `donor / sample / batch` 嵌套层级；生成 32-hex 盲态条码轴。 | `intake/study.json`、`admission/counts.h5ad`、`admission/qc.tsv` |
| **先验层 · 双通道高召回提名** | `Provider V3` + `KG407` 检索器 | 盲态整数计数矩阵 + 解剖部位上下文 | **连续流形通道**：预训练测地线流形模型 `P0 Provider V3` 输出 201 个标准 `CL` 类的逐细胞局部几何后验；**离散知识通道**：检索无源泄露过滤后的 `KG407`、`CellMarker`、`PanglaoDB` 与 `cl.obo` 层级候选。 | `admission/provider/bundle/`、`retrieval-profiles.json` |
| **Stage 1 · 受控整合与定量表征** | `describe` + `summarize` | 盲态计数矩阵 + 供者/批次轴 + 双通道提名 | `scIB` 守卫受控 `Harmony` 去批次；`SCTransform v2` + PCA/kNN/UMAP 几何建图；多分辨率 Leiden 稳定性优选；`COSG` + 供者配对伪批量 `edgeR-QLF` + `fgsea` 定量表征，生成每簇正向支撑、负向排他标志与竞争假设。 | `analysis/evidence.json`、`geometry.npz`、`partition.json`、`report.json` |
| **Stage 2 · 双尺度暂定初判** | `decide` | `analysis/report.json` + 逐条码局部标志/后验矩阵 | 在不改动细胞集合与分簇边界的前提下，联合簇级跨供者统计与单细胞局部证据，赋予每簇及每细胞暂定 `Cell Ontology` ID，标记竞争近缘亚型、疑似混合捕获与稀有亚群线索。 | `analysis/decision/decision.json`、`cell-annotations.csv.gz` |
| **Stage 3 · 质控、对比与拆合复核** | `review`（按需调度 `qc` / `decontx` / `doublet` / `contrast`） | Stage 1/2 完整证据轴 + 原始整数计数矩阵 | 非破坏性四维分层质控（`3-MAD`、`DecontX`、`scDblFinder`、`UCell` 应激解耦）；同超谱系近缘选簇对比；单细胞级稀有亚群重判；带定量验收与自动回滚的局部试拆（Split）/试合（Merge）循环。 | `analysis/review/review.json`、`decision-tree.html` |
| **审计与无损交付** | `check` + `inspect` + `export-h5ad` | Stage 1–3 全套产物 + 原始 `.h5ad` | 离线校验协议完整性、双路径细胞守恒对账（零静默丢细胞），将多尺度聚类、三阶段 `CL` 演进与质控分层无损写回原始 `.h5ad` 副本；若提供独立真值表，冻结后执行 `Cell Ontology` `is_a` 评分。 | `annotated.h5ad`、`inspection.json`、`pipeline-summary.json` |

---

## 2.2 组件一：异构 `.h5ad` 盲态准入与防泄露屏障（Stage 0）

公共数据库（GEO、CELLxGENE、Zenodo）中的 `.h5ad` 格式高度异构：原始 UMI 计数可能存放在 `layers["raw_umi"]`、`layers["counts"]` 或 `adata.raw.X`，基因索引可能为带版本号的 `ENSG00000...`，而样本元信息列名更是千差万别。Stage 0 执行三项标准化保障：

1. **原始整数计数自动定位与基因轴规范化**：自动探测并验证非负整数 UMI 矩阵，对 Ensembl ID 自动映射至权威 HGNC 基因符号并聚合重复映射，拒绝把已做 log-normalize 或中心化缩放的浮点矩阵误当作原始计数送入泊松/负二项统计模型。
2. **实质转录本驱动的解剖上下文与分层识别**：不依赖任何预设配置，直接根据样本高表达实质特征转录本共表达锚点（如 `INS/GCG/PRSS2/CPA1` 指示胰腺，`CD3D/RAG1/PTPRC/AIRE` 指示胸腺，`COL1A1/PRG4/COMP` 指示滑膜/软骨界面）及 `.obs` 基数嵌套关系，自动解析 `species`、`tissue`（映射至 `UBERON`）、`donor`、`sample` 与 `batch`。
3. **严格盲态与知识源防泄露（Holdout Source Exclusion）**：准入层自动剥离所有作者注释列（如 `cell_type`、`author_label`、`cluster_name`），将细胞条码单向散列为 32 位十六进制盲态 ID，并在知识检索阶段自动屏蔽与当前队列同源的发表文献记录（`author_labels_read = false`）。

---

## 2.3 组件二：双通道高召回提名（测地线流形 `Provider V3` + 知识图谱 `KG407`）

为兼顾第 1 章所述的连续流形邻域关系与离散本体知识，`scVerity` 采用双通道互补提名：

- **连续流形通道（`P0` 测地线流形 `Provider V3`）**：基于多器官百万级人类单细胞图谱预训练，输入词表覆盖 **28,231** 个标准人类基因，输出 **201** 个规范 `Cell Ontology` 类别的逐细胞概率分布与局部流形几何侧车特征（product geometry sidecar）。该模型专门针对单细胞局部测地线距离与跨批次稳健表示做过组件消融精简，能够在十余个细胞的极低频尺度上精准召回神经嵴施万细胞、胰岛 $\varepsilon$ 细胞等稀有群体。
- **离散属性与知识通道（`KG407` + `Uberon` + `cl.obo`）**：结合当前推断的解剖器官先验，从 407 个标准化细胞类型标志基因档案及 `Cell Ontology` 有向无环图中检索解剖学兼容的候选谱系、经典正向标志（positive markers）与互斥排他标志（negative / exclusionary markers），防止出现跨胚层或解剖部位违背常识的命名。

---

## 2.4 组件三：`scIB` 守卫受控去批次与跨供者定量表征（Stage 1）

在多供者或多测序文库队列中，无条件强行去批次往往会抹平供者特异的稀有亚群（over-correction），而完全不去批次又会导致同一细胞类型按供者裂解为多个冗余簇。Stage 1 通过两层机制解决这一矛盾：

1. **带生物学保真度守卫的自适应整合（`--integration auto`）**：在 `SCTransform v2` 正则化负二项残差提取的 PCA 空间上拟合候选 `Harmony` 整合，同时定量评估批次混合收益（局部总变差距离 `local_tv` 下降量）与核心生物学表达程序的邻域保真度变化（`worst_program_bio_delta`）。一旦检测到最差生物学程序保真度下降超过安全容忍阈值，自动触发 **`retained_baseline_overcorrection_guard`** 回退保留未受损基线流形，从源头保护稀有亚群不被抹平。
2. **多分辨率聚类与跨供者配对统计引擎**：在优选出的稳定 Leiden 分区（同步保存 `coarser / selected / finer` 三套尺度）上，回到**原始整数 UMI 计数矩阵**并行计算：
   - **`COSG`** 余弦空间特异性标志基因排序；
   - **供者内配对伪批量 `edgeR-QLF`**（准似然 $F$ 检验）：按 `donor × cluster` 聚合原始计数并控制供者主效应，检验差异信号是否在独立生物学个体间一致复现，杜绝单供者离群簇主导高显著性假阳性；
   - **`fgsea`** 基因集富集分析：量化增殖周期、干扰素响应、氧化磷酸化与解离应激等功能轴。

---

## 2.5 组件四：簇与单细胞双尺度暂定初判（Stage 2）

`scVerity` 在 Stage 2（`decide`）将每簇的跨供者差异表达摘要、排他标志缺失证据与逐条码的 `Provider V3` 后验及标志物共检出模式对齐，输出：

- 每个聚类簇的**暂定主身份**（规范 `CL` ID 与标签）及置信状态；
- 每个单细胞条码的**局部证据对齐状态**，显式标记出簇内潜伏的异质性少数派成员（如混在主内分泌簇边缘的 `GHRL+` $\varepsilon$ 细胞，或混在间质簇中的 `SOX10+` 施万细胞），作为 Stage 3 重点核查的靶标清单。

---

## 2.6 组件五：非破坏性四维质控、近缘对比与事务性拆合回环（Stage 3）

Stage 3（`review`）是整套框架提升注释精度与生物学可信度的核心闭环。它不执行盲目的全局硬删细胞，而是围绕 Stage 2 暴露的具体冲突假设执行四项受控动作：

### 1. 四维分层非破坏性质控（Non-Destructive Multi-Axis QC）

- **供者/批次内分层 `3-MAD` 离群诊断**：在每个捕获批次内部识别极低 UMI/基因数或异常高线粒体比例细胞，但默认**非破坏性保留并打标**（`low_rna_outlier_retained`），结合谱系特异性标志检出区分“静息态低 RNA 真实细胞（如幼稚 T 细胞、血管内皮）”与“膜破损碎片”；
- **`DecontX` 环境游离 RNA 定量剥离**：估计每个液滴的环境背景渗漏比例（`qc_decontx_contamination`），专门鉴别外分泌腺酶（`PRSS1`/`CPA1`）、胰岛素（`INS`）或免疫球蛋白（`IGKC`）跨簇背景沾染，检验候选标志基因在去污染后是否依然成立；
- **物理捕获单元感知的 `scDblFinder` 双细胞评估**：严格按物理液滴捕获通道（`10x` lane / `inDrop` library）分层模拟人造双细胞。若输入数据缺少真实物理捕获通道列，自动降级为 `score_only` 探索分值而不做伪精确硬删；对高分混合信号群体，进一步结合**双亲本中位 UMI 比值检验**区分技术双细胞与真实发育过渡态；
- **`UCell` 无参秩次解离应激解耦（`--mode stress`）**：基于单细胞内部基因秩次计算即刻早期基因（`immediate_early`：`FOS/JUN/EGR1/ATF3`）与热休克反应（`heat_shock`：`HSPA1A/HSPA1B/DNAJB1`）活性分值，并统计**剔除应激基因后（stress-disjoint）的内源谱系核心转录本保留率**，从而把“携带高 `FOS/JUN` 的真实软骨/内分泌/免疫细胞”准确归还给其本体谱系，而非错判为未知簇或粗暴丢弃。

### 2. 同超谱系近缘选簇对比（Sibling Contrast）与单细胞级细化

当两个簇或同一簇内的亚群竞争近缘亚型（如胰岛 $\gamma$/PP 细胞 vs $\alpha$/$\beta$ 细胞、巨噬细胞 vs 肥大细胞、皮质 vs 髓质胸腺上皮）时，Stage 3 调度 `contrast` 在原始计数上执行**配对选簇直接对比**，消除全局背景簇稀释效应；对于嵌在大簇内部但具备明确排他转录程序且跨样本一致的少量细胞（如 10–30 个细胞的施万细胞或 $\varepsilon$ 细胞），直接在**单细胞成员层（member-level refinement）**完成精确改判。

### 3. 带定量门控与自动回滚的局部试拆（Split）与试合（Merge）

- **何时试拆（Split）**：仅当簇内存在互斥的核心谱系程序、跨独立供者一致复现，且拆分后子群间核心区分程序达到预设效应量与曲线下面积（如 `AUC >= 0.70` 且检出率差值 `>= 10 pp`）时，拆分才被采纳；若拆分仅切出单供者批次或纯 `FOS/JUN` 应激梯度，立即**事务性回滚**。
- **何时试合（Merge）**：仅当两个相邻簇共享同一核心 `Cell Ontology` 身份、在至少 3 个独立供者上满足双单侧等效性检验（`±10 pp` TOST）且残余差异 `AUC < 0.64`（即差异仅源于测序深度、环境背景或轻度应激）时，合并为统一生物学群体。

---

## 2.7 组件六：双路径细胞守恒对账与可溯源交付

每次运行结束前，`scverity check` 与 `scverity inspect` 离线执行**双路径独立对账（Dual-Path Audit）**：分别从准入工作细胞轴与决策树叶节点流转路径独立核算输入细胞数、保留细胞数、删除细胞数及跨阶段交叉映射矩阵，确保 **`total_discrepancies == 0`**（无任何细胞被静默遗漏或重复计数），最终输出：

1. **`annotated.h5ad`**：保留原始基因计数矩阵不变，在 `.obs` 中写入多尺度聚类（`coarser / selected / finer`）、三阶段 `Cell Ontology` 演进（`provider_top1_cl` → `stage2_tentative_cl` → `final_reviewed_cl` / `final_reviewed_label`）及完整质控分层列；
2. **`analysis/review/decision-tree.html`**：独立无外部依赖的交互式决策树网页，完整呈现每个群从双通道提名、跨供者统计证据、质控剥离到最终裁决或未决原因（unresolved root cause）的证据链。
