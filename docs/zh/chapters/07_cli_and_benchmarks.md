# 命令行参考与三大案例端到端汇总

## 常用子命令

| 子命令 | 功能说明 |
| :--- | :--- |
| `scverity annotate` | **自动批处理注释流程**：一键完成 `.h5ad` 盲态准入检查、核转录组归一化与批次整合评估、`scManifold` 流形参考投影、三阶段闭环注释，并自动导出 `annotated.h5ad`、`inspection.json`（含 `judgment_basis`）、`unresolved-hypotheses.json`、`trajectory.json` 与 `decision-tree.html`（加 `-i` 进入 `scVerity TUI` 对话框模式）。 |
| `scverity tui` | **交互式 Agent 对话框与结果查询**：打开分屏 **实时阶段看板 + Agent 自然语言对话框**；同时提供 `clusters / cluster <id> / hypotheses / trajectory / ask / resolve` 单行终端查询。 |
| `scverity parse-h5ad` / `normalize-h5ad` | 只读检查 `.h5ad` 计数层、基因轴与候选实验设计列，并生成标准化 `study.json`。 |
| `scverity hypotheses` | 导出第三阶段蒸馏出的未决/连续过渡态竞争假设（`export`），或应用专家裁决生成不可变的新一轮注释结果（`resolve`）。 |
| `scverity qc` / `decontx` / `doublet` / `contrast` | 独立执行批次内 `3-MAD` 离群与生理高线粒体核查、`--mode stress`（`UCell` 酶解应激）、`DecontX` 环境游离 RNA、`scDblFinder` 双细胞评分或原始计数配对差异对比。 |
| `scverity inspect` / `check` / `trace` / `score` | 离线生成 `inspection.json`（含三阶段 AI 判断依据）、双路径细胞守恒与账本完整性校验、决策树网页导出，以及冻结后基于独立参考标签的 `Cell Ontology` `is_a` 评分。 |
| `scverity export-h5ad` / `pseudobulk` | 将注释与质控列无损写入 `.h5ad` 副本（不改动原始计数），或按 `供者 × 细胞类型` 聚合原始整数伪批量计数矩阵。 |
| `scverity doctor` / `assets` / `init-config` | 自检 Python/R 生信栈、拉取或软链 Hugging Face 模型与教程案例（`status / link / pull`）、一次性持久化保存模型 API 配置（`-i` 交互配置）。 |

## `annotated.h5ad` 新增 `.obs` 列与三项可审计 JSON 输出

工具严格保留输入 `.h5ad` 的原始计数矩阵与用户原有元数据不变，在 `adata.obs` 中新增 16 列注释与质控字段，并同步输出三份逐字节可核验的 JSON 审计产物：

| 产物 / 字段 | 位置 | 说明 |
| :--- | :--- | :--- |
| **多分辨率聚类** | `adata.obs["scverity_leiden_{coarser,selected,finer}"]` | Stage 1 保存的粗、稳定性选定基准与细分辨率 Leiden 聚类编号。 |
| **三阶段细胞注释** | `adata.obs["{provider_top1_cl,stage2_tentative_cl,final_reviewed_cl,final_reviewed_label,annotation_status}"]` | `scManifold` 参考先验 `CL`、Stage 2 初判 `CL`、Stage 3 终审 `CL` 与标准名称，以及确认状态（`confirmed` / `unresolved`）。 |
| **非破坏性质控指标** | `adata.obs["qc_{outlier_3mad,decontx_contamination,doublet_*,technical_class}"]` | 批次内 `3-MAD` 标记、`DecontX` 环境 RNA 比例、`scDblFinder` 双细胞分值与综合质控类别。 |
| **AI 判断依据** | `inspection.json` $\to$ `clusters[*].judgment_basis` | 逐簇串联 Stage 1 跨供者统计摘要、Stage 2 暂定判词与 Stage 3 复审最终判词及单细胞成员改判明细。 |
| **未决竞争假设** | `analysis/review/unresolved-hypotheses.json` | 结构化列出连续分化过渡态、有丝分裂遮蔽群与争议成员的竞争 `CL` 假设（`H1/H2/parent`）、排他标志物与覆盖细胞数。 |
| **真实调用轨迹** | `trajectory.json` | 按时间顺序完整记录 Stage 0–3 生信步骤、`Split/Merge` 试改结果、每笔 `HTTP 200` 请求报文 SHA-256 与输入/输出 Token 账本。 |

## 三大代表性案例同快照端到端评测与轨迹总表

在同一冻结代码快照（`source_immutability_verified = true`，无预设 `--study`、无人工干预、零特定数据集规则）下顺序运行本教程的三大代表性案例，并在冻结后按 `Cell Ontology` 有向 `is_a` 规则（预测等于真值或沿 `is_a` 合法细化记对，上位泛化与跨分支记错）离线评测：

```{figure} ../_static/figures/tutorial_three_cases_comparison.png
:name: fig-zh-ch07-three-cases
:width: 100%
:align: center

三大代表性案例（Baron 成人胰岛、关节半月板、成人心脏）在同一冻结快照下的三阶段单调递进对比：（左）`Cell Ontology` `is_a` 方向准确率（ACC %）；（右）出现真值类等权 Macro-F1（%）。
```

| 案例（代表性难点） | 工作细胞（可评真值分母） | 簇数 (`S1→S3`) | 耗时 | `scManifold` 先验 ACC / Macro-F1 | Stage 2 初判 ACC / Macro-F1 | Stage 3 终审 ACC / Macro-F1 | 真实调用轨迹与未决假设账本 |
| :--- | ---: | :---: | ---: | :---: | :---: | :---: | :--- |
| **`baron`**<br>成人胰岛（高分泌背景 + 超稀有细胞召回） | `8,569` (`8,569`)<br>`0` 删细胞 · 偏差 `0` | `13 → 13` | `4.6 min`<br>(`277 s`) | `90.42% / 68.74%` | `91.50% / 73.02%` | **`95.19% / 92.69%`** | `39` 步 · `15/15` HTTP 200 · `174,086` tokens · `Split 0/0, Merge 0/0` · `5` 项假设（`209` 细胞） |
| **`meniscus`**<br>关节半月板（重度酶解应激 + 连续过渡态） | `34,962` (`27,953`)<br>`0` 删细胞 · 偏差 `0` | `10 → 11` | `9.6 min`<br>(`579 s`) | `12.45% / 61.41%` | `81.98% / 73.28%` | **`86.71% / 74.36%`** | `88` 步 · `38/38` HTTP 200 · `299,475` tokens · `Split 1/1, Merge 0/0` · `16` 项假设（`12,472` 细胞） |
| **`heart`**<br>成人心脏（40%–75% 高线粒体 + 双平台腔室） | `25,832` (`25,832`)<br>`0` 删细胞 · 偏差 `0` | `16 → 19` | `34.8 min`<br>(`2088 s`) | `23.06% / 65.10%` | `45.34% / 66.98%` | **`46.33% / 70.10%`** | `125` 步 · `54/54` HTTP 200 · `429,949` tokens · `Split 3/3, Merge 0/0` · `16` 项假设（`8,167` 细胞） |
