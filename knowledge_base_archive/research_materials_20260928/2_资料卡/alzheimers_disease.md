# 模型资料卡：阿尔茨海默病（`alzheimers_disease`）

- 生成日期：2026-09-27　版本：0.1-draft
- 分组：神经/精神
- 结论：**可研究复现** —— 有同结局评分且有东亚评估证据，但中国目标人群**年龄别**新发率尚未取得（现有基线为全国汇总估计，缺少逐 5 岁年龄组的分癌种率表），无法计算个人绝对风险；也不能只凭遗传百分位定疾病等级。

## 1. 结局与期限
- 候选结局：阿尔茨海默病（晚发为主，ICD-10 G30）
- 预测期限：未锁定（结局名称与预测期限仍为草案，需与临床/流行病学审核人共同锁定后才能进入建模。）

## 2. 适用条件
- 状态：未锁定。适用地区/年龄/性别或器官条件/祖源/既往病史规则尚未逐病种锁定。
- 待核对的单基因/高外显率基因线索：APP, PSEN1, PSEN2, APOE

## 3. 中国人群基线
- 已核实记录：1 条；已找到的量尺类型：prevalence
  - [prevalence] 痴呆（dementia，65 岁以上）：5.6%（95%CI 3.5–7.6），2013–2015 调查，中国 31 省 157 个疾病监测点，18 岁以上成人 32,552 人，来源：China Mental Health Survey (CMHS), Lancet Psychiatry 2019;6:211-24（已核实）
- 已有已核实的中国发病率记录（**不是**年龄别率，不足以支撑个人绝对风险）：**否**
- 缺口：中国 AD 专项的年龄别发病率（人年）未取得；需查 AD 系统综述/meta 分析原文或 GBD 2021 导出
- 缺口：痴呆与 AD 是两个不同结局，不能混用

**竞争死亡率（partial）**：UN World Population Prospects 2024（经 Our World in Data 分发），粒度 10 岁年龄组、男女合并、2015/2019/2023 三年
- 2023 年示例（/10 万）：<9 64.1、10-19 28.8、20-29 62.0、30-39 92.9、40-49 186.7、50-59 499.0、60-69 1372.5、70-79 3415.0、80-89 10713.8、90-99 27605.0、100+ 58976.1
- 限制：10 岁组太粗，正式模型需要 5 岁组
- 限制：未分性别
- 限制：为 UN WPP 模型估计值，非中国官方登记死亡数据

## 4. 生活/临床因素
- 尚未取得该病种已验证联合模型中真实使用的因素定义、系数、参考组与缺失处理方案。

## 5. 遗传评分
- PGS Catalog 中同结局评分：**63 个**；其中带东亚评估样本记录：**10 个**
- 命中的本体性状：late-onset Alzheimer's disease(EFO_1001870); Alzheimer disease(MONDO_0004975)

| PGS ID | 报告性状 | 变异数 | 权重类型 | 原始构建 | 东亚开发 | 东亚评估 | 文件 |
| --- | --- | ---: | --- | --- | --- | --- | --- |
| PGS004863 | Alzheimer's disease | 74 | log(OR) | GRCh38 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS004863/ScoringFiles/PGS004863.txt.gz) |
| PGS000779 | Alzheimer's disease | 7 | beta | NR | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000779/ScoringFiles/PGS000779.txt.gz) |
| PGS012590 | Alzheimer's disease (excluding the APOE  | 1070111 | beta | GRCh37 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS012590/ScoringFiles/PGS012590.txt.gz) |
| PGS018906 | Alzheimers disease | 87 | beta | GRCh38 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS018906/ScoringFiles/PGS018906.txt.gz) |
| PGS018907 | Alzheimers disease | 383714 | beta | GRCh38 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS018907/ScoringFiles/PGS018907.txt.gz) |

**东亚人群上已报告的性能：**

| PGS ID | 样本量 | 病例/对照 | 祖源 | OR | HR | AUROC | C-index | PMID |
| --- | ---: | --- | --- | --- | --- | --- | --- | --- |
| PGS004863 | 528 | 191.0/337.0 | Korean | 1.186 [0.992,1.418] |  | 0.751 [0.705,0.796] |  | 37450379 |
| PGS004863 | 696 | 157.0/539.0 | Korean | 1.04 [0.871,1.243] |  | 0.637 [0.586,0.689] |  | 37450379 |
| PGS004863 | 2000 | 1000.0/1000.0 | Japanese | 1.12 |  | 0.625 [0.601,0.65] |  | 37450379 |
| PGS000779 | 112 | 33.0/79.0 | Chinese |  |  | 0.612 |  | 32775599 |
| PGS012590 | 26874 | 10610.0/16264.0 |  | 1.39 [1.34,1.44] |  | 0.78 |  | 42661068 |
| PGS018906 | 19090 | 75.0/19015.0 | Han Chinese |  |  | 0.761442370058726 |  | 41094136 |
| PGS018907 | 19090 | 75.0/19015.0 | Han Chinese |  |  | 0.755854500832676 |  | 41094136 |
| PGS018908 | 19090 | 75.0/19015.0 | Han Chinese |  |  | 0.764197388026996 |  | 41094136 |
| PGS018909 | 19090 | 75.0/19015.0 | Han Chinese |  |  | 0.759895521079849 |  | 41094136 |
| PGS018910 | 19090 | 75.0/19015.0 | Han Chinese |  |  | 0.761736173196599 |  | 41094136 |
| PGS001828 | 1802 | / |  |  |  |  |  | 34995502 |
| PGS001347 | 1704 | 129.0/1575.0 |  |  |  | 0.65316 [0.60391,0.70242] |  | 35324888 |

- 遗传评分缺口：
  - 效应等位基因方向、参考基因组版本、位点匹配率与缺失率尚未对本项目 WGS 调用集核对
  - 评分文件的 SHA-256、许可证与下载时间尚未逐文件登记
  - 尚无模型预先声明的缺失位点/质控失败处理方案

## 6. 单基因病证据（ClinGen）
- ClinGen 中与该病种标签相关的基因-疾病对：11 条；命中项目基因线索的：0 条

| 基因 | 疾病 | 遗传方式 | ClinGen 分级 | 日期 |
| --- | --- | --- | --- | --- |
| C9orf72 | frontotemporal dementia and/or amyotrophic lateral s | AD | Definitive | 2021-09-21T03:02:09.665Z |
| CCNF | frontotemporal dementia and/or amyotrophic lateral s | AD | Limited | 2022-04-05T23:04:55.308Z |
| CHCHD10 | frontotemporal dementia and/or amyotrophic lateral s | AD | Moderate | 2022-09-13T16:00:00.000Z |
| CHMP2B | frontotemporal dementia and/or amyotrophic lateral s | AD | Definitive | 2022-07-12T16:00:00.000Z |
| CYLD | frontotemporal dementia and/or amyotrophic lateral s | AD | Limited | 2023-02-23T17:00:00.000Z |
| GRN | frontotemporal dementia and/or amyotrophic lateral s | AD | Definitive | 2023-05-25T16:00:00.000Z |
| HNRNPA2B1 | inclusion body myopathy with early-onset Paget disea | AD | Moderate | 2024-10-24T19:00:00.000Z |
| SQSTM1 | frontotemporal dementia and/or amyotrophic lateral s | AD | Moderate | 2022-12-13T17:00:00.000Z |
| TBK1 | frontotemporal dementia and/or amyotrophic lateral s | AD | Definitive | 2022-11-03T16:00:00.000Z |
| TIA1 | amyotrophic lateral sclerosis 26 with or without fro | AD | Limited | 2022-10-11T17:00:00.000Z |
| VCP | inclusion body myopathy with Paget disease of bone a | AD | Definitive | 2021-12-23T22:35:10.433Z |
- 缺口：ClinVar 变异级分类（提交者、审核状态、冲突）尚未逐变异采集
- 缺口：年龄相关外显率/风险曲线资料尚未采集

## 7. 分档界线
- 高/中/低两条界线尚无指南或决策分析依据，也未预先登记审核人与版本。

## 8. 验收清单（通过 0/7）

| 验收项 | 状态 | 说明 |
| --- | --- | --- |
| 算的病和时间范围说清楚了吗？ | **部分** | 结局名称有 ICD 草案，但预测期限（未来几年、从几岁起算）尚未与临床审核人锁定。 |
| 人群基线是中国目标人群、年龄别的新发率吗？ | **否** | 中国基线只有患病率（或仅有非年龄别发病率），缺年龄别新发率。 |
| 基因权重、效应等位基因、参考基因组和检测质控都对得上吗？ | **否** | 目录层面的变异数/权重类型/构建版本已登记（见 prs 字段与评分文件登记表），但尚未对本项目 WGS 调用集做位点匹配率、等位基因方向与质控核对。 |
| 生活因素的定义和模型系数来自同一适用模型吗？ | **否** | 尚未取得任何病种的已验证联合模型系数与缺失处理方案。 |
| 遗传分数、年龄基线和个人因素在同一目标人群有联合校准/独立验证吗？ | **否** | 尚无联合模型，更无目标人群校准与独立验证。 |
| 两条分级线有证据和对应行动吗？ | **否** | 未取得任何指南或决策分析支持的 T1/T2 界线。 |
| 任一用户结果都能追溯输入、数据、代码、阈值和版本吗？ | **部分** | 采集包本身可追溯（脚本、快照日期、匹配日志、评分文件登记表齐全），但模型与阈值尚不存在。 |

## 9. 溯源
- 数据文件：raw/pgs/pgs_all_metadata_scores.csv, raw/pgs/pgs_all_metadata_performance_metrics.csv, raw/pgs/pgs_all_metadata_evaluation_sample_sets.csv, raw/pgs/pgs_all_metadata_score_development_samples.csv, raw/clingen/gene_validity_download.txt
- 脚本：scripts/disease_master.py, scripts/step1_trait_map.py, scripts/step2_pgs_slice.py, scripts/step3_clingen.py, scripts/baseline_china.py, scripts/step5_build_cards.py
- PGS Catalog 全量元数据导出，导出日期 2026-09-27；目录会持续更新，引用时须记录快照日期
- ClinGen gene-disease validity 官网 download 端点导出，文件头标注 FILE CREATED: 2026-09-27
- 人工审核人：未指定　模型版本：0.1-draft
