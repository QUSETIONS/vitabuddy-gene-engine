# 模型资料卡：癫痫（`epilepsy`）

- 生成日期：2026-09-27　版本：0.1-draft
- 分组：神经/精神
- 结论：**可研究复现** —— 有同结局评分且有东亚评估证据，但中国目标人群**年龄别**新发率尚未取得（现有基线为全国汇总估计，缺少逐 5 岁年龄组的分癌种率表），无法计算个人绝对风险；也不能只凭遗传百分位定疾病等级。

## 1. 结局与期限
- 候选结局：癫痫（ICD-10 G40–G41）
- 预测期限：未锁定（结局名称与预测期限仍为草案，需与临床/流行病学审核人共同锁定后才能进入建模。）

## 2. 适用条件
- 状态：未锁定。适用地区/年龄/性别或器官条件/祖源/既往病史规则尚未逐病种锁定。
- 待核对的单基因/高外显率基因线索：SCN1A, SCN1B, KCNQ2, CDKL5, STXBP1, GABRG2, DEPDC5, TSC1, TSC2

## 3. 中国人群基线
- 已核实记录：0 条；已找到的量尺类型：prevalence
  - [prevalence] 癫痫（全人群）：7.0‰（约 0.7%），中国抗癫痫协会引用的国内最新流行病学资料，全国，估计约 900 万患者（其中活动性癫痫约 600 万），来源：中国抗癫痫协会（CAAE）公开资料；国内调查报告的患病率区间约 4‰–7‰（**未核实**）
- 已有已核实的中国发病率记录（**不是**年龄别率，不足以支撑个人绝对风险）：**否**
- 缺口：中国癫痫年龄别发病率未取得；国内调查多为患病率且以局部地区为主
- 缺口：首次发病年龄集中在儿童与青少年，但缺少全国分年龄发病率表

**竞争死亡率（partial）**：UN World Population Prospects 2024（经 Our World in Data 分发），粒度 10 岁年龄组、男女合并、2015/2019/2023 三年
- 2023 年示例（/10 万）：<9 64.1、10-19 28.8、20-29 62.0、30-39 92.9、40-49 186.7、50-59 499.0、60-69 1372.5、70-79 3415.0、80-89 10713.8、90-99 27605.0、100+ 58976.1
- 限制：10 岁组太粗，正式模型需要 5 岁组
- 限制：未分性别
- 限制：为 UN WPP 模型估计值，非中国官方登记死亡数据

## 4. 生活/临床因素
- 尚未取得该病种已验证联合模型中真实使用的因素定义、系数、参考组与缺失处理方案。

## 5. 遗传评分
- PGS Catalog 中同结局评分：**7 个**；其中带东亚评估样本记录：**5 个**
- 命中的本体性状：epilepsy(MONDO_0005027)

| PGS ID | 报告性状 | 变异数 | 权重类型 | 原始构建 | 东亚开发 | 东亚评估 | 文件 |
| --- | --- | ---: | --- | --- | --- | --- | --- |
| PGS018991 | Epilepsy | 65 | beta | GRCh38 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS018991/ScoringFiles/PGS018991.txt.gz) |
| PGS018992 | Epilepsy | 300225 | beta | GRCh38 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS018992/ScoringFiles/PGS018992.txt.gz) |
| PGS018993 | Epilepsy | 16624 | beta | GRCh38 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS018993/ScoringFiles/PGS018993.txt.gz) |
| PGS018994 | Epilepsy | 983823 | beta | GRCh38 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS018994/ScoringFiles/PGS018994.txt.gz) |
| PGS018995 | Epilepsy | 997881 | beta | GRCh38 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS018995/ScoringFiles/PGS018995.txt.gz) |

**东亚人群上已报告的性能：**

| PGS ID | 样本量 | 病例/对照 | 祖源 | OR | HR | AUROC | C-index | PMID |
| --- | ---: | --- | --- | --- | --- | --- | --- | --- |
| PGS018991 | 18476 | 123.0/18353.0 | Han Chinese |  |  | 0.700836220480115 |  | 41094136 |
| PGS018992 | 18476 | 123.0/18353.0 | Han Chinese |  |  | 0.700663899789981 |  | 41094136 |
| PGS018993 | 18476 | 123.0/18353.0 | Han Chinese |  |  | 0.701523288321751 |  | 41094136 |
| PGS018994 | 18476 | 123.0/18353.0 | Han Chinese |  |  | 0.700272302129113 |  | 41094136 |
| PGS018995 | 18476 | 123.0/18353.0 | Han Chinese |  |  | 0.700600553109547 |  | 41094136 |

- 遗传评分缺口：
  - 效应等位基因方向、参考基因组版本、位点匹配率与缺失率尚未对本项目 WGS 调用集核对
  - 评分文件的 SHA-256、许可证与下载时间尚未逐文件登记
  - 尚无模型预先声明的缺失位点/质控失败处理方案

## 6. 单基因病证据（ClinGen）
- ClinGen 中与该病种标签相关的基因-疾病对：131 条；命中项目基因线索的：10 条

| 基因 | 疾病 | 遗传方式 | ClinGen 分级 | 日期 |
| --- | --- | --- | --- | --- |
| DEPDC5 | focal epilepsy | AD | Definitive | 2018-08-07T04:00:00.000Z |
| GABRG2 | epilepsy | AD | Definitive | 2020-01-21T17:00:00.000Z |
| KCNQ2 | neonatal-onset developmental and epileptic encephalo | AD | Definitive | 2022-06-21T04:00:00.000Z |
| KCNQ2 | neonatal encephalopathy with non-epileptic myoclonus | AD | Definitive | 2022-02-15T20:00:00.000Z |
| SCN1A | generalized epilepsy with febrile seizures plus | AD | Definitive | 2019-09-06T19:43:57.485Z |
| SCN1A | Dravet syndrome | AD | Definitive | 2019-08-20T16:00:00.000Z |
| SCN1A | genetic developmental and epileptic encephalopathy | AD | Definitive | 2025-12-16T18:00:00.000Z |
| SCN1B | generalized epilepsy with febrile seizures plus | AD | Definitive | 2022-12-13T17:00:00.000Z |
| SCN1B | genetic developmental and epileptic encephalopathy | AR | Definitive | 2022-01-04T21:10:51.949Z |
| STXBP1 | genetic developmental and epileptic encephalopathy | AD | Definitive | 2017-10-20T16:00:00.000Z |
| AARS1 | developmental and epileptic encephalopathy, 29 | AR | Definitive | 2025-12-19T17:00:00.000Z |
| ABAT | genetic developmental and epileptic encephalopathy | AR | Moderate | 2022-04-19T16:00:00.000Z |
| ADAM22 | developmental and epileptic encephalopathy | AR | Definitive | 2026-04-07T16:00:00.000Z |
| ADRA2B | epilepsy | AD | Refuted | 2024-06-18T16:00:00.000Z |
| ALDH7A1 | pyridoxine-dependent epilepsy | AR | Definitive | 2019-07-26T16:00:00.000Z |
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
