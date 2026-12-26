# 模型资料卡：ALS(渐冻症)（`als`）

- 生成日期：2026-09-27　版本：0.1-draft
- 分组：神经/精神
- 结论：**不可评级** —— PGS Catalog 全量元数据（6,991 个评分）中确认没有以该疾病为结局的评分，遗传评分环节无法建立，因此不评级。

## 1. 结局与期限
- 候选结局：肌萎缩侧索硬化（ICD-10 G12.2）
- 预测期限：未锁定（结局名称与预测期限仍为草案，需与临床/流行病学审核人共同锁定后才能进入建模。）

## 2. 适用条件
- 状态：未锁定。适用地区/年龄/性别或器官条件/祖源/既往病史规则尚未逐病种锁定。
- 待核对的单基因/高外显率基因线索：SOD1, C9orf72, TARDBP, FUS, TBK1, NEK1, KIF5A

## 3. 中国人群基线
- 已核实记录：5 条；已找到的量尺类型：age_distribution, incidence, prevalence
  - [incidence] 肌萎缩侧索硬化（城市参保人群）：粗发病率 1.65/10 万（2016）（95%CI 1.33–2.01），2016（数据 2012–2016），中国城镇职工与城镇居民基本医疗保险覆盖约 4.3 亿人，来源：Xu L, et al. J Neurol Neurosurg Psychiatry 2020;91(5):520-525（已核实）
  - [prevalence] 肌萎缩侧索硬化（城市参保人群）：粗患病率 2.91/10 万（2016）（95%CI 2.31–3.58），2016（数据 2012–2016），同上，来源：同上（已核实）
  - [incidence] 肌萎缩侧索硬化（标化到 2010 年人口）：1.62/10 万（95%CI 1.58–1.67），2016，同上，来源：同上（已核实）
  - [prevalence] 肌萎缩侧索硬化（标化到 2010 年人口）：2.97/10 万（95%CI 2.91–3.03），2016，同上，来源：同上（已核实）
  - [age_distribution] 肌萎缩侧索硬化：发病与患病率在 75–79 岁组达峰；发病与诊断年龄低于发达国家，2016，同上，来源：同上（已核实）
- 已有已核实的中国发病率记录（**不是**年龄别率，不足以支撑个人绝对风险）：**是**
- 缺口：仅覆盖城镇医保参保人群，农村人群代表性不足；未取得分年龄组具体率值（需原文表格）

**竞争死亡率（partial）**：UN World Population Prospects 2024（经 Our World in Data 分发），粒度 10 岁年龄组、男女合并、2015/2019/2023 三年
- 2023 年示例（/10 万）：<9 64.1、10-19 28.8、20-29 62.0、30-39 92.9、40-49 186.7、50-59 499.0、60-69 1372.5、70-79 3415.0、80-89 10713.8、90-99 27605.0、100+ 58976.1
- 限制：10 岁组太粗，正式模型需要 5 岁组
- 限制：未分性别
- 限制：为 UN WPP 模型估计值，非中国官方登记死亡数据

## 4. 生活/临床因素
- 尚未取得该病种已验证联合模型中真实使用的因素定义、系数、参考组与缺失处理方案。

## 5. 遗传评分
- PGS Catalog 中同结局评分：**0 个**；其中带东亚评估样本记录：**0 个**
- ⚠ 目录中没有以该疾病为结局的评分，也没有可用的相关性状代理评分。

- 遗传评分缺口：
  - 效应等位基因方向、参考基因组版本、位点匹配率与缺失率尚未对本项目 WGS 调用集核对
  - 评分文件的 SHA-256、许可证与下载时间尚未逐文件登记
  - 尚无模型预先声明的缺失位点/质控失败处理方案

## 6. 单基因病证据（ClinGen）
- ClinGen 中与该病种标签相关的基因-疾病对：42 条；命中项目基因线索的：7 条

| 基因 | 疾病 | 遗传方式 | ClinGen 分级 | 日期 |
| --- | --- | --- | --- | --- |
| C9orf72 | frontotemporal dementia and/or amyotrophic lateral s | AD | Definitive | 2021-09-21T03:02:09.665Z |
| FUS | amyotrophic lateral sclerosis type 6 | AD | Definitive | 2021-10-12T18:36:01.087Z |
| KIF5A | amyotrophic lateral sclerosis, susceptibility to, 25 | AD | Definitive | 2022-05-26T11:00:00.000Z |
| NEK1 | amyotrophic lateral sclerosis, susceptibility to, 24 | AD | Definitive | 2022-04-29T19:25:26.542Z |
| SOD1 | amyotrophic lateral sclerosis type 1 | AD | Definitive | 2021-07-13T19:22:26.690Z |
| TARDBP | amyotrophic lateral sclerosis type 10 | AD | Definitive | 2021-07-27T16:06:23.437Z |
| TBK1 | frontotemporal dementia and/or amyotrophic lateral s | AD | Definitive | 2022-11-03T16:00:00.000Z |
| ALS2 | ALS2-related motor neuron disease | AR | Definitive | 2023-02-14T17:00:00.000Z |
| ANG | amyotrophic lateral sclerosis type 9 | AD | Limited | 2022-02-08T00:00:00.000Z |
| ANXA11 | amyotrophic lateral sclerosis type 23 | AD | Definitive | 2021-11-12T21:59:39.032Z |
| ARHGEF28 | amyotrophic lateral sclerosis | SD | Limited | 2024-03-28T19:00:00.000Z |
| ARPP21 | amyotrophic lateral sclerosis | AD | Limited | 2025-01-14T20:00:00.000Z |
| CAV1 | amyotrophic lateral sclerosis | AD | Limited | 2023-12-21T17:00:00.000Z |
| CAV2 | amyotrophic lateral sclerosis | AD | Limited | 2023-12-21T17:00:00.000Z |
| CCNF | frontotemporal dementia and/or amyotrophic lateral s | AD | Limited | 2022-04-05T23:04:55.308Z |
- 缺口：ClinVar 变异级分类（提交者、审核状态、冲突）尚未逐变异采集
- 缺口：年龄相关外显率/风险曲线资料尚未采集

## 7. 分档界线
- 高/中/低两条界线尚无指南或决策分析依据，也未预先登记审核人与版本。

## 8. 验收清单（通过 0/7）

| 验收项 | 状态 | 说明 |
| --- | --- | --- |
| 算的病和时间范围说清楚了吗？ | **部分** | 结局名称有 ICD 草案，但预测期限（未来几年、从几岁起算）尚未与临床审核人锁定。 |
| 人群基线是中国目标人群、年龄别的新发率吗？ | **否** | 中国基线只有患病率（或仅有非年龄别发病率），缺年龄别新发率。 |
| 基因权重、效应等位基因、参考基因组和检测质控都对得上吗？ | **否** | 无同结局评分，不适用。 |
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
