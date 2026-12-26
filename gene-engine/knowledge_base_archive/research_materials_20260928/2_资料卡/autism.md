# 模型资料卡：自闭症（`autism`）

- 生成日期：2026-09-27　版本：0.1-draft
- 分组：神经/精神
- 结论：**可研究复现** —— 有同结局评分可复现，但目录中没有该评分在东亚人群的评估样本记录，迁移到中国目标人群缺乏证据；只能做研究性复现，不能评级。

## 1. 结局与期限
- 候选结局：孤独症谱系障碍（ICD-10 F84）
- 预测期限：未锁定（结局名称与预测期限仍为草案，需与临床/流行病学审核人共同锁定后才能进入建模。）

## 2. 适用条件
- 状态：未锁定。适用地区/年龄/性别或器官条件/祖源/既往病史规则尚未逐病种锁定。
- 待核对的单基因/高外显率基因线索：SHANK3, NLGN3, NLGN4X, MECP2, FMR1, SCN2A, PTEN, CHD8

## 3. 中国人群基线
- 已核实记录：2 条；已找到的量尺类型：prevalence
  - [prevalence] 孤独症谱系障碍（6–12 岁儿童）：0.70%（校正应答率后估计）（95%CI 0.64–0.74），LATENT-NHC 全国多中心研究（2019–2020 发表），目标人群 142,086 名 6–12 岁儿童，125,806 人参与（88.5%），确认 363 例，来源：Zhou H, et al. Neurosci Bull 2020;36(9):961-971（LATENT-NHC Study）（已核实）
  - [prevalence] 孤独症谱系障碍（男/女，6–12 岁）：男 0.95% / 女 0.30%（95%CI 男 0.87–1.02 / 女 0.26–0.34），同上，同上，来源：同上（已核实）
- 已有已核实的中国发病率记录（**不是**年龄别率，不足以支撑个人绝对风险）：**否**
- 缺口：观测患病率 0.29% 与校正后 0.70% 是两个口径，使用时要标明
- 缺口：成人 ASD 患病率与年龄别发病率未取得

**竞争死亡率（partial）**：UN World Population Prospects 2024（经 Our World in Data 分发），粒度 10 岁年龄组、男女合并、2015/2019/2023 三年
- 2023 年示例（/10 万）：<9 64.1、10-19 28.8、20-29 62.0、30-39 92.9、40-49 186.7、50-59 499.0、60-69 1372.5、70-79 3415.0、80-89 10713.8、90-99 27605.0、100+ 58976.1
- 限制：10 岁组太粗，正式模型需要 5 岁组
- 限制：未分性别
- 限制：为 UN WPP 模型估计值，非中国官方登记死亡数据

## 4. 生活/临床因素
- 尚未取得该病种已验证联合模型中真实使用的因素定义、系数、参考组与缺失处理方案。

## 5. 遗传评分
- PGS Catalog 中同结局评分：**2 个**；其中带东亚评估样本记录：**0 个**
- 命中的本体性状：pervasive developmental disorder(MONDO_0000594); autism spectrum disorder(MONDO_0005258)

| PGS ID | 报告性状 | 变异数 | 权重类型 | 原始构建 | 东亚开发 | 东亚评估 | 文件 |
| --- | --- | ---: | --- | --- | --- | --- | --- |
| PGS002790 | Autism spectrum disorder | 916713 | beta | hg19 | 否 | 否 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS002790/ScoringFiles/PGS002790.txt.gz) |
| PGS000327 | Autism spectrum disorder | 35087 | NR | GRCh37 | 否 | 否 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000327/ScoringFiles/PGS000327.txt.gz) |

- 遗传评分缺口：
  - 效应等位基因方向、参考基因组版本、位点匹配率与缺失率尚未对本项目 WGS 调用集核对
  - 评分文件的 SHA-256、许可证与下载时间尚未逐文件登记
  - 尚无模型预先声明的缺失位点/质控失败处理方案

## 6. 单基因病证据（ClinGen）
- ClinGen 中与该病种标签相关的基因-疾病对：259 条；命中项目基因线索的：6 条

| 基因 | 疾病 | 遗传方式 | ClinGen 分级 | 日期 |
| --- | --- | --- | --- | --- |
| CHD8 | complex neurodevelopmental disorder | AD | Definitive | 2018-07-16T10:00:00.000Z |
| FMR1 | fragile X syndrome | XL | Definitive | 2019-06-03T10:00:00.000Z |
| MECP2 | Rett syndrome | XL | Definitive | 2018-05-02T13:26:29.570Z |
| NLGN3 | X-linked complex neurodevelopmental disorder | XL | Moderate | 2018-08-15T10:00:00.000Z |
| NLGN4X | X-linked complex neurodevelopmental disorder | XL | Definitive | 2025-10-10T10:00:00.000Z |
| SCN2A | complex neurodevelopmental disorder | AD | Definitive | 2019-05-07T16:00:00.000Z |
| ADD3 | complex neurodevelopmental disorder with motor featu | AR | Moderate | 2022-08-15T18:00:00.000Z |
| ADGRL1 | complex neurodevelopmental disorder | AD | Definitive | 2026-04-15T19:00:00.000Z |
| ADNP | ADNP-related multiple congenital anomalies - intelle | AD | Definitive | 2020-01-15T11:00:00.000Z |
| AFG2A | syndromic complex neurodevelopmental disorder | AR | Definitive | 2024-07-23T16:00:00.000Z |
| AGO1 | complex neurodevelopmental disorder | AD | Definitive | 2025-11-19T11:00:00.000Z |
| AGTR2 | X-linked complex neurodevelopmental disorder | XL | Disputed | 2020-06-01T22:00:00.000Z |
| ANK2 | complex neurodevelopmental disorder | AD | Definitive | 2020-10-21T10:00:00.000Z |
| ANKRD17 | syndromic complex neurodevelopmental disorder | AD | Definitive | 2024-12-12T17:00:00.000Z |
| AP1G1 | complex neurodevelopmental disorder | AD | Strong | 2022-11-02T19:00:00.000Z |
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
