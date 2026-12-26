# 模型资料卡：淋巴瘤（`lymphoma`）

- 生成日期：2026-09-27　版本：0.1-draft
- 分组：恶性肿瘤
- 结论：**可研究复现** —— 有同结局评分可复现，但目录中没有该评分在东亚人群的评估样本记录，迁移到中国目标人群缺乏证据；只能做研究性复现，不能评级。

## 1. 结局与期限
- 候选结局：首次发生淋巴瘤（ICD-10 C81–C85）
- 预测期限：未锁定（结局名称与预测期限仍为草案，需与临床/流行病学审核人共同锁定后才能进入建模。）

## 2. 适用条件
- 状态：未锁定。适用地区/年龄/性别或器官条件/祖源/既往病史规则尚未逐病种锁定。
- 待核对的单基因/高外显率基因线索：TP53, ATM, CHEK2, TNFRSF13B

## 3. 中国人群基线
- 来源：GLOBOCAN 2022 中国情况表（IARC Global Cancer Observatory）
- 2022 年中国估计新发：**80,829 例**（全国癌种发病顺位第 14 位）
- 0–74 岁累计发病风险：0.4%　死亡：39,700 例　5 年现患：248,984 例
- 口径提示：非霍奇金淋巴瘤 80,829 例；霍奇金淋巴瘤 4,363 例（排名 28）另计
- 估计方法：700 个肿瘤登记处 2018 年数据 + 106 个连续监测登记处 2010–2018 年数据，按性别、城乡分层建立年龄-时期-队列模型外推 2022 年率，再乘以 2022 年人口

**✅ 5 岁年龄别发病率已取得**（IARC Global Cancer Observatory（GLOBOCAN 2022 v1.1）官方 API）
- 取数时间：2026-09-27T16:49:43Z　单位：每 10 万人年（crude rate）
- 口径：GLOBOCAN 2022 中国数据为基于登记处数据的模型估计值，非直接观测；全国口径，不分城乡、不分省份。

| 性别 | 0-4 | 5-9 | 10-14 | 15-19 | 20-24 | 25-29 | 30-34 | 35-39 | 40-44 | 45-49 | 50-54 | 55-59 | 60-64 | 65-69 | 70-74 | 75+ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 合计 | 0.48 | 0.52 | 0.74 | 0.87 | 0.82 | 1.21 | 1.81 | 1.99 | 2.66 | 3.98 | 6.69 | 7.77 | 12.92 | 16.75 | 20.1 | 21.17 |
| 男性 | 0.59 | 0.7 | 0.95 | 1.16 | 0.94 | 1.32 | 2.03 | 2.01 | 2.83 | 4.34 | 7.58 | 8.84 | 14.63 | 19.16 | 23.49 | 25.83 |
| 女性 | 0.37 | 0.32 | 0.51 | 0.53 | 0.68 | 1.08 | 1.58 | 1.98 | 2.47 | 3.61 | 5.77 | 6.71 | 11.23 | 14.42 | 16.96 | 17.46 |

- 全年龄合计（核对用）：合计 80,829 例 / 5.73/10万；男 45,478 例 / 6.31/10万；女 35,351 例 / 5.12/10万
- **注意**：75+ 为合并组（GCO API 的 75-79/80-84/85+ 索引不可作起始索引，由区间相减得到），如模型需要 75 岁以上的细分风险，此处需另找来源。

**2016 年同癌种分性别交叉核对**（国家癌症中心《Cancer incidence and mortality in China, 2016》(Zheng RS, et al. J Natl Cancer Cent 2022;2(1):1-9)）：

| 指标 | 合计 | 男性 | 女性 |
| --- | ---: | ---: | ---: |
| 新发病例数 | 89,900 | 51,600 | 38,300 |
| 世界标化发病率(/10万) | 4.36 | 5.07 | 3.67 |
| 死亡数 | 51,500 | — | — |
| 世界标化死亡率(/10万) | 2.34 | — | — |
- 口径：含淋巴瘤 C81-85,88,90,96
- 核实状态：本轮的逐癌种数值来自公开二手汇总页（cancerfacts.cn）；总量（4,064,000 新发、2,413,500 死亡、ASIR 186.46）与原论文一致，但**逐癌种数值仍需回原论文表 2/表 3 逐条核对后才能入库**

**2016 年分年龄组病例数（仅前 5 位癌种，是病例数不是率）**：
- 男性 0-14：第 3 位，1,040 例
- 女性 0-14：第 3 位，490 例

**竞争死亡率（partial）**：UN World Population Prospects 2024（经 Our World in Data 分发），粒度 10 岁年龄组、男女合并、2015/2019/2023 三年
- 2023 年示例（/10 万）：<9 64.1、10-19 28.8、20-29 62.0、30-39 92.9、40-49 186.7、50-59 499.0、60-69 1372.5、70-79 3415.0、80-89 10713.8、90-99 27605.0、100+ 58976.1
- 限制：10 岁组太粗，正式模型需要 5 岁组
- 限制：未分性别
- 限制：为 UN WPP 模型估计值，非中国官方登记死亡数据
- 升级路径：UN WPP 2024 生命表原始文件（5 岁组分性别 m_x）→ 中国死因监测数据集 → 七普生命表

## 4. 生活/临床因素
- 尚未取得该病种已验证联合模型中真实使用的因素定义、系数、参考组与缺失处理方案。

## 5. 遗传评分
- PGS Catalog 中同结局评分：**17 个**；其中带东亚评估样本记录：**0 个**
- 命中的本体性状：Hodgkins lymphoma(MONDO_0004952); lymphoma(MONDO_0005062); diffuse large B-cell lymphoma(MONDO_0018905); follicular lymphoma(MONDO_0018906); non-Hodgkin lymphoma(MONDO_0018908)

| PGS ID | 报告性状 | 变异数 | 权重类型 | 原始构建 | 东亚开发 | 东亚评估 | 文件 |
| --- | --- | ---: | --- | --- | --- | --- | --- |
| PGS003449 | Hodgkin lymphoma | 21 | log(OR) | hg19 | 否 | 否 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS003449/ScoringFiles/PGS003449.txt.gz) |
| PGS003451 | Marginal zone lymphoma | 2 | log(OR) | hg19 | 否 | 否 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS003451/ScoringFiles/PGS003451.txt.gz) |
| PGS003454 | Diffuse large B-cell lymphoma | 5 | log(OR) | hg19 | 否 | 否 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS003454/ScoringFiles/PGS003454.txt.gz) |
| PGS003455 | Follicular lymphoma | 7 | log(OR) | hg19 | 否 | 否 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS003455/ScoringFiles/PGS003455.txt.gz) |
| PGS000080 | Non-Hodgkin's lymphoma | 19 | log(OR) | GRCh37 | 否 | 否 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000080/ScoringFiles/PGS000080.txt.gz) |

- 遗传评分缺口：
  - 效应等位基因方向、参考基因组版本、位点匹配率与缺失率尚未对本项目 WGS 调用集核对
  - 评分文件的 SHA-256、许可证与下载时间尚未逐文件登记
  - 尚无模型预先声明的缺失位点/质控失败处理方案

## 6. 单基因病证据（ClinGen）
- ClinGen 中与该病种标签相关的基因-疾病对：16 条；命中项目基因线索的：0 条

| 基因 | 疾病 | 遗传方式 | ClinGen 分级 | 日期 |
| --- | --- | --- | --- | --- |
| CASP10 | autoimmune lymphoproliferative syndrome type 2A | AD | Limited | 2024-03-19T16:00:00.000Z |
| CASP8 | autoimmune lymphoproliferative syndrome type 2B | AR | Definitive | 2026-04-28T16:00:00.000Z |
| CD27 | lymphoproliferative syndrome 2 | AR | Definitive | 2025-12-09T17:00:00.000Z |
| CTLA4 | autoimmune lymphoproliferative syndrome due to CTLA4 | AD | Definitive | 2020-12-15T05:00:00.000Z |
| FAAP24 | lymphoproliferative syndrome | AR | Disputed | 2024-06-07T16:00:00.000Z |
| FAS | FAS-related autoimmune lymphoproliferative immune di | SD | Definitive | 2025-10-14T16:00:00.000Z |
| FASLG | autoimmune lymphoproliferative syndrome type 1 | AR | Definitive | 2024-06-07T16:00:00.000Z |
| ITK | lymphoproliferative syndrome 1 | AR | Definitive | 2019-11-21T19:31:48.945Z |
| MAGT1 | X-linked immunodeficiency with magnesium defect, Eps | XL | Definitive | 2025-11-18T17:00:00.000Z |
| PRF1 | familial hemophagocytic lymphohistiocytosis 2 | AR | Definitive | 2023-08-15T11:00:00.000Z |
| RHOG | hemophagocytic lymphohistiocytosis due to RhoG defic | AR | Moderate | 2024-02-20T18:00:00.000Z |
| SH2D1A | X-linked lymphoproliferative disease due to SH2D1A d | XL | Definitive | 2025-10-14T01:00:00.000Z |
| STX11 | familial hemophagocytic lymphohistiocytosis 4 | AR | Definitive | 2023-09-19T16:00:00.000Z |
| STXBP2 | familial hemophagocytic lymphohistiocytosis 5 | AR | Definitive | 2023-09-19T16:00:00.000Z |
| UNC13D | familial hemophagocytic lymphohistiocytosis 3 | AR | Definitive | 2024-01-03T17:00:00.000Z |
- 缺口：ClinVar 变异级分类（提交者、审核状态、冲突）尚未逐变异采集
- 缺口：年龄相关外显率/风险曲线资料尚未采集

## 7. 分档界线
- 高/中/低两条界线尚无指南或决策分析依据，也未预先登记审核人与版本。

## 8. 验收清单（通过 1/7）

| 验收项 | 状态 | 说明 |
| --- | --- | --- |
| 算的病和时间范围说清楚了吗？ | **部分** | 结局名称有 ICD 草案，但预测期限（未来几年、从几岁起算）尚未与临床审核人锁定。 |
| 人群基线是中国目标人群、年龄别的新发率吗？ | **是** | 已取得中国全国分癌种 × 5 岁年龄组发病率（GLOBOCAN 2022，逐年龄组含病例数与人口分母，各年龄组之和与全年龄合计完全吻合）。**待补**：GLOBOCAN 为模型估计值，正式上线前应替换为《中国肿瘤登记年报》或 GBD 2021 的中国观测口径，并补 75–79/80–84/85+ 的分组（当前 75+ 为合并组）。 |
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
