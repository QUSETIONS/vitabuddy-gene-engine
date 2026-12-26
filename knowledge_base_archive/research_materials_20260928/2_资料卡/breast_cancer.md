# 模型资料卡：乳腺癌（`breast_cancer`）

- 生成日期：2026-09-27　版本：0.1-draft
- 分组：恶性肿瘤
- 结论：**可进入验证** —— 同结局评分、东亚评估证据、中国分癌种 × 5 岁年龄组发病率（GLOBOCAN 2022）均已取得；下一步需完成位点质控、目标人群校准、独立验证和两条界线审批，通过前仍不得发个人等级。基线为模型估计值，正式上线前应替换为中国登记口径，并补 75 岁以上分组。

## 1. 结局与期限
- 候选结局：首次发生乳腺恶性肿瘤（ICD-10 C50）
- 预测期限：未锁定（结局名称与预测期限仍为草案，需与临床/流行病学审核人共同锁定后才能进入建模。）

## 2. 适用条件
- 状态：未锁定。适用地区/年龄/性别或器官条件/祖源/既往病史规则尚未逐病种锁定。
- 待核对的单基因/高外显率基因线索：BRCA1, BRCA2, PALB2, TP53, CDH1, PTEN, STK11, ATM, CHEK2

## 3. 中国人群基线
- 来源：GLOBOCAN 2022 中国情况表（IARC Global Cancer Observatory）
- 2022 年中国估计新发：**357,161 例**（全国癌种发病顺位第 6 位）
- 0–74 岁累计发病风险：3.5%　死亡：74,986 例　5 年现患：1,160,496 例
- 估计方法：700 个肿瘤登记处 2018 年数据 + 106 个连续监测登记处 2010–2018 年数据，按性别、城乡分层建立年龄-时期-队列模型外推 2022 年率，再乘以 2022 年人口

**✅ 5 岁年龄别发病率已取得**（IARC Global Cancer Observatory（GLOBOCAN 2022 v1.1）官方 API）
- 取数时间：2026-09-27T16:49:43Z　单位：每 10 万人年（crude rate）
- 口径：GLOBOCAN 2022 中国数据为基于登记处数据的模型估计值，非直接观测；全国口径，不分城乡、不分省份。

| 性别 | 0-4 | 5-9 | 10-14 | 15-19 | 20-24 | 25-29 | 30-34 | 35-39 | 40-44 | 45-49 | 50-54 | 55-59 | 60-64 | 65-69 | 70-74 | 75+ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 合计 | 0.05 | 0.01 | 0.06 | 0.34 | 1.57 | 6.76 | 18.75 | 35.81 | 63.93 | 98.46 | 106.71 | 96.37 | 113.07 | 94.64 | 78.25 | 59.31 |
| 女性 | 0.05 | 0.01 | 0.06 | 0.34 | 1.57 | 6.76 | 18.75 | 35.81 | 63.93 | 98.46 | 106.71 | 96.37 | 113.07 | 94.64 | 78.25 | 59.31 |

- 全年龄合计（核对用）：合计 357,161 例 / 51.71/10万；女 357,161 例 / 51.71/10万
- **注意**：75+ 为合并组（GCO API 的 75-79/80-84/85+ 索引不可作起始索引，由区间相减得到），如模型需要 75 岁以上的细分风险，此处需另找来源。

**2016 年同癌种分性别交叉核对**（国家癌症中心《Cancer incidence and mortality in China, 2016》(Zheng RS, et al. J Natl Cancer Cent 2022;2(1):1-9)）：

| 指标 | 合计 | 男性 | 女性 |
| --- | ---: | ---: | ---: |
| 新发病例数 | 306,000 | — | 306,000 |
| 世界标化发病率(/10万) | 29.05 | None | 29.05 |
| 死亡数 | 71,700 | — | — |
| 世界标化死亡率(/10万) | 6.39 | — | — |
- 核实状态：本轮的逐癌种数值来自公开二手汇总页（cancerfacts.cn）；总量（4,064,000 新发、2,413,500 死亡、ASIR 186.46）与原论文一致，但**逐癌种数值仍需回原论文表 2/表 3 逐条核对后才能入库**

**2016 年分年龄组病例数（仅前 5 位癌种，是病例数不是率）**：
- 女性 15-44：第 1 位，63,140 例
- 女性 45-59：第 1 位，145,540 例
- 女性 60-79：第 3 位，87,750 例

**竞争死亡率（partial）**：UN World Population Prospects 2024（经 Our World in Data 分发），粒度 10 岁年龄组、男女合并、2015/2019/2023 三年
- 2023 年示例（/10 万）：<9 64.1、10-19 28.8、20-29 62.0、30-39 92.9、40-49 186.7、50-59 499.0、60-69 1372.5、70-79 3415.0、80-89 10713.8、90-99 27605.0、100+ 58976.1
- 限制：10 岁组太粗，正式模型需要 5 岁组
- 限制：未分性别
- 限制：为 UN WPP 模型估计值，非中国官方登记死亡数据
- 升级路径：UN WPP 2024 生命表原始文件（5 岁组分性别 m_x）→ 中国死因监测数据集 → 七普生命表

## 4. 生活/临床因素
- 尚未取得该病种已验证联合模型中真实使用的因素定义、系数、参考组与缺失处理方案。

## 5. 遗传评分
- PGS Catalog 中同结局评分：**195 个**；其中带东亚评估样本记录：**29 个**
- 命中的本体性状：breast carcinoma(MONDO_0004989); breast cancer(MONDO_0007254)

| PGS ID | 报告性状 | 变异数 | 权重类型 | 原始构建 | 东亚开发 | 东亚评估 | 文件 |
| --- | --- | ---: | --- | --- | --- | --- | --- |
| PGS000028 | Breast cancer | 83 | log(OR) | hg38 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000028/ScoringFiles/PGS000028.txt.gz) |
| PGS000050 | Breast cancer | 44 | NR | hg19 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000050/ScoringFiles/PGS000050.txt.gz) |
| PGS002294 | Breast cancer | 111 | NR | GRCh37 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS002294/ScoringFiles/PGS002294.txt.gz) |
| PGS005164 | Breast cancer | 109 | beta | GRCh37 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS005164/ScoringFiles/PGS005164.txt.gz) |
| PGS018525 | Breast cancer | 4021 | beta | GRCh38 | 是 | 是 | [文件](https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS018525/ScoringFiles/PGS018525.txt.gz) |

**东亚人群上已报告的性能：**

| PGS ID | 样本量 | 病例/对照 | 祖源 | OR | HR | AUROC | C-index | PMID |
| --- | ---: | --- | --- | --- | --- | --- | --- | --- |
| PGS000028 | 981 | 495.0/486.0 |  |  |  | 0.6 [0.57,0.64] |  | 27565998 |
| PGS000028 | 981 | 495.0/486.0 |  |  |  | 0.65 [0.61,0.68] |  | 27565998 |
| PGS000050 | 23567 | 11905.0/11662.0 |  |  |  | 0.606 |  | 27931260 |
| PGS000050 | 5152 | 2867.0/2285.0 | Chinese |  |  |  | 0.602 | 27931260 |
| PGS002294 | 1104 | 368.0/736.0 | Chinese | 1.67 [1.46,1.92] |  | 0.639 [0.604,0.674] |  | 35311964 |
| PGS002294 | 1104 | 368.0/736.0 | Chinese |  |  | 0.648 [0.613,0.682] |  | 35311964 |
| PGS005164 | 57359 | 486.0/56873.0 | Chinese |  | 1.42 [1.3,1.55] |  | 0.596 | 40019942 |
| PGS018525 | 18527 | 1127.0/17400.0 | Han Chinese |  |  | 0.820052320778386 |  | 41094136 |
| PGS018526 | 18527 | 1127.0/17400.0 | Han Chinese |  |  | 0.825052218788565 |  | 41094136 |
| PGS018527 | 18527 | 1127.0/17400.0 | Han Chinese |  |  | 0.817490642433885 |  | 41094136 |
| PGS018528 | 18527 | 1127.0/17400.0 | Han Chinese |  |  | 0.823481728523493 |  | 41094136 |
| PGS018529 | 18527 | 1127.0/17400.0 | Han Chinese |  |  | 0.821140399188161 |  | 41094136 |

- 遗传评分缺口：
  - 效应等位基因方向、参考基因组版本、位点匹配率与缺失率尚未对本项目 WGS 调用集核对
  - 评分文件的 SHA-256、许可证与下载时间尚未逐文件登记
  - 尚无模型预先声明的缺失位点/质控失败处理方案

## 6. 单基因病证据（ClinGen）
- ClinGen 中与该病种标签相关的基因-疾病对：41 条；命中项目基因线索的：4 条

| 基因 | 疾病 | 遗传方式 | ClinGen 分级 | 日期 |
| --- | --- | --- | --- | --- |
| CDH1 | familial ovarian cancer | AD | No Known Disease Relationship | 2017-08-03T00:00:00 |
| CDH1 | CDH1-related diffuse gastric and lobular breast canc | AD | Definitive | 2024-03-22T17:00:00.000Z |
| CHEK2 | familial ovarian cancer | AD | Refuted | 2024-11-04T18:00:00.000Z |
| STK11 | familial ovarian cancer | AD | No Known Disease Relationship | 2016-10-26T00:00:00 |
| ATRIP | hereditary breast carcinoma | AD | Limited | 2024-08-29T17:00:00.000Z |
| BARD1 | familial ovarian cancer | AD | Disputed | 2024-08-29T17:00:00.000Z |
| BRIP1 | hereditary breast carcinoma | AD | Refuted | 2023-12-21T18:00:00.000Z |
| BRIP1 | familial ovarian cancer | AD | Definitive | 2023-12-20T18:00:00.000Z |
| CHEK1 | familial ovarian cancer | AD | No Known Disease Relationship | 2016-10-12T00:00:00 |
| CHEK1 | hereditary breast carcinoma | AD | No Known Disease Relationship | 2016-10-12T00:00:00 |
| CTNNA1 | CTNNA1-related diffuse gastric and lobular breast ca | AD | Definitive | 2023-07-05T17:00:00.000Z |
| EPCAM | hereditary breast carcinoma | AD | Refuted | 2023-12-21T18:00:00.000Z |
| FANCM | hereditary breast carcinoma | AD | Limited | 2024-11-22T18:00:00.000Z |
| GEN1 | hereditary breast carcinoma | AD | Refuted | 2023-12-21T18:00:00.000Z |
| GEN1 | familial ovarian cancer | AD | No Known Disease Relationship | 2017-01-11T00:00:00 |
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
