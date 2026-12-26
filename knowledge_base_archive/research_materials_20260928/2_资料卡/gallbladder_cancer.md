# 模型资料卡：胆囊癌（`gallbladder_cancer`）

- 生成日期：2026-09-27　版本：0.1-draft
- 分组：恶性肿瘤
- 结论：**不可评级** —— PGS Catalog 全量元数据（6,991 个评分）中确认没有以该疾病为结局的评分，遗传评分环节无法建立，因此不评级。

## 1. 结局与期限
- 候选结局：首次发生胆囊或胆道恶性肿瘤（ICD-10 C23–C24）
- 预测期限：未锁定（结局名称与预测期限仍为草案，需与临床/流行病学审核人共同锁定后才能进入建模。）

## 2. 适用条件
- 状态：未锁定。适用地区/年龄/性别或器官条件/祖源/既往病史规则尚未逐病种锁定。
- 待核对的单基因/高外显率基因线索：TP53, KRAS, BRCA2

## 3. 中国人群基线
- 来源：GLOBOCAN 2022 中国情况表（IARC Global Cancer Observatory）
- 2022 年中国估计新发：**31,132 例**（全国癌种发病顺位第 20 位）
- 0–74 岁累计发病风险：0.13%　死亡：24,543 例　5 年现患：41,039 例
- 估计方法：700 个肿瘤登记处 2018 年数据 + 106 个连续监测登记处 2010–2018 年数据，按性别、城乡分层建立年龄-时期-队列模型外推 2022 年率，再乘以 2022 年人口

**✅ 5 岁年龄别发病率已取得**（IARC Global Cancer Observatory（GLOBOCAN 2022 v1.1）官方 API）
- 取数时间：2026-09-27T16:49:43Z　单位：每 10 万人年（crude rate）
- 口径：GLOBOCAN 2022 中国数据为基于登记处数据的模型估计值，非直接观测；全国口径，不分城乡、不分省份。

| 性别 | 0-4 | 5-9 | 10-14 | 15-19 | 20-24 | 25-29 | 30-34 | 35-39 | 40-44 | 45-49 | 50-54 | 55-59 | 60-64 | 65-69 | 70-74 | 75+ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 合计 | 0 | 0 | 0 | 0.01 | 0.01 | 0.03 | 0.06 | 0.13 | 0.33 | 0.82 | 1.66 | 2.33 | 4.6 | 6.78 | 9.74 | 14.9 |
| 男性 | 0 | 0 | 0 | 0 | 0 | 0.02 | 0.07 | 0.11 | 0.29 | 0.56 | 1.24 | 2.02 | 3.96 | 6.01 | 8.36 | 12.92 |
| 女性 | 0 | 0 | 0 | 0.01 | 0.02 | 0.04 | 0.05 | 0.16 | 0.38 | 1.09 | 2.09 | 2.65 | 5.24 | 7.52 | 11.03 | 16.47 |

- 全年龄合计（核对用）：合计 31,132 例 / 2.21/10万；男 12,663 例 / 1.76/10万；女 18,469 例 / 2.67/10万
- **注意**：75+ 为合并组（GCO API 的 75-79/80-84/85+ 索引不可作起始索引，由区间相减得到），如模型需要 75 岁以上的细分风险，此处需另找来源。

**2016 年同癌种分性别交叉核对**（国家癌症中心《Cancer incidence and mortality in China, 2016》(Zheng RS, et al. J Natl Cancer Cent 2022;2(1):1-9)）：

| 指标 | 合计 | 男性 | 女性 |
| --- | ---: | ---: | ---: |
| 新发病例数 | 55,700 | 26,400 | 29,300 |
| 世界标化发病率(/10万) | 2.39 | 2.36 | 2.41 |
| 死亡数 | 41,400 | — | — |
| 世界标化死亡率(/10万) | 1.73 | — | — |
- 口径：含 C23-24
- 核实状态：本轮的逐癌种数值来自公开二手汇总页（cancerfacts.cn）；总量（4,064,000 新发、2,413,500 死亡、ASIR 186.46）与原论文一致，但**逐癌种数值仍需回原论文表 2/表 3 逐条核对后才能入库**

**2016 年分年龄组病例数（仅前 5 位癌种，是病例数不是率）**：

**竞争死亡率（partial）**：UN World Population Prospects 2024（经 Our World in Data 分发），粒度 10 岁年龄组、男女合并、2015/2019/2023 三年
- 2023 年示例（/10 万）：<9 64.1、10-19 28.8、20-29 62.0、30-39 92.9、40-49 186.7、50-59 499.0、60-69 1372.5、70-79 3415.0、80-89 10713.8、90-99 27605.0、100+ 58976.1
- 限制：10 岁组太粗，正式模型需要 5 岁组
- 限制：未分性别
- 限制：为 UN WPP 模型估计值，非中国官方登记死亡数据
- 升级路径：UN WPP 2024 生命表原始文件（5 岁组分性别 m_x）→ 中国死因监测数据集 → 七普生命表

## 4. 生活/临床因素
- 尚未取得该病种已验证联合模型中真实使用的因素定义、系数、参考组与缺失处理方案。

## 5. 遗传评分
- PGS Catalog 中同结局评分：**0 个**；其中带东亚评估样本记录：**0 个**
- ⚠ 目录中没有以该疾病为结局的评分，下面列出的是**相关但不同结局**的代理性状评分，不可替代：
  - PGS005150　Cholelithiasis（908465 个变异，related_not_outcome）
  - PGS019380　Cholelithiasis and cholecystitis（828 个变异，related_not_outcome）
  - PGS019381　Cholelithiasis and cholecystitis（301092 个变异，related_not_outcome）
  - PGS019382　Cholelithiasis and cholecystitis（504100 个变异，related_not_outcome）
  - PGS019383　Cholelithiasis and cholecystitis（983827 个变异，related_not_outcome）
  - PGS019384　Cholelithiasis and cholecystitis（961215 个变异，related_not_outcome）
  - PGS019385　Cholelithiasis（822 个变异，related_not_outcome）
  - PGS019386　Cholelithiasis（299623 个变异，related_not_outcome）
  - PGS019387　Cholelithiasis（14247 个变异，related_not_outcome）
  - PGS019388　Cholelithiasis（983827 个变异，related_not_outcome）
  - PGS019389　Cholelithiasis（950200 个变异，related_not_outcome）
  - PGS019395　Cholesterolosis of gallbladder（94 个变异，related_not_outcome）
  - PGS019396　Cholesterolosis of gallbladder（317692 个变异，related_not_outcome）
  - PGS019397　Cholesterolosis of gallbladder（22140 个变异，related_not_outcome）
  - PGS019398　Cholesterolosis of gallbladder（983820 个变异，related_not_outcome）

- 遗传评分缺口：
  - 效应等位基因方向、参考基因组版本、位点匹配率与缺失率尚未对本项目 WGS 调用集核对
  - 评分文件的 SHA-256、许可证与下载时间尚未逐文件登记
  - 尚无模型预先声明的缺失位点/质控失败处理方案

## 6. 单基因病证据（ClinGen）
- ClinGen 中与该病种标签相关的基因-疾病对：0 条；命中项目基因线索的：0 条
- 缺口：ClinVar 变异级分类（提交者、审核状态、冲突）尚未逐变异采集
- 缺口：年龄相关外显率/风险曲线资料尚未采集

## 7. 分档界线
- 高/中/低两条界线尚无指南或决策分析依据，也未预先登记审核人与版本。

## 8. 验收清单（通过 1/7）

| 验收项 | 状态 | 说明 |
| --- | --- | --- |
| 算的病和时间范围说清楚了吗？ | **部分** | 结局名称有 ICD 草案，但预测期限（未来几年、从几岁起算）尚未与临床审核人锁定。 |
| 人群基线是中国目标人群、年龄别的新发率吗？ | **是** | 已取得中国全国分癌种 × 5 岁年龄组发病率（GLOBOCAN 2022，逐年龄组含病例数与人口分母，各年龄组之和与全年龄合计完全吻合）。**待补**：GLOBOCAN 为模型估计值，正式上线前应替换为《中国肿瘤登记年报》或 GBD 2021 的中国观测口径，并补 75–79/80–84/85+ 的分组（当前 75+ 为合并组）。 |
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
