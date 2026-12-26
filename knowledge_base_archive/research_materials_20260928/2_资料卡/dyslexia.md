# 模型资料卡：阅读障碍（`dyslexia`）

- 生成日期：2026-09-27　版本：0.1-draft
- 分组：神经/精神
- 结论：**不可评级** —— PGS Catalog 全量元数据（6,991 个评分）中确认没有以该疾病为结局的评分，遗传评分环节无法建立，因此不评级。

## 1. 结局与期限
- 候选结局：发展性阅读障碍（ICD-10 F81.0）
- 预测期限：未锁定（结局名称与预测期限仍为草案，需与临床/流行病学审核人共同锁定后才能进入建模。）

## 2. 适用条件
- 状态：未锁定。适用地区/年龄/性别或器官条件/祖源/既往病史规则尚未逐病种锁定。
- 待核对的单基因/高外显率基因线索：DYX1C1, KIAA0319, DCDC2, ROBO1

## 3. 中国人群基线
- 已核实记录：0 条；已找到的量尺类型：无
- 已有已核实的中国发病率记录（**不是**年龄别率，不足以支撑个人绝对风险）：**否**
- 缺口：中国发展性阅读障碍的全国患病率与发病率均未取得；国内研究以地区性样本为主
- 缺口：PGS Catalog 中确认没有以阅读障碍为结局的评分，只能用教育年限/智力等代理性状

**竞争死亡率（partial）**：UN World Population Prospects 2024（经 Our World in Data 分发），粒度 10 岁年龄组、男女合并、2015/2019/2023 三年
- 2023 年示例（/10 万）：<9 64.1、10-19 28.8、20-29 62.0、30-39 92.9、40-49 186.7、50-59 499.0、60-69 1372.5、70-79 3415.0、80-89 10713.8、90-99 27605.0、100+ 58976.1
- 限制：10 岁组太粗，正式模型需要 5 岁组
- 限制：未分性别
- 限制：为 UN WPP 模型估计值，非中国官方登记死亡数据

## 4. 生活/临床因素
- 尚未取得该病种已验证联合模型中真实使用的因素定义、系数、参考组与缺失处理方案。

## 5. 遗传评分
- PGS Catalog 中同结局评分：**0 个**；其中带东亚评估样本记录：**0 个**
- ⚠ 目录中没有以该疾病为结局的评分，下面列出的是**相关但不同结局**的代理性状评分，不可替代：
  - PGS003510　Fluid intelligence score（979739 个变异，related_not_outcome）
  - PGS003573　Qualifications (years of education)（979739 个变异，related_not_outcome）
  - PGS001232　Fluid intelligence score（10055 个变异，related_not_outcome）
  - PGS001919　Fluid intelligence score（26145 个变异，related_not_outcome）
  - PGS002012　Qualifications (years of education)（50413 个变异，related_not_outcome）
  - PGS002135　Fluid intelligence score（903259 个变异，related_not_outcome）
  - PGS002231　Qualifications (years of education)（950845 个变异，related_not_outcome）
  - PGS002319　College education（1109311 个变异，related_not_outcome）
  - PGS002391　College education（6535 个变异，related_not_outcome）
  - PGS002440　College education（24405 个变异，related_not_outcome）
  - PGS002489　College education（126911 个变异，related_not_outcome）
  - PGS002538　College education（1136 个变异，related_not_outcome）
  - PGS002587　College education（514 个变异，related_not_outcome）
  - PGS002636　College education（577448 个变异，related_not_outcome）
  - PGS002685　College education（980529 个变异，related_not_outcome）

- 遗传评分缺口：
  - 效应等位基因方向、参考基因组版本、位点匹配率与缺失率尚未对本项目 WGS 调用集核对
  - 评分文件的 SHA-256、许可证与下载时间尚未逐文件登记
  - 尚无模型预先声明的缺失位点/质控失败处理方案

## 6. 单基因病证据（ClinGen）
- ClinGen 中与该病种标签相关的基因-疾病对：9 条；命中项目基因线索的：0 条

| 基因 | 疾病 | 遗传方式 | ClinGen 分级 | 日期 |
| --- | --- | --- | --- | --- |
| CAPRIN1 | neurodevelopmental disorder with language impairment | AD | Moderate | 2026-02-02T11:00:00.000Z |
| DHX30 | neurodevelopmental disorder with severe motor impair | AD | Definitive | 2024-11-19T17:00:00.000Z |
| FOXP2 | specific language disorder | AD | Definitive | 2019-05-21T10:00:00.000Z |
| GATAD2B | severe intellectual disability-poor language-strabis | AD | Definitive | 2022-03-18T04:00:00.000Z |
| GRIA2 | neurodevelopmental disorder with language impairment | AD | Definitive | 2023-05-30T16:00:00.000Z |
| NARS1 | neurodevelopmental disorder with microcephaly, impai | AD | Moderate | 2024-03-06T17:00:00.000Z |
| NARS1 | neurodevelopmental disorder with microcephaly, impai | AR | Moderate | 2024-03-06T17:00:00.000Z |
| RNU4-2 | neurodevelopmental disorder with hypotonia, brain an | AD | Strong | 2025-09-03T16:00:00.000Z |
| TANC2 | intellectual developmental disorder with autistic fe | AD | Definitive | 2026-06-22T10:00:00.000Z |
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
