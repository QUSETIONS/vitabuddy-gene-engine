# 公开数据源登记

盘点日期：2026-09-27。许可状态要在每次实际使用前重新检查。

| 来源 | 能拿到什么 | 主要用途 | 当前纳入状态 | 许可/限制 |
| --- | --- | --- | --- | --- |
| ClinGen Gene-Disease Validity | 专家评估的基因—单基因病关系、遗传方式、有效性级别、专家组和日期 | 高外显率/单基因疾病的关键基因证据；不等于常见病 PRS | 已收录全量 CSV | ClinGen 声明整理内容为 CC0 1.0；知识库保留来源与访问日期 |
| PGS Catalog REST + bulk metadata | PGS ID、性状、研究方法、评分变异数、权重类型、开发/验证样本、祖源、已报告性能和评分许可字段 | 发现并初筛多基因评分候选 | 已收录全目录元数据快照和 35 个项目映射的候选子集；未批量复制权重 | 目录元数据可用于候选筛选；每个 score 的权重文件必须单独检查许可，不能假定整个目录可商业复用 |
| 中国国家癌症中心《Cancer incidence and mortality in China, 2022》 | 23 类癌症全国估计；按性别/城乡表格，年龄别模型估计；主表含按癌种的粗率及年龄标准化率 | 中国癌症人群基线候选 | 只登记来源和方法；暂不复制统计表作为商业 KB 数据 | 文章为 CC BY-NC-ND；商业使用、改编或再分发需先取得授权 |
| IHME GBD 2021 Results | 多病种、地区、年龄、性别、年份和指标的模型估计；指标是否提供因病种而异 | 癌症以外的人群负担/发病率筛查候选 | 只登记来源和使用门槛；未下载数据 | 免费协议仅限非商业用途；商业产品需联系 IHME 获取适当许可 |
| 中国 2015 年阿尔茨海默病社区调查（PINDEC） | 60 岁及以上人群的横断面临床诊断患病率；发表总体、年龄边际组和性别边际组 | 当前患病状态的研究基线候选，不是未来发病率 | 整理后的边际数据已收入 `derived/current_status_baselines/china_ad_point_prevalence_2015.json`；不支持年龄×性别联合校准 | 论文为 CC BY 开放许可，引用及再利用须按许可署名；调查在 2015 年、六省实施，部署前须复核时效、人群适用性与数据授权 |
| NHGRI-EBI GWAS Catalog | 已发表 GWAS 研究、显著关联、性状、变异、样本和可用汇总统计链接 | 发现常见变异关联与评分候选 | 待构建逐病种关联快照 | 记录和汇总统计文件的具体使用条款需逐项检查；关联位点不等于因果基因/个人权重 |
| ClinVar / ClinGen Evidence Repository | 具体变异与疾病的分类和证据/提交者信息 | 变异级致病性及单基因解释 | 待纳入可再分发且许可明确的必要字段 | 不能忽略提交者冲突、审查级别、日期和具体疾病/遗传方式 |

## 算法解释上的边界

- 人群发病率是某地区、某时间和某类人群的群体统计，不是用户个人概率。
- 当前患病状态需要患病率；仅有年龄或性别边际率时，不得把两组数字拼成年龄×性别联合患病率。
- PGS 的 `effect_weight` 是特定评分文件的一部分。必须同时核对权重类型、效应等位基因、基因组版本、缺失位点和祖源适用性。
- ClinGen 的某个基因—疾病关联适用于该特定疾病实体和遗传方式。不能把基因出现在表里就当成个人携带致病变异。
- GWAS Catalog 常见关联位点的“映射基因”不自动等于因果基因。
- “公开可访问”不等于“可以用于商业产品”。下载、保存、派生、展示和服务部署应分别过许可审核。

## 重要链接

- ClinGen 下载页：<https://search.clinicalgenome.org/kb/downloads>
- ClinGen CC0 条款：<https://www.clinicalgenome.org/docs/terms-of-use/>
- PGS Catalog 下载/权重格式：<https://www.pgscatalog.org/downloads/>
- PGS Catalog 数据使用 FAQ：<https://www.pgscatalog.org/docs/faq/>
- 中国国家癌症中心 2022 统计：<https://doi.org/10.1016/j.jncc.2024.01.006>
- GBD 2021 Results：<https://ghdx.healthdata.org/gbd-2021/results>
- 中国 2015 年阿尔茨海默病社区调查：<https://doi.org/10.3389/fpubh.2021.733314>
- IHME 非商业协议：<https://www.ihmeclientservices.org/noncommercial.html>
- GWAS Catalog 文档：<https://www.ebi.ac.uk/gwas/docs/>
