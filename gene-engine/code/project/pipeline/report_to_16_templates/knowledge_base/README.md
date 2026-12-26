# VitaBuddy 风险知识库（公开资料工作区）

本目录把公开资料整理成可追溯的知识资产，供算法研究和模型准入审核使用。它不是获批的临床算法，也不会直接给用户生成高/中/低风险。

## 目录

- `sources/`：数据源、字段、下载方式和许可状态登记。
- `downloads/`：允许纳入本地研究知识库的原始公开文件或索引快照。
- `scripts/`：可重复运行的数据更新脚本。
- `derived/`：清洗后的候选清单；每条都保留来源 ID 和审核状态。

## 首批收录

1. ClinGen Gene-Disease Validity 全量公开 CSV（原始快照与去掉前置信息后的规范 CSV）。ClinGen 声明该类整理数据采用 CC0 1.0，仍保留来源和下载日期。
2. PGS Catalog 与项目登记的 35 个健康风险名称相匹配的性状/评分 ID 索引，保存在 `derived/pgs_trait_candidates.json` 和 `.csv`。**当前工作区只有性状命中和关联 PGS ID；脚本可生成的评分元数据表（研究出处、变异数、权重类型、祖源、表现、测试集、许可）目前不在本地目录中。**因此这些 ID 只能作为发现线索，尚不能据当前目录完成逐评分审核。也没有批量下载候选权重文件，或将任何候选自动登记为可用模型。
3. 中国国家癌症中心 2022 年癌症统计与 IHME GBD 2021 的数据源卡片。前者文章许可为 CC BY-NC-ND，后者下载协议限非商业用途；在商业使用授权明确前，只记录来源和限制，不把原始表复制进产品知识库。
4. 阿尔茨海默病当前患病状态预研：从中国 2015 年社区横断面调查整理了总体、年龄边际组和性别边际组的加权点患病率，保存于 `derived/current_status_baselines/china_ad_point_prevalence_2015.json`。年龄与性别只有分别报告的边际结果，没有年龄×性别联合分层；不得据此拼造联合基线或给个人评级。来源论文为 CC BY，数据只作研究候选。

## 一条资料进入算法前要通过

病种/结局相符 → 人群和年龄段相符 → 文件和基因组版本可复现 → 许可允许预期使用 → 统计方法与输入数据适配 → 有独立验证 → 有适用的分界与行动解释。任何一项未完成，都只保留为研究候选，不进入个人评级。

## 更新

在仓库根目录运行：

```bash
python3 pipeline/report_to_16_templates/knowledge_base/scripts/refresh_public_sources.py
```

脚本仅获取无登录的公开 ClinGen 数据和 PGS Catalog 元数据 CSV；不会调用 IHME 下载、不会下载逐个 PGS 权重文件，也不会读取或写入任何个人 DNA/报告资料。

## 非疾病知识库扩展（2026-10-07）

`derived/non_disease_20261007/` 已整理 205 条报告项目资料（92 类特征/代谢等、113 类药物），并为 14 个非疾病模板的 1,111 个叶子条目建立逐项索引。报告中带病理结局的项目另标 `clinical_endpoint_review`；公司项目线索不自动成为可执行规则。

`knowledge_base.json` 与 `knowledge_base.sqlite` 不含个人姓名、检测编号、基因型或个人结果。报告原文、案例结果与身份对照仍留在独立私有交付目录，没有混入共用知识资产。

`marker_rules.json` 有 7 个精确模板项绑定，覆盖 ABCC11 耳垢（沿用原规则并核对坐标）、ALDH2 乙醛清除/脸红和 ACTN3 蛋白功能分型。只解释经质控的 GRCh38 指定位点，不把 ACTN3 分型当整体运动表现，也不生成疾病风险或数值等级。

`cpic_rules.json` 根据本轮新抓取的 CPIC 数据，登记 15 个现有药物模板项目的基因结果查表规则，共 280 条推荐记录引用；需要上游已验证基因功能表型/双倍型，不从单个报告 SNP 猜 *1，不输出临床剂量。

`non_disease_kb.py` 提供精确 `item_id` 的资料检索、位点解释及对现有 `single_sample_all_templates_v1` adapter 的注册。示例：

```bash
python3 pipeline/report_to_16_templates/knowledge_base/derived/non_disease_20261007/non_disease_kb.py --item-id '遗传特征#/genetic_profile/categories/0/traits/0'
```

本轮不是将全部 1,111 项计算完成：7 项有指定位点规则，15 项有 CPIC 查表规则，82 项仅有候选资料，1,007 项尚未匹配本批来源。现有疾病权重、个人报告及前端文件未改动。
