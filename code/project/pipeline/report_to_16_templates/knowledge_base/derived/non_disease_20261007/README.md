# 非疾病项目知识库扩展

本版本收录 205 条公司报告项目资料，包含 92 类特征/代谢等项目和 113 类药物。资料卡没有复制个人基因型、个人结果或公司报告全文。公司资料中仍包含 7 个病理结局项目，已另列为 clinical_endpoint_review，而非普通非疾病特征。

现有 14 个非疾病模板共 1,111 个叶子条目已经逐项登记。名称相同或明确相关机制的资料命中，只是候选引用，不会反转效果方向、挪用分数或自动升级为规则。模板之外的病理、感染结局也加入复核标记；文字命中是审核线索，不是病种诊断或完整临床分类。

## 可执行部分

- 7 个模板项目的位点解释规则：耳垢类型两个入口；乙醛清除一个入口；饮酒脸红两个入口；ACTN3 组成部分两个入口。
- 3 个独立位点：ABCC11 rs17822931、ALDH2 rs671、ACTN3 rs1815739。其中 ABCC11 已在旧库中存在，本轮重新核对；后两种为新增。
- 15 个现有药物项目的 CPIC 基因结果规则，共引用 280 条推荐记录。位点检测不等于完整药物基因功能结果。

所有三个位点的 GRCh38 正链坐标、参考碱基和数据库多等位信息均重新从 RefSNP 核对。ACTN3 仅接受本规则的 C/T，ABCC11 仅接受 C/T，数据库记录的其他等位基因不会硬套解释表。输入需满足现有引擎的 DP≥10、GQ≥20、PASS 和明确质控通过标记；缺失不填参考基因型。

耳垢输出干/湿倾向；ALDH2 输出相关清除能力/脸红倾向；ACTN3 输出蛋白功能型。它们不生成疾病概率、50/70 分界或整体运动能力评价。ACTN3 原始研究支持组成部分及群体关联，不意味着个人的运动表现可以由一个位点决定。[原始研究](https://pubmed.ncbi.nlm.nih.gov/12879365/)

ALDH2 解释依据来自酶功能及酒精挑战研究，不给饮酒量建议，也不从 G/G 推断全面正常清除能力。[功能研究](https://pubmed.ncbi.nlm.nih.gov/2024727/)，[酒精挑战研究](https://pubmed.ncbi.nlm.nih.gov/39075523/)

ABCC11 的转录方向 G/A 与本库 GRCh38 正链 C/T 已对齐；保留罕见变异影响未评估的说明。[原始研究](https://pubmed.ncbi.nlm.nih.gov/16444273/)

## 数据文件

`knowledge_base.json` / `knowledge_base.sqlite` 为证据与条目索引；`template_crosswalk.csv` 为逐项清单；`marker_rules.json` 为位点规则；`cpic_rules.json` 为药物基因结果查表；`sources/` 为本轮抓取的公开数据库快照；`summary.json` 为实际覆盖统计。

`non_disease_kb.py` 的 lookup() 用于检索；interpret() 用于调用已存在的非 PGS 规则引擎；register_for_current_templates() 根据精确 item_id 和规则文件哈希注册现有 16 模板 adapter，并检查模板快照是否变动。未注册项目仍不计算，不套用他人结果。

```python
from non_disease_kb import lookup, interpret, register_for_current_templates
item_id = "营养代谢#/nutritional_metabolism/categories/0/traits/0/items/1"
evidence = lookup(item_id)
# verified_calls 必须由独立质控的 GRCh38 输入提供，不从报告 PDF 补造。
assessment = interpret(item_id, calls=verified_calls)
```

本版本仍为本地研究接入层，不代表个人报告已更新。对于维生素、矿物质需求、多数偏好和复杂心理项目，本轮只收录资料；DNA 关联不是营养缺乏、化验值或人格测量。祖源、实际化验值、暴露和生活背景均不由这组位点补造。

公开 CPIC 数据的最新抓取日期和版本在 source 索引中保留。[CPIC 官方 API](https://api.cpicpgx.org/)
