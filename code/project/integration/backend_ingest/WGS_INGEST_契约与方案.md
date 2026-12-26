# WGS → 后端 ingest：字段契约与方案

> 目标：把 `wgs_phase1` 的 16 模板成品灌进照抄后端的 `bio_report_results` 表，让小程序 `pagesGene` 能读到「你自研引擎」产出的基因报告。
> 这是把「自研 WGS 引擎」接到「照抄系统」的那个插头。

---

## 1. 一句话结论

**你 WGS 的 16 个模板名，和 `bio_report_results.report_type` 的分区枚举完全一一对应**——契约最大卡点已通，ingest 是干净的逐项映射。

```
WGS template_name_cn        bio_report_results.report_type (分区枚举)
遗传性疾病 / 健康风险 / 遗传倾向 / 皮肤特性 / 营养代谢 / 体检分析助手 /
感染抗性 / 运动基因 / 药物指南 / 全基因组WGS / 暴露风险 / 饮食偏好 /
研究项目 / 心理特质 / 遗传特征 / 生活指导      ← 16/16 全部命中
```
（原版 `new2` 是 17 份、分区表共 18 个枚举；你的 16 是其子集，无同义词冲突。）

---

## 2. 三端结构对照

### 2.1 WGS 成品（你的引擎产出）
`outputs/backend_demo_10010_advice/filled_templates/template_XX_<类别>.json`：
```
顶层: case_id / template_name_cn / template_fill_mode / item_count /
      route_evidence(基因/rsID/来源计数) / knowledge_base_validation_counts / items[]
item: trait_id, trait_name_cn, trait_name_en, template_name, fill_method,
      current_label, level, level_category, level_score,
      template_item_conclusion, customer_summary, why_level,
      recommendation, recommendation_source, user_interpretation,
      associated_condition_or_tendency, reporting_boundary,
      knowledge_base_inputs, knowledge_base_validation, evidence_traceability,
      detected_variants_for_user, llm_suggestion_status, ...
```

### 2.2 后端落库表 `bio_report_results`（权威 DDL，来自 `sql/genemind.sql`）
```
id(pk,auto) | user_id | relation_id | sample_id | report_type(分区键) |
category_name | parent_trait_id | parent_trait_name |
index_id | index_name | level | unit | analysis(text) | raw_data_json(json) | created_at
约束: PRIMARY KEY(id, report_type);
      PARTITION BY LIST COLUMNS(report_type)  ← report_type 必须是固定枚举
      level  NOT NULL
      analysis NOT NULL   ← 关键：你 WGS 的"留空"逻辑会触发此约束
```

### 2.3 前端消费（`frontend/src/api/gene.ts`）
- `GET /genePassport/bioReportResult/public/list?userId&relationId&reportType` → `BioReportResult[]`（即本表）→ 小程序按 reportType/category 展示。
- 另有 `gene_test_report_detail`（九大系统概览）和 `/geneTestReportDetail/category`（基因/位点级）见 §5。

---

## 3. 字段映射表（WGS item → bio_report_results 行）

| bio_report_results 列 | 来源（WGS item） | 说明 / 兜底 |
|---|---|---|
| `report_type` | 模板 `template_name_cn` | 必须命中分区枚举，否则跳过 |
| `category_name` | `template_name_cn` | 大类名 |
| `index_id` | `trait_id` | 截 64 字符 |
| `index_name` | `display_trait_name` ? `trait_name_cn` ? `trait_name_en` | 截 100 字符 |
| `level` | `current_label` ? `level` ? `"未评估"` | **NOT NULL，必须兜底** |
| `analysis` | `template_item_conclusion` ? `customer_summary` ? `"暂无解读"` | **NOT NULL，必须兜底** |
| `unit` | `unit`（多无） | 可空 |
| `parent_trait_id/name` | `parent_trait_id/name`（多无） | 可空 |
| `raw_data_json` | 受控证据+溯源：`fill_method / level_score / level_category / current_label / customer_summary / why_level / recommendation / knowledge_base_validation / evidence_traceability / llm_suggestion_status …` | **保留你的核心价值（可溯源、可复核），别丢** |
| `user_id` / `relation_id` / `sample_id` | ingest 参数（目标成员/样本） | 如 10010 / 10010 / S10010 |

> 兜底策略必要：你 phase-1 的"严格留空"会让 `current_label`/`template_item_conclusion` 为空，而两列 NOT NULL，直接插会失败。脚本统一兜底。

---

## 4. ingest 脚本（已提供）

**现行安全边界（2026-09-25）：** 下列命令是历史操作示例，不代表旧产物仍可写库。导入脚本现在先核对 `filled_templates` 同级的 `generation_manifest.json`：样本号必须一致、质量门槛须明确放行且没有 release blocker；`omim_region_burden` 即使在旧清单中写作 `publishable=true` 也会被拒绝。健康风险项目的“高风险提示／中等遗传信号／低证据支持”还会逐项拒绝。当前 V3/V4 审阅稿尚未通过临床发布门槛，因此**不能用此脚本向三个账号重灌正式报告**；`--dry-run` 也会执行同样的输入检查。

**2026-09-26 补充：** 历史 `output.zip` 兼容导出器现在把成品明确标为 `not_for_upload`、`publishable=false`。对应 ZIP 导入器拒绝旧导出器清单和 `omim_region_burden`；即使清单被剥离，16 类模板中任何旧证据强弱标签也不能再被映射为个人高／中／低风险。直接调用 SQL 写入函数同样会在写任何语句前拒绝。这是本地源码保护，尚未部署，也不清除数据库已有旧行。该历史导入流程需另建经验证的类别语义及分级契约才能重新启用。

`D:\project\ingest_wgs_to_bio_report.py`

**幂等**：默认按 `(user_id, sample_id)` 先删后插，可重复跑。
**分区安全**：report_type 不在枚举里则跳过并告警（避免 MySQL 分区报错）。
**utf8mb4**：连接与读写全程 utf8mb4（中文/基因名不乱码；终端显示乱码不影响落库）。

```bash
# 先 dry-run（不需 MySQL，只验读取+映射+计数）
pip install pymysql   # 真正写库前才需要
python D:\project\ingest_wgs_to_bio_report.py --dry-run \
  --user-id 10010 --relation-id 10010 --sample-id S10010 \
  --filled-dir "D:\project\wgs_phase1\outputs\backend_demo_10010_advice\filled_templates"

# 真正写库（连本机 ry）
python D:\project\ingest_wgs_to_bio_report.py \
  --user-id 10010 --relation-id 10010 --sample-id S10010 \
  --filled-dir "D:\project\wgs_phase1\outputs\backend_demo_10010_advice\filled_templates" \
  --mysql-host 127.0.0.1 --mysql-port 3306 --mysql-user root --mysql-password REPLACE_WITH_LOCAL_PASSWORD --mysql-db ry
```

写完后验证（小程序/后端）：
```
GET http://localhost:8080/genemind/genePassport/bioReportResult/public/list
     ?userId=10010&relationId=10010&reportType=遗传性疾病
→ 应返回该样本"遗传性疾病"类别的所有 trait 行（level+analysis 来自你的引擎）
```

---

## 5. 还差的两块（后续，非阻塞）

1. **九大系统概览 `gene_test_report_detail`**：前端 `getGeneEaseInfoListApi`（`/geneTestReportDetail/list/{relationId}`）读的是"循环/呼吸/消化…九系统"的 abnormal_num/high_persent 汇总。你 phase-1 输出里有基因/位点级数据（route_evidence 的 genes/rsIDs），可再写一个聚合 ingest 把每系统的异常统计算出来灌这张表。**优先级中**（概览页要用）。
2. **基因/位点级 `gene_test_report_detail` / `user_gene_test_result`**：`getGeneListByCategoryApi`（`/geneTestReportDetail/category`）返回 GeneListItem（disease/gene/snp/riskUser/systemType/userGenotype）——这是位点级明细。你 phase-1 的 `detected_variants_for_user` 有部分信息，但 systemType/disease/riskAVG 等需要从变异重新归类。**优先级低**（逐项明细页才需要；trait 级 bio_report_results 先够用）。

---

## 6. 全链路验收顺序
1. `wgs_phase1` 跑出 `filled_templates/`（你已完成，10010 可复跑）。
2. 本脚本 dry-run 看计数对不对。
3. 启后端（RUNBOOK §3）、建库导数据。
4. 本脚本真写库。
5. 前端 H5 登录 → pagesGene 选成员 10010 → 能看到你引擎产出的报告（level+解读 = 你的，不是空模板）= 接通成功。
