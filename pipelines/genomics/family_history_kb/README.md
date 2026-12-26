# 家族遗传线索知识库 · FHKB-2026-10-14.5

这是一份**可查询的疾病—基因—具体变异证据库**，不是任何人的家族史记录。亲属患病情况必须来自本人填报或医学资料；不能从本人的 DNA 反推“父母已经患病”。[CDC 家族健康史](https://www.cdc.gov/family-health-history/about/index.html)

## 本次收录

- 21 个项目、42 条疾病／特质—基因关系、45 条具体变异断言，其中 44 条是疾病的 ClinVar 条件特异记录，1 条是 ABCC11 耳垢特质；另有 2 条 SERPINA1 基因型组合规则。39/42 条基因关系已有可匹配的具体位点，另外 3 条单独记录证据缺口。
- 21 个项目现在各有至少 1 条已核对的变异断言。本轮新增 PTEN 错构瘤肿瘤综合征、MEN2B、1 型长 QT 综合征、遗传性副神经节瘤／嗜铬细胞瘤综合征、MEN1、VHL 综合征、结节性硬化症和遗传性弥漫型胃癌及小叶性乳腺癌综合征各 1 条条件特异位点。覆盖的是这些指定点位，不是各疾病的完整变异谱，也不是全基因组阴性判定。
- HFE p.Cys282Tyr 仅在两份等位基因时给出**低外显率的铁负荷遗传线索**；需结合转铁蛋白饱和度、铁蛋白。[HFE GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1440/) PI*ZZ 给出显著缺乏易感线索；PI*SZ 只有在两个点位属于同一分相区块、且 ALT 落在相反单倍型时才给出组合线索。PI*S 单独出现或 PI*SS 不自动等同严重缺乏症。[AATD GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1519/)
- 变异规则目前都是 **GRCh38 上已核对的单核苷酸变异**。缺失/重复、拷贝数变异、重复扩增、复杂等位基因、GRCh37 转换和隐性病复合杂合相位尚未纳入本轮匹配。这是覆盖范围限制，不能用“未命中”代替完整阴性检测。

## 文件和查询

`conditions.jsonl` 保存项目与介绍；`gene_links.jsonl` 保存遗传方式及机制；`variant_assertions.jsonl` 保存具体 GRCh38 HGVS、条件特异 ClinVar RCV、P/LP 分类和复核星级；`genotype_rules.jsonl` 保存 PI*ZZ、PI*SZ 的组合要求；`pending_evidence.jsonl` 单独记录目前未达到自动匹配条件的 3 条关系及所需输入，`auto_match=false`。`family_history_kb.py` 做结构校验与只读匹配；`build_sqlite.py` 将同一批已校验 JSONL 原子构建为 `family_history_kb.sqlite`，建立按基因和位点的索引。数据库只含公开证据，不含用户或亲属基因数据。`manifest.json` 保存版本。

在本目录执行：

```bash
python3 family_history_kb.py validate
python3 -m unittest discover -s . -p 'test_*.py'
python3 build_sqlite.py --output family_history_kb.sqlite
sqlite3 -readonly family_history_kb.sqlite 'SELECT c.name_cn, a.gene, a.normalized_variant_id, a.classification, a.source_url FROM variant_assertions a JOIN conditions c ON c.id=a.condition_id WHERE a.gene="BRCA1";'
python3 family_history_kb.py evaluate --input example_input.json
```

输入必须明确 `genome_build`、完全匹配的 `normalized_variant_id`、`allele_count`、`quality_pass` 和 `germline`。基因名或 rs 号本身不触发阳性。常染色体隐性病的单份等位基因不作为疾病信号；ABCC11 的干性耳垢规则只在两份效应等位基因时触发。PI*SZ 还要求两个样本各有相同非空 `phase_set`、相反的 `alt_haplotype`（1 或 2）；未经验证的分相不触发。`curated_genotype_signal` 是基因型线索，不是血清 AAT 测量或确诊。[囊性纤维化 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1250/)、[ABCC11 ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/RCV000003737/)

## 证据口径

GeneReviews 用于筛选疾病—基因关系及遗传方式；基因关系不代表特定位点致病。[肥厚型心肌病](https://www.ncbi.nlm.nih.gov/books/NBK1768/)、[多囊肾病](https://www.ncbi.nlm.nih.gov/books/NBK1246/)、[家族性高胆固醇血症](https://www.ncbi.nlm.nih.gov/books/NBK174884/)。疾病的逐位点规则来自**疾病对应的** ClinVar RCV，要求 P/LP 和至少 2 星；ClinVar 的星级是提交/复核状态，不是个人患病概率。[ClinVar 复核状态](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/)。所有断言在 JSONL 和 SQLite 中保留原始来源链接和复核日期，未来重审时应逐条检查分类变化。所谓 `curated_variant_signal` 只是当前受检者的已核对基因线索，不能单独诊断、生成治疗建议或推断任何亲属的病史。

本轮把 ClinVar 条件记录中合并显示为“Pathogenic/Likely pathogenic”的分类单独保存为 `pathogenic_or_likely_pathogenic`，不擅自提升为明确“Pathogenic”。新增 [MYL3](https://www.ncbi.nlm.nih.gov/clinvar/RCV000824445.12/) 和 [TPM1](https://www.ncbi.nlm.nih.gov/clinvar/RCV000168063.18/) 均是肥厚型心肌病对应记录、2 星、GRCh38 坐标已核对。其余 3 条关系作为**非自动匹配的待补证据**：EPCAM 相关 Lynch 机制涉及 3′缺失及 MSH2 沉默，须接入可定位边界的 CNV／结构变异输入；ALG5 的 [PKD7 候选](https://www.ncbi.nlm.nih.gov/clinvar/RCV006741710/) 和 ALG9 的 [显性多囊肾病候选](https://www.ncbi.nlm.nih.gov/clinvar/RCV006553674/) 当前疾病特异记录各为 1 星，未达到本库至少 2 星的自动匹配门槛。候选单独保存在 `pending_evidence` 表，查询时不会当作阳性规则。

第一批四条疾病对应记录分别为 [PTEN p.Arg130Ter / PHTS](https://www.ncbi.nlm.nih.gov/clinvar/RCV000199099.35/)、[RET p.Met918Thr / MEN2B](https://www.ncbi.nlm.nih.gov/clinvar/RCV000014941.50/)、[KCNQ1 p.Arg594Gln / LQT1](https://www.ncbi.nlm.nih.gov/clinvar/RCV001731336.8/) 和 [SDHB p.Arg90Ter / 遗传性副神经节瘤和嗜铬细胞瘤](https://www.ncbi.nlm.nih.gov/clinvar/RCV000037718.18/)。KCNQ1 保留 ClinVar 的合并分类；其余三条为致病分类。每条均核对了疾病特异 RCV、2 星复核状态和 GRCh38 HGVS。亲属的实际患病记录仍通过独立输入提供，不从本人这些变异推断。

另外四条是 [MEN1 p.Arg460Ter](https://www.ncbi.nlm.nih.gov/clinvar/RCV000018172.18/)、[VHL p.Arg167Gln](https://www.ncbi.nlm.nih.gov/clinvar/RCV000002300.27/)、[TSC2 p.Arg611Trp](https://www.ncbi.nlm.nih.gov/clinvar/RCV000539587.18/) 和 [CDH1 p.Arg335Ter](https://www.ncbi.nlm.nih.gov/clinvar/RCV000123230.10/)；后两者中的 CDH1 记录与 VHL 记录均经过专家组复核。四条均核对了 GRCh38 坐标及相应疾病的条件特异记录。

本轮数据库是本地可查询知识库快照，没有写入生产业务数据库，也没有与 16 类报告的个人 VCF 数据接口自动对接。真实用户报告还需解决 VCF 规范化、质控、分相及临床复核。尤其是 APC 缺失／重复和其他未收录位点仍在覆盖范围之外。
