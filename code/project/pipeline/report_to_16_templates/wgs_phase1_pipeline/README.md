# WGS Phase 1 Pipeline

这个目录承接第一阶段主链路: 先把 `10010_report.json` 处理成可分块、可路由、可归档、可追溯的结构化证据层，再为后续模板填充和知识库校验提供稳定输入。

当前目标不是直接生成最终自然语言报告，而是先把第一阶段做扎实:

1. 标准化变异记录
2. 分块处理大 JSON
3. 抽取模板目录
4. 路由到模板证据包
5. 汇总阶段性证据结果
6. 用同一批知识库来源对 trait 结论做确定性验证

## 目录

- `parse_and_normalize_10010.py`
- `build_chunks.py`
- `extract_template_catalog.py`
- `route_variants_to_templates.py`
- `summarize_template_evidence.py`
- `build_trait_evidence.py`
- `build_trait_evidence_batch.py`
- `build_trait_knowledge_base.py`
- `build_evidence_demo.py`
- `run_evidence_demo.py`
- `llm_controlled_evidence.py`
- `pipeline_utils.py`
- `config/`

## 预期输出

- `D:\project\wgs_phase1\outputs\stage1_normalized\variants.jsonl`
- `D:\project\wgs_phase1\outputs\stage1_normalized\variants_stats.json`
- `D:\project\wgs_phase1\outputs\stage2_chunks\chunk_manifest.json`
- `D:\project\wgs_phase1\outputs\stage2_chunks\chunk_0001.jsonl`
- `D:\project\wgs_phase1\outputs\template_catalog.json`
- `D:\project\wgs_phase1\outputs\stage4_routed\template_evidence\*.json`
- `D:\project\wgs_phase1\outputs\stage4_routed\unmatched_variants.jsonl`
- `D:\project\wgs_phase1\outputs\stage5_summary\*.json`

## 推荐执行顺序

```powershell
python .\wgs_phase1\wgs_phase1_pipeline\parse_and_normalize_10010.py `
  --input D:\project\wgs_phase1\data\10010_report.json `
  --output-dir D:\project\wgs_phase1\outputs\stage1_normalized

python .\wgs_phase1\wgs_phase1_pipeline\build_chunks.py `
  --input D:\project\wgs_phase1\outputs\stage1_normalized\variants.jsonl `
  --output-dir D:\project\wgs_phase1\outputs\stage2_chunks `
  --chunk-size 5000

python .\wgs_phase1\wgs_phase1_pipeline\extract_template_catalog.py `
  --template-dir D:\path\to\templates `
  --output D:\project\wgs_phase1\outputs\template_catalog.json

python .\wgs_phase1\wgs_phase1_pipeline\route_variants_to_templates.py `
  --input D:\project\wgs_phase1\outputs\stage1_normalized\variants.jsonl `
  --template-catalog D:\project\wgs_phase1\outputs\template_catalog.json `
  --keyword-map D:\project\wgs_phase1\wgs_phase1_pipeline\config\template_keyword_map.example.json `
  --output-dir D:\project\wgs_phase1\outputs\stage4_routed

python .\wgs_phase1\wgs_phase1_pipeline\summarize_template_evidence.py `
  --input-dir D:\project\wgs_phase1\outputs\stage4_routed\template_evidence `
  --output-dir D:\project\wgs_phase1\outputs\stage5_summary
```

## Trait 证据构建

```powershell
python .\wgs_phase1\wgs_phase1_pipeline\build_trait_evidence.py `
  --trait-id hypertension `
  --trait-config D:\project\wgs_phase1\wgs_phase1_pipeline\config\trait_definitions.json `
  --report-json D:\project\wgs_phase1\data\10010_report.json `
  --gwas-tsv D:\project\wgs_phase1\data\gwas-catalog-download-associations-alt-full.tsv `
  --genemap2 D:\project\wgs_phase1\data\genemap2.txt `
  --morbidmap D:\project\wgs_phase1\data\morbidmap.txt `
  --phenotype-to-genes D:\project\wgs_phase1\data\phenotype_to_genes.txt `
  --ctd-parquet D:\project\wgs_phase1\data\human_gene_disease.parquet `
  --output-dir D:\project\wgs_phase1\outputs\trait_evidence
```

这一步现在会在每个 `*_evidence.json` 里额外写出:

- `knowledge_base_validation.verdict`
- `knowledge_base_validation.verdict_reason`
- `knowledge_base_validation.source_checks`
- `knowledge_base_validation.traceability`
- `knowledge_base_validation.rule_checks`
- `knowledge_base_validation.manual_review_flags`

这表示知识库被用了两次:

1. 输入阶段: 生成 trait 证据包
2. 验证阶段: 用相同来源反向检查当前 label 是否站得住

如果一个 trait 有结论但缺少来源链、规则不自洽、或者 decisive evidence 与 label 冲突，就会在 `manual_review_flags` 里暴露出来。

## Trait Batch

```powershell
python .\wgs_phase1\wgs_phase1_pipeline\build_trait_evidence_batch.py `
  --trait-config D:\project\wgs_phase1\wgs_phase1_pipeline\config\trait_definitions.json `
  --report-json D:\project\wgs_phase1\data\10010_report.json `
  --gwas-tsv D:\project\wgs_phase1\data\gwas-catalog-download-associations-alt-full.tsv `
  --genemap2 D:\project\wgs_phase1\data\genemap2.txt `
  --morbidmap D:\project\wgs_phase1\data\morbidmap.txt `
  --phenotype-to-genes D:\project\wgs_phase1\data\phenotype_to_genes.txt `
  --ctd-parquet D:\project\wgs_phase1\data\human_gene_disease.parquet `
  --output-dir D:\project\wgs_phase1\outputs\trait_evidence_all
```

batch 汇总文件 `batch_summary.json` 现在会额外给出:

- `knowledge_base_verdict_counts`
- 每个 trait 的 `knowledge_base_verdict`
- 每个 trait 的 `knowledge_base_manual_review_flags`

补充说明:

- `build_trait_evidence.py` 和 `build_trait_evidence_batch.py` 现在支持额外传入 `--mim2gene` 与 `--mim-titles`
- 建议直接使用 `data\mim2gene.txt` 与 `data\mimTitles.txt`
- 这两份 OMIM 补充表会把 `MIM -> 标题 -> gene` 的溯源链挂进每个 trait 输出
- 它们不会单独抬高风险等级，只负责增强可解释性和证据完整性

## Trait Knowledge Base Assets

当 `trait_evidence_validated_all` 这类全量证据目录已经存在时，可以继续把它落成“每个 trait 一个知识库包”的稳定资产层:

```powershell
python .\wgs_phase1\wgs_phase1_pipeline\build_trait_knowledge_base.py `
  --evidence-dir D:\project\wgs_phase1\outputs\trait_evidence_validated_all `
  --output-dir D:\project\wgs_phase1\outputs\knowledge_bases_validated_all
```

输出结构:

- `outputs\knowledge_bases_validated_all\knowledge_base_manifest.json`
- `outputs\knowledge_bases_validated_all\traits\<trait_id>\knowledge_base.json`
- `outputs\knowledge_bases_validated_all\traits\<trait_id>\variant_traceability.json`
- `outputs\knowledge_bases_validated_all\traits\<trait_id>\sources\*.json`
- `outputs\knowledge_bases_validated_all\traits\<trait_id>\README.md`
- `outputs\knowledge_bases_validated_all\templates\<template_name>\template_knowledge_base_index.json`

这一层的作用有两个:

1. 作为模板填充时的 trait 定向知识库输入
2. 作为模板填充完成后的反向验证输入

也就是说，知识库在第一阶段不只是“后处理解释材料”，而是要前置进入填模板逻辑，并在结果生成后再被用来验证解释是否越界。

## Controlled LLM Mode

如果需要受控 LLM 参与解释和复核，可以先配置:

```powershell
$env:DEEPSEEK_API_KEY = ""
```

然后运行:

```powershell
python .\wgs_phase1\wgs_phase1_pipeline\build_trait_evidence.py `
  --trait-id hypertension `
  --trait-config D:\project\wgs_phase1\wgs_phase1_pipeline\config\trait_definitions.json `
  --report-json D:\project\wgs_phase1\data\10010_report.json `
  --gwas-tsv D:\project\wgs_phase1\data\gwas-catalog-download-associations-alt-full.tsv `
  --genemap2 D:\project\wgs_phase1\data\genemap2.txt `
  --morbidmap D:\project\wgs_phase1\data\morbidmap.txt `
  --phenotype-to-genes D:\project\wgs_phase1\data\phenotype_to_genes.txt `
  --ctd-parquet D:\project\wgs_phase1\data\human_gene_disease.parquet `
  --output-dir D:\project\wgs_phase1\outputs\trait_evidence_llm `
  --llm-mode controlled `
  --llm-model deepseek-v4-flash `
  --llm-thinking
```

受控 LLM 只参与两段:

- 草案解释: 只能基于输入证据包里的事实生成解释
- 审核复核: 检查是否存在无来源陈述、因果夸大、方向错误

典型输出:

- `*_evidence.json`
- `*_evidence.md`
- `*_evidence_llm_review.json`

## Demo

生成交互式 demo:

```powershell
python .\wgs_phase1\wgs_phase1_pipeline\build_evidence_demo.py
python .\wgs_phase1\wgs_phase1_pipeline\run_evidence_demo.py --open-browser
```

这两个脚本现在会自动按当前项目根推导默认目录，不再依赖旧的 `D:\project\wgs_phase1_pipeline` 路径。
