# 上游数据原件与来源

这里是项目存档中的原文件，不是当前在线数据库的实时镜像。文件未经重新计分、改列、重新压缩或换行转换。共 65 个数据文件，精确大小、来源和 SHA-256 见 [原件清单](inventory.csv)。其余说明与索引不计入 65 个文件。

| 目录 | 内容 | 数量 |
| --- | --- | ---: |
| [pgs/weights](pgs/weights/) | PGS Catalog 评分文件（原始归档字节，含 GRCh38 harmonized 版本） | 22 |
| [pgs/metadata](pgs/metadata/) | PGS Catalog 评分、研究、性状、评估、开发人群和性能指标元数据表 | 6 |
| [pgs/traits](pgs/traits/) | 项目按性状保存的 PGS Catalog 检索快照 | 35 |
| [hpo/2026-06-06](hpo/2026-06-06/) | Human Phenotype Ontology 2026-06-06，完整 hp-full.json | 1 |
| [pharmgkb](pharmgkb/) | PharmGKB 临床注释表 clinical_annotations.tsv | 1 |

## PGS 来源及署名

[逐文件索引](pgs/index.csv) 覆盖项目中 89 个 PGS ID、91 份权重。repository_path 非空才表示仓库含原件；upstream 是官方来源，后续版本的字节可能变化。保留评分文件头、作者和文章 DOI，使用时请同时引用对应原作者与 [PGS Catalog](https://www.pgscatalog.org/)，参见 [Catalog 引用及许可说明](https://www.pgscatalog.org/docs/faq/) 和 [EMBL-EBI 使用条款](https://www.ebi.ac.uk/about/terms-of-use/)。PGS Catalog: Lambert et al., Nature Genetics (2021), [doi:10.1038/s41588-021-00783-5](https://doi.org/10.1038/s41588-021-00783-5)。

权重的筛选依据为 Catalog 条款、归档文件头与对应论文许可；publication_license 是论文许可，不代表对全部权重另行授权。CC_BY_PUBLICATION 标记对应原文的 CC BY 声明，原文及版本以逐行链接为准。参见 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。未改动上游评分文件，也不另外授予使用权。文件名带 hmPOS_GRCh38 的是 Catalog 做过坐标统一的版本，并非作者最初提交的坐标文件。

未放入 69 份：37 份标为非商业，20 份仅查到文本与数据挖掘条款，8 份原记录未明，3 份未核实授权，1 份引用的预印本版本与当前正式出版信息不同。保留官方入口及原 SHA-256，不用相近模型替代。

## HPO 及 PharmGKB

This service/product uses the Human Phenotype Ontology (2026-06-06). Find out more at http://www.human-phenotype-ontology.org

HPO © Peter Robinson, Sebastian Koehler, The Human Phenotype Ontology Consortium and The Monarch Initiative. [许可与引用](https://hpo.jax.org/app/license) · [The Human Phenotype Ontology in 2024](https://pubmed.ncbi.nlm.nih.gov/37953324/)。本次存档版本来自文件内的 versionInfo；与历史资源清单所述其他版本分开，不改动本体内容和关系。

PharmGKB / ClinPGx, Stanford University. [数据下载](https://www.clinpgx.org/downloads) · [许可公告](https://blog.clinpgx.org/changes-to-pharmgkb-data-licensing/) · [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)。注释表按归档字节原样保留。各自的上游条款适用于相应文件，不是本项目的统一许可证。

## 验证与外部依赖

在 gene-engine 目录执行 `python3 -B tools/verify_raw.py`。如已依授权保有全套外部权重，可另行指定 `--weights /外部目录` 核对全部 91 份，不需要把外部文件加入 Git。核验不联网，不读取个人报告。

[外部资源清单](../resources/external_resources.json) 区分归档中找到的文件、许可待确认和只留历史索引的资源。GRCh38、dbSNP、gnomAD、ClinVar、GWAS Catalog、CTD 大库不在本次原件中，OMIM、COSMIC 也未再分发。ClinGen 源表已在 [原有知识库](../code/project/pipeline/report_to_16_templates/knowledge_base/downloads/) 中，不重复计数。这里没有个人测序数据、单人评分或账号资料。
