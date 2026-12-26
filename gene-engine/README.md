# VitaBuddy 基因算法与知识库

截至 2026-12-25 的独立源码快照。本仓库按算法、知识库和报告解读分层，不包含应用后端、登录系统、用户报告或发布流水线。研究分数、位点计数和临床风险不是同一指标。

## 上游原始文件

[原始文件及来源](raw/) · [全部 65 份原件哈希](raw/inventory.csv) · [91 份权重逐项状态](raw/pgs/index.csv)。公开目录含 22 份权重、41 份 PGS 元数据与性状检索记录、HPO 和 PharmGKB 各一份。执行 `python3 -B tools/verify_raw.py` 校验。

## 复核补充

本目录是统一交付入口。以代码来源区分冻结版、研究分支和客户端候选，不将历史或未发布实现默认接入生产。

- [冻结知识库](knowledge_base_archive/frozen_v1/)：从 v1 归档按源文件 SHA-256 校验恢复 1,177 项注册表、661 条模型记录、813 条项目绑定、11 个专项位点模型及 5 项关联规则。移除归档内样本和机器路径字段，保留原模型键作为关联标识。5 个模型的原始状态为 unresolved；有绑定并不表示每条模型都能给出结果。
- [多疾病研究引擎](research/multidisease/)：127 个病种条目，含参考分布、影子评分与独立测试。8 份 PGS 权重按哈希绑定，并非 127 个病种均有适用的评分模型。运行前设置 VB_PGS_ASSETS 指向外部目录，再在该目录的代码文件夹运行 python3 -B -m unittest discover；未提供资产时跳过需要权重的用例。
- [PGS 资料](knowledge_base_archive/pgs/)：35 个性状、917 条性状与评分关联、85 条许可核查快照，以及 56 份外部资料的文件指纹。许可记录用于追溯历史资料，不是重新分发许可。
- [位点和报告转换](pipelines/genomics/backend-ingest/) 与 [证据构建](interpretation/scripts/)：来自业务仓库 a76d6f5，修正独立目录下的引用；不包含数据库、账号或原始报告。两个导入实现分属不同年代，历史交接代码在 code/project/integration 下。离线测试不执行导入和回填。
- [解读模型](interpretation/src/features/gene/model/)：与 12 月 25 日工作树逐文件对照，68 个模型文件全部收录。bioReportPage.ts 的应用账号依赖改为显式注入，未注入时不请求数据。其余 67 个文件与该工作树逐字节一致。
- [历史快照](research/history/)：R29 锁定的是历史分档函数，最新客户端将同一段判断提取为 ordinaryMarkerProject。两份代码分别保存，不把历史指纹当成当前版本指纹。历史构建脚本需要原始输入，仅以文本留档。
- [12 月 25 日解读候选差异](candidates/reading-20261225.patch)：未发布版本，保留为独立补丁；不会自动生效。可在仓库根目录用 git apply --check --directory=gene-engine/interpretation gene-engine/candidates/reading-20261225.patch 检查。
- [文件指纹清单](manifest/files.sha256.json) 覆盖本目录全部交付文件（清单自身除外）。在安装依赖前运行校验。清单为版本快照，不自动随文件更改。

## 从哪里开始

| 目录 | 内容与版本 |
| --- | --- |
| [评分内核](code/project/pipeline/report_to_16_templates/release_v1/) | 2026-11-17 交接包中的冻结实现 VB_RESEARCH_1.0.0_20261010，包含合成示例与测试。 |
| [研究复算](research/) | 2026-12-06 冻结的 805 项复算代码、项目目录与模型索引；另存 R29 少位点策略、交付校验和 HTT 专项核验工具。不同规则不混用。 |
| [模型知识库](code/project/pipeline/report_to_16_templates/knowledge_base/) | 评分模型、模板映射、用药规则、证据来源及非疾病 SQLite 库。 |
| [性状定义与注册表](knowledge_base_archive/) | 3,931 个去除样本信息的性状定义及分类索引、专项模型和研究资料。只提取通用定义字段，不保留历史样本的命中清单、评级或证据链。 |
| [家族史知识库](pipelines/genomics/family_history_kb/) | FHKB-2026-10-14.5，取自 WAYBOOOOKI 的 a76d6f5cd3e22e9c3be87e7fc823babf01b5de87；含 JSONL、SQLite、构建及查询测试。 |
| [报告解读](interpretation/) | 2026-12-25 客户端工作树的展示逻辑、证据绑定、分档文案和独立测试，含 R109 本地改动。仅抽取相关模块，不等同已发布的 Android 或网页版本。 |
| [历史流程](code/project/) | 早期分析脚本、16 套空白模板与导入校验。部分旧脚本依赖原环境和外部资源，不是开箱即用的生产服务。 |

[模板总目录](manifest/template_catalog.json) 是 16 套模板的 1,177 个叶子项目；[805 项目录](research/catalog805.csv) 是冻结复算范围；[历史 738 项索引](manifest/historical_rendered_catalog_20261026.json) 仅供回溯。以上计数口径不同，不代表某份个人报告的条目数。

## 离线检查

从仓库根目录进入唯一交付目录后运行（推荐 Python 3.11）。以下 Python 检查不使用个人数据，也不访问生产系统：

```sh
cd gene-engine
python3 -B tools/verify_repo.py
python3 -B tools/audit_snapshot.py
python3 -B tools/test_links.py
python3 -B tools/run_selftests.py
python3 -B research/delivery_gate.py
(cd pipelines/genomics/family_history_kb && python3 -B -m unittest discover)
```

报告解读测试需 Node.js、Vue 和 Vite。首次安装依赖需要访问 npm；这里只运行测试，不启动服务。

```sh
(cd interpretation && npm install --ignore-scripts --no-audit --no-fund && npm test)
```

## 外部输入与数据边界

- 805 项完整复算依赖原始冻结输入，不能只用模型索引重建。将获准使用的 `既有805项报告.json` 与 `805项逐位点证据.zip` 放在仓库外，用 `VB_SOURCE_DIR=/path/to/inputs python3 -B research/frozen805.py --baseline` 核对历史基线。基线匹配仅验证实现一致性，不代表完成临床验证。
- [PGS 索引](research/pgs_manifest.csv) 记录 89 个 PGS ID、91 个文件名及其大小和 SHA-256，其中 22 份存于 [原始权重](raw/pgs/weights/)，69 份仅做外部登记。OMIM 映射仅记录来源与校验值。外部资源按各自许可单独取得，参见 [资源清单](resources/external_resources.json) 和 [配置示例](config/)。
- 不提交真实报告、原始测序文件、逐人位点结果、登录凭据、生产配置或测试输出。仓库中的示例与测试夹具不是用户报告。
