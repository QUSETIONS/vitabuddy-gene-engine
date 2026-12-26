# CKB 2025 乳腺癌 PRS4 评分资产与样本覆盖审计

核查日期：2026-09-27。仅作研究复算准备；不生成三个样本的分数、用户风险等级或产品报告。

## 评分资产和基因组版本

PLOS 2025 S1 Data 的两页混合表共 111 行，并非 109 个乳腺位点。按 `trait=Breast` 且 `score class=PRS4` 筛选后得到 66 个唯一位点：PMID 32139696 有 61 个，PMID 34594039 有 5 个；其余是 15 个宫颈癌 PRS4 和 30 个卵巢癌 PRS7 位点，不应混入乳腺评分。66 个位点中 27 个与 PGS002294 重叠（23 个 SNP、4 个 indel）。

固定评分文件 [`CKB_2025_BREAST_PRS4_GRCh37.tsv`](wgs_phase1_pipeline/config/scores/CKB_2025_BREAST_PRS4_GRCh37.tsv) 有 66 行，SHA-256 `d081aea6d779be028e8370d539137d199018009a673e3378a57f596f616e9439`。来源 S1 Data PDF SHA-256 为 `a1149ae189228718e1ad889452c89bfbb095917a6de0ca1eaa949edb5308331c`。PGS002294 原始 GRCh37 文件 SHA-256 `67e30ceed47f8a89631a0ae3cbb2abef337f22ca0efd1f7e3b49be75c982cd18`；其 GRCh38 harmonized 文件 SHA-256 `fb644977fb43c7d014da21f989703c4c983b237dafb7202ea995f0ed023d6e28`。

全部 66 个 rsID 均能在 Ensembl 找到 GRCh37 主染色体位置；其中 60 个 SNP 的原表坐标及等位基因对完全匹配，且全部映射到 GRCh38。6 个 indel 的规范表示仍待协调：5 个有直接 GRCh38 变异映射，1 个的组装映射区间拆分。逐位点交叉表为 [`CKB_2025_BREAST_PRS4_Ensembl_coordinate_crosswalk.tsv`](wgs_phase1_pipeline/config/scores/CKB_2025_BREAST_PRS4_Ensembl_coordinate_crosswalk.tsv)，SHA-256 `59ff31be592e4eaedc828ef50364c1b21a851b872cf0c889b3e8737fb2e1cc37`。Ensembl GRCh38 与 GRCh37 批量响应 SHA-256 分别为 `26555edba2f4e64cb2a638deb5240fa264038f48787c8cc69f669da9bf1b9c8c` 和 `c036ec73765568695d0e6fa9e2fbf5dbdb8f08bb983f5b656ef139f58bb19bf1`。坐标映射不等于样本基因型通过 QC。

## 三份既有样本的原始输入检查

本地报告目录只有解释后的模板 JSON/PDF，不能还原完整位点基因型。A40 服务器上有三份原始 WGS VCF，头部参考版本为 GRCh38。对坐标和等位基因已确认的 60 个 SNP 进行服务器端流式扫描，只取汇总计数；没有把基因型传回或打印到本地。

| 样本 | 60 个 SNP 位置有记录 | 无记录 | 记录等位基因对匹配 | FILTER=`PASS` / `.` | 有 GQ / DP |
| --- | ---: | ---: | ---: | ---: | ---: |
| SYNTHETIC_SAMPLE_001 | 32 | 28 | 32 | 0 / 32 | 0 / 0 |
| SYNTHETIC_SAMPLE_002 | 26 | 34 | 26 | 0 / 26 | 0 / 0 |
| SYNTHETIC_SAMPLE_003 | 29 | 31 | 29 | 0 / 29 | 0 / 0 |

三份 VCF 的 FORMAT 定义只有 `GT` 和 `PL`，没有 GQ/DP；记录的 FILTER 全是 `.`，不等于 PASS。没有记录的位点也不能推断为 `0/0`，因为这里没有覆盖证据或明确的参考基因型调用。因此当前是 **0/66 个位点可据现有输入确认达到评分器门槛**，而不是说生物学上没有变异，也不是已知真实覆盖率为零。6 个未协调 indel 也未纳入上述 60-SNP 扫描。

研究计算器 [`ckb_prs4_breast_research.py`](wgs_phase1_pipeline/ckb_prs4_breast_research.py) 只做完整 66 位点的效应等位基因剂量乘 beta 求和；要求严格坐标、二倍体调用、明确 QC、GQ 和深度阈值。它不做 liftover、indel 规范化、百分位、绝对风险或报告等级，也没有接入报告生成器或可执行模型列表。

## 兼容边界和下一步

CKB 的 60 个 SNP 已有 GRCh38 映射，但当前原始 VCF 缺少 FILTER 通过证据、GQ 和 DP；6 个 indel 仍需等位基因级规范化。因此不能直接将该文件接到 PGS002294/PRS111 的现有调用链，也不能把缺失记录当作参考基因型。后续需取得带有可靠参考基因型及调用质量字段的原始或重分析调用结果，并逐项协调 6 个 indel；之后才可按统一 QC 并行复算研究原始分数。当前没有足够输入计算三个样本的 PRS，也没有生成任何个人风险分层。

## 研究结论边界

论文在 CKB 队列中对多个评分方案进行构建和评估，再按研究内表现选取策略；报告的队列五分位组和年龄相关十年绝对风险不能直接转成 VitaBuddy 的分数切点或个人发病概率。这里固定的只是一份研究用权重表，尚不是经过独立外部验证、目标平台覆盖审计和人群校准的个人风险模型。
