import { formatGeneConsequence } from "./geneReportConsequence";
import type { BioReportResult } from "@/api/gene";
import { formatGeneReportAnalysisForDisplay } from "@/utils/geneReportAnalysisDisplay";
import {
  getBioReportDisplayTitle,
  getBioReportGroupName,
  getBioReportLevelDisplayText,
  getBioReportLevelSortWeight,
  getBioReportText,
} from "@/utils/bioReportPage";
import { getGeneReportCatalogCategory } from "./geneReportCategoryCatalog";

const UPPER_DENY_LIST = new Set([
  "DNA",
  "RNA",
  "PM",
  "INR",
  "VOCs",
  "CHB",
  "CHS",
  "EAS",
]);

const normalizeText = (value?: string | number | null) => {
  if (value == null) return "";
  const text = String(value)
    .replace(/\b(?:null|undefined)\b/gi, "")
    .replace(/\s+/g, " ")
    .trim();
  return ["", "nan", "n/a", "na", "-", "--"].includes(text.toLowerCase())
    ? ""
    : text;
};

const uniqueList = (values: string[]) => {
  const seen = new Set<string>();
  return values
    .map((value) => value.trim())
    .filter(Boolean)
    .filter((value) => {
      const key = value.toUpperCase();
      if (seen.has(key)) return false;
      seen.add(key);
      return true;
    });
};

const splitGeneGroup = (value: string) =>
  value
    .split(/(?:、|，|,|和|及|与|\s+)/)
    .map((item) => item.trim())
    .filter(Boolean);

export const extractGeneEvidence = (text?: string | null) => {
  const source = normalizeText(text);
  const genes: string[] = [];
  const variants = source.match(/\brs\d+\b/gi) || [];

  const beforeGenePattern =
    /([A-Z][A-Z0-9]{1,12}(?:\s*(?:、|，|,|和|及|与)\s*[A-Z][A-Z0-9]{1,12})*)\s*基因/g;
  let match: RegExpExecArray | null;
  while ((match = beforeGenePattern.exec(source))) {
    genes.push(...splitGeneGroup(match[1]));
  }

  const parenthesizedGenePattern =
    /基因[（(]([A-Z][A-Z0-9]{1,12}(?:\s*(?:、|，|,|和|及|与)\s*[A-Z][A-Z0-9]{1,12})*)[）)]/g;
  while ((match = parenthesizedGenePattern.exec(source))) {
    genes.push(...splitGeneGroup(match[1]));
  }

  const explicitGenePattern = /命中基因[:：]\s*([A-Z0-9、，,\s和及与-]+)/g;
  while ((match = explicitGenePattern.exec(source))) {
    genes.push(...splitGeneGroup(match[1]));
  }

  const exampleGenePattern = /(?:如|例如)\s*([A-Z][A-Z0-9]{1,12})/g;
  while ((match = exampleGenePattern.exec(source))) {
    genes.push(match[1]);
  }

  return {
    genes: uniqueList(genes).filter(
      (gene) => !UPPER_DENY_LIST.has(gene.toUpperCase()),
    ),
    variants: uniqueList(variants.map((variant) => variant.toLowerCase())),
  };
};

export const firstEvidenceSentence = (text?: string | null) => {
  const normalized = normalizeText(text);
  if (!normalized) return "";
  const sentences = normalized
    .split(/(?<=[。！？；;])\s*/)
    .map((sentence) => sentence.trim())
    .filter(Boolean);
  const sentence =
    sentences.find((item) => /检测到|命中|基因|\brs\d+\b|变异/i.test(item)) ||
    sentences.find((item) => /证据[:：]/.test(item)) ||
    sentences[0] ||
    normalized;
  return sentence.length > 118 ? `${sentence.slice(0, 118)}...` : sentence;
};

const parseAnalysisSections = (analysis?: string | null) => {
  const text = formatGeneReportAnalysisForDisplay(analysis || "");
  const resultMatch = text.match(
    /结果[:：]\s*([\s\S]*?)(?=\n?原因[:：]|\n?证据[:：]|$)/,
  );
  const reasonMatch = text.match(
    /原因[:：]\s*([\s\S]*?)(?=\n?证据[:：]|$)/,
  );
  const evidenceMatch = text.match(/证据[:：]\s*([\s\S]*)/);

  return {
    text,
    result: resultMatch?.[1]?.trim() || "",
    reason: reasonMatch?.[1]?.trim() || "",
    evidence: evidenceMatch?.[1]?.trim() || "",
    original: !resultMatch && !reasonMatch && !evidenceMatch ? text : "",
  };
};

const buildRiskMeaningText = (
  titleText: string,
  groupText: string,
  levelText: string,
  geneText: string,
  variantText: string,
) => {
  const evidenceCore = [
    geneText ? `命中基因 ${geneText}` : "",
    variantText ? `命中位点 ${variantText}` : "",
  ]
    .filter(Boolean)
    .join("，");
  const resultTone = /高|较高|偏高|显著|强|风险/.test(levelText)
    ? "提示该项目需要重点关注"
    : /低|较低|偏低|未检出|阴性/.test(levelText)
      ? "提示该项目目前未显示明显升高信号"
      : "提示该项目需要结合生活方式、体检指标和家族史综合理解";

  return `${titleText} 属于「${groupText}」报告项，当前结果为「${levelText}」。${evidenceCore || "当前报告未提供结构化基因或位点证据"}，${resultTone}。基因结果反映的是先天倾向或药物反应线索，不等同于临床诊断；真正风险还会受到年龄、生活方式、既往病史、体检指标和用药情况影响。`;
};

export type GeneHealthActionPlan = {
  priority: string;
  intro: string;
  immediateActions: string[];
  tracking: string;
  escalation: string;
};

const buildHealthActionPlan = (
  item: Pick<BioReportResult, "reportType" | "indexName">,
  levelText: string,
): GeneHealthActionPlan => {
  const report = normalizeText(item.reportType);
  const title = getBioReportText(item.indexName, "该报告项目");
  const levelWeight = getBioReportLevelSortWeight(levelText);
  const isHigh = levelWeight >= 300;
  const isLow = levelWeight === 100;

  if (/全基因组WGS|研究项目/.test(report)) {
    return {
      priority: "研究性参考",
      intro: `「${title}」属于关联性基因结果，反映统计层面的遗传倾向，不代表疾病诊断、个人绝对风险或治疗指征。`,
      immediateActions: [
        "把该项与本人已有的体检、生活方式或家族史放在一起看；没有对应的真实指标时，不因单条关联结果改变治疗或用药。",
        "从报告主题关联的可改变因素中选择 1 项，连续记录 2–4 周的实际表现，再决定是否调整生活方式。",
      ],
      tracking: "在下一次常规体检、相关指标变化或生活方式调整后复核；优先看真实测量数据是否支持这一倾向。",
      escalation: "出现持续症状、异常检查结果或明确家族聚集时，再带着本页证据链咨询相关临床医生。",
    };
  }

  if (report === "药物指南") {
    return {
      priority: "用药前沟通",
      intro: `「${title}」提示可能存在药物反应或代谢差异；它用于辅助医生和药师决策，不可单独作为处方依据。`,
      immediateActions: [
        "在开始、调整或长期使用相关药物前，把本页结论和证据链告知医生或药师，并同步现用药、过敏史和既往不良反应。",
        "按医嘱完成必要的疗效或安全性监测；不要仅凭本报告自行停药、换药、加量或减量。",
      ],
      tracking: "在新开药、出现副作用、疗效不佳或联合用药变化时，重新核对该项目。",
      escalation: "出现严重或进行性不良反应、过敏表现，或症状明显加重时，应及时就医。",
    };
  }

  if (/健康风险|遗传性疾病/.test(report)) {
    if (isHigh) {
      return {
        priority: "重点跟进",
        intro: `当前「${levelText}」提示「${title}」应优先纳入健康档案；它表示遗传相关信号较强，仍需结合真实健康数据确认。`,
        immediateActions: [
          "整理本人和一级亲属的相关病史、既往检查与现有症状，在常规就诊或体检咨询时一并提供。",
          "由医生结合项目名称选择合适的筛查或复查指标；同时从饮食、运动、睡眠、吸烟饮酒等可改变因素中确定 1–2 个目标。",
        ],
        tracking: "将相关检查结果和生活方式目标记录在健康档案中，按医生建议或下次常规体检节奏复核。",
        escalation: "出现相应症状、检查异常或明确家族聚集时，应优先咨询医生或遗传咨询专业人员。",
      };
    }
    return {
      priority: isLow ? "常规管理" : "持续关注",
      intro: isLow
        ? `当前「${levelText}」未显示「${title}」的明显升高遗传信号，但不能排除环境、生活方式和后天因素。`
        : `当前「${levelText}」提示「${title}」可纳入常规健康管理，重点看真实体检指标和生活方式。`,
      immediateActions: [
        "按年龄和既往史完成常规体检；如有家族史，可在体检或就诊时主动说明本项结果。",
        "维持可持续的饮食、睡眠和运动节律，不用单条基因结果替代现有健康管理方案。",
      ],
      tracking: "在年度体检、家族史变化或生活方式长期改变后再复核，不需要频繁重复解读同一条结果。",
      escalation: "若出现相关症状、体检异常或家族成员确诊，应咨询医生进一步判断。",
    };
  }

  if (/感染抗性|暴露风险/.test(report)) {
    return {
      priority: isHigh ? "重点预防" : "预防优先",
      intro: `「${title}」可作为日常预防与暴露管理的参考，当前等级为「${levelText}」。`,
      immediateActions: [
        "核对可避免的暴露因素和常规防护措施，把可执行的防护动作放入日常习惯。",
        "保持睡眠、营养和慢病管理等基础健康措施；本项不能替代疫苗、职业防护或公共卫生建议。",
      ],
      tracking: "在暴露环境、旅行计划、职业场景或健康状态改变时重新评估防护策略。",
      escalation: "出现感染相关症状、明确暴露史或持续不适时，应按临床或公共卫生建议及时咨询。",
    };
  }

  if (/营养|饮食/.test(report)) {
    return {
      priority: "生活方式优化",
      intro: `「${title}」适合用作饮食选择的个性化线索，当前等级为「${levelText}」，不等于需要极端忌口或补充剂干预。`,
      immediateActions: [
        "一次只调整 1–2 个饮食变量，例如食物结构、进餐规律或摄入频率，并连续记录 2–4 周。",
        "用体重、腰围、饱腹感、消化反应或体检指标评估实际效果，而不是只看基因结论。",
      ],
      tracking: "将有效的改变保留为长期习惯；若使用营养补充剂，应结合饮食情况和专业建议再决定。",
      escalation: "出现持续胃肠不适、体重异常变化或化验指标异常时，请咨询医生或注册营养师。",
    };
  }

  if (/运动/.test(report)) {
    return {
      priority: "训练优化",
      intro: `「${title}」可用于微调训练与恢复策略，当前等级为「${levelText}」，不代表运动能力的上限或伤病风险诊断。`,
      immediateActions: [
        "根据当前体能和既往伤病选择可持续的运动计划，训练量一次只做小幅调整。",
        "记录运动频率、主观疲劳、睡眠和恢复感受 2–4 周，用真实反馈判断是否保留调整。",
      ],
      tracking: "在训练负荷、体重或恢复状态明显变化后复盘，不把单一基因结果作为训练强度的唯一依据。",
      escalation: "出现胸痛、晕厥、持续疼痛或异常疲劳等警示症状时，应停止自行加量并及时就医。",
    };
  }

  if (/皮肤/.test(report)) {
    return {
      priority: "护理优化",
      intro: `「${title}」可作为皮肤日常护理的参考，当前等级为「${levelText}」，不等同于皮肤疾病诊断。`,
      immediateActions: [
        "优先稳定基础护理：温和清洁、保湿、防晒；新增产品先从少量和低频开始观察。",
        "记录刺激、泛红、出油或干燥等真实反应，再决定是否调整护理方式。",
      ],
      tracking: "以 2–4 周为一个观察周期，避免同时叠加多种新产品而无法判断效果。",
      escalation: "皮疹、瘙痒、红肿或色素异常持续存在或加重时，请咨询皮肤科医生。",
    };
  }

  if (/心理/.test(report)) {
    return {
      priority: "状态观察",
      intro: `「${title}」反映的是群体层面的性状关联，当前等级为「${levelText}」，不能用于给个人贴标签或判断心理疾病。`,
      immediateActions: [
        "用睡眠、压力、情绪和日常功能等可观察指标了解自己的真实状态，而不是仅依据基因结果解释感受。",
        "选择一项可持续的恢复习惯，如固定睡眠时间、规律运动或减少高压时段，并观察 2–4 周。",
      ],
      tracking: "关注趋势而非单日波动；若生活节律变化较大，再回看是否需要调整支持方式。",
      escalation: "情绪低落、焦虑、失眠或功能受损持续存在、明显加重，或出现自伤想法时，应尽快寻求专业帮助。",
    };
  }

  return {
    priority: "生活方式优化",
    intro: `「${title}」当前结果为「${levelText}」，适合作为个性化健康管理的参考，而非单独的诊断或决策依据。`,
    immediateActions: [
      "从饮食、运动、睡眠或压力管理中选择 1 项能执行的改变，连续观察 2–4 周。",
      "把真实体感、行为记录和体检指标作为调整依据，不以单一基因结果替代健康评估。",
    ],
    tracking: "在体检、生活方式或健康目标变化后复盘这项建议，保留有效做法。",
    escalation: "出现持续不适、检查异常或不确定如何处理时，请结合本页证据链咨询专业人员。",
  };
};

export const buildGeneEvidenceSummary = (
  item: Pick<
    BioReportResult,
    | "analysis"
    | "level"
    | "indexName"
    | "parentTraitName"
    | "categoryName"
    | "reportType"
  >,
) => {
  const sections = parseAnalysisSections(item.analysis);
  const levelText = getBioReportLevelDisplayText(item, "未提供");
  const titleText = getBioReportDisplayTitle(item.indexName);
  const groupText = getBioReportGroupName(item, "报告分组");
  const evidence = extractGeneEvidence(sections.text);
  const displayEvidence = evidence;
  const sourceSentence = firstEvidenceSentence(sections.evidence || sections.text);
  const hitCountText =
    displayEvidence.genes.length || displayEvidence.variants.length
      ? `命中 ${displayEvidence.genes.length} 个基因${
          displayEvidence.variants.length ? `、${displayEvidence.variants.length} 个位点` : ""
        }`
      : "未提取到明确基因位点";
  const geneText = displayEvidence.genes.length ? displayEvidence.genes.join("、") : "";
  const variantText = displayEvidence.variants.length ? displayEvidence.variants.join("、") : "";
  const evidenceText = displayEvidence.genes.length || displayEvidence.variants.length
    ? [
      `证据结论：${hitCountText}。`,
      geneText ? `命中基因：${geneText}。` : "",
      variantText ? `命中位点：${variantText}。` : "",
      `报告依据：该证据来自「${groupText} / ${titleText}」项目，用于解释当前「${levelText}」结果。`,
      `原始说明：${sourceSentence}`,
      ]
      .filter(Boolean)
      .join("\n")
    : "当前报告未提供结构化基因或位点证据。";
  const interpretationText = buildRiskMeaningText(
    titleText,
    groupText,
    levelText,
    geneText,
    variantText,
  );
  const actionPlan = buildHealthActionPlan(item, levelText);

  return {
    titleText,
    groupText,
    levelText,
    resultText:
      sections.result ||
      `${titleText} 的报告结果为 ${levelText}。`,
    reasonText:
      sections.reason ||
      sections.original ||
      "当前报告未提供进一步的判读原因。",
    evidenceText,
    interpretationText,
    actionText: actionPlan.immediateActions.join("；"),
    actionPlan,
    sourceSentence,
    genes: displayEvidence.genes,
    variants: displayEvidence.variants,
    hitCountText,
    compactText:
      displayEvidence.genes.length || displayEvidence.variants.length
        ? `${hitCountText}：${[
            geneText,
            variantText,
          ].filter(Boolean).join(" / ")}`
        : sourceSentence || "暂无结构化证据",
    sections,
  };
};

type JsonRecord = Record<string, unknown>;

const toJsonRecord = (value: unknown): JsonRecord =>
  value && typeof value === "object" && !Array.isArray(value)
    ? (value as JsonRecord)
    : {};

const firstJsonRecord = (...values: unknown[]): JsonRecord =>
  values
    .map((value) => toJsonRecord(value))
    .find((value) => Object.keys(value).length > 0) || {};

const toJsonRecordArray = (value: unknown): JsonRecord[] =>
  Array.isArray(value)
    ? value.filter(
        (item): item is JsonRecord =>
          Boolean(item) && typeof item === "object" && !Array.isArray(item),
      )
    : [];

const toJsonTextArray = (value: unknown): string[] =>
  Array.isArray(value)
    ? value
        .map((item) =>
          normalizeText(
            typeof item === "string" || typeof item === "number" ? item : null,
          ),
        )
        .filter(Boolean)
    : [];

const firstJsonText = (...values: unknown[]) => {
  for (const value of values) {
    const text = normalizeText(
      typeof value === "string" || typeof value === "number" ? value : null,
    );
    if (text) return text;
  }
  return "";
};

const uniqueJsonText = (values: string[]) =>
  Array.from(new Set(values.map((value) => normalizeText(value)).filter(Boolean)));

const getJsonText = (record: JsonRecord, ...keys: string[]) =>
  firstJsonText(...keys.map((key) => record[key]));

const getJsonRecordArray = (record: JsonRecord, ...keys: string[]) =>
  keys.flatMap((key) => toJsonRecordArray(record[key]));

const hasJsonValue = (value: unknown) => {
  if (typeof value === "string" || typeof value === "number") {
    return Boolean(normalizeText(value));
  }
  if (Array.isArray(value)) return value.length > 0;
  if (value && typeof value === "object") return Object.keys(value as JsonRecord).length > 0;
  return false;
};

/** 同一变异会同时出现在模板摘要和 evidence_trace sidecar 中；按已有字段合并，不覆盖更完整的一侧。 */
const mergeJsonRecord = (base: JsonRecord, incoming: JsonRecord): JsonRecord => {
  const merged: JsonRecord = { ...base };
  Object.entries(incoming).forEach(([key, incomingValue]) => {
    const existingValue = merged[key];
    if (!hasJsonValue(existingValue)) {
      if (hasJsonValue(incomingValue)) merged[key] = incomingValue;
      return;
    }
    if (
      existingValue &&
      incomingValue &&
      typeof existingValue === "object" &&
      typeof incomingValue === "object" &&
      !Array.isArray(existingValue) &&
      !Array.isArray(incomingValue)
    ) {
      merged[key] = mergeJsonRecord(
        toJsonRecord(existingValue),
        toJsonRecord(incomingValue),
      );
      return;
    }
    if (
      Array.isArray(existingValue) &&
      Array.isArray(incomingValue) &&
      incomingValue.length > existingValue.length
    ) {
      merged[key] = incomingValue;
    }
  });
  return merged;
};

const buildVariantIdentity = (variant: JsonRecord, index: number) => {
  const gene = getJsonText(variant, "gene").toUpperCase();
  const rsid = getJsonText(variant, "rsid", "rsId").toLowerCase();
  const variantText = getJsonText(
    variant,
    "variantId",
    "variant_id",
    "variant",
  );
  const coordinates = firstJsonRecord(variant.coordinates);
  const coordinateText = [
    getJsonText(coordinates, "chrom"),
    getJsonText(coordinates, "pos"),
    getJsonText(coordinates, "ref"),
    getJsonText(coordinates, "alt"),
  ]
    .filter(Boolean)
    .join(":");
  // 同一 WGS 位点会同时出现在模板摘要（`chr:pos A>G`）和证据侧车
  // （`chr:pos:A:G`）中。先归一为 chr:pos:ref:alt，才能合并成一张卡片。
  const normalizeVariantIdentity = (value: string) => {
    const text = normalizeText(value);
    const match = text.match(
      /^([^:\s]+):(\d+)(?::|\s+)([acgtn]+)(?::|>)([acgtn]+)$/i,
    );
    if (match) {
      return [match[1], match[2], match[3], match[4]]
        .map((part) => part.toLowerCase())
        .join(":");
    }
    return normalizeComparableText(text).toLowerCase();
  };
  const identity = normalizeVariantIdentity(rsid || variantText || coordinateText);
  return identity ? `${gene}|${identity}` : `${gene}|unresolved-${index}`;
};

const mergeVariantRecords = (variants: JsonRecord[]) => {
  const mergedByIdentity = new Map<string, JsonRecord>();
  variants.forEach((variant, index) => {
    const key = buildVariantIdentity(variant, index);
    const existing = mergedByIdentity.get(key);
    mergedByIdentity.set(key, existing ? mergeJsonRecord(existing, variant) : variant);
  });
  return Array.from(mergedByIdentity.values());
};

const formatSourceDb = (value: string) => {
  const text = normalizeText(value);
  const key = text.toLowerCase();
  if (!text) return "";
  if (key.includes("omim")) return "OMIM";
  if (key.includes("clinvar")) return "ClinVar";
  if (key.includes("pharmgkb")) return "PharmGKB";
  if (key.includes("gwas")) return "GWAS Catalog";
  if (key.includes("ctd")) return "CTD";
  if (key.includes("dbsnp")) return "dbSNP";
  return text.replace(/_records?$/i, "").replace(/_/g, " ");
};

/** `knowledge_sources` 里也包含功能注释键；只有明确的数据库键才可放入“知识库来源”。 */
const formatKnownKnowledgeSourceDb = (value: string) => {
  const text = normalizeText(value);
  if (!/(?:omim|clinvar|pharmgkb|gwas|ctd|dbsnp)/i.test(text)) return "";
  return formatSourceDb(text);
};

const formatVariantRole = (value: string) => {
  const text = normalizeText(value);
  const key = text.toLowerCase();
  if (!text) return "";
  if (key === "direct_omim_trait_annotation") return "OMIM 项目直接注释";
  if (key === "omim_region_variant") return "OMIM 疾病相关区域变异";
  if (key === "sample_risk_allele_support") return "样本风险等位基因匹配";
  if (key === "direct_annotation") return "直接数据库注释";
  if (key === "gene_or_annotation_support") return "基因/数据库注释支持";
  if (key === "gwas_risk_allele_support") return "GWAS 风险等位基因匹配";
  if (key === "pharmgkb_drug_support") return "PharmGKB 药物基因组支持";
  return formatEvidenceRole(text);
};

const formatZygosity = (value: string) => {
  const text = normalizeText(value);
  const key = text.toLowerCase();
  if (key === "heterozygous_alt") return "杂合变异";
  if (key === "homozygous_alt") return "纯合变异";
  if (key === "heterozygous") return "杂合";
  if (key === "homozygous") return "纯合";
  return text;
};

const formatEvidenceTier = (value: string) => {
  const text = normalizeText(value);
  const key = text.toLowerCase();
  if (!text) return "";
  if (key === "region_high") return "区域负担高等级证据";
  if (key === "region_medium") return "区域中等支持证据";
  if (key === "region_low") return "区域初步支持证据";
  if (key === "region_insufficient") return "未达到证据阈值";
  if (key === "region_candidate") return "区域候选证据";
  if (key === "region_support_candidate") return "区域支持性证据";
  if (key === "region_gwas_candidate") return "GWAS 关联支持证据";
  if (key === "region_pharmgkb_candidate") return "药物基因组支持证据";
  if (key === "tier_1") return "一级直接证据";
  if (key === "tier_2") return "二级支持证据";
  if (key === "tier_3") return "有限支持证据";
  if (key === "tier_4") return "证据不足";
  if (/elevated|strong/.test(key) && /genetic.*evidence/.test(key)) {
    return "较高证据支持";
  }
  if (/moderate/.test(key) && /genetic.*evidence/.test(key)) {
    return "中等证据支持";
  }
  if (/(limited|low)/.test(key) && /genetic.*evidence/.test(key)) {
    return "初步证据支持";
  }
  return text;
};

const formatLevelPolicy = (value: string) => {
  const text = normalizeText(value);
  const key = text.toLowerCase();
  if (key === "omim_region_burden") return "OMIM 疾病相关区域变异负担规则";
  if (key === "gwas_risk_allele") return "GWAS 风险等位基因匹配规则";
  if (key === "pharmgkb_annotation") return "PharmGKB 药物基因组注释规则";
  return text;
};

const formatClinvarSignificance = (value: string) => {
  const text = normalizeText(value);
  if (!text) return "";
  if (/^unknown$/i.test(text)) return "意义未明确";
  if (/^pathogenic$/i.test(text)) return "致病";
  if (/^likely_pathogenic$/i.test(text)) return "可能致病";
  if (/^benign$/i.test(text)) return "良性";
  if (/^likely_benign$/i.test(text)) return "可能良性";
  return text;
};

const formatFrequency = (value: string) => {
  const text = normalizeText(value);
  if (!text) return "";
  const numeric = Number(text);
  if (!Number.isFinite(numeric)) return text;
  return numeric < 0.0001 && numeric > 0
    ? numeric.toExponential(2)
    : String(Number(numeric.toFixed(6)));
};

const formatCoordinates = (coordinates: JsonRecord) => {
  const chrom = getJsonText(coordinates, "chrom", "chr", "chromosome");
  const pos = getJsonText(coordinates, "pos", "position");
  const ref = getJsonText(coordinates, "ref");
  const alt = getJsonText(coordinates, "alt");
  if (!chrom && !pos && !ref && !alt) return "";
  const locus = [chrom, pos].filter(Boolean).join(":");
  const allele = ref || alt ? `${ref || "?"}>${alt || "?"}` : "";
  return [locus, allele].filter(Boolean).join(" ");
};

const getReadableKnowledgeSources = (knowledgeSources: JsonRecord) =>
  Object.entries(knowledgeSources)
    .flatMap(([key, value]) => {
      const values = Array.isArray(value)
        ? toJsonTextArray(value)
        : [
            normalizeText(
              typeof value === "string" || typeof value === "number"
                ? value
                : null,
            ),
          ];
      const content = values.filter(Boolean).slice(0, 3).join("；");
      if (!content) return [];
      const normalizedKey = key.toLowerCase();
      const label =
        /omim.*mim.*number/.test(normalizedKey)
          ? "OMIM 编号"
          : /omim.*phenotype/.test(normalizedKey)
            ? "OMIM 表型注释"
            : /ctd.*disease/.test(normalizedKey)
              ? "CTD 关联疾病"
              : /gwas.*(?:trait|association)/.test(normalizedKey)
                ? "GWAS 关联信息"
                : /pharmgkb/.test(normalizedKey)
                  ? "PharmGKB 注释"
                  : key
                      .replace(/_/g, " ")
                      .replace(/\bOMIM\b/i, "OMIM")
                      .replace(/\bCTD\b/i, "CTD");
      return [{ label, value: content }];
    })
    .slice(0, 4);

const formatDecisionLabel = (label: string) => {
  const text = normalizeText(label);
  const key = text.toLowerCase();
  if (!text) return "";
  if (/elevated.*genetic.*evidence|strong.*genetic.*evidence/.test(key)) {
    return "较高证据支持";
  }
  if (/moderate.*genetic.*evidence/.test(key)) return "中等证据支持";
  if (/limited.*genetic.*evidence|low.*genetic.*evidence/.test(key)) {
    return "初步证据支持";
  }
  if (key === "supportive_gene_level_evidence_only") return "基因层面支持性证据";
  if (key === "insufficient_for_high_risk_call") return "不足以判定为高风险";
  if (/high_risk|elevated.*risk/.test(key)) return "高风险提示";
  if (/moderate.*risk/.test(key)) return "中等风险提示";
  if (/low.*risk/.test(key)) return "低风险提示";
  if (/association_not_diagnostic/.test(key)) return "关联性证据（非诊断）";
  return text;
};

const formatEvidenceStrength = (input: string, decisionLabel: string) => {
  const text = normalizeText(input).toLowerCase();
  if (/tier[_\s-]?1/.test(text)) return "一级直接证据";
  if (/tier[_\s-]?2/.test(text)) return "二级支持证据";
  if (/tier[_\s-]?3|limited_support/.test(text)) return "有限支持证据";
  if (/tier[_\s-]?4|insufficient_evidence/.test(text)) return "证据不足";
  return formatDecisionLabel(decisionLabel);
};

const formatEvidenceRole = (role: string) => {
  const text = normalizeText(role);
  const key = text.toLowerCase();
  if (!text) return "";
  if (/sample_risk_allele_support|risk_allele/.test(key)) return "样本匹配证据";
  if (/direct.*clinical|clinical.*direct/.test(key)) return "直接临床证据";
  if (/carrier/.test(key)) return "携带者证据";
  if (/gwas/.test(key)) return "GWAS 关联证据";
  return text;
};

const formatCausality = (value: string) => {
  const text = normalizeText(value);
  const key = text.toLowerCase();
  if (!text) return "";
  if (/association_not_diagnostic/.test(key)) return "关联性证据，非诊断";
  if (/not_diagnostic/.test(key)) return "非诊断性证据";
  if (/direct/.test(key)) return "直接证据";
  return text;
};

const formatValidationStatus = (value: string) => {
  const text = normalizeText(value);
  const key = text.toLowerCase();
  if (!text) return "";
  if (key === "pass") return "已通过知识库校验";
  if (key === "qualified_evidence_found") return "已检出可追溯证据";
  if (key === "no_qualified_evidence") return "未检出达到规则阈值的证据";
  if (/review|manual/.test(key)) return "需要人工复核";
  if (/fail|error/.test(key)) return "待复核";
  return text;
};

const formatValidationReason = (value: string) => {
  const text = normalizeText(value);
  const key = text.toLowerCase();
  if (!text) return "";
  if (
    /recomputed.*legacy.*deterministic.*all evidence.*traceable/.test(key)
  ) {
    return "已按可追溯的确定性规则完成复算，关键证据可回溯至本样本的报告侧车数据。";
  }
  return text;
};

const formatEvidenceDecisionRule = (
  value: string,
  levelPolicy = "",
  evidenceTier = "",
) => {
  const text = normalizeText(value);
  const key = text.toLowerCase();
  const policy = normalizeText(levelPolicy).toLowerCase();
  const tier = normalizeText(evidenceTier).toLowerCase();
  if (!text) return "";
  const isOmimRegionRule =
    policy === "omim_region_burden" ||
    /two or more called variants.*directly concordant omim.*region/.test(key);
  if (isOmimRegionRule) {
    if (tier === "region_high") {
      return "同一项目直接对应的 OMIM 疾病相关基因区域中，检出不少于 2 个真实携带变异，已达到区域负担高等级规则。";
    }
    if (/region_(?:medium|low|candidate|support_candidate)/.test(tier)) {
      return "本项保留了相关区域或知识库注释线索，但未达到 OMIM 区域高等级规则（不少于 2 个真实携带变异）；当前等级表示证据支持程度，不代表临床诊断。";
    }
    if (tier === "region_insufficient") {
      return "未检出达到 OMIM 区域高等级规则（不少于 2 个真实携带变异）的样本证据；本项仅作常规健康管理参考。";
    }
  }
  if (policy === "gwas_risk_allele" || /gwas.*risk.*allele/.test(tier)) {
    return "检测到与本项目相关的 GWAS 风险等位基因匹配，按群体关联证据规则完成分级；不代表临床诊断或个人绝对风险。";
  }
  if (policy === "pharmgkb_annotation" || /pharmgkb/.test(tier)) {
    return "检测到 PharmGKB 药物基因组注释支持；用药调整仍应由医生或药师结合病情、剂量和合并用药判断。";
  }
  if (
    /two or more called variants.*directly concordant omim.*region.*high region-burden/.test(
      key,
    )
  ) {
    return "同一项目直接对应的 OMIM 疾病相关基因区域中，检出不少于 2 个真实携带变异时，判定为高风险提示。";
  }
  return text;
};

const formatFillMethod = (value: string) => {
  const text = normalizeText(value);
  const key = text.toLowerCase();
  if (key === "direct_only") return "直接证据填充";
  if (key === "deterministic_evidence_bounded") return "证据边界规则生成";
  return text;
};

const getResultKind = (reportType: string) => {
  if (/药物/.test(reportType)) return "用药提示";
  if (/全基因组WGS|研究项目/.test(reportType)) return "研究关联";
  if (reportType === "饮食偏好") return "饮食偏好";
  if (/运动|营养|饮食|皮肤|心理|遗传特征|遗传倾向|生活指导/.test(reportType)) {
    return "性状倾向";
  }
  return "遗传风险";
};

/** 饮食偏好沿用报告的分层结果，但不在用户页面使用疾病风险措辞。 */
const formatDietPreferenceNarrative = (value: string, reportType: string) => {
  if (reportType !== "饮食偏好" || !value) return value;

  return value
    .replace(/中高风险|中等风险|中度风险|中风险|风险中等|风险一般|\b(?:moderate|medium) risk\b/gi, "偏好中等")
    .replace(/极低风险|很低风险|较低风险|低风险|风险较低|风险低|低度风险|\blow risk\b/gi, "偏好较低")
    .replace(/极高风险|很高风险|较高风险|高风险|风险较高|风险高|\bhigh risk\b/gi, "偏好较高");
};

const normalizeComparableText = (value: string) =>
  normalizeText(value).replace(/[\s。！？；;，,、:：'"“”‘’（）()「」【】]/g, "");

/**
 * 详情首屏只承载一条用户能快速读懂的结论。完整 JSON 结论仍会保留在展开区。
 */
const shortenForUserPreview = (value: string, maxLength: number) => {
  const text = normalizeText(value);
  if (!text) return "";

  const firstSentence =
    text
      .split(/(?<=[。！？])/)
      .map((item) => item.trim())
      .find(Boolean) || text;
  if (firstSentence.length <= maxLength) return firstSentence;

  const candidate = firstSentence.slice(0, maxLength);
  const breakpoint = Math.max(
    candidate.lastIndexOf("。"),
    candidate.lastIndexOf("；"),
    candidate.lastIndexOf("，"),
    candidate.lastIndexOf("、"),
  );
  const preview =
    breakpoint >= Math.floor(maxLength * 0.52)
      ? candidate.slice(0, breakpoint + 1)
      : candidate;
  return `${preview.replace(/[，、；;：:]+$/, "")}…`;
};

const isGenericReason = (value: string) => {
  const text = normalizeText(value);
  return (
    !text ||
    /(?:未提供进一步的判读原因|未提供可展示的判读原因|报告未提供.*判读原因)/.test(
      text,
    )
  );
};

const buildReadableLevelReason = ({
  reportType,
  category,
  group,
  level,
  genes,
  variants,
  evidenceCount,
}: {
  reportType: string;
  category: string;
  group: string;
  level: string;
  genes: string[];
  variants: string[];
  evidenceCount: number;
}) => {
  const previewGenes = genes.slice(0, 2).join("、");
  const previewVariants = variants.slice(0, 2).join("、");
  const sampleEvidence =
    previewGenes && previewVariants
      ? `本项检测到样本中 ${previewGenes} 等基因区域的变异（如 ${previewVariants}）`
      : previewGenes
        ? `本项检测到样本中 ${previewGenes} 等基因区域的变异`
        : previewVariants
          ? `本项检测到样本中的关键位点（如 ${previewVariants}）`
          : "本项保留了与当前分级对应的报告证据";
  const countText = evidenceCount > 0 ? `，并引用 ${evidenceCount} 条关键变异` : "";
  const context = uniqueJsonText([reportType, category || group]).join(" / ");

  return `${sampleEvidence}${countText}；系统按「${context || "该报告"}」项目进行分级，因此给出${level}结果。`;
};

export type GeneReportEvidenceCard = {
  key: string;
  gene: string;
  rsid: string;
  genotype: string;
  zygosity: string;
  variant: string;
  coordinates: string;
  role: string;
  causality: string;
  explanation: string;
  sources: string[];
  sourceDetails: Array<{
    key: string;
    source: string;
    details: string[];
    reference: string;
  }>;
  evidenceTier: string;
  evidenceScore: string;
  evaluationDecision: string;
  clinvar: string;
  populationFrequency: string;
  functionalAnnotation: string;
  knowledgeSources: Array<{ label: string; value: string }>;
};

export type GeneReportDetailDisplay = {
  resultKind: string;
  title: string;
  group: string;
  category: string;
  heroMeta: string;
  level: string;
  decisionLabel: string;
  conclusion: string;
  fullConclusion: string;
  hasLongConclusion: boolean;
  reason: string;
  fullReason: string;
  hasLongReason: boolean;
  detectedSummary: string;
  detectedGenes: string[];
  detectedVariants: string[];
  primaryGene: string;
  primaryVariant: string;
  evidenceStrength: string;
  evidenceStatus: string;
  evidenceStatusReason: string;
  sourceDbs: string[];
  evidenceSourceSummary: string;
  /** 参与本项等级判读的样本变异数量；不是明细卡的总数。 */
  detectedEvidenceCount: number;
  /** 当前报告 JSON 中保留的可展开变异明细数量。 */
  evidenceDetailCount: number;
  /** 对明细卡与完整判读纳入量关系的用户可读说明。 */
  evidencePreviewText: string;
  evidenceCards: GeneReportEvidenceCard[];
  evidenceMetrics: Array<{ label: string; value: string }>;
  evidenceDecisionRule: string;
  scientificLimits: string[];
  evidenceFallback: string;
  actionPlan: GeneHealthActionPlan;
  boundary: string;
  technicalRows: Array<{ label: string; value: string }>;
};

/**
 * 将 16 类报告中保存的 JSON 统一转换为面向用户的详情视图。
 * 该函数只读取已有的报告字段，不重算 level、不补造证据。
 */
export const buildGeneReportDetailDisplay = (
  item: Pick<
    BioReportResult,
    | "analysis"
    | "level"
    | "unit"
    | "indexId"
    | "indexName"
    | "parentTraitName"
    | "categoryName"
    | "reportType"
  >,
  rawData?: JsonRecord | null,
): GeneReportDetailDisplay => {
  const summary = buildGeneEvidenceSummary(item);
  const reportType = normalizeText(item.reportType);
  const raw = toJsonRecord(rawData);
  const sourceItem = firstJsonRecord(raw.sourceItem, raw.source_item, raw.item, raw);
  const trait = firstJsonRecord(raw.trait, sourceItem.trait);
  const category = firstJsonRecord(raw.category, sourceItem.category);
  const traceability = firstJsonRecord(
    raw.evidenceTraceability,
    raw.evidence_traceability,
    sourceItem.evidenceTraceability,
    sourceItem.evidence_traceability,
  );
  const evidenceTrace = firstJsonRecord(
    raw.evidenceTrace,
    raw.evidence_trace,
    sourceItem.evidenceTrace,
    sourceItem.evidence_trace,
  );
  const validation = firstJsonRecord(
    raw.knowledgeBaseValidation,
    raw.knowledge_base_validation,
    sourceItem.knowledgeBaseValidation,
    sourceItem.knowledge_base_validation,
  );
  const currentLabel = firstJsonText(
    raw.currentLabel,
    raw.current_label,
    sourceItem.currentLabel,
    sourceItem.current_label,
  );
  const categoryCandidates = uniqueJsonText([
    getGeneReportCatalogCategory(reportType, item.indexId),
    getJsonText(category, "nameCn", "name_cn", "name"),
    getJsonText(sourceItem, "categoryName", "category_name"),
    normalizeText(item.categoryName),
    summary.groupText,
  ]);
  // 优先展示与报告类型不同的具体系统分类；历史数据只有泛分类时不重复显示。
  const categoryText =
    categoryCandidates.find(
      (candidate) =>
        normalizeComparableText(candidate) !== normalizeComparableText(reportType),
    ) ||
    categoryCandidates[0] ||
    summary.groupText;
  const rawConclusion =
    firstJsonText(
      raw.customerSummary,
      raw.customer_summary,
      sourceItem.templateItemConclusion,
      sourceItem.template_item_conclusion,
      sourceItem.conclusion,
    ) || summary.resultText;
  const rawConclusionText = formatDietPreferenceNarrative(
    rawConclusion,
    reportType,
  );
  // 详情页的“报告结论”是一个分级标签，而不是摘要卡。无论 JSON 中保存了
  // 多长的客户说明，前端可见结论都必须严格等于当前 level。这样也能兼容仍在
  // 缓存中的旧详情模板：它们若读取 `conclusion`，同样只会得到风险/倾向等级。
  const conclusion = summary.levelText;
  const fullConclusion = rawConclusionText || summary.levelText;
  const reasonCandidate = firstJsonText(
    raw.whyLevel,
    raw.why_level,
    sourceItem.templateItemExplanation,
    sourceItem.template_item_explanation,
    sourceItem.explanation,
    summary.reasonText,
  );
  const candidateFullReason = formatDietPreferenceNarrative(
    reasonCandidate.replace(/\s+/g, "") === rawConclusion.replace(/\s+/g, "")
      ? ""
      : reasonCandidate,
    reportType,
  );
  const reportingBoundary = firstJsonText(
    raw.reportingBoundary,
    raw.reporting_boundary,
    raw.userInterpretation && toJsonRecord(raw.userInterpretation).boundary,
    sourceItem.reportingBoundary,
    sourceItem.reporting_boundary,
  );
  const declaredSourceDbs = uniqueJsonText([
    ...toJsonTextArray(traceability.sourceDbs),
    ...toJsonTextArray(traceability.source_dbs),
    ...toJsonTextArray(sourceItem.sourceDbs),
    ...toJsonTextArray(sourceItem.source_dbs),
  ]);
  const rawVariants = mergeVariantRecords([
    ...getJsonRecordArray(traceability, "keyVariantsPreview", "key_variants_preview"),
    ...getJsonRecordArray(raw, "detectedVariantsPreview", "detected_variants_preview"),
    ...getJsonRecordArray(sourceItem, "detectedVariantsForUser", "detected_variants_for_user"),
    ...getJsonRecordArray(evidenceTrace, "variants", "keyVariantsPreview", "key_variants_preview"),
  ]);
  // Full evidence remains available in raw JSON.  The screen starts with a
  // bounded set of cards so a report with hundreds of true variants does not
  // freeze a mobile WebView; the displayed total tells the reader that the
  // cards are representative rather than the whole evidence set.
  const evidenceDetailCount = rawVariants.length;
  const evidenceCards = rawVariants
    .map((variant, index) => {
      const gene = getJsonText(variant, "gene");
      const rsid = getJsonText(variant, "rsid", "rsId");
      const genotype = getJsonText(variant, "genotype", "observedAlt", "observed_alt");
      const variantText = getJsonText(variant, "variant", "variantId", "variant_id");
      const rawRole = getJsonText(variant, "evidenceRole", "evidence_role", "evidenceType", "evidence_type");
      const rawCausality = getJsonText(variant, "causalityLevel", "causality_level");
      const sourceChain = getJsonRecordArray(variant, "sourceChain", "source_chain");
      const sources = uniqueJsonText(
        sourceChain.map((source) => formatSourceDb(getJsonText(source, "sourceDb", "source_db"))),
      ).filter(Boolean).slice(0, 4);
      const coordinates = firstJsonRecord(variant.coordinates);
      const clinvar = firstJsonRecord(variant.clinvar);
      const populationFrequency = firstJsonRecord(
        variant.populationFrequency,
        variant.population_frequency,
      );
      const functionalAnnotation = firstJsonRecord(
        variant.functionalAnnotation,
        variant.functional_annotation,
      );
      const evaluation = firstJsonRecord(variant.evaluation);
      const sourceDetails = sourceChain
        .map((source, sourceIndex) => {
          const sourceName = formatSourceDb(getJsonText(source, "sourceDb", "source_db"));
          const terms = toJsonTextArray(source.matchedTerms ?? source.matched_terms).slice(0, 3);
          const details = uniqueJsonText([
            getJsonText(source, "matchedTrait", "matched_trait"),
            ...terms,
            getJsonText(source, "matchedRsid", "matched_rsid"),
            getJsonText(source, "riskAllele", "risk_allele"),
            getJsonText(source, "observedAlt", "observed_alt"),
          ]).slice(0, 5);
          const reference = getJsonText(source, "pubmedId", "pubmed_id", "pmid");
          return {
            key: `${sourceName || "source"}-${sourceIndex}`,
            source: sourceName,
            details,
            reference,
          };
        })
        .filter((source) => source.source || source.details.length || source.reference)
        .slice(0, 4);
      const clinvarText = uniqueJsonText([
        getJsonText(clinvar, "disease"),
        formatClinvarSignificance(getJsonText(clinvar, "significance")),
        getJsonText(clinvar, "reviewStatus", "review_status"),
      ]).join(" · ");
      const populationFrequencyText = uniqueJsonText([
        (() => {
          const globalAf = formatFrequency(getJsonText(populationFrequency, "globalAf", "global_af"));
          return globalAf ? `全球 AF ${globalAf}` : "";
        })(),
        (() => {
          const eastAsianAf = formatFrequency(getJsonText(populationFrequency, "eastAsianAf", "east_asian_af"));
          return eastAsianAf ? `东亚 AF ${eastAsianAf}` : "";
        })(),
      ]).join(" · ");
      const functionalAnnotationText = uniqueJsonText([
        formatGeneConsequence(getJsonText(functionalAnnotation, "consequence")),
        getJsonText(functionalAnnotation, "impact"),
        getJsonText(functionalAnnotation, "hgvsc"),
        getJsonText(functionalAnnotation, "hgvsp"),
      ]).join(" · ");
      const key = buildVariantIdentity(variant, index);
      return {
        key,
        gene,
        rsid,
        genotype,
        zygosity: formatZygosity(getJsonText(variant, "zygosity")),
        variant: variantText,
        coordinates: formatCoordinates(coordinates),
        role: formatDietPreferenceNarrative(formatVariantRole(rawRole), reportType),
        causality: formatDietPreferenceNarrative(formatCausality(rawCausality), reportType),
        explanation: formatDietPreferenceNarrative(
          getJsonText(variant, "whyItMatters", "why_it_matters"),
          reportType,
        ),
        sources,
        sourceDetails,
        evidenceTier: formatEvidenceTier(getJsonText(evaluation, "evidenceTier", "evidence_tier")),
        evidenceScore: getJsonText(evaluation, "evidenceScore", "evidence_score"),
        evaluationDecision: formatVariantRole(getJsonText(evaluation, "decision")),
        clinvar: clinvarText,
        populationFrequency: populationFrequencyText,
        functionalAnnotation: functionalAnnotationText,
        knowledgeSources: getReadableKnowledgeSources(
          firstJsonRecord(variant.knowledgeSources, variant.knowledge_sources),
        ),
      };
    })
    .filter((card) => Boolean(card.gene || card.rsid || card.variant || card.coordinates))
    .slice(0, 10);
  const sourceDbs = uniqueJsonText([
    ...declaredSourceDbs,
    ...rawVariants.flatMap((variant) => [
      ...getJsonRecordArray(variant, "sourceChain", "source_chain").map((source) =>
        getJsonText(source, "sourceDb", "source_db"),
      ),
      ...Object.keys(
        firstJsonRecord(variant.knowledgeSources, variant.knowledge_sources),
      ).map(formatKnownKnowledgeSourceDb),
    ]),
  ].map(formatSourceDb)).slice(0, 8);
  const evidenceCount = Number(
    firstJsonText(
      traceability.keyEvidenceVariantCount,
      traceability.key_evidence_variant_count,
    ),
  );
  const detectedGenes = uniqueJsonText([
    ...evidenceCards.map((card) => card.gene),
    ...summary.genes,
  ]).slice(0, 6);
  const detectedVariants = uniqueJsonText([
    // WGS 侧车未必有 dbSNP rsID；此时显示真实的 chr:pos:ref:alt，不能误报“未提供”。
    ...evidenceCards.map((card) => card.rsid || card.variant || card.coordinates),
    ...summary.variants,
  ]).slice(0, 6);
  const observedEvidenceCount =
    Number.isFinite(evidenceCount) && evidenceCount > 0
      ? evidenceCount
      : Math.max(evidenceCards.length, detectedVariants.length);
  const fullReason = isGenericReason(candidateFullReason)
    ? ""
    : candidateFullReason;
  const reason =
    shortenForUserPreview(fullReason, 118) ||
    buildReadableLevelReason({
      reportType,
      category: categoryText,
      group: summary.groupText,
      level: summary.levelText,
      genes: detectedGenes,
      variants: detectedVariants,
      evidenceCount: observedEvidenceCount,
    });
  const detectedSummary = observedEvidenceCount
    ? `本项等级判读纳入 ${observedEvidenceCount} 条样本变异${
        evidenceDetailCount
          ? `；报告保留 ${evidenceDetailCount} 条可展开的代表性证据明细`
          : ""
      }。`
    : detectedGenes.length || detectedVariants.length
      ? "本项报告保留了基因或位点信息，但未提供关键变异数量。"
      : "本项 JSON 未提供可展示的样本变异；结论仍以报告中的判读结果为准。";
  const evidenceSourceText =
    firstJsonText(
      raw.evidenceText,
      raw.evidence_text,
      sourceItem.evidenceText,
      sourceItem.evidence_text,
    ) || summary.sourceSentence;
  const evidenceStatus = formatValidationStatus(
    getJsonText(
      validation,
      "verdict",
      "status",
    ) || getJsonText(evidenceTrace, "evidenceStatus", "evidence_status"),
  );
  const evidenceStatusReason = formatDietPreferenceNarrative(
    formatValidationReason(
      getJsonText(validation, "verdictReason", "verdict_reason"),
    ),
    reportType,
  );
  const sidecarEvidenceTier = formatEvidenceTier(
    getJsonText(evidenceTrace, "evidenceTier", "evidence_tier"),
  );
  const evidenceStrength = sidecarEvidenceTier || formatEvidenceStrength(
    [conclusion, reason, getJsonText(sourceItem, "currentLabel", "current_label")]
      .filter(Boolean)
      .join(" "),
    currentLabel,
  ) || (observedEvidenceCount ? "已保留关键变异依据" : "未标注证据等级");
  const evidenceMetrics = [
    { label: "判定规则", value: formatLevelPolicy(getJsonText(evidenceTrace, "levelPolicy", "level_policy")) },
    { label: "评估样本变异", value: getJsonText(evidenceTrace, "evaluatedSampleVariantCount", "evaluated_sample_variant_count") },
    { label: "项目匹配变异", value: getJsonText(evidenceTrace, "matchedVariantCount", "matched_variant_count") },
    { label: "合格证据", value: getJsonText(evidenceTrace, "qualifiedVariantCount", "qualified_variant_count") },
    { label: "OMIM 区域变异", value: getJsonText(evidenceTrace, "omimRegionVariantCount", "omim_region_variant_count") },
    { label: "GWAS 匹配", value: getJsonText(evidenceTrace, "gwasRiskMatchCount", "gwas_risk_match_count") },
    { label: "PharmGKB 匹配", value: getJsonText(evidenceTrace, "pharmgkbMatchCount", "pharmgkb_match_count") },
    { label: "证据分数", value: getJsonText(evidenceTrace, "evidenceScore", "evidence_score") },
  ].filter((metric) => Boolean(metric.value));
  const evidenceDecisionRule = formatEvidenceDecisionRule(
    getJsonText(evidenceTrace, "decisionRule", "decision_rule"),
    getJsonText(evidenceTrace, "levelPolicy", "level_policy"),
    getJsonText(evidenceTrace, "evidenceTier", "evidence_tier"),
  );
  const evidencePreviewText = evidenceCards.length
    ? observedEvidenceCount > evidenceCards.length
      ? `当前展示 ${evidenceCards.length} 条代表性明细；本项分级共纳入 ${observedEvidenceCount} 条关键变异。`
      : `当前展示 ${evidenceCards.length} 条关键证据明细。`
    : "";
  const scientificLimits = toJsonTextArray(
    evidenceTrace.scientificLimits ?? evidenceTrace.scientific_limits,
  ).slice(0, 8);
  const technicalRows = [
    { label: "特征 ID", value: getJsonText(sourceItem, "traitId", "trait_id") || getJsonText(trait, "traitId", "trait_id") },
    { label: "报告分类", value: normalizeText(item.categoryName) || getJsonText(category, "nameCn", "name_cn") },
    { label: "报告分组", value: normalizeText(item.parentTraitName) || getJsonText(trait, "nameCn", "name_cn") },
    { label: "英文标识", value: getJsonText(sourceItem, "traitNameEn", "trait_name_en", "nameEn", "name_en") || getJsonText(trait, "nameEn", "name_en") },
    { label: "JSON 判定标签", value: formatDietPreferenceNarrative(currentLabel, reportType) },
    { label: "填充方式", value: formatFillMethod(getJsonText(sourceItem, "fillMethod", "fill_method")) },
    { label: "知识库校验", value: evidenceStatus },
  ].filter((row) => Boolean(row.value));
  return {
    resultKind: getResultKind(reportType),
    title: summary.titleText,
    group: summary.groupText,
    category: categoryText,
    heroMeta: uniqueJsonText([reportType, categoryText]).join(" · ") || "基因报告",
    // `unit` 在旧导入里可能是“高”或字符串 null；等级已经是完整的用户文案，
    // 详情页绝不能把它再次拼接成“高风险高”或“较高风险null”。
    level: summary.levelText,
    decisionLabel: formatDietPreferenceNarrative(formatDecisionLabel(currentLabel), reportType),
    conclusion,
    fullConclusion,
    hasLongConclusion:
      Boolean(fullConclusion) &&
      normalizeComparableText(fullConclusion) !== normalizeComparableText(conclusion) &&
      fullConclusion.length > conclusion.length + 8,
    reason,
    fullReason,
    hasLongReason:
      Boolean(fullReason) &&
      normalizeComparableText(fullReason) !== normalizeComparableText(reason) &&
      fullReason.length > reason.length + 8,
    detectedSummary,
    detectedGenes,
    detectedVariants,
    primaryGene: detectedGenes[0] || "",
    primaryVariant: detectedVariants[0] || "",
    evidenceStrength,
    evidenceStatus,
    evidenceStatusReason,
    sourceDbs,
    evidenceSourceSummary: sourceDbs.length
      ? `已记录 ${sourceDbs.length} 个知识库来源`
      : observedEvidenceCount
        ? "已保留关键变异依据"
        : "未提供可展示来源",
    detectedEvidenceCount: observedEvidenceCount,
    evidenceDetailCount,
    evidencePreviewText,
    evidenceCards,
    evidenceMetrics,
    evidenceDecisionRule,
    scientificLimits,
    evidenceFallback: formatDietPreferenceNarrative(
      evidenceSourceText || "本项未提供可展开的关键变异证据。",
      reportType,
    ),
    actionPlan: summary.actionPlan,
    boundary:
      formatDietPreferenceNarrative(reportingBoundary, reportType) ||
      "本报告用于健康管理参考，不替代临床诊断、疾病筛查或处方决策；如有症状、家族史或异常检查结果，应结合医生建议进一步评估。",
    technicalRows,
  };
};
