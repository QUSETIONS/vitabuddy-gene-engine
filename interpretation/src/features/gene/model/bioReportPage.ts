// Pure display helpers from the client. No login, storage, or request layer.
import { getBioReportDisplayColor, getBioReportText } from './bioReportDisplayFields'
import type { BioReportResult } from '../api/gene'
import type { SparseMarkerGrade } from './geneAssociationDecision'
import { isTechnicalGeneCategory } from './geneReportReader'
export * from './bioReportDisplayFields'
export const getBioReportGroupName = (
  item: Pick<BioReportResult, "parentTraitName" | "categoryName" | "reportType">,
  fallback = "未分组",
) => {
  return (
    (!isTechnicalGeneCategory(item.parentTraitName) ? getBioReportText(item.parentTraitName, "") : "") ||
    (!isTechnicalGeneCategory(item.categoryName) ? getBioReportText(item.categoryName, "") : "") ||
    getBioReportText(item.reportType, "") ||
    fallback
  );
};

export const getBioReportDisplayValue = (
  item: Pick<BioReportResult, "level" | "unit">,
  options?: {
    fallback?: string;
    includeUnit?: boolean;
  },
) => {
  const fallback = options?.fallback ?? "未提供";
  const levelText = getBioReportText(item.level, "");
  const unitText = getBioReportText(item.unit, "");
  if (!levelText) return fallback;
  if (options?.includeUnit === false || !unitText) return levelText;
  return `${levelText}${unitText}`;
};

const DIET_PREFERENCE_REPORT_TYPE = "饮食偏好";

/**
 * 饮食偏好不是疾病风险：保留后端的高/中/低分层含义，但换成用户可理解的偏好表述。
 * 其他报告类型仍原样展示后端等级。
 */
const getTraitTendencyDisplayText = (
  item: Pick<BioReportResult, "level"> & Partial<Pick<BioReportResult, "reportType" | "indexId" | "indexName" | "parentTraitName">>,
) => {
  const level = getBioReportText(item.level, "");
  if (!level || getBioReportText(item.reportType, "") !== DIET_PREFERENCE_REPORT_TYPE) {
    return level;
  }

  if (["高档", "中档", "低档", "暂不评级"].includes(level)) return level;
  const normalized = level.replace(/\s+/g, "").toLowerCase();
  if (
    /中高风险|中等风险|中度风险|中风险|风险中等|风险一般|中等|中度|适中|一般|^中$|^medium(?:risk)?$/.test(
      normalized,
    )
  ) {
    return "偏好中等";
  }
  if (
    /极低风险|很低风险|较低风险|低风险|风险较低|风险低|低度风险|极低|很低|较低|偏低|低倾向|^低$|^low(?:risk)?$/.test(
      normalized,
    )
  ) {
    return "偏好较低";
  }
  if (
    /极高风险|很高风险|较高风险|高风险|风险较高|风险高|极高|很高|较高|偏高|高倾向|^高$|^high(?:risk)?$/.test(
      normalized,
    )
  ) {
    return "偏好较高";
  }

  return level;
};

export const getBioReportSparseMarkerGrade = (item: { level?: string | null }): SparseMarkerGrade | undefined => {
  const marker = (item as typeof item & { sparseMarkerGrade?: SparseMarkerGrade }).sparseMarkerGrade;
  return marker?.band === item.level ? marker : undefined;
};

/** 列表右侧直接显示档位。 */
export const getBioReportLevelDisplayText = (
  item: Pick<BioReportResult, "level"> & Partial<Pick<BioReportResult, "reportType" | "indexId" | "indexName" | "parentTraitName" | "finalDisplay">>,
  fallback = "未提供",
) => item.finalDisplay ? item.finalDisplay.label || fallback : getTraitTendencyDisplayText(item) || fallback;

export const getBioReportLevelSortWeight = (level?: string | null) => {
  const text = getBioReportText(level, "");
  if (!text || /^(?:未检出差异|查看检测记录|查看位点结果|暂无有效结果)$/.test(text)) return 0;

  if (
    /极高|很高|较高|偏高|高|显著|明显|很强|较强|强|优势|优|佳|很大影响|大影响/.test(
      text,
    )
  ) {
    return 300;
  }

  if (/中等|中度|适中|一般|平均|正常|尚可|中/.test(text)) {
    return 200;
  }

  if (
    /极低|很低|较低|偏低|低|很弱|较弱|弱|不足|不明显|阴性|未检出|未检测到/.test(
      text,
    )
  ) {
    return 100;
  }

  return 0;
};

