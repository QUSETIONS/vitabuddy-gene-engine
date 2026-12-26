// Keep these shared fields independent of the page loader and its final-row renderer.
import type { BioReportResult } from '@/api/gene'
import { getReaderTitle } from './geneReportReader'
import { getConsolidatedCopy } from './geneConsolidatedCopy';
import { getGeneV4ModelTitle } from './geneV4Specific';

type BioReportRawNode = Record<string, any> | null;

export interface BioReportRawData {
  item?: BioReportRawNode;
  trait?: BioReportRawNode;
  category?: BioReportRawNode;
  [key: string]: any;
}

export const parseBioReportRawData = (
  rawDataJson?: string | null,
): BioReportRawData | null => {
  if (!rawDataJson) return null;
  try {
    const parsed = JSON.parse(rawDataJson);
    return parsed && typeof parsed === "object" ? parsed : null;
  } catch (error) {
    console.warn("[bio-report] 解析 rawDataJson 失败", error);
    return null;
  }
};

export const getBioReportText = (
  value?: string | null,
  fallback = "未提供",
) => {
  const text = typeof value === "string" ? value.trim() : "";
  const normalized = text.toLowerCase().replace(/\s+/g, "");
  // 历史导入数据里有把数据库 NULL 序列化为字符串的记录。
  // 这些并不是给用户看的文本，不能出现在等级、单位或标题中。
  if (["null", "undefined", "nan", "n/a", "na", "-", "--"].includes(normalized)) {
    return fallback;
  }
  return text || fallback;
};

/** Reader-facing name only; keep the stored indexName for API identity checks. */
export const getBioReportDisplayTitle = (value?: string | null | { indexName: string; displayName?: string | null; finalDisplay?: BioReportResult['finalDisplay']; indexId?: string; reportType?: string; rawDataJson?: string | null }): string => {
  if (value && typeof value === 'object') {
    if (value.displayName && value.finalDisplay) return value.displayName
    const copy = getConsolidatedCopy(value)
    if (!copy) return getBioReportText(value.indexName, '研究项目')
    const raw = parseBioReportRawData(value.rawDataJson)
    return getGeneV4ModelTitle(value, raw ?? undefined) ?? copy.title
  }
  const title = getBioReportText(value, "研究项目");
  // These three stored trait labels are broader than the endpoints named in their reviewed detail reports.
  const endpointTitles: Record<string, string> = {
    软组织修复能力: "PCOLCE2蛋白水平",
    "DNA 修复能力": "RAD51蛋白水平",
    细胞凋亡效率: "TRAIL蛋白水平",
  };
  return getReaderTitle(title) || endpointTitles[title] || title;
};

/** The same grade-word palette is used in category rows, overview and detail. */
export const getBioReportDisplayColor = (value?: string | null | { level?: string | null; finalDisplay?: BioReportResult['finalDisplay'] }): string => {
  if (typeof value === 'object' && value?.finalDisplay) return value.finalDisplay.color
  const level = getBioReportText(typeof value === 'object' && value ? value.level : value, '')
  if (['低档', '正常', '低', '低风险', '偏好较低'].includes(level)) return '#20815f'
  if (['中档', '中', '中风险', '偏好中等'].includes(level)) return '#9c6500'
  if (['高档', '高', '高风险', '偏好较高'].includes(level)) return '#c53c3c'
  return '#64748b'
};
