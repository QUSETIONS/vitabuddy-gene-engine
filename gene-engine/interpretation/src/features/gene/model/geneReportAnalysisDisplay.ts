/** 后端在无解读时写入的占位句，列表/卡片等处不展示 */
const PLACEHOLDER_ANALYSIS = new Set([
  "原始结果未提供分析说明",
  "原始结果为提供分析说明",
]);

/** 祖源单倍群等模块：有真实解读则返回原文，否则返回空串（不渲染说明区） */
export function formatGeneReportAnalysisForDisplay(
  raw?: string | null,
): string {
  const t = (raw ?? "").trim();
  if (!t || PLACEHOLDER_ANALYSIS.has(t)) return "";
  return t;
}
