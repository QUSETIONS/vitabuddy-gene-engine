import type { BioReportResult } from '@/api/gene'

/**
 * 历史兼容导出：账号隔离启用后，不再把前端静态报告当作用户检测结果。
 */
export const loadStaticGeneReportRows = async (
  reportType: string,
): Promise<BioReportResult[]> => {
  void reportType
  return []
}

/**
 * 历史兼容导出：只透传当前账号接口返回的数据，不补齐静态项目。
 */
export const mergeBioReportRowsWithStaticCatalog = async (
  reportType: string,
  apiRows: BioReportResult[],
): Promise<BioReportResult[]> => {
  void reportType
  return Array.isArray(apiRows) ? apiRows : []
}
