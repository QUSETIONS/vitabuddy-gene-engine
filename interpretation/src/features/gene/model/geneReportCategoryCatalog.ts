/**
 * 报告详情使用的项目 -> 系统分类索引。
 *
 * 早期已入库的报告有时只保存了“遗传性疾病”这类模板总分类；本索引只补充
 * 正式报告模板本身已有的系统名称，不参与 level、结论或证据的判定。
 */
const categoryByReportTypeAndIndexId: Record<string, Record<string, string>> = {
  遗传性疾病: {
    dmd: '神经与神经肌肉系统',
    sma: '神经与神经肌肉系统',
    autosomal_dominant_spastic_ataxia: '神经与神经肌肉系统',
    emery_dreifuss_muscular_dystrophy: '神经与神经肌肉系统',
    huntingtons_disease: '神经与神经肌肉系统',
    mcc2d: '先天性代谢障碍',
    cpt_deficiency: '先天性代谢障碍',
    pku: '先天性代谢障碍',
    maple_syrup_urine_disease: '先天性代谢障碍',
    glycogen_storage_disease: '先天性代谢障碍',
    thalassemia: '血液与免疫系统',
    hemophilia: '血液与免疫系统',
    sickle_cell_anemia: '血液与免疫系统',
    scid: '血液与免疫系统',
    albinism: '皮肤与结缔组织',
    epidermolysis_bullosa: '皮肤与结缔组织',
    ectodermal_dysplasia: '皮肤与结缔组织',
    marfan_syndrome: '皮肤与结缔组织',
    osteogenesis_imperfecta: '皮肤与结缔组织',
    congenital_deafness: '视觉、听觉与感官',
    retinitis_pigmentosa: '视觉、听觉与感官',
    usher_syndrome: '视觉、听觉与感官',
    leber_congenital_amaurosis: '视觉、听觉与感官',
    '21_hydroxylase_deficiency': '内分泌与生殖系统',
    '17_alpha_hydroxylase_deficiency': '内分泌与生殖系统',
    congenital_hypothyroidism: '内分泌与生殖系统',
    pkd: '内分泌与生殖系统',
    congenital_diarrhea: '消化与排泄系统',
    cystic_fibrosis: '消化与排泄系统',
    tufting_enteropathy: '消化与排泄系统',
    wilson_disease: '消化与排泄系统',
  },
}

const normalizeLookupKey = (value?: string | null) =>
  typeof value === 'string' ? value.trim().toLowerCase() : ''

export const getGeneReportCatalogCategory = (
  reportType?: string | null,
  indexId?: string | null,
) => {
  const type = typeof reportType === 'string' ? reportType.trim() : ''
  const index = normalizeLookupKey(indexId)
  if (!type || !index) return ''
  return categoryByReportTypeAndIndexId[type]?.[index] || ''
}
