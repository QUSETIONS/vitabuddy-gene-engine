/**
 * 基因报告各子页面的下拉菜单配置（祖源、易感疾病、营养代谢等）
 * 供 MyNavBar 及基因报告页面统一使用
 */
export interface GeneReportMenuItem {
  title: string
  color?: string
  url: string
}

export const GENE_REPORT_MENU_LIST: GeneReportMenuItem[] = [
  {
    title: '遗传性疾病',
    color: '#FFAB4E',
    url: '/pagesGene/02GeneticDiseases/02GeneticDiseases',
  },
  {
    title: '感染抗性',
    color: '#84e4b8 ',
    url: '/pagesGene/03ImmuneResistance/03ImmuneResistance',
  },
  {
    title: '健康风险',
    color: '#f88986',
    url: '/pagesGene/04HealthRisk/04HealthRisk',
  },
  {
    title: '药物指南',
    color: '#ffa25c',
    url: '/pagesGene/05MedicineGuide/05MedicineGuide',
  },
  {
    title: '遗传特征',
    color: '#fcbc8e',
    url: '/pagesGene/06GeneticCharacteristics/06GeneticCharacteristics',
  },
  {
    title: '生活指导',
    color: '#00CBF1',
    url: '/pagesGene/07LifestyleGuidance/07LifestyleGuidance',
  },
  {
    title: '营养代谢',
    color: '#FDDDC7',
    url: '/pagesGene/08NutritionalMetabolism/08NutritionalMetabolism',
  },
  {
    title: '暴露风险',
    color: '#ffa9a9',
    url: '/pagesGene/09ExposureRisk/09ExposureRisk',
  },
  {
    title: '体检分析助手',
    color: '#999dfd',
    url: '/pagesGene/10MedicalExamAnalysisAssistant/10MedicalExamAnalysisAssistant',
  },
  {
    title: '饮食偏好',
    color: '#fe8b28',
    url: '/pagesGene/11DietaryReferences/11DietaryReferences',
  },
  {
    title: '研究项目',
    color: '#8ea0fd',
    url: '/pagesGene/12AnalysisItems/12AnalysisItems',
  },
  {
    title: '心理特质',
    color: '#ffa8aa',
    url: '/pagesGene/13PsychologicalTraits/13PsychologicalTraits',
  },
  {
    title: '运动能力',
    color: '#35C0BF',
    url: '/pagesGene/14SportGene/14SportGene',
  },
  {
    title: '皮肤特征',
    color: '#ff8dd0',
    url: '/pagesGene/15SkinCharacteristics/15SkinCharacteristics',
  },
  {
    title: '遗传倾向',
    color: '#93eafb',
    url: '/pagesGene/16GeneticPredisposition/16GeneticPredisposition',
  },

]
