/** Generated from pipelines/genomics/family_history_kb. Match only the same named condition. */
export const FAMILY_HISTORY_KB_RELEASE = "FHKB-2026-10-14.5"

export interface FamilyHistoryKnowledgeItem {
  id: string
  name: string
  kind: 'hereditary_disease' | 'inherited_trait'
  description: string
  sourceUrl: string
  genes: string[]
}

export const FAMILY_HISTORY_KNOWLEDGE: FamilyHistoryKnowledgeItem[] = [
  {
    "id": "HBOC",
    "name": "遗传性乳腺癌和卵巢癌易感综合征",
    "kind": "hereditary_disease",
    "description": "部分人因特定胚系致病变异而增加乳腺、卵巢及相关癌症的风险；家族成员是否患病仍须单独记录。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1247/",
    "genes": [
      "BRCA1",
      "BRCA2"
    ]
  },
  {
    "id": "LYNCH",
    "name": "林奇综合征",
    "kind": "hereditary_disease",
    "description": "由错配修复相关胚系致病变异等引起的遗传性肿瘤易感综合征，涉及结直肠癌等多种癌症。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1211/",
    "genes": [
      "EPCAM",
      "MLH1",
      "MSH2",
      "MSH6",
      "PMS2"
    ]
  },
  {
    "id": "FH",
    "name": "家族性高胆固醇血症",
    "kind": "hereditary_disease",
    "description": "可由特定基因机制导致终生 LDL 胆固醇升高；个人是否患病还需要血脂和临床信息。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK174884/",
    "genes": [
      "APOB",
      "LDLR",
      "LDLRAP1",
      "PCSK9"
    ]
  },
  {
    "id": "EARWAX",
    "name": "耳垢类型",
    "kind": "inherited_trait",
    "description": "ABCC11 的特定位点与干性或湿性耳垢关系明确；这不是疾病或家族成员患病史。",
    "sourceUrl": "https://www.nature.com/articles/ng1733",
    "genes": [
      "ABCC11"
    ]
  },
  {
    "id": "HCM",
    "name": "非综合征型肥厚型心肌病",
    "kind": "hereditary_disease",
    "description": "部分病例与心肌肌节基因的胚系致病变异有关；是否患病须结合心脏影像及临床评估。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1768/",
    "genes": [
      "ACTC1",
      "MYBPC3",
      "MYH7",
      "MYL2",
      "MYL3",
      "TNNI3",
      "TNNT2",
      "TPM1"
    ]
  },
  {
    "id": "ADPKD",
    "name": "常染色体显性多囊肾病",
    "kind": "hereditary_disease",
    "description": "多囊肾可与PKD1、PKD2等基因有关；诊断还需要家族信息、肾脏影像或明确的致病变异。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1246/",
    "genes": [
      "ALG5",
      "ALG9",
      "DNAJB11",
      "GANAB",
      "IFT140",
      "PKD1",
      "PKD2"
    ]
  },
  {
    "id": "MARFAN",
    "name": "FBN1相关马凡综合征",
    "kind": "hereditary_disease",
    "description": "可累及主动脉、眼和骨骼系统；单个基因结果不能代替临床诊断。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1335/",
    "genes": [
      "FBN1"
    ]
  },
  {
    "id": "CF",
    "name": "囊性纤维化",
    "kind": "hereditary_disease",
    "description": "CFTR功能异常所致的常染色体隐性疾病；单个致病等位基因通常只提示携带，确诊需合适的基因型及临床/功能检测。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1250/",
    "genes": [
      "CFTR"
    ]
  },
  {
    "id": "SCD",
    "name": "镰状细胞病",
    "kind": "hereditary_disease",
    "description": "HBB基因的特定致病组合可导致镰状细胞病；单个HbS等位基因属于携带状态而非HbSS疾病。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1377/",
    "genes": [
      "HBB"
    ]
  },
  {
    "id": "ATTR",
    "name": "遗传性转甲状腺素蛋白淀粉样变性",
    "kind": "hereditary_disease",
    "description": "TTR胚系致病变异可增加心脏或神经系统相关淀粉样变性的可能性，外显率随变异和年龄而异。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1194/",
    "genes": [
      "TTR"
    ]
  },
  {
    "id": "HFEHC",
    "name": "HFE相关血色病",
    "kind": "hereditary_disease",
    "description": "HFE相关铁负荷异常通常涉及双等位基因；即使基因型符合也存在低外显率，须结合铁蛋白和转铁蛋白饱和度。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1440/",
    "genes": [
      "HFE"
    ]
  },
  {
    "id": "FAP",
    "name": "APC相关家族性腺瘤性息肉病",
    "kind": "hereditary_disease",
    "description": "APC胚系致病变异可引起多发性肠道腺瘤和结直肠癌易感，需要以临床评估确认。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1345/",
    "genes": [
      "APC"
    ]
  },
  {
    "id": "AATD",
    "name": "α1抗胰蛋白酶缺乏症",
    "kind": "hereditary_disease",
    "description": "SERPINA1致病组合可造成肺或肝脏表现；蛋白定量、表型和基因检测应结合解释。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1519/",
    "genes": [
      "SERPINA1"
    ]
  },
  {
    "id": "PHTS",
    "name": "PTEN错构瘤肿瘤综合征",
    "kind": "hereditary_disease",
    "description": "与胚系PTEN致病变异有关，可出现大头围、皮肤黏膜表现、消化道息肉及特定肿瘤易感；本人表现及亲属病史需分别核实。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1488/",
    "genes": [
      "PTEN"
    ]
  },
  {
    "id": "MEN2B",
    "name": "多发性内分泌腺瘤病2B型",
    "kind": "hereditary_disease",
    "description": "与特定RET激活性胚系变异相关的综合征，可涉及甲状腺髓样癌和嗜铬细胞瘤等；需由专科结合检查解释。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1257/",
    "genes": [
      "RET"
    ]
  },
  {
    "id": "LQT1",
    "name": "1型长QT综合征",
    "kind": "hereditary_disease",
    "description": "与KCNQ1相关的遗传性心律失常易感类型；遗传线索不等同于心电图QT间期异常，需结合心电图及病史。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1129/",
    "genes": [
      "KCNQ1"
    ]
  },
  {
    "id": "HPPGL",
    "name": "遗传性副神经节瘤和嗜铬细胞瘤综合征",
    "kind": "hereditary_disease",
    "description": "可由SDHB等胚系致病变异造成相关肿瘤易感；实际肿瘤情况与亲属患病情况均需独立医学资料核实。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1548/",
    "genes": [
      "SDHB"
    ]
  },
  {
    "id": "MEN1",
    "name": "多发性内分泌腺瘤病1型",
    "kind": "hereditary_disease",
    "description": "与MEN1胚系致病变异相关，可涉及甲状旁腺、垂体及胰腺神经内分泌肿瘤；实际表现需专科检查。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1538/",
    "genes": [
      "MEN1"
    ]
  },
  {
    "id": "VHLS",
    "name": "VHL综合征",
    "kind": "hereditary_disease",
    "description": "与VHL胚系致病变异相关的遗传性肿瘤易感综合征，可累及视网膜、中枢神经系统、肾脏和肾上腺等；本人及亲属表现分别核实。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1463/",
    "genes": [
      "VHL"
    ]
  },
  {
    "id": "TSC",
    "name": "结节性硬化症",
    "kind": "hereditary_disease",
    "description": "可由TSC1或TSC2致病变异引起，表现涉及皮肤、脑、肾脏及其他器官，个体差异较大。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1220/",
    "genes": [
      "TSC2"
    ]
  },
  {
    "id": "DGLBCS",
    "name": "遗传性弥漫型胃癌及小叶性乳腺癌综合征",
    "kind": "hereditary_disease",
    "description": "CDH1等胚系致病变异可增加弥漫型胃癌易感；女性还可能增加小叶性乳腺癌易感，病理类型需核对。",
    "sourceUrl": "https://www.ncbi.nlm.nih.gov/books/NBK1139/",
    "genes": [
      "CDH1"
    ]
  }
]

export interface ReportedFamilyHistory {
  diseaseName: string
  relationship: string
  confirmDate?: string
}

export interface FamilyHistoryAssessment {
  diseaseName: string
  relationship: string
  confirmDate: string
  relationGroup: '一级亲属' | '其他亲属' | '关系待核对'
  match: FamilyHistoryKnowledgeItem | null
  status: '知识库同名' | '病名待核对'
  guidance: string
}

const FIRST_DEGREE = new Set(['父亲', '母亲', '哥哥', '弟弟', '姐姐', '妹妹', '儿子', '女儿'])
const normalizeName = (value: string): string => value.normalize('NFKC').replace(/\s+/g, '').trim()
const knowledgeByName = new Map(FAMILY_HISTORY_KNOWLEDGE.map((item) => [normalizeName(item.name), item]))

export const assessFamilyHistory = (records: readonly ReportedFamilyHistory[]): FamilyHistoryAssessment[] =>
  records.filter((record) => Boolean(record.diseaseName?.trim())).map((record) => {
    const diseaseName = record.diseaseName.trim()
    const relationship = record.relationship?.trim() || '关系待补充'
    const match = knowledgeByName.get(normalizeName(diseaseName)) ?? null
    const relationGroup = FIRST_DEGREE.has(relationship) ? '一级亲属'
      : relationship === '关系待补充' ? '关系待核对' : '其他亲属'
    return {
      diseaseName,
      relationship,
      confirmDate: record.confirmDate?.trim() || '',
      relationGroup,
      match,
      status: match ? '知识库同名' : '病名待核对',
      guidance: match
        ? relationGroup === '一级亲属'
          ? '已记录一级亲属的该项情况。就诊时可带上亲属的确诊资料，请医生结合本人情况判断。'
          : '已记录亲属的该项情况。建议核对亲属关系和确诊资料，再结合本人情况解读。'
        : '这条记录已保存；目前尚未与本期知识库中的具体项目同名对应，请核对疾病全称。',
    }
  })
