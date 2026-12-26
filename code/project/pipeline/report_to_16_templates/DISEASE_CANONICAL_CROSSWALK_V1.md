# VitaBuddy 疾病主键与跨模板映射草稿 V1

日期：2026-09-28  
状态：**待产品/医学核对；不接入运行时，不代表疾病模型已准入。**  
目的：把同一疾病在16模板、生活/暴露因素和候选定义中的不同记录串起来，避免把影响因素、指标或疾病亚型重复算成病种。

依赖的初步分类见 [DISEASE_CATALOG_CLASSIFICATION_V1.md](DISEASE_CATALOG_CLASSIFICATION_V1.md)。复杂病、遗传病、感染性疾病和精神/神经发育状况分开管理；复杂疾病常由多个遗传因素与环境共同影响，遗传病也不只一种遗传机制。[NHGRI：Complex Disease](https://www.genome.gov/genetics-glossary/Complex-Disease)、[NHGRI：Genetic Disorders](https://www.genome.gov/es/node/17781)、[WHO：ICD-11 CDDR](https://www.who.int/publications/i/item/9789240077263)

## 1. 主键约定

本稿使用 `draft.condition.<slug>` 作为**临时疾病主键**，只为整理当前仓库；它不是ICD、MONDO或其他标准医学编码，也不应直接写入生产数据。正式编码和别名要经过病名/本体核对后再补。

| 字段 | 用法 |
| --- | --- |
| `condition_id` | 同一临床疾病的唯一主键；例如肺癌只建一个疾病主记录 |
| `source_entry` | 保留模板原始文件名和 `trait_id`，用于回溯，不覆盖原始ID |
| `target_kind` | 区分 `disease_outcome`、`susceptibility`、`severity`、`carrier_or_recurrence`、`clinical_measure`、`host_response`、`exposure_modifier` |
| `mapping_status` | `proposed_same_condition`（拟合并）、`candidate_new_condition`（候选新病）、`modifier_only`（仅因素）、`not_disease`（非疾病）、`needs_review`（待核） |
| `current_case_definition` | 目前均未从模板得到；不能由病名或遗传倾向自动推定“当前患病” |

同一疾病可以有多个 `source_entry` 和不同的 `target_kind`。例如，“肺癌疾病条目”和“吸烟对肺癌的影响”共享疾病主键，但后者只能作为因素记录，不是另一种肺癌，也不能单独产生一个疾病等级。遗传性肿瘤综合征则与它可能导致的肿瘤分开建主键。

## 2. 健康风险的35个临时主键

`健康风险.json` 的35条作为本组初始来源键；下面ID是加了 `draft.condition.` 前缀后的临时主键。名称、适用人群、标准疾病编码和当前/未来目标仍未核验。

| 子组 | 临时主键后缀（对应原 `trait_id`） |
| --- | --- |
| 肿瘤（20） | `lung_cancer`, `gastric_cancer`, `liver_cancer`, `colorectal_cancer`, `esophageal_cancer`, `pancreatic_cancer`, `thyroid_cancer`, `breast_cancer`, `prostate_cancer`, `nasopharyngeal_cancer`, `laryngeal_cancer`, `oral_cancer`, `renal_cancer`, `bladder_cancer`, `melanoma`, `neuroblastoma`, `lymphoma`, `leukemia`, `multiple_myeloma`, `gallbladder_cancer` |
| 神经/精神相关（15） | `alzheimers_disease`, `parkinsons_disease`, `schizophrenia`, `bipolar_disorder`, `major_depressive_disorder`, `anxiety_disorder`, `ocd`, `autism`, `adhd`, `epilepsy`, `migraine`, `dyslexia`, `narcolepsy`, `restless_legs_syndrome`, `als` |

第二组保留来源分组，但在模型目录中还应拆为神经退行性疾病、精神/行为状况、神经发育状况和其他神经疾病。模板中的 `autism`、`adhd`、`dyslexia` 等不应被一个宽泛的“神经/精神风险模型”处理。

## 3. 遗传性疾病的31个临时主键

这31项各自先建候选疾病主键，暂不与复杂疾病或名称相似的疾病合并。必须在后续核对疾病标准名、基因、遗传方式和“携带/患病”结果定义后，才可准入模型。

| 来源分组 | 临时主键后缀（对应原 `trait_id`） |
| --- | --- |
| 神经与神经肌肉（5） | `dmd`, `sma`, `autosomal_dominant_spastic_ataxia`, `emery_dreifuss_muscular_dystrophy`, `huntingtons_disease` |
| 先天性代谢障碍（5） | `mcc2d`, `cpt_deficiency`, `pku`, `maple_syrup_urine_disease`, `glycogen_storage_disease` |
| 血液与免疫（4） | `thalassemia`, `hemophilia`, `sickle_cell_anemia`, `scid` |
| 皮肤与结缔组织（5） | `albinism`, `epidermolysis_bullosa`, `ectodermal_dysplasia`, `marfan_syndrome`, `osteogenesis_imperfecta` |
| 视觉、听觉与感官（4） | `congenital_deafness`, `retinitis_pigmentosa`, `usher_syndrome`, `leber_congenital_amaurosis` |
| 内分泌与生殖（4） | `21_hydroxylase_deficiency`, `17_alpha_hydroxylase_deficiency`, `congenital_hypothyroidism`, `pkd` |
| 消化与排泄（4） | `congenital_diarrhea`, `cystic_fibrosis`, `tufting_enteropathy`, `wilson_disease` |

注意：`pkd` 等缩写尚需核对具体疾病实体；不能只凭缩写自动映射到标准病名。31条均为“模板疾病候选”，不是31种已经确认的致病变异或当前病例。

## 4. 感染抗性：同一感染主键下保留不同结果类型

以下按模板原始 `trait_id` 分类。结果类型是根据条目名称作的初步映射；它不是对遗传关联证据强弱的认可。

| 来源分组 | 疾病/状况目标（拟挂 `draft.condition.*`） | 非疾病结果或需另分层的来源条目 |
| --- | --- | --- |
| 病毒（20） | `hepatitis_virus_susceptibility`, `norovirus_risk`, `hiv_infection_risk`, `hpv_persistence_risk`, `influenza_susceptibility`, `covid_severity_risk`, `herpes_simplex_susceptibility`, `shingles_susceptibility`, `ebv_disease_risk`, `dengue_severity_risk`, `zika_susceptibility`, `rotavirus_enteritis`, `rs_vsusceptibility`, `hantavirus_risk`, `polio_resistance`, `viral_myocarditis_risk`, `viral_encephalitis_susceptibility` | `chronic_viral_carrier_tendency`（携带状态）；`interferon_synthesis`、`vaccine_response_level`（宿主反应） |
| 细菌（15） | `tb_susceptibility`, `leprosy_susceptibility`, `h_pylori_risk`, `pneumococcus_susceptibility`, `meningococcus_risk`, `typhoid_susceptibility`, `cholera_sensitivity`, `brucellosis_tendency`, `uti_recurrence_risk`, `bacillary_dysentery_susceptibility`, `lyme_disease_susceptibility`, `sepsis_evolution_tendency` | `staphylococcus_colonization`（定植状态）；`periodontal_pathogen_sensitivity`、`anthrax_toxin_sensitivity`（暴露/宿主反应，待核） |
| 真菌（10） | `candida_susceptibility`, `cryptococcus_risk`, `aspergillosis_susceptibility`, `athlete_foot_recurrence`, `onychomycosis_risk`, `sporotrichosis_tendency`, `pcp_risk`, `histoplasmosis_sensitivity`, `fungal_keratitis_risk` | `fungal_skin_barrier`（宿主屏障特征） |
| 寄生虫（10） | `amebiasis_risk`, `malaria_risk`, `toxoplasma_persistence`, `schistosomiasis_susceptibility`, `giardia_risk`, `intestinal_parasite_tendency`, `leishmania_susceptibility`, `trypanosomiasis_risk` | `parasite_allergy_intensity`（宿主反应）；`cutaneous_leishmania_healing`（病程/恢复结果） |
| 免疫防御（5） | `sepsis_organ_failure_risk`, `cytokine_storm_risk`, `post_infectious_autoimmunity`（并发症或感染后状况） | `iga_base_level`, `macrophage_bactericidal_efficiency`（免疫功能特征） |

病毒、细菌、真菌和寄生虫表中的病名目标暂按模板名称建立临时疾病主键；原始条目仍保留其特定结果类型。尚未确认具体病原体或病种的宽泛条目不拆成假精确目标：`hepatitis_virus_susceptibility` 要核实是否需拆为乙肝和丙肝，`ebv_disease_risk` 要明确具体EBV相关疾病，`candida_susceptibility` 等要明确是何种感染。`hpv_persistence_risk` 是持续感染结果，`polio_resistance` 是抗性结果，均不能表达成当前已感染。

可直接提出的跨模板关联：

| 疾病主键 | 模板来源 | 处理方式 |
| --- | --- | --- |
| `draft.condition.melanoma` | `健康风险/melanoma`、`皮肤特性/melanoma_risk`、`生活指导/uv_melanoma` | 合并疾病实体；分别保留疾病结果、易感/基础和紫外线因素三种来源 |
| `draft.condition.herpes_simplex` | `感染抗性/herpes_simplex_susceptibility`、`皮肤特性/herpes_resistance` | 疾病实体拟合并；感染易感与局部抵御特征不得共用同一个评分结果 |
| `draft.condition.sepsis` | `感染抗性/sepsis_evolution_tendency`、`感染抗性/sepsis_organ_failure_risk` | 拟挂到同一病种；分别标为病程进展与器官衰竭严重程度 |
| `draft.condition.h_pylori_infection` | `感染抗性/h_pylori_risk` | 只代表幽门螺杆菌感染/相关胃炎方向；不与 `draft.condition.gastric_cancer` 合并 |
| `draft.condition.leishmaniasis` | `感染抗性/leishmania_susceptibility`、`感染抗性/cutaneous_leishmania_healing` | 先挂同一疾病家族；保留“易感”与“皮肤型疾病愈合”两个结果及亚型 |
| `draft.condition.periodontitis` | `感染抗性/periodontal_pathogen_sensitivity`、`生活指导/smoking_periodontitis` | 前者病原敏感度、后者吸烟影响；二者都是因素/易感结果，不是已患牙周炎 |

## 5. 皮肤疾病与状况的临时挂接

| 临时疾病主键 | 皮肤模板来源 | 处理 |
| --- | --- | --- |
| `draft.condition.melanoma` | `melanoma_risk` | 与健康风险的黑色素瘤共用实体，结果类型仍分开 |
| `draft.condition.herpes_simplex` | `herpes_resistance` | 与单纯疱疹实体拟关联；抵御能力不等于感染状态 |
| `draft.condition.vitiligo` | `vitiligo_predisposition` | 白癜风候选；仅易感倾向 |
| `draft.condition.acne` | `acne_resistance`, `closed_comedone_resistance` | 痤疮与闭口是疾病/表型关系，先挂同一皮肤问题家族，具体层级待核 |
| `draft.condition.rosacea` | `rosacea_resistance` | 玫瑰痤疮候选；仅抵御能力 |
| `draft.condition.atopic_dermatitis` | `atopic_dermatitis` | 特应性皮炎候选；仅倾向 |
| `draft.condition.psoriasis` | `psoriasis_risk` | 银屑病候选；仅易感 |
| `draft.condition.urticaria` | `urticaria_predisposition` | 荨麻疹候选；需核对是否对应自发性荨麻疹 |
| `draft.condition.contact_dermatitis` | `contact_dermatitis` | 接触性皮炎候选；与特定暴露反应相关 |
| `draft.condition.seborrheic_dermatitis` | `seborrheic_dermatitis` | 脂溢性皮炎候选；模板用“抵御”措辞，结果方向需核 |
| `draft.condition.folliculitis` | `folliculitis_resistance` | 毛囊炎候选；仅抵御能力 |
| `draft.condition.keloid` | `keloid_risk` | 瘢痕疙瘩候选；可能是修复/表型结果，待定义 |
| `draft.condition.alopecia_areata` | `alopecia_areata_risk` | 斑秃候选 |
| `draft.condition.androgenetic_alopecia` | `androgenetic_alopecia` | 雄激素性脱发候选 |
| `draft.condition.melasma` | `melasma_resistance` | 黄褐斑倾向候选；疾病实体及结果方向待核 |
| `draft.condition.varicose_veins` | `varicose_vein_resistance` | 静脉曲张候选；与皮肤外观/循环指标分开核验 |

`metal_allergy`、`dust_mite_reaction`、`hormonal_dermatitis`、`preservative_tolerance`、`telangiectasia_tendency`、`cold_stimulus_reaction`、`dandruff_tendency`、红斑/色素沉着/痣形成、妊娠纹、脱发以外的毛发特征等条目先放在疾病边界复核，不自动成为疾病主记录。判断依据需来自明确定义，而不是我们在这里凭名称下医学结论。

## 6. 候选定义文件的53项逐类处置

`trait_definitions.json` 与模板ID没有精确相同项，因此下面是语义映射提案，不是自动匹配结果。

| 数量 | 候选ID | 初步处置 |
| ---: | --- | --- |
| 3 | `breast_cancer_risk`, `pancreatic_cancer_risk`, `colorectal_cancer_risk` | 分别挂到乳腺癌、胰腺癌、结直肠癌主键；保留“易感性”结果类型，与疾病是否已发生分开 |
| 7 | `hypertension`, `type_2_diabetes`, `obesity`, `coronary_artery_disease`, `atrial_fibrillation`, `hypercholesterolemia`, `hypertriglyceridemia` | 独立疾病/临床状况候选；前五项是疾病/状况候选，后两项是临床诊断候选，均不在当前35项健康风险表中，不能只因存在候选定义就认为已进入报告 |
| 2 | `ischemic_stroke_susceptibility`, `intracerebral_hemorrhage_susceptibility` | 新建两个不同脑血管病候选；缺血性卒中与脑内出血不可合并 |
| 3 | `cholesterol_risk`, `triglyceride_risk`, `glucose_risk` | 临床测量/连续性状，不当作疾病；需要单独病例界值时再判断能否定义为临床状况 |
| 31 | `familial_hypercholesterolemia`, `hereditary_breast_ovarian_cancer`, `hereditary_pancreatic_cancer`, `hereditary_colorectal_cancer`, `familial_hypertrophic_cardiomyopathy`, `benign_familial_hematuria`, `brain_tumor_polyposis_syndrome`, `gastric_adenocarcinoma_proximal_polyposis`, `dilated_cardiomyopathy_1g`, `congenital_myopathy_with_cardiomyopathy`, `myofibrillar_myopathy_with_early_respiratory_failure`, `desmoid_disease_hereditary`, `hyper_ige_syndrome_2_with_recurrent_infections`, `autoinflammation_antibody_deficiency_immune_dysregulation_syndrome`, `stiff_skin_syndrome`, `primary_ciliary_dyskinesia_3_with_or_without_situs_inversus`, `primary_ciliary_dyskinesia_7_with_or_without_situs_inversus`, `primary_ciliary_dyskinesia_40`, `hereditary_angiopathy_with_nephropathy_aneurysms_and_muscle_cramps`, `dehydrated_hereditary_stomatocytosis_with_or_without_pseudohyperkalemia`, `hereditary_breast_ovarian_cancer_type_2`, `hereditary_pancreatic_cancer_type_2`, `primary_ciliary_dyskinesia_15`, `primary_ciliary_dyskinesia_34`, `hereditary_mixed_polyposis_syndrome_2`, `mismatch_repair_cancer_syndrome_2`, `hereditary_breast_ovarian_cancer_type_1`, `hereditary_pancreatic_cancer_susceptibility_type_4`, `ectodermal_dysplasia_skin_fragility_syndrome`, `hereditary_sensory_neuropathy_with_spastic_paraplegia`, `cardiac_arrhythmia_syndrome_with_or_without_skeletal_muscle_weakness` | 遗传病/综合征候选，先各自保留。HBOC、遗传性胰腺癌及原发性纤毛运动障碍的亚型可加“疾病家族”父级，但未经本体核对不能把具体综合征或亚型折叠成同一条模型 |
| 7 | `lactose_tolerance_intolerance_tendency`, `dairy_food_liking_tendency`, `lemon_odor_identification_tendency`, `coffee_consumption_tendency`, `alcohol_consumption_tendency`, `bitter_taste_perception_tendency`, `food_addiction_tendency` | 不进入疾病目录；乳糖不耐受作为消化反应/性状另行评估，食物成瘾是边界用语，需产品与医学审阅后再决定是否属于健康状况 |

上表的“七项”候选疾病/临床状况需拆开理解：`hypertension`、`type_2_diabetes`、`obesity`、`coronary_artery_disease`、`atrial_fibrillation` 是候选疾病/状况；`hypercholesterolemia`、`hypertriglyceridemia` 是临床诊断候选，与连续血脂指标不同。它们都不是当前35项健康风险中的独立行。

## 7. 生活/暴露因素的挂接表

以下只表示模板文字中提到的因素—结局关系；不表示系数、因果关系或证据已验证。

| 临时疾病主键 | 生活指导来源 | 暴露风险来源/备注 |
| --- | --- | --- |
| `draft.condition.lung_cancer` | `smoking_lung_cancer`、`drinking_lung_cancer`、`radon_lung_cancer` | 暴露模板另有烟气、柴油废气、二手烟、粉尘等因素记录；它们应单独审核暴露定义，不能仅凭名称当成肺癌模型输入 |
| `draft.condition.colorectal_cancer` | `smoking_crc_risk`、`drinking_crc`、`red_meat_crc` | 暂无独立暴露到结直肠癌的规范化链接 |
| `draft.condition.gastric_cancer` | `smoking_gastric_cancer`、`drinking_gastric_cancer` | 幽门螺杆菌感染/胃炎是不同目标，不与胃癌合并 |
| `draft.condition.esophageal_cancer` | `smoking_esophageal_cancer`、`drinking_esophageal_cancer` | — |
| `draft.condition.pancreatic_cancer` | `smoking_pancreatic_cancer`、`drinking_pancreatic_cancer` | 遗传性胰腺癌综合征另列 |
| `draft.condition.breast_cancer` | `drinking_breast_cancer` | 遗传性乳腺-卵巢癌综合征另列 |
| `draft.condition.liver_cancer` | `drinking_liver_cancer` | — |
| `draft.condition.bladder_cancer` | `smoking_bladder_cancer`、`drinking_bladder_cancer` | — |
| `draft.condition.prostate_cancer` | `smoking_prostate_cancer` | — |
| `draft.condition.oral_cancer` | `smoking_oral_cancer` | — |
| `draft.condition.melanoma` | `uv_melanoma` | `uv_radiation` |
| `draft.condition.leukemia` | `formaldehyde_leukemia` | `暴露风险/benzene`名称明确提到白血病；其他暴露和疾病关联仍需核实 |
| `draft.condition.alzheimers_disease` | `exercise_alzheimers` | — |
| `draft.condition.parkinsons_disease` | `pesticide_parkinson` | `pesticides`等暴露条目；需核验暴露来源和时间窗 |
| `draft.condition.coronary_artery_disease` | `smoking_coronary_heart_disease`、`drinking_coronary_heart_disease`、`exercise_coronary_heart_disease`、`job_stress_chd`、`seasonal_chd` | CAD与CHD是否使用同一标准实体待核 |
| `draft.condition.hypertension` | `smoking_hypertension`、`drinking_hypertension`、`exercise_hypertension`、`high_salt_hypertension` | — |
| `draft.condition.type_2_diabetes` | `exercise_diabetes`、`high_sugar_diabetes`、`sleep_deprivation_metabolic` | `体检分析助手`血糖相关测量是证据输入，不等同糖尿病 |
| 候选：痛风 | `drinking_gout` | 尚无健康风险主条目 |
| 候选：胰腺炎 | `drinking_pancreatitis` | 尚无健康风险主条目 |
| 候选：克罗恩病、类风湿关节炎、牙周炎、非酒精性脂肪肝、心肌梗死、骨质疏松、黄斑变性、听力损失 | `smoking_crohns_disease`、`smoking_rheumatoid_arthritis`、`smoking_periodontitis`、`exercise_fatty_liver`、`caffeine_mi`、`calcium_osteoporosis`、`blue_light_macular`、`noise_hearing_loss` | 目前仅从生活/暴露条目看到；列为“因素中出现的疾病结局候选”，不能直接并入35项已登记病种 |

## 8. 不能误合并的几组

| 表面相似 | 处理 |
| --- | --- |
| 乳腺癌 vs 遗传性乳腺-卵巢癌综合征 | 前者是肿瘤疾病；后者是遗传易感综合征，不合并 |
| 胰腺癌/结直肠癌 vs 对应遗传性癌症综合征 | 肿瘤实体与遗传综合征分开；结果类型也分开 |
| 高胆固醇血症 vs 胆固醇数值/风险 | 临床诊断候选与连续检查指标分开 |
| 幽门螺杆菌感染/胃炎 vs 胃癌 | 不同疾病实体，可在病因或因素层建立关系 |
| 缺血性卒中 vs 脑内出血 | 不同脑血管事件，不能共用同一个目标标签 |
| 感染易感 vs 已感染 | 前者是倾向/风险结果，不能写作当前感染诊断 |
| sepsis进展 vs sepsis器官衰竭 | 可共用败血症疾病主键，但分别标进展和严重并发症 |
| 痤疮 vs 闭口粉刺 | 可能是疾病与表型层级，暂挂同一家族，未核前不折叠为同一模型 |

## 9. 当前计数与准入边界

- 当前模板里有962条记录；这不是962个疾病。
- 35项健康风险、31项遗传性疾病、感染及皮肤中的疾病相关项目先作为目录候选。
- 53个 `trait_definitions` ID 与模板没有精确ID交集；本稿提出的语义挂接必须由疾病主键别名表保存，不能靠字符串包含自动合并。
- 本稿列出的是“哪些目标需要独立定义”，不是“哪些可以计算”。健康风险登记表限定35项范围，并说明未完成模型整理；绝对风险模型登记为空。
- 所有 `draft.condition.*` 都是文档临时主键。正式接入前至少要完成标准病名/编码核对、病例定义、目标类型、遗传机制与证据审核；当前/未来预测目标也必须逐病种明确。

## 10. 下一步

先由产品/医学负责人审阅本表中标为 `needs_review` 的合并与边界项；确认后再把该表整理成正式机器可读的疾病主目录。之后才为每个疾病补病例定义、年龄/性别/器官适用条件、遗传证据和个人等级准入，不在本稿里填权重或分界线。
