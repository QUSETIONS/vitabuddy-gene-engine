"""Presentation-only 0-100 scales. No disease probability or risk grade calibration."""
from decimal import Decimal,localcontext
from copy import deepcopy
import math

def dec(value):
    if isinstance(value,bool)or not isinstance(value,(int,float,str,Decimal)):raise ValueError('numeric_value_required')
    x=Decimal(str(value))
    if not x.is_finite():raise ValueError('finite_value_required')
    return x

def minmax(x,lo,hi):
    x,lo,hi=map(dec,(x,lo,hi))
    if hi<=lo or not lo<=x<=hi:raise ValueError('invalid_or_outside_model_bounds')
    with localcontext()as ctx:
        ctx.prec=80;return Decimal(100)*(x-lo)/(hi-lo)

def specification(row):
    x=dec(row['score']);unit=row.get('score_unit','');measure=row.get('score_measure','')
    if '0_100'in unit:
        if not 0<=x<=100:raise ValueError('existing_index_outside_range')
        return dict(method='existing_index_identity',value=x,lo='0',hi='100',formula='S100 = S原',
            scope='保留原有百分制指标；本轮没有重新计算原模型。',bound_origin='original_index_scale')
    if unit=='研究分组编码':
        if x not in (0,100):raise ValueError('unregistered_group_code')
        return dict(method='existing_group_code_identity',value=x,lo='0',hi='100',formula='S100 = 原分组编码',
            scope='0和100仍是研究分组标签，不是性状强弱或风险。',bound_origin='original_explicit_group_labels')
    if measure=='source_log_association_component':
        rule=row['source_effect_rule'];ratios=rule['reported_ratios']
        if rule.get('status')!='ready_research_component':raise ValueError('source_orientation_or_rule_not_ready')
        if rule['kind']=='categorical_log_or':possible=[dec(ratios[str(i)])for i in range(3)]
        elif rule['kind']in('dominant_log_or','dominant_log_shr'):possible=[Decimal(1),dec(ratios['carrier'])]
        else:raise ValueError('unsupported_source_mode')
        with localcontext()as ctx:
            ctx.prec=80
            logs=[r.ln()for r in possible];lo=min(logs);hi=max(logs);exact_x=dec(row['association_ratio_source_text']).ln()
        assert math.isclose(float(exact_x),float(x),abs_tol=1e-14)
        value=minmax(exact_x,lo,hi)
        return dict(method='source_mode_log_ratio_minmax',value=value,lo=str(lo),hi=str(hi),
            exact_input=str(exact_x),formula='S100 = 100 × [ln(R本次) - min ln(R各组)] / [max ln(R各组) - min ln(R各组)]',
            scope='只表示原文基因型/携带者规则中的位置。100不是100%患病，也不代表不同疾病风险相同。',
            bound_origin='all_source_genotype_groups_frozen_before_normalization',source_possible_ratios=[str(r)for r in possible])
    if unit=='published_genotype_combination_points':
        calc=row['calculation'];lo=calc['lower_bound_exact_decimal'];hi=calc['upper_bound_exact_decimal']
        return dict(method='observed_genotype_points_minmax',value=minmax(x,lo,hi),lo=lo,hi=hi,
            formula=f'S100 = 100 × ({x} - {lo}) / ({hi} - {lo})',
            scope='原文组合分在已测规则范围中的比例，不是全身柔韧性或疾病风险。',bound_origin='original_observed_rule_bounds')
    if unit=='epsilon4_haplotype_copies':
        return dict(method='resolved_haplotype_fraction',value=minmax(x,0,2),lo='0',hi='2',
            formula=f'S100 = 100 × {x} / 2',scope='已解析ε4单倍型份数的展示比例，不是AD风险。',bound_origin='two_chromosomal_haplotype_copies')
    if 'copies'in unit:
        if unit=='specified_marker_allele_copies_0_2':n=1
        else:n=row.get('measured_loci')or row.get('calculation',{}).get('observed_loci')
        if isinstance(n,bool)or not isinstance(n,int)or n<=0:raise ValueError('measured_marker_count_required')
        hi=2*n
        return dict(method='measured_allele_fraction',value=minmax(x,0,hi),lo='0',hi=str(hi),measured_marker_count=n,
            formula=f'S100 = 100 × {x} / (2 × {n})',
            scope='指定等位基因份数占已测位点展示容量的比例；分母不包含缺失位点。0不排除清单外变异。',
            bound_origin='display_capacity_two_copies_per_qualified_marker_not_disease_severity')
    if unit=='repeat_count'and measure=='HTT_repeat_count':
        if x<0 or x!=x.to_integral_value():raise ValueError('nonnegative_integer_repeat_count_required')
        # An explicit reporting window, not a clinical threshold or penetrance curve.
        value=min(Decimal(100),x)
        return dict(method='repeat_count_display_window',value=value,lo='0',hi='100',
            formula='S100 = min(CAG实测次数, 100)',
            scope='0-100次的展示窗口：17次显示17分；超过100次显示100并保留原次数。100是显示上限，不是医学界值。',
            bound_origin='custom_presentation_window_only',overflow=bool(x>100))
    raise ValueError('unregistered_score_unit:'+unit)

def normalize_row(row):
    if row['score']is None:return deepcopy(row)
    original={k:deepcopy(row.get(k))for k in ['score','score_unit','score_measure','status','explanation','display_label','level','level_semantic','index_band_cn','index_band_policy']}
    spec=specification(row);x=spec.pop('value');assert 0<=x<=100
    out=deepcopy(row);out.update(original_result=original,score=float(x),score_unit='index_0_100',
        score_measure='presentation_standardized_index_0_100',schema_version='uniform-display-index-v23',
        level=None,level_semantic='presentation_index_not_clinical_risk_grade',index_band_cn=None,index_band_policy=None,
        display_label='百分制展示指数',explanation=f'展示指数{float(x):.2f}/100。{spec["formula"]}。{spec["scope"]} 原始结果：'+(row.get('explanation')or''),
        normalization=dict(policy_id='VB_PRESENTATION_MINMAX_V1',exact_decimal=str(x),original_value=str(row['score']),
            original_unit=row.get('score_unit'),original_measure=row.get('score_measure'),new_raw_genetic_data_computed=False,
            missing_genotype_imputation=False,clinical_calibration=False,**spec))
    return out
