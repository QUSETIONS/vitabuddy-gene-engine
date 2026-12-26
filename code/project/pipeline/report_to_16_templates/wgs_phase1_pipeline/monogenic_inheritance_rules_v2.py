"""Interpret genotype evidence and inheritance; no fabricated disease scores."""
from collections import defaultdict
import math


def qualified_call(call, variant, ploidy_confirmed=False):
    if call is None or call.get('qc_pass') is not True:
        return False
    chrom = variant['variant_id'].split(':')[0]
    if chrom in ('X','Y') and not ploidy_confirmed:
        return False
    alleles = call.get('alleles',[])
    expected = call.get('ploidy',2) if chrom in ('X','Y') else 2
    return (type(call.get('depth')) is int and call['depth'] >= 10
            and type(call.get('gq')) in (int,float) and math.isfinite(call['gq']) and call['gq'] >= 20
            and len(alleles) == expected and expected in (1,2)
            and all(a in variant['alleles'] for a in alleles))


def evaluate_panel(rule, calls, ploidy_confirmed=False):
    if rule.get('kind') != 'monogenic_variant_panel' or rule.get('panel_reviewed') is not True:
        raise ValueError('exact_condition_specific_panel_required')
    by_id = {c['variant_id']: c for c in calls}
    if len(by_id) != len(calls):
        raise ValueError('duplicate_calls')
    variants = rule['variants'];seen = set();observed = [];unavailable = 0
    if not isinstance(variants,list) or not variants:
        raise ValueError('nonempty_explicit_variant_panel_required')
    for v in variants:
        identity = v['variant_id']
        if identity in seen or v['condition_id'] != rule['condition_id']:
            raise ValueError('duplicate_or_cross_condition_variant')
        seen.add(identity)
        if (v['classification'] not in {'Pathogenic','Likely_pathogenic','Pathogenic/Likely_pathogenic'}
                or type(v['review_stars']) is not int or not 2 <= v['review_stars'] <= 4
                or v['conflicting'] is not False or v['gene_validity'] not in {'Definitive','Strong'}):
            raise ValueError('qualified_condition_specific_classification_required')
        annotations = v.get('scope_annotations') or [v]
        if any(a['inheritance'] not in {'AD','AR','XL','XLR','XLD'} for a in annotations):
            raise ValueError('explicit_supported_inheritance_required')
        call = by_id.get(identity)
        if not qualified_call(call,v,ploidy_confirmed):
            unavailable += 1;continue
        dosage = call['alleles'].count(v['pathogenic_allele'])
        if dosage:
            bindings = {(a['gene'],a['inheritance']) for a in annotations}
            if len(bindings) != 1:
                observed.append({'kind':'inheritance_binding_ambiguous','variant_id':identity})
                continue
            gene,moi = next(iter(bindings))
            observed.append({'kind':'bound_allele','variant_id':identity,'gene':gene,'inheritance':moi,
                             'dosage':dosage,'ploidy':len(call['alleles']),
                             'phase_set':call.get('phase_set'),'pathogenic_haplotype':call.get('pathogenic_haplotype')})
    statuses = [];recessive = defaultdict(list)
    for o in observed:
        if o['kind'] != 'bound_allele':
            statuses.append(o['kind']);continue
        moi = o['inheritance']
        if moi in {'AD','XLD'} or (moi in {'XL','XLR'} and o['ploidy'] == 1) or o['dosage'] == 2:
            statuses.append('inheritance_compatible_genotype_requires_confirmation')
        elif moi in {'XL','XLR'}:
            statuses.append('X_linked_heterozygous_finding_sex_context_needed')
        else:
            recessive[o['gene']].append(o)
    for gene, group in recessive.items():
        if len(group) == 1:
            statuses.append('single_recessive_allele_carrier_candidate_not_disease')
            continue
        trans = any(a.get('phase_set') and a.get('phase_set') == b.get('phase_set')
                    and type(a.get('pathogenic_haplotype')) is int
                    and type(b.get('pathogenic_haplotype')) is int
                    and {a['pathogenic_haplotype'],b['pathogenic_haplotype']} == {0,1}
                    for i,a in enumerate(group) for b in group[i+1:])
        statuses.append('inheritance_compatible_genotype_requires_confirmation' if trans else 'multiple_recessive_alleles_phase_unresolved')
    if not observed:
        statuses = (['no_qualified_panel_calls_no_negative_finding'] if unavailable == len(variants)
                    else ['no_pathogenic_allele_in_qualified_panel_calls_not_disease_exclusion'])
    return {'condition_id':rule['condition_id'],'panel_variants':len(variants),
            'qualified_calls':len(variants)-unavailable,'unavailable_calls':unavailable,
            'detected_panel_allele_count':len(observed),'finding_statuses':sorted(set(statuses)),
            'risk_score':None,'risk_level':None,'clinical_diagnosis':None,
            'whole_disease_excluded':False,'clinical_confirmation_required':bool(observed),
            'panel_calling_complete':unavailable == 0,'whole_condition_model_complete':False,
            'scope':'snapshot condition-specific germline SNV findings only; not whole-disease risk'}


def interpret_htt_repeat(result):
    """Interpret repeat categories only when caller filters and intervals pass.

    These categories describe HTT alleles, not current clinical disease.
    """
    values = result.get('repeat_counts');intervals = result.get('confidence_intervals')
    if (result.get('filter') != 'PASS' or type(result.get('coverage')) not in (int,float)
            or not math.isfinite(result['coverage']) or result['coverage'] < 10
            or not isinstance(values,list) or len(values) != 2
            or any(type(v) is not int or v < 0 for v in values)
            or not isinstance(intervals,list) or len(intervals) != 2):
        return {'status':'repeat_QC_not_admitted','risk_score':None,'risk_level':None}
    def category(n):
        return 'normal_range' if n <= 26 else 'intermediate_allele' if n <= 35 else 'reduced_penetrance_expansion' if n <= 39 else 'full_penetrance_expansion'
    categories = []
    for n, bounds in zip(values,intervals):
        if not isinstance(bounds,list) or len(bounds) != 2 or any(type(x) is not int for x in bounds) or not 0 <= bounds[0] <= n <= bounds[1]:
            raise ValueError('valid_repeat_confidence_interval_required')
        categories.append(category(n) if category(bounds[0]) == category(bounds[1]) else 'confidence_interval_crosses_category_boundary')
    return {'status':'HTT_repeat_interpreted_research_only','allele_categories':categories,
            'clinical_diagnosis':None,'risk_score':None,'risk_level':None,
            'repeat_result_not_current_disease_diagnosis':True}


def parse_htt_caller_input(caller_json, vcf_text):
    """ExpansionHunter uses VARID in INFO; VCF ID can be '.' and JSON omits FILTER."""
    matches = []
    for line in vcf_text.splitlines():
        if line.startswith('#') or not line:
            continue
        fields = line.split('\t')
        if len(fields) < 8:
            raise ValueError('valid_EH_VCF_required')
        info = dict(x.split('=',1) for x in fields[7].split(';') if '=' in x)
        if info.get('VARID') == 'HTT':
            matches.append(fields)
    if len(matches) != 1:
        raise ValueError('unique_HTT_CAG_variant_required')
    locus = caller_json['LocusResults']['HTT'];variant = locus['Variants']['HTT']
    if len(matches[0]) != 10:
        raise ValueError('single_sample_HTT_VCF_required')
    sample = dict(zip(matches[0][8].split(':'),matches[0][9].split(':')))
    if (sample.get('REPCN') != variant['Genotype']
            or sample.get('REPCI') != variant['GenotypeConfidenceInterval']):
        raise ValueError('HTT_JSON_and_VCF_repeat_counts_intervals_must_agree')
    return {'filter':matches[0][6],'coverage':locus['Coverage'],
            'repeat_counts':[int(x) for x in variant['Genotype'].split('/')],
            'confidence_intervals':[[int(x) for x in part.split('-')] for part in variant['GenotypeConfidenceInterval'].split('/')]}


def evaluate_dual_ploidy_absence(variants, haploid_calls, diploid_calls):
    """Report agreement on allele absence, not sex or confirmed inheritance.

    No pathogenic finding is admitted by this operation. A site is usable only
    when independently called haploid and diploid genotypes both pass QC and
    both exclude the specific allele. Neither a positive finding nor an
    unresolved call becomes a negative or a disease-risk score.
    """
    if not variants or len(variants) != len(haploid_calls) or len(variants) != len(diploid_calls):
        raise ValueError('nonempty_aligned_dual_ploidy_input_required')
    seen = set();negative = unavailable = ambiguous = 0
    for v,h,d in zip(variants,haploid_calls,diploid_calls):
        if v['variant_id'] in seen or not v['variant_id'].startswith(('X:','Y:')):
            raise ValueError('unique_sex_chromosome_variants_required')
        seen.add(v['variant_id'])
        if (v['classification'] not in {'Pathogenic','Likely_pathogenic','Pathogenic/Likely_pathogenic'}
                or type(v['review_stars']) is not int or not 2 <= v['review_stars'] <= 4
                or v['conflicting'] is not False or v['gene_validity'] not in {'Strong','Definitive'}):
            raise ValueError('qualified_condition_specific_classification_required')
        # True here permits QC under each explicit assumption only. It is not
        # carried into the clinical/inheritance output as confirmed ploidy.
        if (h is None or d is None or h.get('ploidy') != 1 or d.get('ploidy') != 2
                or not qualified_call(h,v,True) or not qualified_call(d,v,True)):
            unavailable += 1;continue
        if v['pathogenic_allele'] not in h['alleles'] and v['pathogenic_allele'] not in d['alleles']:
            negative += 1
        else:
            ambiguous += 1
    return {'panel_variants':len(variants),'qualified_robust_absence_calls':negative,
            'unavailable_calls':unavailable,'alternate_or_discordant_calls_not_interpreted':ambiguous,
            'pathogenic_allele_count_in_qualified_absence_subset':0 if negative else None,
            'ploidy_confirmed':False,'sex_inferred':False,'risk_score':None,'risk_level':None,
            'whole_disease_excluded':False,'method':'agreement on absence under both explicit ploidy assumptions'}
