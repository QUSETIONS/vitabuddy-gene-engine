"""Exact GenCC gene-condition-inheritance bindings for all 31 template routes.

Rule registration is distinct from complete gene/variant coverage. Narrow
conditions never inherit classifications from phenocopies or a related enzyme.
"""
from collections import defaultdict

NARROW_GENES = {
    'dmd': {'DMD'}, 'sma': {'SMN1'}, 'huntingtons_disease': {'HTT'},
    '21_hydroxylase_deficiency': {'CYP21A2'}, '17_alpha_hydroxylase_deficiency': {'CYP17A1'},
    'pku': {'PAH'}, 'wilson_disease': {'ATP7B'}, 'cystic_fibrosis': {'CFTR'},
    'marfan_syndrome': {'FBN1'}, 'sickle_cell_anemia': {'HBB'},
    'thalassemia': {'HBA1','HBA2','HBB'}, 'mcc2d': {'MCCC1','MCCC2'},
}
MOI = {'Autosomal dominant':'AD', 'Autosomal recessive':'AR',
       'X-linked':'XL', 'X-linked recessive':'XLR', 'X-linked dominant':'XLD'}
STRONG = {'Definitive','Strong'}
CONFLICT = {'Disputed Evidence','Refuted Evidence','No Known Disease Relationship'}


def build_registry(gencc):
    items = gencc['items']
    if len(items) != 31 or len({i['trait_id'] for i in items}) != 31:
        raise ValueError('exact_31_unique_template_items_required')
    scopes, routes, excluded = [], [], []
    for item in items:
        condition = item['trait_id']; groups = defaultdict(list)
        for r in item['assertions']:
            groups[(r['gene_symbol'],r['disease_curie'],r['moi_title'])].append(r)
        admitted = []
        for (gene,disease,moi), rows in sorted(groups.items()):
            why = None
            classes = {r['classification_title'] for r in rows}
            if condition in NARROW_GENES and gene not in NARROW_GENES[condition]:
                why = 'outside_explicit_condition_gene_scope'
            elif condition == 'huntingtons_disease' and disease != 'MONDO:0007739':
                why = 'not_canonical_HTT_Huntington_endpoint'
            elif condition == 'autosomal_dominant_spastic_ataxia' and moi != 'Autosomal dominant':
                why = 'recessive_or_semidominant_scope_not_AD_template'
            elif classes & CONFLICT:
                why = 'gene_disease_disputed_or_refuted'
            elif not classes & STRONG:
                why = 'strong_gene_disease_evidence_missing'
            elif moi not in MOI:
                why = 'inheritance_requires_separate_review'
            if why:
                excluded.append({'condition_id':condition,'gene':gene,'disease_curie':disease,'inheritance':moi,'reason':why})
                continue
            aliases = {disease} | {r['disease_original_curie'] for r in rows if r['disease_original_curie'].startswith('OMIM:')}
            supported = [r for r in rows if r['classification_title'] in STRONG]
            s = {'condition_id':condition,'item_id':item['item_id'],'gene':gene,
                 'disease_curie':disease,'disease_title':supported[0]['disease_title'],
                 'inheritance':MOI[moi],'condition_aliases':sorted(aliases),
                 'gene_validity':'Definitive' if 'Definitive' in classes else 'Strong',
                 'source_assertions':[{k:r[k] for k in ('sgc_id','version_number','classification_title','submitter_title')} for r in supported]}
            scopes.append(s);admitted.append(s)
        modalities = ['SNV','indel','CNV']
        if condition == 'huntingtons_disease': modalities = ['HTT_CAG_repeat']
        if condition in {'dmd','sma','hemophilia','21_hydroxylase_deficiency','thalassemia'}:
            modalities.append('locus_specific_copy_or_rearrangement_analysis')
        routes.append({'condition_id':condition,'name_cn':item['name_cn'],
                       'kind':'repeat_expansion' if condition == 'huntingtons_disease' else 'condition_specific_variant_rule',
                       'registered_gene_condition_groups':len(admitted),
                       'genes':sorted({s['gene'] for s in admitted}),
                       'required_modalities':modalities,'background_used':False,
                       'rule_registered':bool(admitted),'clinical_risk':None,
                       'whole_condition_model_complete':False})
    return {'schema_version':'monogenic-scope-registry-v2','scopes':scopes,
            'routes':routes,'excluded_groups':excluded,
            'source_receipt':gencc['source_receipt'],'clinical_risk_generated':False}


def validate_registry(registry):
    routes = registry.get('routes',[]);scopes = registry.get('scopes',[])
    if len(routes) != 31 or len({r['condition_id'] for r in routes}) != 31:
        raise ValueError('exact_31_registry_routes_required')
    ids = {r['condition_id'] for r in routes};seen = set()
    for s in scopes:
        key = s['condition_id'],s['gene'],s['disease_curie'],s['inheritance']
        if key in seen or s['condition_id'] not in ids:
            raise ValueError('duplicate_or_unbound_scope')
        seen.add(key)
        if s['inheritance'] not in MOI.values() or s['gene_validity'] not in STRONG or s['disease_curie'] not in s['condition_aliases'] or not s['source_assertions']:
            raise ValueError('exact_supported_scope_required')
        if s['condition_id'] in NARROW_GENES and s['gene'] not in NARROW_GENES[s['condition_id']]:
            raise ValueError('narrow_template_gene_mismatch')
        if s['condition_id'] == 'autosomal_dominant_spastic_ataxia' and s['inheritance'] != 'AD':
            raise ValueError('AD_template_inheritance_mismatch')
    return scopes
