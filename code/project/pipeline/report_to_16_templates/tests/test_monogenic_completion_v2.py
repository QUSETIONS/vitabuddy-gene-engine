from copy import deepcopy
import pytest
from build_monogenic_disease_panels_v1 import select_variant
from monogenic_scope_registry_v2 import build_registry,validate_registry
from monogenic_inheritance_rules_v2 import evaluate_panel,interpret_htt_repeat,parse_htt_caller_input

def scope(gene='GAA',moi='AR'):
    return {'condition_id':'test','gene':gene,'inheritance':moi,'gene_validity':'Definitive',
            'condition_aliases':['MONDO:0001'],'disease_curie':'MONDO:0001','source_assertions':[{'sgc_id':'fixture'}]}

def variant(identity='1:2:G:A',moi='AR'):
    return {'condition_id':'test','variant_id':identity,'gene':'GAA','inheritance':moi,
            'alleles':['G','A'],'pathogenic_allele':'A','gene_validity':'Definitive',
            'classification':'Pathogenic','review_stars':3,'conflicting':False}

def panel(variants):
    return {'kind':'monogenic_variant_panel','panel_reviewed':True,'condition_id':'test','variants':variants}

def call(identity='1:2:G:A',alleles=None,**extra):
    return {'variant_id':identity,'alleles':alleles or ['G','A'],'depth':30,'gq':60,'qc_pass':True,**extra}

def line(chrom='1',gene='GAA',condition='MONDO:0001',review='reviewed_by_expert_panel'):
    return f'{chrom}\t2\t42\tG\tA\t.\t.\tGENEINFO={gene}:1;CLNSIG=Pathogenic;CLNREVSTAT={review};ORIGIN=1;CLNDISDB={condition};CLNDN=Pompe'

def test_scope_and_review_filters():
    assert len(select_variant(line(),[scope()])[0]) == 1
    assert not select_variant(line(gene='OTHER'),[scope()])[0]
    assert not select_variant(line(condition='MONDO:0002'),[scope()])[0]
    assert not select_variant(line(review='no_assertion_criteria_provided'),[scope()])[0]
    assert not select_variant(line(condition='MONDO:0001|MONDO:0002'),[scope()])[0]

def test_sex_chromosome_scope_requires_explicit_builder_opt_in():
    assert not select_variant(line(chrom='X'),[scope()])[0]
    assert select_variant(line(chrom='X'),[scope()],allow_sex_chromosomes=True)[0]

def test_gene_index_matches_original_selection():
    s=scope();assert select_variant(line(),[s]) == select_variant(line(),[s],scope_index={'GAA':[s]})

def test_heterozygous_AR_not_high_disease_risk():
    r=evaluate_panel(panel([variant()]),[call()]);assert r['finding_statuses'] == ['single_recessive_allele_carrier_candidate_not_disease']
    assert r['risk_score'] is None and r['risk_level'] is None

@pytest.mark.parametrize('moi,alleles',[('AD',['G','A']),('AR',['A','A'])])
def test_inheritance_compatible_is_finding_not_diagnosis(moi,alleles):
    r=evaluate_panel(panel([variant(moi=moi)]),[call(alleles=alleles)])
    assert 'inheritance_compatible_genotype_requires_confirmation' in r['finding_statuses']
    assert r['clinical_diagnosis'] is None

def test_zero_or_missing_does_not_default_low():
    for calls in ([],[call(alleles=['G','G'])]):
        r=evaluate_panel(panel([variant()]),calls);assert r['risk_level'] is None and not r['whole_disease_excluded']

def test_two_AR_alleles_require_trans_phase():
    p=panel([variant(),variant('1:3:G:A')]);calls=[call(),call('1:3:G:A')]
    assert evaluate_panel(p,calls)['finding_statuses'] == ['multiple_recessive_alleles_phase_unresolved']
    calls[0].update(phase_set='x',pathogenic_haplotype=0);calls[1].update(phase_set='x',pathogenic_haplotype=1)
    assert evaluate_panel(p,calls)['finding_statuses'] == ['inheritance_compatible_genotype_requires_confirmation']

def test_ambiguous_inheritance_never_picks_first():
    v=variant();v['scope_annotations']=[scope(moi='AR'),scope(moi='AD')]
    assert evaluate_panel(panel([v]),[call()])['finding_statuses'] == ['inheritance_binding_ambiguous']

def test_X_ploidy_not_assumed_from_diploid_call():
    v=variant('X:2:G:A',moi='XLR');c=call('X:2:G:A',alleles=['A'],ploidy=1)
    assert evaluate_panel(panel([v]),[c])['qualified_calls'] == 0
    assert evaluate_panel(panel([v]),[c],ploidy_confirmed=True)['detected_panel_allele_count'] == 1

def test_duplicate_calls_rejected():
    with pytest.raises(ValueError):evaluate_panel(panel([variant()]),[call(),call()])

@pytest.mark.parametrize('n,expected',[(26,'normal_range'),(27,'intermediate_allele'),(35,'intermediate_allele'),(36,'reduced_penetrance_expansion'),(39,'reduced_penetrance_expansion'),(40,'full_penetrance_expansion')])
def test_HTT_boundary_categories(n,expected):
    r=interpret_htt_repeat({'filter':'PASS','coverage':30,'repeat_counts':[n,n],'confidence_intervals':[[n,n],[n,n]]})
    assert r['allele_categories'] == [expected,expected] and r['clinical_diagnosis'] is None

def test_HTT_interval_crossing_not_forced_into_category():
    r=interpret_htt_repeat({'filter':'PASS','coverage':30,'repeat_counts':[35,20],'confidence_intervals':[[34,36],[20,20]]})
    assert r['allele_categories'][0] == 'confidence_interval_crosses_category_boundary'

def test_HTT_failed_QC():
    assert interpret_htt_repeat({'filter':'LowDepth'})['status'] == 'repeat_QC_not_admitted'


def test_EH_missing_JSON_filter_and_VCF_ID_dot_are_handled():
    caller={'LocusResults':{'HTT':{'Coverage':25,'Variants':{'HTT':{'Genotype':'18/20','GenotypeConfidenceInterval':'18-18/20-20'}}}}}
    vcf='chr4\t3074876\t.\tA\t<STR>\t.\tPASS\tVARID=HTT;RU=CAG\tREPCN:REPCI\t18/20:18-18/20-20\nchr4\t3074939\t.\tA\t<STR>\t.\tPASS\tVARID=HTT_CCG;RU=CCG\tREPCN:REPCI\t7/8:7-7/8-8\n'
    parsed=parse_htt_caller_input(caller,vcf)
    assert interpret_htt_repeat(parsed)['allele_categories']==['normal_range','normal_range']
    with pytest.raises(ValueError,match='must_agree'):
        parse_htt_caller_input(caller,vcf.replace('18/20:', '18/40:'))


def test_empty_panel_rejected_not_zero_risk():
    with pytest.raises(ValueError):evaluate_panel(panel([]),[])


def test_no_qualified_calls_is_not_negative():
    assert evaluate_panel(panel([variant()]),[])['finding_statuses'] == ['no_qualified_panel_calls_no_negative_finding']


def test_real_registry_rejects_narrow_gene_and_wrong_AD_inheritance():
    routes=[{'condition_id':'dmd'}]+[{'condition_id':str(i)} for i in range(30)]
    s={**scope(gene='UTRN'),'condition_id':'dmd'}
    with pytest.raises(ValueError,match='narrow_template_gene_mismatch'):
        validate_registry({'routes':routes,'scopes':[s]})
    routes[0]['condition_id']='autosomal_dominant_spastic_ataxia';s['condition_id']=routes[0]['condition_id']
    with pytest.raises(ValueError,match='AD_template_inheritance_mismatch'):
        validate_registry({'routes':routes,'scopes':[s]})


def rcv_xml(review='criteria provided, multiple submitters, no conflicts',condition='C123',variant_type='single nucleotide variant'):
    return f'''<Release><VariationArchive VariationID="42" Accession="VCV000000042" Version="2">
    <ClassifiedRecord><SimpleAllele><GeneList><Gene Symbol="GAA"/></GeneList><VariantType>{variant_type}</VariantType>
    <Location><SequenceLocation Assembly="GRCh38" Chr="1" positionVCF="2" referenceAlleleVCF="G" alternateAlleleVCF="A"/></Location>
    </SimpleAllele></ClassifiedRecord><Trait><XRef DB="MONDO" ID="MONDO:0001"/><XRef DB="MedGen" ID="C123"/></Trait>
    <RCVAccession Accession="RCV000000001" Version="3"><ClassifiedConditionList><ClassifiedCondition DB="MedGen" ID="{condition}">Fixture</ClassifiedCondition></ClassifiedConditionList>
    <RCVClassifications><GermlineClassification><ReviewStatus>{review}</ReviewStatus><Description>Pathogenic</Description></GermlineClassification></RCVClassifications>
    </RCVAccession></VariationArchive></Release>'''.encode()


def test_RCV_rescue_requires_exact_condition_not_aggregate():
    from build_condition_rcv_panel_v2 import build_panel
    p=build_panel(rcv_xml(),scope(),42,'RCV000000001')
    assert p['variants'][0]['variant_id']=='1:2:G:A'
    assert p['variants'][0]['RCV_accession_version']=='RCV000000001.3'
    assert evaluate_panel(p,[call()])['finding_statuses']==['single_recessive_allele_carrier_candidate_not_disease']


@pytest.mark.parametrize('kwargs',[{'condition':'Cother'},{'review':'no assertion criteria provided'}, {'review':'criteria provided, single submitter'}, {'variant_type':'Haplotype'}])
def test_RCV_rescue_rejects_weak_or_cross_condition_evidence(kwargs):
    from build_condition_rcv_panel_v2 import build_panel
    with pytest.raises(ValueError):build_panel(rcv_xml(**kwargs),scope(),42,'RCV000000001')


def test_RCV_explicit_OMIM_alias_bridge_and_single_submitter_not_admitted():
    from build_condition_rcv_panel_v2 import build_panel
    xml=rcv_xml().replace(b'DB="MONDO" ID="MONDO:0001"',b'DB="OMIM" ID="123456"')
    sc=scope();sc['condition_aliases']=['MONDO:0001','OMIM:123456']
    p=build_panel(xml,sc,42,'RCV000000001')
    assert p['variants'][0]['explicit_GenCC_alias_bridges']==['OMIM:123456']
    weak=build_panel(rcv_xml(review='criteria provided, single submitter'),scope(),42,'RCV000000001',allow_single_submitter_candidates=True)
    assert weak['kind']=='candidate_variant_panel' and not weak['panel_reviewed']
    with pytest.raises(ValueError):evaluate_panel(weak,[call()])
