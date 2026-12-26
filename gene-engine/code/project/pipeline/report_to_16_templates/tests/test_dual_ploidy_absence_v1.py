import pytest
from monogenic_inheritance_rules_v2 import evaluate_dual_ploidy_absence


def v():
    return {'variant_id':'X:2:G:A','alleles':['G','A'],'pathogenic_allele':'A',
            'classification':'Pathogenic','review_stars':2,'conflicting':False,'gene_validity':'Strong'}


def c(alleles,**kwargs):
    return {'alleles':alleles,'ploidy':len(alleles),'depth':25,'gq':80,'qc_pass':True,**kwargs}


def test_both_negative_is_evidence_not_disease_score():
    r=evaluate_dual_ploidy_absence([v()],[c(['G'])],[c(['G','G'])])
    assert r['qualified_robust_absence_calls']==1
    assert r['pathogenic_allele_count_in_qualified_absence_subset']==0
    assert not r['ploidy_confirmed'] and not r['whole_disease_excluded'] and r['risk_score'] is None


@pytest.mark.parametrize('h,d',[(None,c(['G','G'])),(c(['G']),None),(c(['G'],depth=5),c(['G','G'])),(c(['G']),c(['G','G'],gq=0))])
def test_unavailable_is_not_zero(h,d):
    r=evaluate_dual_ploidy_absence([v()],[h],[d]);assert r['pathogenic_allele_count_in_qualified_absence_subset'] is None


@pytest.mark.parametrize('h,d',[(c(['G']),c(['G','A'])),(c(['A']),c(['G','G'])),(c(['A']),c(['A','A']))])
def test_positive_or_discordant_never_becomes_absence(h,d):
    r=evaluate_dual_ploidy_absence([v()],[h],[d]);assert r['qualified_robust_absence_calls']==0 and r['alternate_or_discordant_calls_not_interpreted']==1


def test_invalid_parallel_input_rejected():
    with pytest.raises(ValueError):evaluate_dual_ploidy_absence([v()],[],[])
    with pytest.raises(ValueError):evaluate_dual_ploidy_absence([v(),v()],[c(['G'])]*2,[c(['G','G'])]*2)
