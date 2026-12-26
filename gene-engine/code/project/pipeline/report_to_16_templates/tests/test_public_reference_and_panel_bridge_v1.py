import json
from pathlib import Path
import pytest
from verify_public_snv_reference_v1 import index_fasta,fetch_base,verify
from run_monogenic_bam_rules_v1 import adapt_panel_calls
from non_pgs_rule_engine_v1 import interpret_monogenic_rule


def fasta(tmp_path):
    p=tmp_path/'test.fa';p.write_bytes(b'>chr1\nACGT\nTGCA\n')
    Path(str(p)+'.fai').write_text('chr1\t8\t6\t4\t5\n');return p


def test_fai_newlines_and_one_based(tmp_path):
    p=fasta(tmp_path);idx=index_fasta(Path(str(p)+'.fai'))
    with p.open('rb') as f:
        assert ''.join(fetch_base(f,idx,'1',i) for i in range(1,9))=='ACGTTGCA'
        with pytest.raises(ValueError):fetch_base(f,idx,'1',0)
        with pytest.raises(ValueError):fetch_base(f,idx,'X',1)


def test_reference_failures_retained(tmp_path):
    p=fasta(tmp_path);v=tmp_path/'test.vcf';o=tmp_path/'report.json'
    v.write_text('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t1\ta\tA\tG\t.\t.\t.\n1\t5\tb\tC\tT\t.\t.\t.\n')
    r=verify(v,p,o)
    assert r['reference_matched_count']==1 and r['reference_failed_count']==1
    assert json.loads(o.read_text())['failed_public_candidates'][0]['reference_base']=='T'


def rule():
    return {'kind':'monogenic_variant_panel','panel_reviewed':True,'condition_id':'test',
        'variants':[{'variant_id':'1:2:C:T','condition_id':'test','alleles':['C','T'],
            'pathogenic_allele':'T','inheritance':'AR','gene':'G','gene_validity':'Definitive',
            'classification':'Pathogenic','review_stars':2,'conflicting':False}]}


def call(**kw):
    r={'chromosome':'1','position':2,'genotype_alleles':['C','T'],'depth':20,'gq':50,'qc_pass':True,'raw_filter':'.'}
    r.update(kw);return r


def test_actual_alleles_preserved_no_phase_invented():
    calls=adapt_panel_calls(rule(),[call()]);result=interpret_monogenic_rule(rule(),calls)
    assert calls[0]['alleles']==['C','T'] and 'phase_set' not in calls[0]
    assert result['finding']=='single_recessive_allele_detected'
    assert result['risk'] is None


@pytest.mark.parametrize('calls',[[],[call(qc_pass=False,gq=3)],[call(genotype_alleles=['C','G'])]])
def test_missing_failed_and_unexpected_alleles_not_reassuring(calls):
    r=interpret_monogenic_rule(rule(),adapt_panel_calls(rule(),calls))
    assert r['status']=='input_unavailable' and r['risk'] is None


def test_duplicate_calls_rejected():
    with pytest.raises(ValueError):adapt_panel_calls(rule(),[call(),call()])
