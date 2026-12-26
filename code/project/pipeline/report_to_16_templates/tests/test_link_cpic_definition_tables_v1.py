import pytest
from link_cpic_definition_tables_v1 import join


def tables():
    return {'gene':[{'symbol':'G','chromosequenceid':'NC_000001.11'}],
        'allele_definition':[{'id':1,'genesymbol':'G','name':'*2','structuralvariation':False},
            {'id':2,'genesymbol':'G','name':'*1','matchesreferencesequence':True}],
        'sequence_location':[{'id':5,'genesymbol':'G','position':12}],
        'allele_location_value':[{'alleledefinitionid':1,'locationid':5,'variantallele':'R'}],
        'allele':[{'id':9,'definitionid':1,'genesymbol':'G','functionalstatus':'No function'}],
        'diplotype':[],'gene_result':[]}


def test_relational_components_restored_without_IUPAC_guess():
    rows,s=join(tables())
    assert s['component_link_count']==1 and s['definitions_with_components']==1
    assert rows[0]['components'][0]['variant_allele_literal']=='R'
    assert 'IUPAC_or_complex_definition_requires_explicit_matcher' in rows[0]['caller_blockers']
    assert 'no_component_records_not_default_reference_allele' in rows[1]['caller_blockers']
    assert all(r['patient_allele_caller_ready'] is False for r in rows)


def test_orphan_rejected():
    t=tables();t['allele_location_value'][0]['locationid']=999
    with pytest.raises(ValueError):join(t)


def test_cross_gene_link_rejected():
    t=tables();t['sequence_location'][0]['genesymbol']='OTHER'
    with pytest.raises(ValueError):join(t)


def test_duplicates_rejected():
    t=tables();t['allele_definition'].append(t['allele_definition'][0])
    with pytest.raises(ValueError):join(t)
