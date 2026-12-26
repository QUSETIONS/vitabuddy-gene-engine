"""Join existing hash-pinned CPIC tables; do not call alleles from patient VCF.

Keep IUPAC/multivalued definitions, structural flags, and absent links explicit.
No fallback *1, implied completeness, clinical dose, or risk grade is emitted.
"""
import argparse
from collections import Counter,defaultdict
import hashlib
import json
from pathlib import Path


def join(tables):
    def indexed(rows,key):
        out={r[key]:r for r in rows}
        if len(out)!=len(rows):raise ValueError('duplicate_source_table_key:'+key)
        return out
    definitions=indexed(tables['allele_definition'],'id')
    locations=indexed(tables['sequence_location'],'id')
    genes=indexed(tables['gene'],'symbol')
    links=defaultdict(list);functions=defaultdict(list);issues=[]
    for link in tables['allele_location_value']:
        d=definitions.get(link['alleledefinitionid']);loc=locations.get(link['locationid'])
        if d is None or loc is None:raise ValueError('orphan_allele_location_link')
        if d['genesymbol']!=loc['genesymbol']:raise ValueError('definition_location_gene_mismatch')
        links[d['id']].append({'source_link':link,'source_location':loc,
            'variant_allele_literal':link['variantallele'],
            'ambiguous_or_complex_value':len(link['variantallele'])!=1 or link['variantallele'] not in 'ACGT'})
    for allele in tables['allele']:
        if allele.get('definitionid') is not None:
            if allele['definitionid'] not in definitions:
                issues.append({'reason':'functional_allele_has_unavailable_definition','allele_id':allele['id']});continue
            if definitions[allele['definitionid']]['genesymbol']!=allele['genesymbol']:
                raise ValueError('functional_allele_definition_gene_mismatch')
            functions[allele['definitionid']].append(allele)
    out=[]
    for d in definitions.values():
        gene=genes.get(d['genesymbol'])
        components=links[d['id']];blockers=[]
        if gene is None or not gene.get('chromosequenceid'):blockers.append('explicit_chromosome_reference_missing')
        if not components:blockers.append('no_component_records_not_default_reference_allele')
        if d.get('structuralvariation'):blockers.append('structural_variation_requires_separate_caller')
        if any(v['ambiguous_or_complex_value'] for v in components):blockers.append('IUPAC_or_complex_definition_requires_explicit_matcher')
        if not functions[d['id']]:blockers.append('functional_allele_mapping_missing')
        out.append({'definition_id':d['id'],'genesymbol':d['genesymbol'],'name':d['name'],
            'source_definition':d,'gene_reference':gene,'components':components,'functional_records':functions[d['id']],
            'caller_blockers':blockers,'patient_allele_caller_ready':False,'clinical_result':None})
    by_gene=Counter(r['genesymbol'] for r in out)
    summary={'definition_count':len(out),'component_link_count':sum(len(r['components']) for r in out),
        'location_count':len(locations),'definitions_with_components':sum(bool(r['components']) for r in out),
        'definition_counts_by_gene':dict(by_gene),'diplotype_rows':len(tables['diplotype']),
        'diplotype_genes':sorted({r['genesymbol'] for r in tables['diplotype']}),
        'gene_result_rows':len(tables['gene_result']),'gene_result_genes':sorted({r['genesymbol'] for r in tables['gene_result']}),
        'blocker_counts':dict(Counter(b for r in out for b in r['caller_blockers'])),
        'orphan_component_links':0,'issues':issues,'patient_inputs_used':False,'drug_results_generated':0}
    return out,summary


def build(source,receipt_path,output):
    output.mkdir(parents=True,exist_ok=False)
    receipt=json.loads(receipt_path.read_text());hashes={Path(r['file']).name:r['sha256'] for r in receipt['cpic_source_tables']}
    tables={};sources=[]
    for name in ['gene','allele','allele_definition','sequence_location','allele_location_value','gene_result','diplotype']:
        path=source/(name+'.json');raw=path.read_bytes();digest=hashlib.sha256(raw).hexdigest()
        if hashes.get(path.name)!=digest:raise ValueError('snapshot_source_hash_mismatch:'+name)
        data=json.loads(raw)
        if not isinstance(data,list):raise ValueError('API_error_or_invalid_table:'+name)
        tables[name]=data;sources.append({'file':str(path),'sha256':digest,'rows':len(data)})
    rows,summary=join(tables);summary['sources']=sources
    (output/'linked_allele_definitions.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2)+'\n')
    (output/'diplotype_lookup.json').write_text(json.dumps(tables['diplotype'],ensure_ascii=False,indent=2)+'\n')
    (output/'gene_result.json').write_text(json.dumps(tables['gene_result'],ensure_ascii=False,indent=2)+'\n')
    (output/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    print('CPIC_EXISTING_TABLES_JOINED',json.dumps({k:v for k,v in summary.items() if k not in ('sources','issues')},ensure_ascii=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',required=True,type=Path)
    p.add_argument('--receipt',required=True,type=Path);p.add_argument('--output',required=True,type=Path)
    a=p.parse_args();build(a.source,a.receipt,a.output)
