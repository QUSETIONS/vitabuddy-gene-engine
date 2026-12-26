"""Rescue explicitly bound RCV evidence excluded by multi-condition VCF scope.

The per-condition GermlineClassification is used, never the aggregate VCV
classification or a keyword match. Trait MONDO-to-MedGen links must be present
in the same public XML record. Result is a small SNV panel, not complete risk.
"""
import hashlib
import xml.etree.ElementTree as ET

STARS = {'criteria provided, multiple submitters, no conflicts': 2,
         'reviewed by expert panel': 3, 'practice guideline': 4}
PATHOGENIC = {'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic'}


def build_panel(xml_bytes, scope, variation_id, rcv_accession, allow_single_submitter_candidates=False):
    records = [v for v in ET.fromstring(xml_bytes).findall('VariationArchive')
               if v.get('VariationID') == str(variation_id)]
    if len(records) != 1 or scope['gene_validity'] not in {'Strong','Definitive'}:
        raise ValueError('unique_VCV_and_supported_gene_condition_required')
    record = records[0];simple = record.find('ClassifiedRecord/SimpleAllele')
    if simple is None or simple.findtext('VariantType') != 'single nucleotide variant':
        raise ValueError('simple_SNV_required_not_haplotype')
    if scope['gene'] not in {g.get('Symbol') for g in simple.findall('GeneList/Gene')}:
        raise ValueError('exact_gene_required')
    medgen = set(); bridges = set()
    aliases = set(scope.get('condition_aliases',[])) | {scope['disease_curie']}
    for trait in record.findall('.//Trait'):
        references = set()
        for x in trait.findall('.//XRef'):
            db,identifier = x.get('DB'),x.get('ID')
            if db in {'MONDO','OMIM'} and identifier:
                references.add(identifier if identifier.startswith(db+':') else db+':'+identifier)
        if references & aliases:
            bridges.update(references & aliases)
            medgen.update(x.get('ID') for x in trait.findall('.//XRef') if x.get('DB') == 'MedGen')
    rcvs = [r for r in record.findall('.//RCVAccession') if r.get('Accession') == rcv_accession]
    if len(rcvs) != 1:
        raise ValueError('unique_explicit_RCV_required')
    rcv = rcvs[0];conditions = rcv.findall('ClassifiedConditionList/ClassifiedCondition')
    if (len(conditions) != 1 or conditions[0].get('DB') != 'MedGen'
            or conditions[0].get('ID') not in medgen):
        raise ValueError('RCV_exact_single_condition_cross_reference_required')
    cl = rcv.find('RCVClassifications/GermlineClassification')
    stars = dict(STARS)
    if allow_single_submitter_candidates:
        stars['criteria provided, single submitter'] = 1
    if cl is None or cl.findtext('ReviewStatus') not in stars or cl.findtext('Description') not in PATHOGENIC:
        raise ValueError('RCV_germline_consensus_pathogenic_required')
    locations = [x for x in simple.findall('Location/SequenceLocation')
                 if x.get('Assembly') == 'GRCh38' and x.get('positionVCF')]
    if len(locations) != 1:
        raise ValueError('unique_GRCh38_VCF_allele_required')
    loc = locations[0];ref = loc.get('referenceAlleleVCF');alt = loc.get('alternateAlleleVCF')
    if ref not in 'ACGT' or alt not in 'ACGT' or len(ref) != 1 or len(alt) != 1 or ref == alt:
        raise ValueError('literal_distinct_SNV_alleles_required')
    identity = ':'.join([loc.get('Chr'),loc.get('positionVCF'),ref,alt])
    variant = {'variant_id':identity,'condition_id':scope['condition_id'],
               'gene':scope['gene'],'inheritance':scope['inheritance'],
               'gene_validity':scope['gene_validity'],'classification':cl.findtext('Description').replace(' ','_'),
               'review_stars':stars[cl.findtext('ReviewStatus')],'conflicting':False,
               'alleles':[ref,alt],'pathogenic_allele':alt,'scope_annotations':[scope],
               'RCV_accession_version':rcv_accession+'.'+rcv.get('Version'),
               'VCV_accession_version':record.get('Accession')+'.'+record.get('Version'),
               'exact_condition_title':conditions[0].text,'exact_condition_medgen':conditions[0].get('ID'),
               'explicit_GenCC_alias_bridges':sorted(bridges),
               'RCV_condition_title_preserved_not_renamed':True}
    admitted = variant['review_stars'] >= 2
    return {'condition_id':scope['condition_id'],
            'kind':'monogenic_variant_panel' if admitted else 'candidate_variant_panel',
            'panel_reviewed':admitted,'exploratory_candidate_only':not admitted,
            'variants':[variant],'public_XML_sha256':hashlib.sha256(xml_bytes).hexdigest(),
            'classification_scope':'single RCV germline; not aggregate VCV',
            'whole_condition_model_complete':False,'reference_base_verification_required':True}
