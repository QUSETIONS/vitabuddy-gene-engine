import copy
import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wgs_phase1_pipeline'))
from audit_unresolved_pgs_coordinates_v1 import audit
from bounded_full_model_band_v1 import full_model_envelope
from finalize_broad_full_models_v1 import independent_bounds


class BroadVerificationTests(unittest.TestCase):
    def test_independent_dosage_enumeration_and_tampered_bounds(self):
        loci=[{'key':str(i),'effect_allele':'G','weight_text':w} for i,w in enumerate(('1','-0.01','0.02'))]
        calls=[{'key':'0','genotype_alleles':['A','G'],'qc_pass':True,'depth':30,'gq':60}]
        result=full_model_envelope(loci,calls)
        independent_bounds(loci,calls,result)
        for key,value in (('weighted_score_interval_lower_exact','0'),('interval_proven_experimental_band','low'),('score_interval_index_upper',99)):
            changed=copy.deepcopy(result);changed[key]=value
            with self.assertRaises(ValueError):independent_bounds(loci,calls,changed)

    def test_ALT_and_blank_not_misclassified_as_sex_chromosomes(self):
        text='#variants_number=4\n#pgs_id=PGS000001\n#trait_reported=Test\n#genome_build=GRCh37\n'
        text+='hm_chr\thm_pos\tchr_name\tchr_position\n1\t100\t1\t90\n1_alt\t5\t1\t95\n\t\t1\t101\nX\t10\tX\t10\n'
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'test.gz';path.write_bytes(gzip.compress(text.encode()));result=audit(path)
        self.assertEqual(result['coordinate_class_counts'],{'primary_autosomal_coordinate':1,'alternate_or_nonprimary_contig':1,'missing_harmonized_coordinate':1,'sex_or_mitochondrial_coordinate':1})
        self.assertFalse(result['source_rows_deleted'])
