import copy
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from extract_public_rls_weights_v1 import validate_rows


class PublicRLSWeightsTests(unittest.TestCase):
    def setUp(self):
        self.records=[{"rsid":"rs"+str(i+1),"uid":"1_"+str(i+1)+"_C_T","CHR":1,"BP":i+1,
            "EA":"T","OA":"C","BETA":-0.2} for i in range(216)]
        self.uids=[r["uid"] for r in self.records]

    def test_effect_not_first_lexically_sorted_UID_allele(self):
        validate_rows(self.records,self.uids)
        self.assertEqual(self.records[0]["EA"],"T")
        self.assertEqual(self.records[0]["BETA"],-0.2)

    def test_missing_rows_or_duplicate_UID_rejected(self):
        with self.assertRaises(ValueError):validate_rows(self.records[:-1],self.uids[:-1])
        self.records[-1]=self.records[0]
        with self.assertRaises(ValueError):validate_rows(self.records,[r['uid'] for r in self.records])

    def test_mismatched_coordinate_or_nonfinite_weight_rejected(self):
        for key,value in (("BP",99999),("EA","A"),("BETA",float('nan'))):
            records=copy.deepcopy(self.records);records[0][key]=value
            with self.assertRaises(ValueError):validate_rows(records,self.uids)


if __name__=="__main__":unittest.main()
