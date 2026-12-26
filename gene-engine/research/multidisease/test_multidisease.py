import csv
from copy import deepcopy
from decimal import Decimal
import gzip
import json
from pathlib import Path
import unittest

from engine import load_pgs_asset, multidisease

D = Path(__file__).resolve().parent
import os
ASSETS = Path(os.environ.get("VB_PGS_ASSETS", D / "assets"))
CATALOG = json.loads((D/"catalog.json").read_text())
SUPPORTED = {"esophageal_cancer","colorectal_cancer","alzheimers_disease","multiple_myeloma","neuroblastoma"}
PANEL = {"kind":"monogenic_variant_panel","panel_reviewed":True,"condition_id":"pku",
         "variants":[{"variant_id":"12:123:A:G","condition_id":"pku","classification":"Pathogenic",
                      "review_stars":2,"conflicting":False,"gene_validity":"Strong","inheritance":"AR",
                      "gene":"SYNTHETIC_GENE","alleles":["A","G"],"pathogenic_allele":"G"}]}


def fixture():
    catalog = deepcopy(CATALOG)
    catalog["conditions"]["pku"]["synthetic_panel"] = PANEL
    calls = {}
    for row in catalog["conditions"].values():
        if not row.get("asset"):
            continue
        try:
            loci = load_pgs_asset(ASSETS,row["asset"])
        except ValueError:
            continue
        for chrom,pos,rs,ea,oa,_ in loci:
            ref,alt = sorted([ea,oa])
            gt = [[ref,ref],[ref,alt],[alt,alt]][pos % 3]
            c = dict(chromosome=chrom,position=pos,rsid=rs,ref=ref,alt=alt,
                     depth=35,gq=60,filter="PASS",qc_pass=True,genotype_alleles=gt)
            key = (chrom,pos)
            if key in calls and calls[key] != c:
                raise ValueError("synthetic_input_inconsistent")
            calls[key] = c
    sample = dict(genome_build="GRCh38",input_kind="synthetic_test",calls=list(calls.values()),
                  synthetic_panel_calls=[{"variant_id":"12:123:A:G","alleles":["A","G"],
                                          "depth":30,"gq":50,"qc_pass":True}])
    return catalog,sample


def index(result):
    return {r["condition_id"]:r for r in result["rows"]}


@unittest.skipUnless(ASSETS.is_dir(), "Set VB_PGS_ASSETS to the 8 external PGS assets")
class MultiDiseaseTests(unittest.TestCase):
    def setUp(self):
        self.cat,self.sample = fixture()

    def run_result(self):
        return index(multidisease(self.sample,self.cat,ASSETS))

    def test_complete_inventory_and_no_clinical_grade(self):
        results = self.run_result()
        self.assertEqual(len(results),127)
        self.assertEqual({cid for cid,r in results.items() if r["status"]=="research_score_only"},SUPPORTED)
        for row in results.values():
            self.assertIsNone(row["clinical_diagnosis"])
            self.assertIsNone(row["risk_grade"])
            self.assertIsNone(row["absolute_risk"])

    def test_direct_recomputation(self):
        rows=self.run_result()
        calls={(c["chromosome"],c["position"]):c["genotype_alleles"] for c in self.sample["calls"]}
        for cid in SUPPORTED:
            with self.subTest(cid=cid):
                mid=rows[cid]["model_id"]
                with gzip.open(ASSETS/(mid+"_hmPOS_GRCh38.txt.gz"),"rt") as f:
                    records=list(csv.DictReader((l for l in f if not l.startswith("#")),delimiter="\t"))
                exact=sum(Decimal(r["effect_weight"]) * sum(a==r["effect_allele"] for a in calls[(r["hm_chr"],int(r["hm_pos"]))]) for r in records)
                self.assertEqual(Decimal(rows[cid]["raw_score"]),exact)

    def test_missing_data_isolates_disease(self):
        before=self.run_result()
        del self.sample["calls"][0]
        after=self.run_result()
        withheld={cid for cid in SUPPORTED if after[cid]["status"]=="not_scored"}
        self.assertGreater(len(withheld),0)
        self.assertLess(len(withheld),len(SUPPORTED))
        for cid in SUPPORTED-withheld:
            self.assertEqual(before[cid],after[cid])

    def test_incompatible_and_bad_quality_calls(self):
        for field,val in [("rsid","rs0"),("filter","."),("gq",19),("alt","N"),("depth",9)]:
            with self.subTest(field=field):
                _,self.sample=fixture()
                self.sample["calls"][0][field]=val
                self.assertTrue(any(r["status"]=="not_scored" for r in self.run_result().values()))

    def test_wrong_build_and_duplicate_rejected(self):
        self.sample["genome_build"]="GRCh37"
        with self.assertRaisesRegex(ValueError,"genome_build"):
            self.run_result()
        self.sample["genome_build"]="GRCh38"
        self.sample["calls"].append(self.sample["calls"][0])
        with self.assertRaisesRegex(ValueError,"duplicate_sample_position"):
            self.run_result()

    def test_model_endpoint_and_hash_pinning(self):
        for field,val,reason in [("sha256","0"*64,"pgs_asset_sha256_mismatch"),
                                 ("trait","different disease","pgs_asset_endpoint_or_metadata_mismatch")]:
            with self.subTest(field=field):
                cat=deepcopy(self.cat)
                cat["conditions"]["gastric_cancer"]["asset"][field]=val
                self.assertEqual(index(multidisease(self.sample,cat,ASSETS))["gastric_cancer"]["reason"],reason)

    def test_special_routes_and_blocked_assets(self):
        rows=self.run_result()
        self.assertEqual(rows["gastric_cancer"]["reason"],"pgs_asset_needs_sex_chromosome_dosage_policy")
        self.assertEqual(rows["lung_cancer"]["reason"],"pgs_asset_needs_special_allele_normalization")
        self.assertEqual(rows["type_2_diabetes_mellitus"]["reason"],"pgs_asset_needs_other_allele_or_coordinates")
        self.assertEqual(rows["huntingtons_disease"]["status"],"special_assay_required")
        self.assertEqual(rows["tb_susceptibility"]["status"],"endpoint_review_required")
        self.assertIn("single_recessive_allele_carrier_candidate_not_disease",rows["pku"]["finding_statuses"])
        self.sample["synthetic_panel_calls"][0]["alleles"]=["G","G"]
        self.assertIn("inheritance_compatible_genotype_requires_confirmation",self.run_result()["pku"]["finding_statuses"])
        self.sample["input_kind"]="research"
        self.assertEqual(self.run_result()["pku"]["status"],"no_bound_variant_panel")

if __name__ == "__main__":
    unittest.main()
