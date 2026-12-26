import argparse
import gzip
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from collect_public_rule_assets_v1 import fetch_table, inspect_score, match_drug
from batch_admit_pgs_models_v1 import admit_batch


class Response(io.BytesIO):
    def __init__(self,rows,content_range):
        super().__init__(json.dumps(rows).encode());self.headers={"Content-Range":content_range}


class PublicAssetTests(unittest.TestCase):
    def test_pagination_uses_offset_even_if_pages_are_capped(self):
        urls=[]
        def fetch(req):
            urls.append(req.full_url)
            return Response([{ "id":len(urls)}],f"{len(urls)-1}-{len(urls)-1}/3")
        self.assertEqual(len(fetch_table("test",fetch=fetch)),3)
        self.assertIn("offset=2",urls[-1])

    def test_duplicate_pages_fail(self):
        n=[]
        def fetch(req):
            n.append(1);return Response([{"id":1}],f"{len(n)-1}-{len(n)-1}/2")
        with self.assertRaisesRegex(ValueError,"repeated_public"):fetch_table("test",fetch=fetch)

    def test_total_change_fails(self):
        n=[]
        def fetch(req):
            n.append(1);return Response([{"id":len(n)}],"0-0/2" if len(n)==1 else "1-1/3")
        with self.assertRaisesRegex(ValueError,"table_changed"):fetch_table("test",fetch=fetch)

    def test_missing_other_is_not_an_indel(self):
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/"score.gz"
            p.write_bytes(gzip.compress(b"#variants_number=1\n#weight_type=beta\nrsID\thm_chr\thm_pos\teffect_allele\thm_inferOtherAllele\teffect_weight\nrs1\t1\t100\tG\tA\t-0.2\n"))
            r=inspect_score(p);self.assertEqual(r["structural_flags"]["missing_other_rows"],1)
            self.assertEqual(r["structural_flags"]["explicit_complex_allele_rows"],0)
            self.assertEqual(r["structural_flags"]["single_harmonized_other_available_rows"],1)
            self.assertFalse(r["coordinate_verified"]);self.assertFalse(r["patient_scored"])

    def test_drug_match_removed_or_nonactionable_is_not_rule(self):
        item={"index_id":"test_drug","path":["item"]};doc={"item":{"name_en":"Test Drug (Brand)"}}
        drug=[{"name":"test drug","drugid":"D"}]
        pair={"drugid":"D","removed":False,"usedforrecommendation":True,"guidelineid":1,"genesymbol":"G"}
        rec=[{"id":1,"drugid":"D"}]
        self.assertEqual(match_drug(item,doc,drug,[pair],rec)["source_status"],"guideline_rule_source_found")
        for change in ({"removed":True},{"usedforrecommendation":False},{"drugid":"other"}):
            self.assertEqual(match_drug(item,doc,drug,[{**pair,**change}],rec)["source_status"],"no_exact_active_CPIC_rule_found")

    def test_one_asset_failure_does_not_abort_others(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);reviews=root/"reviews.json"
            reviews.write_text(json.dumps({"schema_version":"reviewed-pgs-research-assets-v1","models":[
                {"pgs_id":"PGS000001","condition_id":"one"},{"pgs_id":"PGS000002","condition_id":"two"}]}))
            args=argparse.Namespace(reviews=reviews,assets_directory=root,reference=root/"ref",dbsnp=root/"db",registry=root/"reg",policy=root/"pol",output_directory=root/"out")
            def importer(arg):
                if arg.pgs_id=="PGS000001":raise ValueError("synthetic_coordinate_failure")
            r=admit_batch(args,importer=importer)
            self.assertFalse(r[0]["coordinate_verified"]);self.assertTrue(r[1]["coordinate_verified"])
            self.assertEqual(len(json.loads((root/"out/admitted.reviews.json").read_text())["models"]),1)


if __name__=="__main__":unittest.main()
