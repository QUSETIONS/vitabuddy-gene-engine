import unittest
from copy import deepcopy
from assay import job, drop, reference
from engine import shadow, calculate
from pgs_reference_distribution_v1 import canonical_digest


class ShadowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref = reference()

    def compare(self, v, ref=None, **kwargs):
        ref = ref if ref is not None else self.ref
        return shadow(v, reference=ref, **({"expected_sha256":ref["asset_sha256"],
                       "population":"synthetic"} | kwargs))

    def test_clean_low_medium_high_and_exact_score(self):
        for a,b,band in [(0,1,"low"),(1,1,"medium"),(2,0,"high")]:
            with self.subTest(band=band):
                out = self.compare(job(a,b))
                self.assertEqual(out["research_band"], band)
                self.assertEqual(float(out["raw_score_exact"]), .5*a-.25*b)
                self.assertIsNone(out["absolute_risk"])
                self.assertIsNone(out["clinical_risk_grade"])

    def test_old_band_flip_from_mask(self):
        full = job(1,2)
        masked = drop(full,1)
        self.assertEqual(calculate(full)["display_band"],"low")
        self.assertEqual(calculate(masked)["display_band"],"medium")
        self.assertEqual(self.compare(masked)["reason"],"full_model_calls_or_score_unavailable")

    def test_boundary_uncertainty(self):
        out = self.compare(job(1,2))
        self.assertEqual(out["reason"], "reference_band_unstable")
        self.assertIsNone(out["research_band"])

    def test_reference_hash_and_model_version(self):
        v = job(1,1)
        self.assertEqual(self.compare(v, expected_sha256="0"*64)["reason"],"reference_hash_mismatch")
        v["model"]["model_version"] = "2"
        self.assertEqual(self.compare(v)["reason"], "reference_model_binding_mismatch")

    def test_allele_build_and_qc(self):
        for field,value in [("gq",19),("depth",9),("alternate_allele","T"),("filter",".")]:
            v = job(1,1)
            v["sample"]["calls"][0][field]=value
            self.assertIsNone(self.compare(v)["research_band"])
        v = job(1,1)
        v["sample"]["genome_build"]="GRCh37"
        self.assertIsNone(self.compare(v)["research_band"])

    def test_wrong_population_and_rule_route(self):
        self.assertEqual(self.compare(job(1,1), population="other")["reason"],"model_target_population_mismatch")
        v = job(1,1)
        v["kind"] = "genotype_table"
        self.assertEqual(self.compare(v)["reason"],"unsupported_score_route_or_direction")

    def test_tampered_distribution(self):
        r = deepcopy(self.ref)
        r["scores_sorted"][0] = -99
        self.assertEqual(self.compare(job(1,1),r)["reason"],"reference_hash_mismatch")

    def test_small_reference(self):
        r = deepcopy(self.ref)
        r["scores_sorted"] = [s for s in r["scores_sorted"][::10]]
        r["sample_count"] = r["input_count"] = len(r["scores_sorted"])
        from pgs_reference_distribution_v1 import _moments
        r["mean"], r["population_sd"] = _moments(r["scores_sorted"])
        r["asset_sha256"] = canonical_digest({k:v for k,v in r.items() if k != "asset_sha256"})
        self.assertEqual(self.compare(job(1,1), r)["reason"], "reference_below_pilot_size")


if __name__ == "__main__":
    unittest.main()
