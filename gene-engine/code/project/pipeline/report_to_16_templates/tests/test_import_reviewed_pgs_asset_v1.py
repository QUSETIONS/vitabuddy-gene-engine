import copy
import gzip
import hashlib
import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from import_reviewed_pgs_asset_v1 import parse_reviewed_asset, coordinate_rows, bind_research_model
from disease_algorithm_kernel_v1 import admit_result, validate_model_spec, ModelSpecError
from research_catalog_v1 import build_research_catalog_from_registry


class ReviewedPGSImporterTests(unittest.TestCase):
    def test_coordinate_pair_policy_requires_unique_exact_ID_pair_and_FASTA(self):
        header = "hm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight"
        raw, review = self.fixture("1\t100\tG\tA\t-0.2\n2\t200\tT\tC\t0.3", header)
        with self.assertRaisesRegex(ValueError, "missing_required"):
            parse_reviewed_asset(raw, review)
        review["identifier_policy"] = "explicit_harmonized_coordinate_pair_unique_dbSNP"
        _, rows = parse_reviewed_asset(raw, review)
        record = {"id": "rs1", "position": 100, "reference": "G", "alternates": ["A"]}
        loci, crosswalk = coordinate_rows(rows[:1], lambda *a: "G", lambda *a: [record])
        self.assertEqual(crosswalk[0]["rsID"], "")
        self.assertEqual(crosswalk[0]["verified_dbsnp_identifier"], "rs1")
        self.assertEqual(loci[0]["weight"], -0.2)
        for records in ([], [record, {**record, "id": "rs2"}], [{**record, "position": 101}],
                        [{**record, "reference": "C", "alternates": ["T"]}]):
            with self.assertRaises(ValueError):
                coordinate_rows(rows[:1], lambda *a: "G", lambda *a: records)
        with self.assertRaises(ValueError):
            coordinate_rows(rows[:1], lambda *a: "A", lambda *a: [record])

    def test_NR_requires_published_additive_review_and_keeps_opaque_units(self):
        raw, review = self.fixture()
        raw = gzip.compress(gzip.decompress(raw).replace(b"#weight_type=beta", b"#weight_type=NR"))
        review.update(source_sha256=hashlib.sha256(raw).hexdigest(), weight_type="NR")
        with self.assertRaisesRegex(ValueError, "unsupported_weight"):
            parse_reviewed_asset(raw, review)
        review.update(weight_adapter="reviewed_published_additive_opaque_units",
                      published_additive_method_reviewed=True, method_source_url="https://doi.org/10.test/test")
        metadata, rows = parse_reviewed_asset(raw, review)
        self.assertEqual(metadata["weight_type"], "NR")
        self.assertEqual([r["effect_weight"] for r in rows], ["-0.2", "0.3"])
        for alteration in ({"published_additive_method_reviewed": False}, {"method_source_url": "wrong"}):
            with self.assertRaisesRegex(ValueError, "unsupported_weight"):
                parse_reviewed_asset(raw, {**review, **alteration})

    def test_harmonized_identifier_requires_review_and_exact_database_match(self):
        header = "hm_rsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight"
        raw, review = self.fixture(header=header)
        with self.assertRaisesRegex(ValueError, "missing_required_source_column"):
            parse_reviewed_asset(raw, review)
        review["identifier_policy"] = "explicit_hm_rsID_exact_dbSNP"
        _, rows = parse_reviewed_asset(raw, review)
        self.assertEqual(rows[0]["rsID"], "rs1")
        self.assertIn("pending_exact", rows[0]["identifier_source"])
        with self.assertRaises(ValueError):
            coordinate_rows(rows, lambda *a: "G", lambda *a: [])
        records = {100: [{"id": "rs1", "position": 100, "reference": "G", "alternates": ["A"]}],
                   200: [{"id": "rs2", "position": 200, "reference": "C", "alternates": ["T"]}]}
        loci, crosswalk = coordinate_rows(rows, lambda c,p,n: "G" if p==100 else "C", lambda c,p: records[p])
        self.assertEqual(len(loci), 2)
        self.assertEqual(crosswalk[0]["identifier_source"], rows[0]["identifier_source"])

    def test_harmonized_identifier_adapter_does_not_replace_present_author_ID(self):
        header = "rsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\thm_rsID"
        raw, review = self.fixture("rs1\t1\t100\tG\tA\t-0.2\trs999\nrs2\t2\t200\tT\tC\t0.3\trs998", header)
        review["identifier_policy"] = "explicit_hm_rsID_exact_dbSNP"
        _, rows = parse_reviewed_asset(raw, review)
        self.assertEqual(rows[0]["rsID"], "rs1")
        self.assertNotIn("identifier_source", rows[0])

    def test_invalid_harmonized_ID_is_not_guessed(self):
        header = "hm_rsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight"
        for identifier in ("", "1:100", "rs1;rs2", "rsbad"):
            raw, review = self.fixture(identifier+"\t1\t100\tG\tA\t-0.2\nrs2\t2\t200\tT\tC\t0.3", header)
            review["identifier_policy"] = "explicit_hm_rsID_exact_dbSNP"
            with self.assertRaisesRegex(ValueError, "valid_harmonized"):
                parse_reviewed_asset(raw, review)

    def test_missing_other_column_requires_explicit_review_and_single_harmonized_base(self):
        header="rsID\thm_chr\thm_pos\teffect_allele\thm_inferOtherAllele\teffect_weight"
        raw,review=self.fixture("rs1\t1\t100\tG\tA\t-0.2\nrs2\t2\t200\tT\tC\t0.3",header)
        with self.assertRaisesRegex(ValueError,"missing_required_source_column"):parse_reviewed_asset(raw,review)
        review["allele_completion_policy"]="single_harmonized_other_exact_dbSNP"
        _,rows=parse_reviewed_asset(raw,review)
        self.assertEqual(rows[0]["other_allele"],"A")
        self.assertIn("pending_exact",rows[0]["other_allele_source"])
        with self.assertRaises(ValueError):coordinate_rows(rows,lambda *a:"G",lambda *a:[])

    def test_harmonized_multiallelic_empty_or_long_other_is_not_guessed(self):
        header="rsID\thm_chr\thm_pos\teffect_allele\thm_inferOtherAllele\teffect_weight"
        for other in ("A/T","","AT","N"):
            raw,review=self.fixture("rs1\t1\t100\tG\t"+other+"\t-0.2\nrs2\t2\t200\tT\tC\t0.3",header)
            review["allele_completion_policy"]="single_harmonized_other_exact_dbSNP"
            with self.assertRaisesRegex(ValueError,"single_harmonized"):parse_reviewed_asset(raw,review)

    def test_unit_weight_adapter_is_explicit_and_never_reweights(self):
        raw,review=self.fixture("rs1\t1\t100\tG\tA\t1\nrs2\t2\t200\tT\tC\t1")
        text=gzip.decompress(raw).replace(b"#weight_type=beta",b"#weight_type=Unweighted")
        raw=gzip.compress(text);review.update(source_sha256=hashlib.sha256(raw).hexdigest(),weight_type="Unweighted")
        with self.assertRaisesRegex(ValueError,"unsupported_weight"):parse_reviewed_asset(raw,review)
        review["weight_adapter"]="explicit_unit_weights"
        self.assertEqual([r["effect_weight"] for r in parse_reviewed_asset(raw,review)[1]],["1","1"])
        bad=gzip.compress(text.replace(b"G\tA\t1",b"G\tA\t0.9"));review["source_sha256"]=hashlib.sha256(bad).hexdigest()
        with self.assertRaisesRegex(ValueError,"explicit_unit"):parse_reviewed_asset(bad,review)

    def fixture(self, body=None, header=None):
        body = body or "rs1\t1\t100\tG\tA\t-0.2\nrs2\t2\t200\tT\tC\t0.3"
        header = header or "rsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight"
        text = ("#format_version=2.0\n#pgs_id=PGS_TEST\n#trait_reported=Test disease\n#trait_efo=EFO_TEST\n"
                "#weight_type=beta\n#citation=test doi:10.test/test\n#variants_number=2\n#HmPOS_build=GRCh38\n"
                +header+"\n"+body+"\n")
        raw = gzip.compress(text.encode())
        review = {"pgs_id": "PGS_TEST", "condition_id": "test", "source_sha256": hashlib.sha256(raw).hexdigest(),
                  "trait_reported": "Test disease", "trait_efo": "EFO_TEST", "weight_type": "beta",
                  "variants_number": 2, "doi": "10.test/test", "research_use_authorized": True}
        return raw, review

    def test_preserves_full_count_negative_weight_and_reference_effect_direction(self):
        raw, review = self.fixture()
        metadata, rows = parse_reviewed_asset(raw, review)
        records = {100: [{"id": "rs1", "position": 100, "reference": "G", "alternates": ["A"]}],
                   200: [{"id": "rs2", "position": 200, "reference": "C", "alternates": ["T"]}]}
        loci, crosswalk = coordinate_rows(rows, lambda c,p,n: "G" if p==100 else "C", lambda c,p: records[p])
        self.assertEqual(len(loci), 2)
        self.assertEqual(loci[0]["effect_allele"], loci[0]["reference_allele"])
        self.assertEqual(loci[0]["weight"], -0.2)
        self.assertEqual(crosswalk[0]["source_weight_text"], "-0.2")

    def test_hash_trait_count_and_weight_semantics_fail_closed(self):
        raw, review = self.fixture()
        for alteration in ({"source_sha256": "a"*64}, {"trait_efo": "wrong"}, {"variants_number": 1},
                           {"weight_type": "OR"}, {"doi": "wrong"}):
            with self.assertRaises(ValueError):
                parse_reviewed_asset(raw, {**review, **alteration})

    def test_X_missing_multiallelic_duplicate_and_nonfinite_rejected_without_dropping(self):
        for body in ("rs1\tX\t100\tG\tA\t0.2\nrs2\t2\t200\tT\tC\t0.3",
                     "rs1\t1\t\tG\tA\t0.2\nrs2\t2\t200\tT\tC\t0.3",
                     "rs1\t1\t100\tG\tA/T\t0.2\nrs2\t2\t200\tT\tC\t0.3",
                     "rs1\t1\t100\tG\tA\t0.2\nrs2\t1\t100\tT\tC\t0.3",
                     "rs1\t1\t100\tG\tA\tnan\nrs2\t2\t200\tT\tC\t0.3"):
            raw, review = self.fixture(body)
            with self.assertRaises(ValueError):
                parse_reviewed_asset(raw, review)

    def test_nonadditive_flags_and_dosage_weights_rejected(self):
        base = "rsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight"
        for column, value in (("is_interaction", "True"), ("is_recessive", "True"), ("dosage_0_weight", "0.2")):
            raw, review = self.fixture("rs1\t1\t100\tG\tA\t0.2\t"+value+"\nrs2\t2\t200\tT\tC\t0.3\t", base+"\t"+column)
            with self.assertRaises(ValueError):
                parse_reviewed_asset(raw, review)

    def test_indel_cannot_lose_original_source_coordinates(self):
        raw, review = self.fixture("rs1\t1\t100\tA\tAT\t0.2\nrs2\t2\t200\tT\tC\t0.3")
        with self.assertRaisesRegex(ValueError, "original_coordinates"):
            parse_reviewed_asset(raw, review)

    def test_wrong_public_ID_strand_and_SNV_coordinate_shift_fail(self):
        _, rows = parse_reviewed_asset(*self.fixture())
        for record in ({"id": "rs3", "position": 100, "reference": "G", "alternates": ["A"]},
                       {"id": "rs1", "position": 100, "reference": "C", "alternates": ["T"]},
                       {"id": "rs1", "position": 101, "reference": "G", "alternates": ["A"]}):
            with self.assertRaises(ValueError):
                coordinate_rows(rows[:1], lambda *a: record["reference"], lambda *a: [record])

    def test_coordinate_failure_identifies_public_source_row_without_sample(self):
        _, rows = parse_reviewed_asset(*self.fixture())
        with self.assertRaisesRegex(ValueError,"source_row=rs1:1:100"):
            coordinate_rows(rows[:1],lambda *a:"G",lambda *a:[])

    def test_experimental_registry_unique_keys_not_production_approval(self):
        registry = {"schema_version": "health-risk-model-registry-v2", "absolute_risk_models": {},
                    "relative_genetic_models": {}, "inventory": {"test": {"relative_genetic_risk": {"status": "catalog_associations_unreviewed"}}}}
        policy = {"schema_version": "disease-algorithm-catalog-v1", "plugins": []}
        review = self.fixture()[1]
        spec = {"condition_id": "test", "model_id": "PGS_TEST-coordinated-GRCh38-v1", "model_status": "research_only", "result_type": "research_raw_score"}
        new_registry, new_policy = bind_research_model(registry, policy, spec, "a"*64, review)
        self.assertEqual(registry["inventory"]["test"]["relative_genetic_risk"]["status"], "catalog_associations_unreviewed")
        self.assertEqual(new_registry["relative_genetic_models"], {})
        catalog = build_research_catalog_from_registry(new_registry, new_policy)
        self.assertEqual(catalog["plugins"][0]["input_key"], "pgs_test")
        self.assertEqual(catalog["approved_model_count"], 0)
        with self.assertRaises(ValueError):
            bind_research_model(registry, policy, spec, "a"*64, {**review, "research_use_authorized": False})
