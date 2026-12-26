import unittest
from pathlib import Path
import shutil
import tempfile

from family_history_kb import ROOT, evaluate, load


class FamilyHistoryKnowledgeBaseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.kb = load()

    def test_curated_release_has_condition_specific_rules_without_personal_data(self):
        self.assertEqual(len(self.kb["conditions"]), 21)
        self.assertEqual(len(self.kb["links"]), 42)
        self.assertEqual(len(self.kb["assertions"]), 45)
        self.assertEqual(len(self.kb["genotype_rules"]), 2)
        self.assertEqual(len(self.kb["pending_evidence"]), 3)
        self.assertEqual({row["condition_id"] for row in self.kb["assertions"]},
                         {row["id"] for row in self.kb["conditions"]})
        self.assertEqual({row["genome_build"] for row in self.kb["assertions"]}, {"GRCh38"})
        aatd = next(row for row in self.kb["links"] if row["condition_id"] == "AATD")
        self.assertEqual(aatd["inheritance"], "autosomal_codominant")

    def test_gene_name_or_uncurated_variant_does_not_claim_family_disease(self):
        results = evaluate(self.kb, relatives=[], variants=[{
            "gene": "BRCA1", "genome_build": "GRCh38", "normalized_variant_id": "NC_TEST:g.1A>T",
            "allele_count": 1, "quality_pass": True, "germline": True,
        }])
        hboc = next(row for row in results if row["condition_id"] == "HBOC")
        self.assertEqual(hboc["family_history"]["status"], "not_provided")
        self.assertEqual(hboc["genetic_signal"]["status"], "no_curated_match_not_a_negative_test")
        self.assertFalse(hboc["claim_of_relative_disease_from_personal_genome"])

    def test_real_family_history_record_is_its_own_source(self):
        results = evaluate(self.kb, relatives=[{"condition_id": "FH", "relationship": "母亲"}], variants=[])
        fh = next(row for row in results if row["condition_id"] == "FH")
        self.assertEqual(fh["family_history"], {"status": "reported", "reported_relatives": ["母亲"]})
        self.assertEqual(fh["genetic_signal"]["status"], "genomic_data_not_provided")

    def test_low_quality_or_non_germline_sample_cannot_match_curated_rule(self):
        kb = {**self.kb, "assertions": [{
            "condition_id": "HBOC", "gene": "BRCA1", "genome_build": "GRCh38",
            "normalized_variant_id": "NC_TEST:g.1A>T", "source_url": "https://example.test/assertion",
        }]}
        sample = {"gene": "BRCA1", "genome_build": "GRCh38", "normalized_variant_id": "NC_TEST:g.1A>T", "allele_count": 1}
        for quality_pass, germline in ((False, True), (True, False)):
            result = evaluate(kb, relatives=[], variants=[{**sample, "quality_pass": quality_pass, "germline": germline}])[0]
            self.assertEqual(result["genetic_signal"]["status"], "no_curated_match_not_a_negative_test")

    def test_exact_curated_match_does_not_invent_relatives(self):
        kb = {**self.kb, "assertions": [{
            "condition_id": "HBOC", "gene": "BRCA1", "genome_build": "GRCh38",
            "normalized_variant_id": "NC_TEST:g.1A>T", "source_url": "https://example.test/assertion",
        }]}
        result = evaluate(kb, relatives=[], variants=[{
            "gene": "BRCA1", "genome_build": "GRCh38", "normalized_variant_id": "NC_TEST:g.1A>T",
            "allele_count": 1, "quality_pass": True, "germline": True,
        }])[0]
        self.assertEqual(result["genetic_signal"]["status"], "curated_variant_signal")
        self.assertEqual(result["family_history"]["status"], "not_provided")
        self.assertFalse(result["claim_of_relative_disease_from_personal_genome"])

    def test_vus_assertion_is_rejected_before_evaluation(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            for name in ("manifest.json", "conditions.jsonl", "gene_links.jsonl", "variant_assertions.jsonl", "genotype_rules.jsonl", "pending_evidence.jsonl"):
                shutil.copyfile(ROOT / name, temporary / name)
            with (temporary / "variant_assertions.jsonl").open("a", encoding="utf-8") as stream:
                stream.write('{"condition_id":"HBOC","gene":"BRCA1","genome_build":"GRCh38","normalized_variant_id":"NC_000017.11:g.43106487A>T","mechanism":"germline_pathogenic_variant","classification":"uncertain_significance","review_status_stars":3,"source_url":"https://www.ncbi.nlm.nih.gov/clinvar/RCV000047597/","reviewed_on":"2026-10-14"}\n')
            with self.assertRaisesRegex(ValueError, "reviewed P/LP"):
                load(temporary)

    def test_recessive_single_copy_is_not_a_curated_disease_signal(self):
        kb = {**self.kb, "assertions": [{
            "condition_id": "FH", "gene": "LDLRAP1", "genome_build": "GRCh38",
            "normalized_variant_id": "NC_TEST:g.2A>T", "source_url": "https://example.test/assertion",
        }]}
        fh = next(row for row in evaluate(kb, relatives=[], variants=[{
            "gene": "LDLRAP1", "genome_build": "GRCh38", "normalized_variant_id": "NC_TEST:g.2A>T",
            "allele_count": 1, "quality_pass": True, "germline": True,
        }]) if row["condition_id"] == "FH")
        self.assertEqual(fh["genetic_signal"]["status"], "no_curated_match_not_a_negative_test")

    def test_actual_curated_brca_variant_is_a_personal_signal_not_family_history(self):
        sample = {
            "gene": "BRCA1", "genome_build": "GRCh38", "normalized_variant_id": "NC_000017.11:g.43106487A>C",
            "allele_count": 1, "quality_pass": True, "germline": True,
        }
        hboc = next(row for row in evaluate(self.kb, relatives=[], variants=[sample]) if row["condition_id"] == "HBOC")
        self.assertEqual(hboc["genetic_signal"]["status"], "curated_variant_signal")
        self.assertEqual(hboc["family_history"]["status"], "not_provided")

    def test_recessive_single_copy_does_not_become_disease_signal(self):
        sample = {
            "gene": "HBB", "genome_build": "GRCh38", "normalized_variant_id": "NC_000011.10:g.5227002T>A",
            "allele_count": 1, "quality_pass": True, "germline": True,
        }
        scd = next(row for row in evaluate(self.kb, relatives=[], variants=[sample]) if row["condition_id"] == "SCD")
        self.assertEqual(scd["genetic_signal"]["status"], "no_curated_match_not_a_negative_test")
        sample["allele_count"] = 2
        scd = next(row for row in evaluate(self.kb, relatives=[], variants=[sample]) if row["condition_id"] == "SCD")
        self.assertEqual(scd["genetic_signal"]["status"], "curated_variant_signal")

    def test_earwax_requires_two_effect_alleles_on_the_verified_strand(self):
        sample = {
            "gene": "ABCC11", "genome_build": "GRCh38", "normalized_variant_id": "NC_000016.10:g.48224287C>T",
            "allele_count": 1, "quality_pass": True, "germline": True,
        }
        trait = next(row for row in evaluate(self.kb, relatives=[], variants=[sample]) if row["condition_id"] == "EARWAX")
        self.assertEqual(trait["genetic_signal"]["status"], "no_curated_match_not_a_negative_test")
        sample["allele_count"] = 2
        trait = next(row for row in evaluate(self.kb, relatives=[], variants=[sample]) if row["condition_id"] == "EARWAX")
        self.assertEqual(trait["genetic_signal"]["status"], "curated_variant_signal")
        self.assertIn("干性耳垢", trait["genetic_signal"]["matched_variants"][0]["effect"])

    def test_non_genomic_or_non_condition_specific_assertion_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            for name in ("manifest.json", "conditions.jsonl", "gene_links.jsonl", "variant_assertions.jsonl", "genotype_rules.jsonl", "pending_evidence.jsonl"):
                shutil.copyfile(ROOT / name, temporary / name)
            bad = {
                "condition_id": "HBOC", "gene": "BRCA1", "genome_build": "GRCh38",
                "normalized_variant_id": "NC_TEST:g.1A>T", "mechanism": "germline_pathogenic_variant",
                "classification": "pathogenic", "review_status_stars": 3,
                "source_url": "https://www.ncbi.nlm.nih.gov/clinvar/RCV000047597/", "reviewed_on": "2026-10-14",
            }
            with (temporary / "variant_assertions.jsonl").open("a", encoding="utf-8") as stream:
                stream.write(__import__("json").dumps(bad) + "\n")
            with self.assertRaisesRegex(ValueError, "exact genomic SNV"):
                load(temporary)

    @staticmethod
    def sample(gene, variant_id, copies, **extra):
        return {"gene": gene, "genome_build": "GRCh38", "normalized_variant_id": variant_id,
                "allele_count": copies, "quality_pass": True, "germline": True, **extra}

    def result_for(self, condition_id, samples):
        return next(row for row in evaluate(self.kb, relatives=[], variants=samples)
                    if row["condition_id"] == condition_id)

    def test_hfe_c282y_requires_two_copies_and_remains_predisposition(self):
        variant = "NC_000006.12:g.26092913G>A"
        self.assertEqual(self.result_for("HFEHC", [self.sample("HFE", variant, 1)])["genetic_signal"]["status"],
                         "no_curated_match_not_a_negative_test")
        result = self.result_for("HFEHC", [self.sample("HFE", variant, 2)])
        self.assertEqual(result["genetic_signal"]["status"], "curated_variant_signal")
        self.assertIn("外显率较低", result["genetic_signal"]["matched_variants"][0]["effect"])
        self.assertEqual(result["family_history"]["status"], "not_provided")

    def test_fap_expert_curated_snv_is_callable_with_one_copy(self):
        for variant in ("NC_000005.10:g.112766411G>A", "NC_000005.10:g.112780782G>A"):
            result = self.result_for("FAP", [self.sample("APC", variant, 1)])
            self.assertEqual(result["genetic_signal"]["status"], "curated_variant_signal")
            self.assertEqual(result["family_history"]["status"], "not_provided")

    def test_new_disease_gene_links_are_callable_without_invented_history(self):
        cases = [
            ("HBOC", "BRCA2", "NC_000013.11:g.32336450C>T"),
            ("LYNCH", "MSH6", "NC_000002.12:g.47800714C>T"),
            ("LYNCH", "PMS2", "NC_000007.14:g.6005918C>A"),
            ("FH", "PCSK9", "NC_000001.11:g.55057454G>T"),
            ("FH", "APOB", "NC_000002.12:g.21006288C>T"),
            ("HCM", "TNNT2", "NC_000001.11:g.201365291C>T"),
            ("HCM", "ACTC1", "NC_000015.10:g.34793398C>T"),
            ("HCM", "MYL2", "NC_000012.12:g.110911093C>T"),
            ("HCM", "TNNI3", "NC_000019.10:g.55154094C>T"),
            ("HCM", "MYL3", "NC_000003.12:g.46860702C>T"),
            ("HCM", "TPM1", "NC_000015.10:g.63062219C>T"),
            ("ADPKD", "PKD1", "NC_000016.10:g.2090802G>A"),
            ("ADPKD", "IFT140", "NC_000016.10:g.1557934C>A"),
            ("ADPKD", "DNAJB11", "NC_000003.12:g.186582011C>T"),
            ("ADPKD", "GANAB", "NC_000011.10:g.62634891G>A"),
            ("PHTS", "PTEN", "NC_000010.11:g.87933147C>T"),
            ("MEN2B", "RET", "NC_000010.11:g.43121968T>C"),
            ("LQT1", "KCNQ1", "NC_000011.10:g.2778024G>A"),
            ("HPPGL", "SDHB", "NC_000001.11:g.17033078G>A"),
            ("MEN1", "MEN1", "NC_000011.10:g.64804789G>A"),
            ("VHLS", "VHL", "NC_000003.12:g.10149823G>A"),
            ("TSC", "TSC2", "NC_000016.10:g.2070570C>T"),
            ("DGLBCS", "CDH1", "NC_000016.10:g.68811854C>T"),
        ]
        for condition, gene, variant in cases:
            with self.subTest(condition=condition, gene=gene):
                result = self.result_for(condition, [self.sample(gene, variant, 1)])
                self.assertEqual(result["genetic_signal"]["status"], "curated_variant_signal")
                self.assertEqual(result["family_history"]["status"], "not_provided")

    def test_ldlrap1_requires_two_copies_despite_condition_specific_p_lp_record(self):
        variant = "NC_000001.11:g.25562643G>A"
        one = self.result_for("FH", [self.sample("LDLRAP1", variant, 1)])
        self.assertEqual(one["genetic_signal"]["status"], "no_curated_match_not_a_negative_test")
        two = self.result_for("FH", [self.sample("LDLRAP1", variant, 2)])
        self.assertEqual(two["genetic_signal"]["status"], "curated_variant_signal")
        self.assertEqual(two["family_history"]["status"], "not_provided")

    def test_mixed_p_lp_aggregate_is_recorded_without_upgrading_to_p(self):
        variants = {row["gene"]: row for row in self.kb["assertions"] if row["gene"] in {"APOB", "LDLRAP1", "GANAB"}}
        self.assertEqual(set(variants), {"APOB", "LDLRAP1", "GANAB"})
        self.assertTrue(all(row["classification"] == "pathogenic_or_likely_pathogenic" for row in variants.values()))
        self.assertTrue(all(row["review_status_stars"] == 2 for row in variants.values()))

    def test_pending_evidence_does_not_turn_candidate_or_structural_gap_into_signal(self):
        cases = [
            ("ADPKD", "ALG5", "NC_000013.11:g.36993669G>A"),
            ("ADPKD", "ALG9", "NC_000011.10:g.111865230G>A"),
            ("LYNCH", "EPCAM", "NC_000002.12:g.1A>T"),
        ]
        for condition, gene, variant in cases:
            with self.subTest(gene=gene):
                result = self.result_for(condition, [self.sample(gene, variant, 1)])
                self.assertEqual(result["genetic_signal"]["status"], "no_curated_match_not_a_negative_test")
                self.assertEqual(result["family_history"]["status"], "not_provided")

    def test_aatd_zz_matches_but_single_z_or_ss_does_not(self):
        z = "NC_000014.9:g.94378610C>T"
        s = "NC_000014.9:g.94380925T>A"
        for sample in (self.sample("SERPINA1", z, 1), self.sample("SERPINA1", s, 2)):
            result = self.result_for("AATD", [sample])
            self.assertEqual(result["genetic_signal"]["status"], "no_curated_match_not_a_negative_test")
        result = self.result_for("AATD", [self.sample("SERPINA1", z, 2)])
        self.assertEqual(result["genetic_signal"]["status"], "curated_genotype_signal")
        self.assertEqual(result["genetic_signal"]["matched_genotypes"][0]["genotype"], "PI*ZZ")
        self.assertEqual(result["family_history"]["status"], "not_provided")

    def test_aatd_sz_requires_verified_trans_phase_and_quality(self):
        z = self.sample("SERPINA1", "NC_000014.9:g.94378610C>T", 1)
        s = self.sample("SERPINA1", "NC_000014.9:g.94380925T>A", 1)
        for variants in ([z, s],
                         [{**z, "phase_set": "p1", "alt_haplotype": 1}, {**s, "phase_set": "p1", "alt_haplotype": 1}],
                         [{**z, "phase_set": "p1", "alt_haplotype": 1}, {**s, "phase_set": "p2", "alt_haplotype": 2}],
                         [{**z, "phase_set": "p1", "alt_haplotype": 1}, {**s, "phase_set": "p1", "alt_haplotype": 2, "quality_pass": False}]):
            self.assertEqual(self.result_for("AATD", variants)["genetic_signal"]["status"],
                             "no_curated_match_not_a_negative_test")
        result = self.result_for("AATD", [{**z, "phase_set": "p1", "alt_haplotype": 1},
                                           {**s, "phase_set": "p1", "alt_haplotype": 2}])
        self.assertEqual(result["genetic_signal"]["status"], "curated_genotype_signal")
        self.assertEqual(result["genetic_signal"]["matched_genotypes"][0]["genotype"], "PI*SZ")

    def test_duplicate_and_conflicting_calls_do_not_create_extra_signals(self):
        variant = self.sample("HFE", "NC_000006.12:g.26092913G>A", 2)
        result = self.result_for("HFEHC", [variant, dict(variant)])
        self.assertEqual(len(result["genetic_signal"]["matched_variants"]), 1)
        with self.assertRaisesRegex(ValueError, "conflicting variant calls"):
            self.result_for("HFEHC", [variant, {**variant, "allele_count": 1}])

    def test_genotype_rule_cannot_reference_uncurated_variant(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            for name in ("manifest.json", "conditions.jsonl", "gene_links.jsonl", "variant_assertions.jsonl", "genotype_rules.jsonl", "pending_evidence.jsonl"):
                shutil.copyfile(ROOT / name, temporary / name)
            rules = (temporary / "genotype_rules.jsonl").read_text(encoding="utf-8").splitlines()
            import json
            first = json.loads(rules[0])
            first["requirements"][0]["normalized_variant_id"] = "NC_000014.9:g.1A>T"
            rules[0] = json.dumps(first)
            (temporary / "genotype_rules.jsonl").write_text("\n".join(rules) + "\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "invalid allele requirements"):
                load(temporary)


if __name__ == "__main__":
    unittest.main()
