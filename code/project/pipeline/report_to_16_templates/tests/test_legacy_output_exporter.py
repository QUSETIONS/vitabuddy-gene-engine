from __future__ import annotations

import importlib.util
import inspect
import json
import tempfile
import unittest
import zipfile
from pathlib import Path


MODULE_PATH = Path(__file__).resolve().parents[1] / "a100_runtime" / "export_legacy_output.py"
SPEC = importlib.util.spec_from_file_location("legacy_output_exporter", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


class LegacyOutputExporterTests(unittest.TestCase):
    def test_legacy_compatibility_export_is_review_only(self) -> None:
        status = MODULE.legacy_release_status()
        self.assertEqual(status["level_policy"], "legacy_output_evidence_strength")
        self.assertTrue(status["not_for_upload"])
        self.assertFalse(status["quality_gate"]["publishable"])
        self.assertTrue(status["quality_gate"]["release_blockers"])

    def test_v3_or_legacy_region_archive_cannot_silently_reenter_old_exporter(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            archive = root / "source.zip"
            destination = root / "existing_output"
            destination.mkdir()
            sentinel = destination / "keep.txt"
            sentinel.write_text("user data", encoding="utf-8")
            for policy in ("evidence_bounded_v3", "omim_region_burden"):
                with zipfile.ZipFile(archive, "w") as bundle:
                    bundle.writestr("generation_manifest.json", json.dumps({
                        "sample_id": "CASE1", "level_policy": policy,
                    }))
                with self.assertRaises(ValueError):
                    MODULE.export_legacy(archive, destination)
                self.assertEqual(sentinel.read_text(encoding="utf-8"), "user data")

    def test_cross_template_bridge_is_disabled_by_default(self) -> None:
        parameter = inspect.signature(MODULE.export_legacy).parameters["bridge_target_template"]
        self.assertIsNone(parameter.default)

    def test_old_level_rule_two_omim_hits_is_elevated(self) -> None:
        trace = MODULE.make_trace(omim=2)
        self.assertEqual(MODULE.legacy_current_label(trace), "elevated_genetic_evidence")

    def test_old_level_rule_omim_plus_gwas_is_elevated(self) -> None:
        trace = MODULE.make_trace(omim=1, gwas=1)
        self.assertEqual(MODULE.legacy_current_label(trace), "elevated_genetic_evidence")

    def test_old_level_rule_single_direct_hit_is_moderate(self) -> None:
        self.assertEqual(
            MODULE.legacy_current_label(MODULE.make_trace(omim=1)),
            "moderate_genetic_evidence",
        )
        self.assertEqual(
            MODULE.legacy_current_label(MODULE.make_trace(gwas=1)),
            "moderate_genetic_evidence",
        )

    def test_old_level_rule_gene_or_annotation_support_is_low(self) -> None:
        trace = MODULE.make_trace(matched=3, qualified=0)
        self.assertEqual(
            MODULE.legacy_current_label(trace),
            "supportive_gene_level_evidence_only",
        )

    def test_pharmgkb_only_does_not_become_old_elevated_level(self) -> None:
        trace = MODULE.make_trace(pharmgkb=3, matched=3, qualified=3)
        self.assertEqual(MODULE.legacy_current_label(trace), "moderate_genetic_evidence")

    def test_targeted_nonrisk_reference_call_is_not_published_as_low(self) -> None:
        trace = MODULE.make_trace(matched=1, targeted_status="reference_or_nonrisk_called")
        self.assertEqual(MODULE.legacy_current_label(trace), "insufficient_for_high_risk_call")
        self.assertFalse(MODULE.should_publish(trace))

    def test_wrapper_matches_old_top_level_contract(self) -> None:
        payload = MODULE.build_template_payload(
            sample_id="SYNTHETIC_SAMPLE_004",
            report_sha256="abc",
            template_id="template_01",
            template_name="遗传性疾病",
            source_report_name="遗传性疾病.json",
            report_items=[{
                "key": "root/dmd",
                "item": {"trait_id": "dmd", "name_cn": "杜氏肌营养不良", "level": "旧", "analysis": "解释"},
                "trace": MODULE.make_trace(omim=2, matched=2, qualified=2),
            }],
        )
        self.assertEqual(
            set(payload),
            {
                "case_id", "input_file", "output_rule", "template_id", "template_name",
                "template_name_cn", "template_fill_mode", "item_count", "route_evidence",
                "knowledge_base_reused_twice", "knowledge_base_validation_counts",
                "source_packets", "items",
            },
        )
        self.assertEqual(payload["case_id"], "SYNTHETIC_SAMPLE_004")
        self.assertEqual(payload["item_count"], 1)
        self.assertEqual(
            set(payload["items"][0]),
            {
                "trait_id", "trait_name_cn", "trait_name_en", "template_name", "fill_method",
                "current_label", "template_item_conclusion", "template_item_definition",
                "template_item_explanation", "reporting_boundary", "knowledge_base_inputs",
                "knowledge_base_validation", "evidence_traceability",
            },
        )
        self.assertEqual(payload["items"][0]["current_label"], "elevated_genetic_evidence")

    def test_low_gene_support_has_no_key_evidence_variant_preview_like_old_output(self) -> None:
        trace = MODULE.make_trace(matched=1)
        trace["variants"] = [{
            "variant_id": "rs1",
            "gene": "GENE1",
            "evaluation": {"decision": "gene_or_annotation_support"},
        }]
        payload = MODULE.build_template_payload(
            sample_id="SYNTHETIC_SAMPLE_004",
            report_sha256="abc",
            template_id="template_02",
            template_name="健康风险",
            source_report_name="健康风险.json",
            report_items=[{
                "key": "root/example",
                "item": {"trait_id": "example", "name_cn": "示例", "level": "", "analysis": "基因支持"},
                "trace": trace,
            }],
        )
        evidence = payload["items"][0]["evidence_traceability"]
        self.assertEqual(evidence["key_evidence_variant_count"], 0)
        self.assertEqual(evidence["key_variants_preview"], [])

    def test_gwas_source_chain_uses_legacy_scalar_fields(self) -> None:
        card = {
            "variant_id": "rs1",
            "coordinates": {"alt": "G"},
            "knowledge_sources": {
                "GWAS_Associations": [{
                    "GWAS_Trait": "Example trait",
                    "GWAS_RiskAllele": "rs1-G",
                    "GWAS_PValue": 1e-9,
                    "GWAS_EffectSize": 0.2,
                }]
            },
        }
        rows = MODULE.source_chain(card)
        self.assertEqual(rows[0]["source_db"], "GWAS")
        self.assertEqual(rows[0]["matched_trait"], "Example trait")
        self.assertEqual(rows[0]["risk_allele"], "G")
        self.assertNotIn("matched_terms", rows[0])

    def test_new_wgs_groups_real_sample_gwas_matches_by_trait(self) -> None:
        trace_documents = [{
            "items": [{
                "variants": [{
                    "variant_id": "rs1",
                    "gene": "GENE1",
                    "coordinates": {"chrom": "chr1", "pos": 10, "ref": "A", "alt": "G"},
                    "evaluation": {
                        "decision": "gwas_risk_allele_support",
                        "qualified_gwas_associations": [{
                            "trait": "Example trait", "risk_allele": "G",
                            "risk_allele_dosage": 1, "p_value": 1e-9, "effect_size": 0.2,
                        }],
                    },
                }, {
                    "variant_id": "rs2",
                    "gene": "GENE2",
                    "coordinates": {"chrom": "chr2", "pos": 20, "ref": "C", "alt": "T"},
                    "evaluation": {
                        "decision": "gwas_risk_allele_support",
                        "qualified_gwas_associations": [{
                            "trait": "Example trait", "risk_allele": "T",
                            "risk_allele_dosage": 2, "p_value": 2e-10, "effect_size": 0.3,
                        }],
                    },
                }]
            }]
        }]
        payload, trace = MODULE.build_wgs_payload(
            "SYNTHETIC_SAMPLE_004", "abc", trace_documents
        )
        self.assertEqual(payload["template_id"], "template_10")
        self.assertEqual(payload["template_name"], "全基因组WGS")
        self.assertEqual(payload["item_count"], 1)
        self.assertEqual(payload["items"][0]["current_label"], "moderate_genetic_evidence")
        self.assertEqual(payload["items"][0]["evidence_traceability"]["key_evidence_variant_count"], 2)
        self.assertEqual(
            payload["items"][0]["evidence_traceability"]["key_variants_preview"][0]["variant_id"],
            "1_10_A_G",
        )
        self.assertEqual(trace["item_count"], 1)

    def test_new_wgs_excludes_reference_risk_allele_to_match_old_alt_rule(self) -> None:
        documents = [{"items": [{"variants": [{
            "variant_id": "rs1",
            "coordinates": {"chrom": "chr1", "pos": 10, "ref": "A", "alt": "G"},
            "evaluation": {"qualified_gwas_associations": [{
                "trait": "Reference-risk trait", "risk_allele": "A",
                "risk_allele_dosage": 1, "p_value": 1e-9,
            }]},
        }]}]}]
        payload, _ = MODULE.build_wgs_payload("SYNTHETIC_SAMPLE_004", "abc", documents)
        self.assertEqual(payload["item_count"], 0)

    def test_gwas_reference_enrichment_fills_pubmed_and_gene_by_exact_composite_key(self) -> None:
        document = {"items": [{"variants": [{
            "variant_id": "rs1",
            "gene": "",
            "knowledge_sources": {"GWAS_Associations": [{
                "GWAS_Trait": "Heart rate recovery",
                "GWAS_RiskAllele": "rs1-A",
            }]},
            "evaluation": {"qualified_gwas_associations": [{
                "trait": "Heart rate recovery", "risk_allele": "A",
            }]},
        }]}]}
        reference = {
            ("rs1", "heart rate recovery", "A"): {
                "pubmed_ids": {"12345678"},
                "genes": {"GENE1"},
            }
        }
        metrics = MODULE.enrich_trace_document(document, reference)
        card = document["items"][0]["variants"][0]
        self.assertEqual(card["gene"], "GENE1")
        self.assertEqual(
            card["knowledge_sources"]["GWAS_Associations"][0]["PubMedID"],
            "12345678",
        )
        self.assertEqual(metrics["cards_gene_filled"], 1)
        self.assertGreaterEqual(metrics["associations_pubmed_filled"], 1)

    def test_multi_locus_gwas_risk_string_extracts_current_variant_allele(self) -> None:
        risk = "rs1465641-A; rs12995333-T; rs2163349-T"
        self.assertEqual(MODULE.gwas_risk_base(risk, "rs12995333"), "T")
        self.assertEqual(
            MODULE.extract_gwas_rsids(risk),
            {"rs1465641", "rs12995333", "rs2163349"},
        )

    def test_dbsnp_gene_map_fills_blank_pharmgkb_card_with_provenance(self) -> None:
        document = {"items": [{"variants": [{
            "variant_id": "rs2585428",
            "gene": "",
            "knowledge_sources": {"PharmGKB_Phenotypes": ["Example phenotype"]},
            "evaluation": {"decision": "pharmgkb_annotation"},
        }]}]}
        metrics = MODULE.enrich_trace_document(
            document, {}, {"rs2585428": ["CYP24A1"]}
        )
        card = document["items"][0]["variants"][0]
        self.assertEqual(card["gene"], "CYP24A1")
        self.assertEqual(card["gene_mapping_source"], "NCBI_dbSNP_RefSNP")
        self.assertEqual(metrics["cards_gene_filled_from_dbsnp"], 1)
        preview = MODULE.old_variant_preview(card)
        self.assertIn(
            "NCBI dbSNP", {row["source_db"] for row in preview["source_chain"]}
        )

    def test_dbsnp_unmapped_locus_uses_explicit_non_gene_sentinel(self) -> None:
        document = {"items": [{"variants": [{
            "variant_id": "rs1",
            "gene": "",
            "knowledge_sources": {"PharmGKB_Phenotypes": ["Example phenotype"]},
            "evaluation": {"decision": "pharmgkb_annotation"},
        }]}]}
        MODULE.enrich_trace_document(
            document, {}, {"rs1": ["INTERGENIC_OR_UNMAPPED"]}
        )
        card = document["items"][0]["variants"][0]
        preview = MODULE.old_variant_preview(card)
        self.assertEqual(card["gene"], "INTERGENIC_OR_UNMAPPED")
        dbsnp = next(row for row in preview["source_chain"] if row["source_db"] == "NCBI dbSNP")
        self.assertEqual(dbsnp["mapped_genes"], [])
        self.assertEqual(dbsnp["mapping_status"], "no_overlapping_gene_in_refsnp_annotation")

    def test_bridge_reproduces_old_rsid_overlap_contract(self) -> None:
        target = {"items": [{"variants": [{
            "variant_id": "rs1", "gene": "GENE1",
        }]}]}
        candidate_trace = MODULE.make_trace(gwas=1, matched=1, qualified=1)
        candidate_trace.update({
            "item_identity": "candidate_trait | 候选性状 | Candidate trait",
            "item_key": "candidate/trait",
            "variants": [{
                "variant_id": "rs1", "gene": "GENE1",
                "evaluation": {"decision": "gwas_risk_allele_support"},
            }],
        })
        items, traces = MODULE.build_bridge_entries(
            "暴露风险",
            target,
            {"evidence_trace/健康风险.evidence.json": {
                "template": "健康风险", "items": [candidate_trace],
            }},
            set(),
            12,
        )
        self.assertEqual(len(items), 1)
        self.assertEqual(items[0]["fill_method"], "bridge_overlap_bounded")
        self.assertEqual(items[0]["current_label"], "moderate_genetic_evidence")
        self.assertEqual(
            items[0]["evidence_traceability"]["bridge_overlap_summary"]["rsid_overlap_count"],
            1,
        )
        self.assertEqual(MODULE.legacy_current_label(traces[0]), "moderate_genetic_evidence")


if __name__ == "__main__":
    unittest.main()
