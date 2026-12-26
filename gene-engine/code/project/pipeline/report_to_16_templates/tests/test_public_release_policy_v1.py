"""Release protocol tests use synthetic fixtures, not clinical performance."""
import copy
import sys
from pathlib import Path
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from build_public_panel_reference_v1 import reviewed_release_policy, make_public_reference, score_panel_records, inspect_panel_targets, scope_availability_to_fetch, reviewed_panel_header, require_scoring_scope
from fetch_public_pgs_panel_v1 import RELEASES
from pgs_reference_distribution_v1 import canonical_digest, validate_reference_distribution, ReferenceDistributionError
from test_public_panel_reference_v1 import panels, metadata, reference
from test_disease_research_tiering_v1 import fixture_model


def test_2019_requires_PASS_not_2022_dot_exception():
    config = RELEASES["2019"]
    fetch = {"reference_version": config["version"], "source_collection_url": config["base"],
             "release_quality_document_path": "/tmp/"+config["document"]}
    text = "calling directly against GRCh38; restricted to biallelic SNVs and INDELs; phasing"
    policy = reviewed_release_policy(fetch, text)
    assert policy["accepted_filters"] == ["PASS"] and policy["allow_filter_dot"] is False
    for key in ("reference_version", "source_collection_url", "release_quality_document_path"):
        altered = {**fetch, key: "wrong"}
        with pytest.raises(ValueError):
            reviewed_release_policy(altered, text)
    with pytest.raises(ValueError):
        reviewed_release_policy(fetch, "no confirmed quality protocol")
    rows = panels()
    rows[0]["records"][0][6] = "."
    with pytest.raises(ValueError):
        score_panel_records(fixture_model(), rows, metadata(), allow_release_filter_dot=policy["allow_filter_dot"])


def test_2022_preserves_prior_filtering_exception():
    config = RELEASES["2022"]
    fetch = {"reference_version": config["version"], "source_collection_url": config["base"],
             "release_quality_document_path": "/tmp/"+config["document"]}
    policy = reviewed_release_policy(fetch, "Filtering criteria applied prior to phasing to all variant types: FILTER=PASS.")
    assert policy["accepted_filters"] == ["PASS", "."] and policy["allow_filter_dot"] is True


def test_cache_2019_filter_policy_cannot_accept_dot():
    old = reference()
    source = {**old["source"], "reference_version": RELEASES["2019"]["version"]}
    qc = {**old["public_panel_qc"], "accepted_release_filters": ["PASS"]}
    model = fixture_model()
    asset = make_public_reference(model, score_panel_records(model, panels(), metadata()),
        population_label="synthetic_population", source=source, provenance=qc)
    assert asset["public_panel_qc"]["accepted_release_filters"] == ["PASS"]
    for field, value in (("accepted_release_filters", ["PASS", "."]), ("target_record_filter_counts", {"PASS": 1, ".": 1})):
        tampered = copy.deepcopy(asset)
        tampered["public_panel_qc"][field] = value
        tampered["asset_sha256"] = canonical_digest({k: v for k, v in tampered.items() if k != "asset_sha256"})
        with pytest.raises(ReferenceDistributionError):
            validate_reference_distribution(model, tampered, expected_sha256=tampered["asset_sha256"], population_label="synthetic_population")


def test_bounded_audit_does_not_call_unqueried_targets_missing():
    audit = inspect_panel_targets(fixture_model(), panels()[:1], metadata())
    scoped = scope_availability_to_fetch(audit, {"subsets": [{"chromosome": "1", "regions": "chr1:1-15"}]})
    assert scoped["model_target_count"] == 2 and scoped["audited_target_count"] == 1
    assert scoped["model_targets_outside_audited_windows"] == 1
    assert scoped["status_counts"] == {"exact_target_present": 1}
    assert scoped["partial_score_generated"] is False
    for region in ("chr2:1-15", "chr1:20-10", "chr1:0-15", "chr1:30-40"):
        with pytest.raises(ValueError):
            scope_availability_to_fetch(audit, {"subsets": [{"chromosome": "1", "regions": region}]})


def test_official_liftover_protocol_is_separate_and_PASS_only():
    config = RELEASES["phase3_2021"]
    fetch = {"reference_version": config["version"], "source_collection_url": config["base"],
             "release_quality_document_path": "/tmp/"+config["document"]}
    text = "NYGC CrossMap version 0.5.4 excluded multiple hits and REF allele matches ALT allele."
    policy = reviewed_release_policy(fetch, text)
    assert policy["accepted_filters"] == ["PASS"] and policy["allow_filter_dot"] is False
    with pytest.raises(ValueError):
        reviewed_release_policy(fetch, text.replace("0.5.4", "different"))


def test_official_header_prefix_adapter_keeps_length_and_record_checks():
    header = "##contig=<ID=14,length=107043718,assembly=GRCh38_full_analysis_set_plus_decoy_hla.fa>\n##contig=<ID=chr14>"
    rows = [["chr14", "105761758"]]
    result = reviewed_panel_header(header, "chr14", 107043718, "phase3_2021", rows)
    assert result["contig_length_verified"] is True
    assert result["active_record_contig_name"] == "chr14"
    assert result["coordinates_or_genotypes_rewritten"] is False
    for h, r in ((header.replace("107043718", "107349540"), rows), (header, [["14", "105761758"]]),
                 (header, []), (header.replace("<ID=chr14>", "<ID=chr14,length=1>"), rows)):
        with pytest.raises(ValueError):
            reviewed_panel_header(h, "chr14", 107043718, "phase3_2021", r)
    with pytest.raises(ValueError):
        reviewed_panel_header(header, "chr14", 107043718, "2019", rows)


def test_bounded_probes_cannot_build_reference_even_if_neighboring_loci_present():
    for field in ("all_model_targets_selected", "all_model_chromosomes_selected"):
        with pytest.raises(ValueError):
            require_scoring_scope({field: False})
        require_scoring_scope({field: False}, availability_only=True)
    require_scoring_scope({"all_model_targets_selected": True, "all_model_chromosomes_selected": True})
    # Legacy full manifests still undergo the downstream all-locus checks.
    require_scoring_scope({})
