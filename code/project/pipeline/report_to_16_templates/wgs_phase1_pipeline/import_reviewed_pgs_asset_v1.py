"""Import a full, hash-pinned PGS into the shared research model contract.

No fitting, manual weights, strand guessing, locus removal or clinical approval.
Exact allele-pair dbSNP verification is also required for palindromic SNVs.
"""
from __future__ import annotations

import argparse
import copy
import csv
import gzip
import hashlib
import io
import json
import math
import re
import subprocess
from pathlib import Path

from coordinate_pgs002294_asset_v1 import select_exact_candidate
from indel_haplotype_review_v1 import validate_review
from disease_algorithm_kernel_v1 import validate_model_spec
from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write


def parse_reviewed_asset(raw, review):
    if hashlib.sha256(raw).hexdigest() != review.get("source_sha256"):
        raise ValueError("source_asset_hash_mismatch")
    text = gzip.decompress(raw).decode("utf-8")
    metadata, body = {}, []
    for line in text.splitlines():
        if line.startswith("#"):
            if "=" in line:
                key, value = line.lstrip("#").split("=", 1)
                if key in metadata:
                    raise ValueError("duplicate_source_metadata")
                metadata[key] = value
        elif line.strip():
            body.append(line)
    if metadata.get("format_version") != "2.0" or metadata.get("HmPOS_build") != "GRCh38":
        raise ValueError("requires_format2_GRCh38_harmonized_asset")
    for field in ("pgs_id", "trait_reported", "trait_efo", "weight_type"):
        if metadata.get(field) != review.get(field):
            raise ValueError("reviewed_metadata_mismatch:"+field)
    unit_weights = review.get("weight_type") == "Unweighted" and review.get("weight_adapter") == "explicit_unit_weights"
    # Catalog NR is not an OR, beta or probability. Only a reviewed published
    # additive construct may use its unchanged weights as opaque research units.
    opaque_weights = (review.get("weight_type") == "NR" and
                      review.get("weight_adapter") == "reviewed_published_additive_opaque_units" and
                      review.get("published_additive_method_reviewed") is True and
                      review.get("method_source_url") == "https://doi.org/"+review.get("doi", ""))
    if review.get("weight_type") not in {"beta", "log(OR)", "ln(OR)", "log(HR)"} and not unit_weights and not opaque_weights:
        raise ValueError("unsupported_weight_semantics_no_implicit_conversion")
    if review.get("doi") not in metadata.get("citation", ""):
        raise ValueError("source_publication_mismatch")
    reader = csv.DictReader(io.StringIO("\n".join(body)), delimiter="\t")
    completion = review.get("allele_completion_policy") == "single_harmonized_other_exact_dbSNP"
    harmonized_id = review.get("identifier_policy") == "explicit_hm_rsID_exact_dbSNP"
    coordinate_id = review.get("identifier_policy") == "explicit_harmonized_coordinate_pair_unique_dbSNP"
    required = {"hm_chr", "hm_pos", "effect_allele", "effect_weight"}
    if not coordinate_id:
        required.add("hm_rsID" if harmonized_id else "rsID")
    required.add("hm_inferOtherAllele" if completion else "other_allele")
    if not required.issubset(reader.fieldnames or []):
        raise ValueError("missing_required_source_column")
    rows = list(reader)
    expected = review.get("variants_number")
    if isinstance(expected, bool) or not isinstance(expected, int) or expected < 1:
        raise ValueError("invalid_reviewed_locus_count")
    if len(rows) != expected or int(metadata.get("variants_number", "0")) != expected:
        raise ValueError("full_score_locus_count_mismatch")
    seen = set()
    for row in rows:
        if not row.get("rsID") and coordinate_id:
            row["rsID"] = ""
            row["identifier_source"] = "source_coordinate_pair_pending_unique_dbSNP_FASTA"
        if not row.get("rsID") and harmonized_id:
            if not re.fullmatch(r"rs[0-9]+", row.get("hm_rsID", "")):
                raise ValueError("requires_valid_harmonized_rsID")
            row["rsID"] = row["hm_rsID"]
            row["identifier_source"] = "PGS_hm_rsID_pending_exact_dbSNP_FASTA"
        if not row.get("other_allele") and completion:
            inferred = row.get("hm_inferOtherAllele", "")
            if not re.fullmatch(r"[ACGT]", inferred) or len(row["effect_allele"]) != 1:
                raise ValueError("single_harmonized_non_effect_allele_required")
            row["other_allele"] = inferred
            row["other_allele_source"] = "PGS_hm_inferOtherAllele_pending_exact_dbSNP_FASTA"
        for flag in ("is_haplotype", "is_diplotype", "is_interaction", "is_dominant", "is_recessive"):
            if row.get(flag, "").lower() not in {"", "false", "0"}:
                raise ValueError("non_additive_variant_not_supported")
        if any(row.get(k) for k in ("dosage_0_weight", "dosage_1_weight", "dosage_2_weight", "inclusion_criteria")):
            raise ValueError("conditional_or_nonadditive_weight_not_supported")
        if row["hm_chr"] not in {str(c) for c in range(1, 23)}:
            raise ValueError("sex_chromosome_or_non_autosomal_requires_ploidy_model")
        if not row["hm_pos"].isdecimal() or int(row["hm_pos"]) < 1:
            raise ValueError("missing_harmonized_position")
        if not re.fullmatch(r"rs[0-9]+", row["rsID"]) and not (coordinate_id and row["rsID"] == ""):
            raise ValueError("requires_explicit_rsID")
        effect, other = row["effect_allele"], row["other_allele"]
        if row.get("identifier_source") == "source_coordinate_pair_pending_unique_dbSNP_FASTA" and (len(effect) != 1 or len(other) != 1):
            raise ValueError("coordinate_only_adapter_requires_SNVs")
        if effect == other or not all(re.fullmatch(r"[ACGT]+", s) for s in (effect, other)):
            raise ValueError("ambiguous_or_unsupported_allele_pair")
        if len(effect) != len(other) and (row.get("chr_name") != row["hm_chr"] or
                                        not row.get("chr_position", "").isdecimal()):
            raise ValueError("indel_original_coordinates_required")
        weight = float(row["effect_weight"])
        if unit_weights and weight != 1:
            raise ValueError("unweighted_model_requires_explicit_unit_weight_every_row")
        if not math.isfinite(weight) or abs(weight) > 100:
            raise ValueError("invalid_source_weight")
        key = (row["hm_chr"], int(row["hm_pos"]))
        if key in seen:
            raise ValueError("duplicate_source_coordinate")
        seen.add(key)
    return metadata, rows


def coordinate_rows(rows, fetch, lookup, *, indel_reviews=None):
    loci, crosswalk, seen = [], [], set()
    for row in rows:
        chrom, position = row["hm_chr"], int(row["hm_pos"])
        effect, other = row["effect_allele"], row["other_allele"]
        is_indel = len(effect) != len(other)
        if is_indel:
            receipt = (indel_reviews or {}).get(row["rsID"])
            if receipt is None:
                raise ValueError("indel_source_haplotype_review_required")
            target = validate_review(row, receipt, fetch, lookup(chrom, position))
            if target.pop("effect_allele") != effect:
                raise ValueError("effect_label_representation_change_requires_new_adapter")
        else:
            try:
                records = lookup(chrom, position)
                query_row = row
                if row.get("identifier_source") == "source_coordinate_pair_pending_unique_dbSNP_FASTA":
                    candidates = [r for r in records if r["position"] == position and
                                  re.fullmatch(r"rs[0-9]+", r["id"]) and
                                  any({r["reference"], a} == {effect, other} for a in r["alternates"])]
                    identities = {r["id"] for r in candidates}
                    if len(identities) != 1:
                        raise ValueError("coordinate_pair_requires_unique_exact_dbSNP_identity")
                    query_row = {**row, "rsID": next(iter(identities))}
                target = select_exact_candidate(query_row, records, fetch)
            except ValueError as error:
                # Public model coordinates only. Identify the failed source row
                # without dumping a sample callset or weakening matching rules.
                raise ValueError(f"{error}:source_row={row['rsID']}:{chrom}:{position}") from error
        if len(effect) == len(other) == 1 and target["position"] != position:
            raise ValueError("SNV_coordinate_shift_requires_review")
        key = (chrom, target["position"])
        if key in seen:
            raise ValueError("duplicate_coordinated_coordinate")
        seen.add(key)
        weight = float(row["effect_weight"])
        variant_id = f"{chrom}:{target['position']}:{target['reference']}:{target['alternate']}"
        loci.append({"variant_id": variant_id, "reference_allele": target["reference"],
                     "alternate_allele": target["alternate"], "effect_allele": effect, "weight": weight})
        crosswalk.append({"rsID": row["rsID"], "hm_rsID": row.get("hm_rsID"), "chrom": chrom,
            "verified_dbsnp_identifier": query_row["rsID"] if not is_indel else row["rsID"],
            "source_position": position, **target, "coordinate_delta": target["position"]-position,
            "effect_allele": effect, "source_weight_text": row["effect_weight"], "weight": weight,
            "identifier_source": row.get("identifier_source", "author_reported_rsID"),
            "other_allele_source": row.get("other_allele_source", "author_reported_other_allele"),
            "evidence": ("original_source_both_alleles_local_haplotype_and_verified_ID_mapping" if is_indel
                         else "dbSNP_exact_ID_exact_pair_and_actual_GRCh38_FASTA")})
    return loci, crosswalk


def bind_research_model(registry, policy, spec, digest, review):
    registry, policy = copy.deepcopy(registry), copy.deepcopy(policy)
    if registry.get("schema_version") != "health-risk-model-registry-v2":
        raise ValueError("registry_schema_mismatch")
    if registry.get("absolute_risk_models") or registry.get("relative_genetic_models"):
        raise ValueError("experiment_requires_empty_approved_catalogs")
    condition = spec["condition_id"]
    if condition not in registry["inventory"] or review.get("research_use_authorized") is not True:
        raise ValueError("research_condition_or_authorization_missing")
    if spec["model_status"] != "research_only" or spec["result_type"] != "research_raw_score":
        raise ValueError("research_binding_cannot_approve_personal_model")
    relative = registry["inventory"][condition]["relative_genetic_risk"]
    relative.update(status="research_candidate_only", candidate={"model_id": spec["model_id"],
        "scoring_file_sha256": digest, "source_pgs_id": review["pgs_id"],
        "source_scoring_file_sha256": review["source_sha256"],
        "scope": "full_fixed_asset_controlled_research_only", "commercial_license_cleared": False})
    policy["plugins"] = [p for p in policy.get("plugins", []) if p["condition_id"] != condition]
    policy["plugins"].append({"condition_id": condition, "model_id": spec["model_id"], "model_version": spec.get("model_version", "1"),
        "plugin_state": "research_only", "adapter_id": "generic_additive", "asset_id": review["pgs_id"].lower(),
        "input_key": review["pgs_id"].lower(), "score_asset_sha256": digest, "research_use_authorized": True})
    policy.update(source_registry="registry.research.json", registry_passthrough=True,
        experiment_scope="controlled_research_only_not_production_registry")
    policy["policy"] = {"allow_user_tiering": False, "allow_percentile": False, "allow_absolute_risk": False,
                        "scope": "research_only_not_for_personal_tiering"}
    return registry, policy


def build(args):
    reviews = json.loads(args.reviews.read_text())
    if reviews.get("schema_version") != "reviewed-pgs-research-assets-v1":
        raise ValueError("review_manifest_schema_mismatch")
    matches = [r for r in reviews["models"] if r.get("pgs_id") == args.pgs_id]
    if len(matches) != 1 or matches[0].get("research_use_authorized") is not True:
        raise ValueError("model_not_uniquely_reviewed_for_research")
    review = matches[0]
    metadata, rows = parse_reviewed_asset(args.asset.read_bytes(), review)
    def fetch(chrom, pos, size):
        data = subprocess.check_output(["samtools", "faidx", str(args.reference), f"chr{chrom}:{pos}-{pos+size-1}"], text=True)
        return "".join(data.splitlines()[1:]).upper()
    contigs = {}
    for line in subprocess.check_output(["bcftools", "index", "-s", str(args.dbsnp)], text=True).splitlines():
        name = line.split("\t")[0]
        if name.startswith("NC_0000"):
            contigs[str(int(name.split(".")[0].split("_")[1]))] = name
    def lookup(chrom, pos):
        region = f"{contigs[chrom]}:{max(1,pos-2)}-{pos+2}"
        text = subprocess.check_output(["bcftools", "view", "-H", "-r", region, str(args.dbsnp)], text=True)
        result = []
        for line in text.splitlines():
            f = line.split("\t")
            result.append({"id": f[2], "position": int(f[1]), "reference": f[3], "alternates": f[4].split(",")})
        return result
    indel_reviews = None
    if getattr(args, "indel_reviews", None):
        reviews_data = json.loads(args.indel_reviews.read_text())
        if reviews_data.get("source_score_sha256") != review["source_sha256"]:
            raise ValueError("indel_review_source_score_hash_mismatch")
        indel_reviews = reviews_data["reviews"]
    loci, crosswalk = coordinate_rows(rows, fetch, lookup, indel_reviews=indel_reviews)
    provenance = {"source_score_sha256": review["source_sha256"], "source_pgs_id": args.pgs_id,
        "review_manifest_sha256": file_sha256(args.reviews), "reference_sha256": file_sha256(args.reference),
        "dbsnp_index_sha256": file_sha256(Path(str(args.dbsnp)+".tbi")),
        "dbsnp_path": str(args.dbsnp.resolve()), "dbsnp_size": args.dbsnp.stat().st_size,
        "weights_changed": False, "effect_alleles_changed": False, "loci_dropped": 0,
        "clinical_validation": False, "commercial_license_cleared": False, "rights_note": review["rights_note"]}
    provenance.update(source_trait_reported=metadata["trait_reported"], source_trait_efo=metadata["trait_efo"],
                      endpoint_note=review.get("endpoint_note", "Published source endpoint only"))
    provenance["other_alleles_completed_from_harmonized_source"] = sum("other_allele_source" in r for r in rows)
    provenance["identifiers_from_harmonized_source"] = sum("identifier_source" in r for r in rows)
    provenance["coordinate_only_identity_rows"] = sum(r.get("identifier_source") == "source_coordinate_pair_pending_unique_dbSNP_FASTA" for r in rows)
    provenance["source_weight_type"] = metadata["weight_type"]
    provenance["weight_adapter"] = review.get("weight_adapter", "published_additive_weights_unchanged")
    if indel_reviews is not None:
        provenance["indel_reviews_sha256"] = file_sha256(args.indel_reviews)
        provenance["coordinate_adapter_version"] = "source-indel-haplotype-reviewed-v2"
    spec = {"schema_version": "disease-algorithm-model-v1", "condition_id": review["condition_id"],
        "model_id": args.pgs_id+"-coordinated-GRCh38-v"+("2" if indel_reviews is not None else "1"),
        "model_version": "2" if indel_reviews is not None else "1", "outcome": review["condition_id"],
        "population_label": review["population_label"], "result_type": "research_raw_score",
        "model_kind": "research_pgs", "model_status": "research_only", "genome_build": "GRCh38",
        "use_status": "research_only_not_for_personal_tiering", "weight_semantics": "additive_diploid",
        "missing_policy": "require_all", "input_qc_policy": {"min_gq": 20, "min_depth": 10, "filter": "PASS"},
        "evidence": {"external_validation": False, "calibration": False, "population_applicability": False,
                     "threshold_review": False, "license_cleared": False, "research_use_authorized": True},
        "source_provenance": provenance, "loci": loci}
    validate_model_spec(spec)
    args.output_dir.mkdir(mode=0o700, parents=True, exist_ok=False)
    _atomic_write(args.output_dir/"model.json", spec)
    digest = file_sha256(args.output_dir/"model.json")
    _atomic_write(args.output_dir/"coordinate.crosswalk.json", {"metadata": metadata, "provenance": provenance, "entries": crosswalk})
    registry, policy = bind_research_model(json.loads(args.registry.read_text()), json.loads(args.policy.read_text()), spec, digest, review)
    _atomic_write(args.output_dir/"registry.research.json", registry)
    _atomic_write(args.output_dir/"catalog.policy.research.json", policy)
    summary = {"condition_id": review["condition_id"], "source_pgs_id": args.pgs_id, "model_sha256": digest,
        "full_model_loci": len(loci), "indel_loci": sum(len(l["reference_allele"])!=len(l["alternate_allele"]) for l in loci),
        "shifted_coordinates": sum(r["coordinate_delta"]!=0 for r in crosswalk), "weights_changed": False,
        "loci_dropped": 0, "personal_tiering_enabled": False, "commercial_license_cleared": False}
    _atomic_write(args.output_dir/"asset.summary.json", summary)
    print(json.dumps(summary, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("asset", "reference", "dbsnp", "reviews", "registry", "policy", "output-dir"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--pgs-id", required=True)
    parser.add_argument("--indel-reviews", type=Path, help="Hash-bound original-source haplotype reviews; required for indels.")
    build(parser.parse_args())


if __name__ == "__main__":
    main()
