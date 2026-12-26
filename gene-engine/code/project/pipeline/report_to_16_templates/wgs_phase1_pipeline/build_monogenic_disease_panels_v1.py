"""Build bounded germline SNV finding panels from exact GenCC/ClinVar scopes.

These are snapshot panels, not comprehensive disease exclusion or risk grades.
No CNV, repeats, indels, modifiers, VUS or cross-condition classifications enter.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import re
import subprocess
from pathlib import Path

SCOPES = {
    "pku": [("PAH", "MONDO:0009861", "AR")],
    "wilson_disease": [("ATP7B", "MONDO:0010200", "AR")],
    "cystic_fibrosis": [("CFTR", "MONDO:0009061", "AR")],
    "marfan_syndrome": [("FBN1", "MONDO:0007947", "AD")],
    "17_alpha_hydroxylase_deficiency": [("CYP17A1", "MONDO:0008730", "AR")],
    "tufting_enteropathy": [("EPCAM", "MONDO:0013184", "AR")],
    "mcc2d": [("MCCC1", "MONDO:0008861", "AR"), ("MCCC2", "MONDO:0008862", "AR")],
}
STARS = {"criteria_provided,_multiple_submitters,_no_conflicts": 2,
         "reviewed_by_expert_panel": 3, "practice_guideline": 4}
PATHOGENIC = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def reviewed_scopes(gencc):
    result = []
    for item in gencc["items"]:
        for gene, disease, inheritance in SCOPES.get(item["trait_id"], []):
            moi = "HP:0000006" if inheritance == "AD" else "HP:0000007"
            rows = [r for r in item["assertions"] if (r["gene_symbol"], r["disease_curie"], r["moi_curie"]) == (gene, disease, moi)]
            if any(r["classification_title"] in {"Disputed Evidence", "Refuted Evidence", "No Known Disease Relationship"} for r in rows):
                raise ValueError("conflicting_gene_disease_scope:" + gene)
            supported = [r for r in rows if r["classification_title"] in {"Definitive", "Strong"}]
            if not supported:
                raise ValueError("missing_strong_exact_gene_disease_scope:" + gene)
            # Only identifiers from this exact disease+inheritance group.
            aliases = {disease} | {r["disease_original_curie"] for r in rows
                                    if r["disease_original_curie"].startswith("OMIM:")}
            result.append({"condition_id": item["trait_id"], "item_id": item["item_id"], "gene": gene,
                           "disease_curie": disease, "inheritance": inheritance, "condition_aliases": sorted(aliases),
                           "gene_validity": "Definitive" if any(r["classification_title"] == "Definitive" for r in supported) else "Strong",
                           "source_assertions": [{k: r[k] for k in ("sgc_id", "version_number", "classification_title", "submitter_title")} for r in supported]})
    if len(result) != sum(map(len, SCOPES.values())):
        raise ValueError("incomplete_scope_manifest")
    return result


def select_variant(line, scopes, allow_sex_chromosomes=False, scope_index=None):
    f = line.rstrip().split("\t")
    chromosomes = {str(c) for c in range(1, 23)} | ({"X","Y"} if allow_sex_chromosomes else set())
    if len(f) < 8 or f[0] not in chromosomes or not f[1].isdigit():
        return [], "unsupported_coordinate"
    ref, alt = f[3:5]
    if not re.fullmatch("[ACGT]", ref) or not re.fullmatch("[ACGT]", alt) or ref == alt:
        return [], "outside_SNV_scope"
    info = dict(part.split("=", 1) for part in f[7].split(";") if "=" in part)
    genes = {s.split(":", 1)[0] for s in info.get("GENEINFO", "").split("|")}
    relevant = [s for gene in sorted(genes) for s in scope_index.get(gene, [])] if scope_index is not None else [s for s in scopes if s["gene"] in genes]
    if not relevant:
        return [], "other_gene"
    if info.get("CLNSIG") not in PATHOGENIC or info.get("CLNSIGCONF") or info.get("CLNSIGINCL"):
        return [], "nonpathogenic_conflicted_or_included_assertion"
    stars = STARS.get(info.get("CLNREVSTAT"), 0)
    if stars < 2 or info.get("ORIGIN") != "1":
        return [], "review_or_germline_scope_missing"
    # VCF classification is variant-aggregate. A multi-condition record cannot
    # prove which condition has the pathogenic assertion without RCV/SCV review.
    databases = info.get("CLNDISDB", "")
    if not databases or "|" in databases or "|" in info.get("CLNDN", ""):
        return [], "requires_condition_specific_RCV_review"
    identifiers = {v.replace("MONDO:MONDO:", "MONDO:") for v in databases.split(",")}
    found = []
    for scope in relevant:
        if not identifiers.intersection(scope["condition_aliases"]):
            continue
        found.append({"variant_id": f"{f[0]}:{f[1]}:{ref}:{alt}", "alleles": [ref, alt],
                      "pathogenic_allele": alt, "condition_id": scope["condition_id"], "gene": scope["gene"],
                      "inheritance": scope["inheritance"], "gene_validity": scope["gene_validity"],
                      "classification": info["CLNSIG"], "review_stars": stars, "conflicting": False,
                      "clinvar_variation_id": f[2], "source_disease_ids": sorted(identifiers),
                      "exact_scope": scope["disease_curie"], "source_assertions": scope["source_assertions"]})
    return found, "selected" if found else "other_condition"


def build(args):
    gencc = json.loads(args.gencc.read_text())
    registry_path = getattr(args, "scope_manifest", None)
    registry = json.loads(registry_path.read_text()) if registry_path else None
    if registry:
        from monogenic_scope_registry_v2 import validate_registry
        scopes = validate_registry(registry)
        conditions = [r["condition_id"] for r in registry["routes"]]
    else:
        scopes = reviewed_scopes(gencc)
        conditions = list(SCOPES)
    scope_index = {}
    for scope in scopes:
        scope_index.setdefault(scope["gene"], []).append(scope)
    selected, counts, header = [], Counter(), {}
    with gzip.open(args.clinvar, "rt") as stream:
        for line in stream:
            if line.startswith("##") and "=" in line:
                k, v = line[2:].rstrip().split("=", 1)
                if k in ("reference", "fileDate", "source"):
                    header[k] = v
            if line.startswith("#"):
                continue
            matches, reason = select_variant(line, scopes, allow_sex_chromosomes=bool(registry), scope_index=scope_index)
            counts[reason] += 1
            selected.extend(matches)
    if (header.get("reference") != "GRCh38" or header.get("source") != "ClinVar" or
            header.get("fileDate") != "2026-09-23"):
        raise ValueError("requires_GRCh38_ClinVar_20260923_source")
    regions = sorted({"chr"+v["variant_id"].split(":")[0]+":"+v["variant_id"].split(":")[1]+"-"+v["variant_id"].split(":")[1] for v in selected})
    bases = {}
    for offset in range(0, len(regions), 200):
        text = subprocess.check_output(["samtools", "faidx", str(args.reference), *regions[offset:offset+200]], text=True)
        current = None
        for line in text.splitlines():
            if line.startswith(">"):
                current = line[1:]; bases[current] = ""
            else:
                bases[current] += line.upper()
    for allele in selected:
        chrom, pos, ref, alt = allele["variant_id"].split(":")
        if bases.get(f"chr{chrom}:{pos}-{pos}") != ref:
            raise ValueError("public_variant_reference_mismatch:" + allele["variant_id"])
    provenance = {"clinvar_sha256": digest(args.clinvar), "clinvar_header": header,
                  "gencc_evidence_sha256": digest(args.gencc), "reference_sha256": digest(args.reference),
                  "patient_data_read": False, "clinical_risk_generated": False}
    args.output.mkdir(parents=True, exist_ok=False)
    receipts = []
    for condition in conditions:
        variants = [v for v in selected if v["condition_id"] == condition]
        # One genomic allele can have several supported inheritance/subtype
        # bindings. Keep those annotations without duplicating the allele call.
        if registry:
            merged = {}
            for v in variants:
                key = v["variant_id"]
                if key not in merged:
                    merged[key] = {**v, "scope_annotations": []}
                merged[key]["scope_annotations"].append({k:v[k] for k in ("gene", "inheritance", "exact_scope", "source_disease_ids", "source_assertions")})
            variants = list(merged.values())
        elif len({v["variant_id"] for v in variants}) != len(variants):
            raise ValueError("duplicate_panel_variant")
        if not variants:
            receipts.append({"condition_id": condition, "rule_registered": False, "reason": "no_variants_in_strict_SNV_scope"})
            continue
        rule = {"rule_id": condition+"-ClinVar20260923-bounded-SNV-v1", "kind": "monogenic_variant_panel",
                "condition_id": condition, "panel_reviewed": True, "variants": variants, "provenance": provenance,
                "scope": "exact_gene_condition_inheritance_nonconflicting_germline_SNV_findings_only",
                "comprehensive_disease_screen": False, "CNV_indel_repeat_detection": False,
                "absence_does_not_exclude_disease": True, "clinical_confirmation_required": True,
                "allow_user_delivery": False}
        path = args.output/(condition+".rule.json")
        path.write_text(json.dumps(rule, ensure_ascii=False, indent=2)+"\n")
        receipts.append({"condition_id": condition, "item_id": next(s["item_id"] for s in scopes if s["condition_id"] == condition),
                         "rule_id": rule["rule_id"], "rule_file_sha256": digest(path), "rule_kind": rule["kind"],
                         "input_key": condition, "rule_registered": True, "SNV_count": len(variants),
                         "comprehensive_disease_screen": False})
    summary = {"exact_scopes": scopes, "receipts": receipts, "scan_reasons": dict(counts), "provenance": provenance,
               "bounded_panels_registered": sum(r["rule_registered"] for r in receipts)}
    (args.output/"panels.public.summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2)+"\n")
    print(json.dumps({k: v for k,v in summary.items() if k not in ("exact_scopes", "scan_reasons")}, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope-manifest", type=Path)
    for name in ("gencc", "clinvar", "reference", "output"):
        parser.add_argument("--"+name, type=Path, required=True)
    build(parser.parse_args())
