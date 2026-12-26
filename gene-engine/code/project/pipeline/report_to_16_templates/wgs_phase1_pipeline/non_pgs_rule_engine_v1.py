"""Research-only genotype, inheritance and CPIC gene-result interpretation.

This is NOT a star-allele caller, CNV/repeat detector, clinical diagnosis, dose
calculator or a replacement for disease-specific source/coverage validation.
"""
from __future__ import annotations
from collections import defaultdict
import copy
import math
import re


def result(status, label, reason, **extra):
    return {"status":status,"display_label":label,"reason":reason,
        "score":None,"level":None,"risk":None,"absolute_risk":None,
        "allow_user_delivery":False,**extra}


def usable_call(call, variant_id, alleles):
    if call.get("variant_id") != variant_id or call.get("genome_build") != "GRCh38":
        return False
    gt=call.get("alleles")
    if not isinstance(gt,list) or len(gt)!=2 or any(a not in alleles for a in gt): return False
    for name, threshold in (("depth",10),("gq",20)):
        value=call.get(name)
        if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or value<threshold: return False
    return call.get("filter")=="PASS" and call.get("qc_pass") is True


def interpret_genotype_rule(rule, calls):
    """Exact, pre-reviewed forward-GRCh38 genotype table; never guess strand."""
    if rule.get("kind")!="genotype_table" or rule.get("coordinate_verified") is not True:
        raise ValueError("reviewed_coordinate_bound_genotype_rule_required")
    if rule.get("semantic") not in ("trait","tendency","metabolism","preference"):
        raise ValueError("genotype_table_cannot_generate_disease_or_drug_risk")
    variant=rule["variant_id"]; matches=[c for c in calls if c.get("variant_id")==variant]
    if len(matches)!=1 or not usable_call(matches[0],variant,rule["alleles"]):
        return result("input_unavailable","暂未计算","missing_duplicate_or_failed_genotype_QC")
    key="/".join(sorted(matches[0]["alleles"]))
    if key not in rule["genotype_labels"]: raise ValueError("genotype_not_in_reviewed_rule")
    return result("interpreted_research_only",rule["genotype_labels"][key],"exact_genotype_table_match",
        interpretation=rule["genotype_labels"][key],rule_id=rule["rule_id"],semantic=rule["semantic"])


def interpret_monogenic_rule(rule, calls):
    """Variant detection and inheritance compatibility, never current disease."""
    if rule.get("kind")!="monogenic_variant_panel" or rule.get("panel_reviewed") is not True:
        raise ValueError("reviewed_condition_specific_panel_required")
    panel=rule.get("variants",[])
    if not panel: raise ValueError("nonempty_variant_panel_required")
    candidates, unavailable=[],False
    seen=set()
    for allele in panel:
        identity=allele["variant_id"]
        if identity in seen: raise ValueError("duplicate_panel_variant")
        seen.add(identity)
        if allele.get("condition_id")!=rule["condition_id"] or allele.get("inheritance") not in ("AD","AR"):
            raise ValueError("exact_condition_and_supported_inheritance_required")
        if allele.get("gene_validity") not in ("Definitive","Strong"):
            raise ValueError("reviewed_gene_disease_validity_required")
        if allele.get("classification") not in ("Pathogenic","Likely_pathogenic","Pathogenic/Likely_pathogenic"):
            raise ValueError("VUS_or_other_nonpathogenic_panel_allele_not_admitted")
        stars=allele.get("review_stars")
        if isinstance(stars,bool) or not isinstance(stars,int) or stars<2 or stars>4 or allele.get("conflicting") is not False:
            raise ValueError("nonconflicting_reviewed_germline_classification_required")
        matches=[c for c in calls if c.get("variant_id")==identity]
        if len(matches)!=1 or not usable_call(matches[0],identity,allele["alleles"]):
            unavailable=True;continue
        call=matches[0]; dosage=call["alleles"].count(allele["pathogenic_allele"])
        if dosage: candidates.append((allele,call,dosage))
    # A positive finding remains reportable as a finding despite unrelated gaps;
    # an absent finding is never a reassuring low-risk or complete-screen result.
    if not candidates:
        return result("input_unavailable" if unavailable else "interpreted_research_only","未形成疾病判定",
            "incomplete_panel_calls" if unavailable else "no_panel_allele_detected_not_disease_exclusion")
    if any(a["inheritance"]=="AD" or dose==2 for a,c,dose in candidates):
        finding="inheritance_compatible_genotype_detected"
    else:
        genes=defaultdict(list)
        for allele,call,dose in candidates: genes[allele["gene"]].append((allele,call))
        trans=False; multiple=False
        for pairs in genes.values():
            if len(pairs)<2: continue
            multiple=True
            for i,(_,a) in enumerate(pairs):
                for _,b in pairs[i+1:]:
                    phase=a.get("phase_set")
                    if phase and phase==b.get("phase_set") and type(a.get("pathogenic_haplotype")) is int and type(b.get("pathogenic_haplotype")) is int and a["pathogenic_haplotype"] in (0,1) and b["pathogenic_haplotype"] in (0,1) and a["pathogenic_haplotype"]!=b["pathogenic_haplotype"]:
                        trans=True
        finding="inheritance_compatible_genotype_detected" if trans else (
            "multiple_recessive_alleles_phase_unresolved" if multiple else "single_recessive_allele_detected")
    return result("interpreted_research_only","检出需复核的遗传结果",finding,
        finding=finding,condition_id=rule["condition_id"],panel_complete=not unavailable,
        excludes_disease=False,clinical_confirmation_required=True)


def interpret_cpic_gene_results(rule, gene_results, recommendations):
    """Translate validated upstream gene results; do not infer *1 from silence."""
    if rule.get("kind")!="cpic_gene_result" or not rule.get("drug_id") or not rule.get("required_genes"):
        raise ValueError("exact_drug_gene_rule_required")
    required=rule["required_genes"]
    matches={}
    for gene in required:
        rows=[r for r in gene_results if r.get("gene")==gene]
        if len(rows)!=1 or rows[0].get("validated") is not True or rows[0].get("qc_pass") is not True or not re.fullmatch(r"[0-9a-f]{64}",rows[0].get("source_sha256","")):
            return result("input_unavailable","暂未计算","validated_gene_result_missing_or_duplicate")
        if not isinstance(rows[0].get("lookup_value"),str) or not rows[0]["lookup_value"]:
            return result("input_unavailable","暂未计算","gene_result_lookup_value_missing")
        matches[gene]=rows[0]["lookup_value"]
    found=[r for r in recommendations if r.get("drugid")==rule["drug_id"]
        and r.get("guidelineid")==rule["guideline_id"] and r.get("lookupkey")==matches]
    if not found: return result("not_computed","暂未计算","no_exact_CPIC_lookup_match")
    # Preserve multiple indication/population rows, but do not select clinical
    # advice or generate doses while clinical context is deferred.
    return result("interpreted_research_only","已匹配药物遗传反应规则","exact_CPIC_gene_result_lookup",
        gene_results=copy.deepcopy(matches),source_recommendation_ids=[r["id"] for r in found],
        population_contexts=sorted({r.get("population") or "unspecified" for r in found}),
        clinical_context_status="deferred_by_request",clinical_dose_generated=False,
        user_drug_recommendation_generated=False)


def translate_verified_diplotype(call, diplotypes):
    """Official table lookup after an independently validated allele caller."""
    if call.get("validated") is not True or call.get("qc_pass") is not True or not re.fullmatch(r"[0-9a-f]{64}",call.get("source_sha256","")):
        raise ValueError("validated_diplotype_provenance_required")
    alleles=call.get("diplotype")
    if not isinstance(alleles,list) or len(alleles)!=2 or any(not isinstance(a,str) or not a for a in alleles):
        raise ValueError("explicit_diplotype_required_no_default_star1")
    found=[r for r in diplotypes if r["genesymbol"]==call.get("gene")
        and sorted(r["diplotype"].split("/"))==sorted(alleles)]
    keys=[r.get("lookupkey") for r in found]
    if not keys or any(k!=keys[0] for k in keys) or not isinstance(keys[0],dict) or call["gene"] not in keys[0]:
        raise ValueError("no_unique_official_diplotype_gene_result")
    return {"gene":call["gene"],"lookup_value":keys[0][call["gene"]],"validated":True,"qc_pass":True,
        "source_sha256":call["source_sha256"],"phenotype":found[0]["generesult"]}
