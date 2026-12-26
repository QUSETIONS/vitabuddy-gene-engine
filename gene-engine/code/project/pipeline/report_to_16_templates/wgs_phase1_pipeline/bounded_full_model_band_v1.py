"""Full-model algebraic envelopes for unknown genotypes, not subset PRS.

Every unusable locus retains its published weight and all 0/1/2 possibilities.
A band is reported only if both exact envelope endpoints are in that band.
Never a clinical risk, a best-guess score, imputation, or midpoint prediction.
"""
from decimal import Decimal, localcontext
import math
import re

from experimental_weight_grade_v1 import band_exact_score
from pgs_exact_arithmetic_v1 import decimal_text
from score_band_policy_v2 import DEFAULT_POLICY


def full_model_envelope(loci, calls):
    if not loci: raise ValueError("full_nonempty_model_required")
    by_key = {c["key"]: c for c in calls}
    if len(by_key) != len(calls): raise ValueError("duplicate_calls")
    keys = {l["key"] for l in loci}
    if len(keys) != len(loci) or not set(by_key) <= keys: raise ValueError("duplicate_model_or_unbound_call")
    known, unknown = [], []
    for locus in loci:
        w = Decimal(locus["weight_text"])
        if not w.is_finite() or abs(w) > 100: raise ValueError("invalid_source_weight")
        if not re.fullmatch("[ACGT]+", locus["effect_allele"]): raise ValueError("unsupported_EA")
        call = by_key.get(locus["key"])
        if call is None or call.get("qc_pass") is not True:
            unknown.append(w); continue
        a = call.get("genotype_alleles", [])
        allowed = locus.get("allowed_alleles", list("ACGT"))
        if (len(a) != 2 or any(x not in allowed for x in a) or type(call.get("depth")) is not int or call["depth"] < 10
                or isinstance(call.get("gq"), bool) or not isinstance(call.get("gq"), (float,int))
                or not math.isfinite(call["gq"]) or not 20 <= call["gq"] <= 999):
            raise ValueError("false_qualified_call_contract")
        known.append((w, a.count(locus["effect_allele"])))
    with localcontext() as ctx:
        ctx.prec = 400 + len(str(len(loci)))
        lower = sum((2 * min(Decimal(l["weight_text"]), Decimal(0)) for l in loci), Decimal(0))
        upper = sum((2 * max(Decimal(l["weight_text"]), Decimal(0)) for l in loci), Decimal(0))
        actual_known = sum((w * n for w, n in known), Decimal(0))
        score_lower = actual_known + sum((2 * min(w, Decimal(0)) for w in unknown), Decimal(0))
        score_upper = actual_known + sum((2 * max(w, Decimal(0)) for w in unknown), Decimal(0))
        # Missing weights remain explicitly in the calculation, never dropped.
        assert lower <= score_lower <= score_upper <= upper
    result = {"full_model_locus_count": len(loci), "qualified_locus_count": len(known),
              "unknown_locus_count": len(unknown), "all_model_weights_retained": True,
              "unknown_genotypes_imputed": False, "exact_score_computed": not unknown,
              "weighted_score_interval_lower_exact": decimal_text(score_lower), "weighted_score_interval_upper_exact": decimal_text(score_upper),
              "interval_proven_experimental_band": None, "score_interval_index_lower": None, "score_interval_index_upper": None,
              "band_policy": DEFAULT_POLICY,
              "clinical_risk_fields_null": True, "clinical_validation_completed": False,
              "user_delivery_enabled": False, "tier": None, "risk_level": None, "absolute_risk": None, "current_diagnosis": None}
    if upper == lower: return {**result, "status": "zero_weight_interval"}
    a, lo = band_exact_score(decimal_text(score_lower), lower, upper)
    b, hi = band_exact_score(decimal_text(score_upper), lower, upper)
    result.update(score_interval_index_lower=lo, score_interval_index_upper=hi)
    if a == b: result.update(interval_proven_experimental_band=a, status="full_model_band_constant_over_unknown_genotypes")
    else: result["status"] = "unknown_genotypes_can_change_engineering_band"
    return result


def deidentified_envelope(result):
    return {k:v for k,v in result.items() if k not in {"weighted_score_interval_lower_exact", "weighted_score_interval_upper_exact"}}


def generic_envelope(model, calls):
    loci = [{"key": l["variant_id"], "effect_allele": l["effect_allele"], "weight_text": str(l["weight"]),
             "allowed_alleles": [l["reference_allele"], l["alternate_allele"]]} for l in model["loci"]]
    return full_model_envelope(loci, [{**c,"key":c["variant_id"]} for c in calls])


def native_envelope(model, calls):
    return full_model_envelope([{**l,"key": (l["chromosome"],l["position"])} for l in model["loci"]],
                               [{**c,"key":(c["chromosome"],c["position"])} for c in calls])
