"""Exact decimal representation of fixed coefficients; no weight re-estimation.

Use only after the caller has validated the model and coordinated genotypes.
Floats are interpreted by their stored decimal strings, not rounded for display.
"""
from collections.abc import Mapping
from decimal import Decimal, InvalidOperation, localcontext
import math
import re

EXACT_METHOD = "exact_fixed_weight_decimal_sum_v1"


def decimal_text(value):
    if not value.is_finite():
        raise ValueError("nonfinite_exact_score")
    if value == 0:
        return "0"
    result = format(value, "f")
    return result.rstrip("0").rstrip(".") if "." in result else result


def parse_exact_score(value):
    if not isinstance(value, str) or not value or len(value) > 700 or not re.fullmatch(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?", value):
        raise ValueError("invalid_exact_score_string")
    try:
        number = Decimal(value)
    except InvalidOperation as error:
        raise ValueError("invalid_exact_score_string") from error
    if not number.is_finite() or decimal_text(number) != value:
        raise ValueError("noncanonical_exact_score_string")
    return number


def exact_additive_score(spec, dosages):
    loci = spec["loci"]
    if not isinstance(dosages, Mapping) or set(dosages) != {locus["variant_id"] for locus in loci}:
        raise ValueError("exact_dosage_set_incomplete_or_extra")
    if len(loci) != len(dosages):
        raise ValueError("duplicate_exact_model_locus")
    with localcontext() as context:
        # Float coefficients span at most ~326 decimal places. Include carries
        # from the number of loci, preserving small terms through cancellation.
        context.prec = 350 + len(str(len(loci)))
        total = Decimal(0)
        for locus in loci:
            dosage = dosages[locus["variant_id"]]
            weight = locus["weight"]
            if type(dosage) is not int or dosage not in (0, 1, 2):
                raise ValueError("exact_dosage_not_diploid_integer")
            if isinstance(weight, bool) or not isinstance(weight, (int, float)) or not math.isfinite(weight):
                raise ValueError("invalid_exact_weight")
            total += Decimal(str(weight)) * dosage
        return decimal_text(total)
