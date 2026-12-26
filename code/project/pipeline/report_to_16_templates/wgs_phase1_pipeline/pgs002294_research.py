"""Reproduce the raw PRS111 sum for research; no absolute risk or report tier.

The PGS Catalog labels its weight type NR, but the Yang et al. 2022 supplement
defines PRS as the sum of allele dosage times the supplied weight. Negative
weights can equivalently be expressed as positive contributions from the
opposite allele; this shifts every diploid score by the same constant. Neither
convention is a calibrated personal-risk model.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import csv
import gzip
import hashlib
import math
import re
from typing import Any


SCORE_ID = "PGS002294"
SCORE_SHA256 = "fb644977fb43c7d014da21f989703c4c983b237dafb7202ea995f0ed023d6e28"


class ResearchScoreInputError(ValueError):
    """Cannot reproduce the raw score from the supplied, reviewed inputs."""


def _number(value: Any, label: str, *, low: float, high: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ResearchScoreInputError(f"invalid {label}")
    result = float(value)
    if not math.isfinite(result) or not low <= result <= high:
        raise ResearchScoreInputError(f"invalid {label}")
    return result


def _parse_catalog_score(score_bytes: bytes) -> dict[tuple[str, int], dict[str, Any]]:
    if not isinstance(score_bytes, bytes) or hashlib.sha256(score_bytes).hexdigest() != SCORE_SHA256:
        raise ResearchScoreInputError("PGS002294 scoring file digest mismatch")
    try:
        source = gzip.decompress(score_bytes).decode("utf-8")
    except (OSError, UnicodeError) as error:
        raise ResearchScoreInputError("invalid scoring file") from error
    headers = {line for line in source.splitlines() if line.startswith("#")}
    if not {"#pgs_id=PGS002294", "#variants_number=111", "#HmPOS_build=GRCh38"}.issubset(headers):
        raise ResearchScoreInputError("unexpected score identity, count, or genome build")
    data_lines = (line for line in source.splitlines() if line and not line.startswith("#"))
    reader = csv.DictReader(data_lines, delimiter="\t")
    required = {"hm_chr", "hm_pos", "effect_allele", "other_allele",
                "effect_weight", "allelefrequency_effect"}
    if not required.issubset(reader.fieldnames or []):
        raise ResearchScoreInputError("missing scoring columns")
    loci: dict[tuple[str, int], dict[str, Any]] = {}
    for row in reader:
        chrom = (row["hm_chr"] or "").removeprefix("chr")
        position = row["hm_pos"] or ""
        effect = (row["effect_allele"] or "").upper()
        other = (row["other_allele"] or "").upper()
        if not chrom.isdecimal() or not 1 <= int(chrom) <= 22 or not position.isdecimal():
            raise ResearchScoreInputError("unmapped or non-autosomal score locus")
        if effect == other or not all(re.fullmatch(r"[ACGT]+", allele) for allele in (effect, other)):
            raise ResearchScoreInputError("ambiguous score allele")
        key = (chrom, int(position))
        if key in loci:
            raise ResearchScoreInputError("duplicate score coordinate")
        weight_text = row["effect_weight"] or ""
        try:
            weight = float(weight_text)
        except ValueError as error:
            raise ResearchScoreInputError("invalid effect weight") from error
        try:
            frequency = float(row["allelefrequency_effect"] or "")
        except ValueError as error:
            raise ResearchScoreInputError("invalid effect allele frequency") from error
        loci[key] = {"effect": effect, "other": other,
                     "weight": _number(weight, "effect weight", low=-100, high=100),
                     "frequency": _number(frequency, "effect allele frequency", low=0, high=1)}
    if len(loci) != 111:
        raise ResearchScoreInputError("expected exactly 111 mapped score loci")
    return loci


def _score_complete_calls(
    loci: Mapping[tuple[str, int], Mapping[str, Any]], calls: Sequence[Mapping[str, Any]],
    *, min_gq: float, min_depth: float,
) -> float:
    """Strict raw weighted sum; synthetic tests may supply a smaller locus map."""
    if not isinstance(calls, Sequence) or isinstance(calls, (str, bytes)):
        raise ResearchScoreInputError("missing genotype calls")
    index: dict[tuple[str, int], Mapping[str, Any]] = {}
    for call in calls:
        if not isinstance(call, Mapping):
            raise ResearchScoreInputError("invalid genotype call")
        chrom = str(call.get("chrom", "")).removeprefix("chr")
        pos = call.get("position")
        if not chrom.isdecimal() or isinstance(pos, bool) or not isinstance(pos, int):
            raise ResearchScoreInputError("invalid genotype coordinate")
        key = (chrom, pos)
        if key in index:
            raise ResearchScoreInputError(f"duplicate genotype call at {key}")
        index[key] = call
    if set(index) != set(loci):
        raise ResearchScoreInputError("missing or extra genotype calls")
    terms: list[float] = []
    for key, locus in loci.items():
        call = index[key]
        if call.get("qc_pass") is not True or call.get("filter") != "PASS":
            raise ResearchScoreInputError(f"unqualified genotype at {key}")
        if (_number(call.get("gq"), "genotype quality", low=0, high=999) < min_gq
                or _number(call.get("depth"), "depth", low=0, high=1000000) < min_depth):
            raise ResearchScoreInputError(f"insufficient genotype quality at {key}")
        ref = str(call.get("reference_allele", "")).upper()
        alt = str(call.get("alternate_allele", "")).upper()
        if {ref, alt} != {locus["effect"], locus["other"]} or ref == alt:
            raise ResearchScoreInputError(f"score and call alleles disagree at {key}")
        alleles = call.get("genotype_alleles")
        if not isinstance(alleles, list) or len(alleles) != 2 or any(
            not isinstance(allele, str) or allele.upper() not in {ref, alt} for allele in alleles
        ):
            raise ResearchScoreInputError(f"invalid diploid genotype at {key}")
        dosage = sum(allele.upper() == locus["effect"] for allele in alleles)
        if "dosage" in call and call["dosage"] != dosage:
            raise ResearchScoreInputError(f"effect-allele dosage mismatch at {key}")
        terms.append(locus["weight"] * dosage)
    return math.fsum(terms)


def _recoding_offset(loci: Mapping[tuple[str, int], Mapping[str, Any]]) -> float:
    """Signed sum + offset = positive-weight risk-allele sum for diploids."""
    return math.fsum(-2 * locus["weight"] for locus in loci.values() if locus["weight"] < 0)


def reference_moment_check(score_bytes: bytes) -> dict[str, float | str]:
    """Theoretical score moments, not an observed Chinese reference cohort.

    Assumes Hardy-Weinberg genotype frequencies and independent loci. The
    training-set EAFs need not represent current target users. This is only a
    way to check the score's numerical convention against a published scale.
    """
    loci = _parse_catalog_score(score_bytes)
    signed_mean = math.fsum(
        2 * locus["frequency"] * locus["weight"] for locus in loci.values()
    )
    variance = math.fsum(
        2 * locus["frequency"] * (1 - locus["frequency"]) * locus["weight"] ** 2
        for locus in loci.values()
    )
    offset = _recoding_offset(loci)
    return {
        "scope": "theoretical_scale_check_not_reference_percentiles",
        "signed_score_mean": signed_mean,
        "risk_allele_recoded_mean": signed_mean + offset,
        "independent_locus_standard_deviation": math.sqrt(variance),
        "recoding_offset": offset,
    }


def score_pgs002294_research(
    score_bytes: bytes, sample: Mapping[str, Any], *, min_gq: float,
    min_depth: float, qc_policy_reference: str,
) -> dict[str, Any]:
    """Score only complete reviewed calls against the pinned GRCh38 file.

    Callset provenance and the QC policy still require independent review;
    this function does not authenticate that JSON calls came from a BAM/VCF.
    """
    if not isinstance(sample, Mapping) or not isinstance(sample.get("sample_id"), str) or not sample["sample_id"].strip():
        raise ResearchScoreInputError("missing sample_id")
    if sample.get("genome_build") != "GRCh38":
        raise ResearchScoreInputError("sample and score genome builds differ")
    if not isinstance(qc_policy_reference, str) or not qc_policy_reference.strip():
        raise ResearchScoreInputError("missing QC policy reference")
    minimum_gq = _number(min_gq, "minimum GQ", low=1, high=999)
    minimum_depth = _number(min_depth, "minimum depth", low=1, high=1000000)
    loci = _parse_catalog_score(score_bytes)
    raw_score = _score_complete_calls(loci, sample.get("calls"),
                                      min_gq=minimum_gq, min_depth=minimum_depth)
    return {
        "scope": "research_raw_score_only_not_absolute_risk_or_report_grade",
        "sample_id": sample["sample_id"], "score_id": SCORE_ID,
        "score_file_sha256": SCORE_SHA256, "locus_count": len(loci),
        "raw_weighted_score": raw_score,
        "risk_allele_recoded_score": raw_score + _recoding_offset(loci),
        "qc_policy_reference": qc_policy_reference,
    }
