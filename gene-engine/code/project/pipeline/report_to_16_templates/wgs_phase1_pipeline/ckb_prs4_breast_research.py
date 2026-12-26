"""Reproduce the CKB 2025 breast PRS4 raw score for research only.

This implementation consumes exact calls represented at the supplement's
coordinates and the pinned, breast-only 66-row extract. Ensembl cross-checks
confirm the GRCh37 coordinate and allele pairs for all 60 SNPs, and map those
SNPs to GRCh38. The six indels still require representation harmonization.
There is no liftover or indel normalization. No percentiles, absolute risk, or
report grades are calculated.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import csv
import hashlib
import math
import re
from typing import Any


SCORE_ID = "CKB_2025_BREAST_PRS4"
SCORE_FILE_SHA256 = "d081aea6d779be028e8370d539137d199018009a673e3378a57f596f616e9439"
SOURCE_PDF_SHA256 = "a1149ae189228718e1ad889452c89bfbb095917a6de0ca1eaa949edb5308331c"
EXPECTED_ROWS = 66
REQUIRED_COLUMNS = (
    "trait", "score_class", "rsid", "chromosome_grch37", "position_grch37",
    "effect_allele", "other_allele", "beta", "source_pmid",
)


class ResearchScoreInputError(ValueError):
    """The supplied score asset or genotype calls are not suitable to score."""


def _finite_number(value: Any, label: str, *, low: float, high: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ResearchScoreInputError(f"invalid {label}")
    result = float(value)
    if not math.isfinite(result) or not low <= result <= high:
        raise ResearchScoreInputError(f"invalid {label}")
    return result


def _read_score(score_bytes: bytes) -> dict[tuple[str, int], dict[str, Any]]:
    if not isinstance(score_bytes, bytes) or hashlib.sha256(score_bytes).hexdigest() != SCORE_FILE_SHA256:
        raise ResearchScoreInputError("pinned CKB PRS4 score-file digest mismatch")
    try:
        reader = csv.DictReader(score_bytes.decode("utf-8").splitlines(), delimiter="\t")
    except UnicodeError as error:
        raise ResearchScoreInputError("score file must be UTF-8 TSV") from error
    if tuple(reader.fieldnames or ()) != REQUIRED_COLUMNS:
        raise ResearchScoreInputError("unexpected CKB PRS4 score-file columns")

    loci: dict[tuple[str, int], dict[str, Any]] = {}
    rsids: set[str] = set()
    for row in reader:
        chrom, pos = row["chromosome_grch37"], row["position_grch37"]
        effect = row["effect_allele"].upper()
        other = row["other_allele"].upper()
        rsid = row["rsid"]
        if row["trait"] != "breast_cancer" or row["score_class"] != "PRS4":
            raise ResearchScoreInputError("non-breast or non-PRS4 row in score file")
        if row["source_pmid"] not in {"32139696", "34594039"}:
            raise ResearchScoreInputError("unexpected variant source in score file")
        if not chrom.isdecimal() or not 1 <= int(chrom) <= 22 or not pos.isdecimal() or int(pos) < 1:
            raise ResearchScoreInputError("invalid or non-autosomal GRCh37 coordinate")
        if not re.fullmatch(r"rs\d+", rsid) or rsid in rsids:
            raise ResearchScoreInputError("invalid or duplicate rsID")
        if effect == other or not all(re.fullmatch(r"[ACGT]+", allele) for allele in (effect, other)):
            raise ResearchScoreInputError("invalid effect/other allele")
        key = (chrom, int(pos))
        if key in loci:
            raise ResearchScoreInputError("duplicate score coordinate")
        try:
            beta = float(row["beta"])
        except ValueError as error:
            raise ResearchScoreInputError("invalid beta") from error
        loci[key] = {"rsid": rsid, "effect": effect, "other": other,
                     "beta": _finite_number(beta, "beta", low=-100, high=100)}
        rsids.add(rsid)
    if len(loci) != EXPECTED_ROWS:
        raise ResearchScoreInputError(f"expected exactly {EXPECTED_ROWS} breast PRS4 loci")
    return loci


def _score_calls(
    loci: Mapping[tuple[str, int], Mapping[str, Any]], calls: Sequence[Mapping[str, Any]],
    *, min_gq: float, min_depth: float,
) -> float:
    if not isinstance(calls, Sequence) or isinstance(calls, (str, bytes)):
        raise ResearchScoreInputError("missing genotype calls")
    indexed: dict[tuple[str, int], Mapping[str, Any]] = {}
    for call in calls:
        if not isinstance(call, Mapping):
            raise ResearchScoreInputError("invalid genotype call")
        chrom = str(call.get("chrom", "")).removeprefix("chr")
        pos = call.get("position")
        if not chrom.isdecimal() or isinstance(pos, bool) or not isinstance(pos, int):
            raise ResearchScoreInputError("invalid genotype coordinate")
        key = (chrom, pos)
        if key in indexed:
            raise ResearchScoreInputError(f"duplicate genotype call at {key}")
        indexed[key] = call
    if set(indexed) != set(loci):
        raise ResearchScoreInputError("missing or extra genotype calls")

    terms: list[float] = []
    for key, locus in loci.items():
        call = indexed[key]
        if call.get("qc_pass") is not True or call.get("filter") != "PASS":
            raise ResearchScoreInputError(f"unqualified genotype at {key}")
        if (_finite_number(call.get("gq"), "GQ", low=0, high=999) < min_gq
                or _finite_number(call.get("depth"), "depth", low=0, high=1_000_000) < min_depth):
            raise ResearchScoreInputError(f"insufficient genotype quality at {key}")
        ref = str(call.get("reference_allele", "")).upper()
        alt = str(call.get("alternate_allele", "")).upper()
        if ref == alt or {ref, alt} != {locus["effect"], locus["other"]}:
            raise ResearchScoreInputError(f"alleles disagree with exact score representation at {key}")
        alleles = call.get("genotype_alleles")
        if not isinstance(alleles, list) or len(alleles) != 2 or any(
            not isinstance(allele, str) or allele.upper() not in {ref, alt} for allele in alleles
        ):
            raise ResearchScoreInputError(f"invalid diploid genotype at {key}")
        dosage = sum(allele.upper() == locus["effect"] for allele in alleles)
        if "dosage" in call and call["dosage"] != dosage:
            raise ResearchScoreInputError(f"effect-allele dosage mismatch at {key}")
        terms.append(locus["beta"] * dosage)
    return math.fsum(terms)


def score_ckb_prs4_research(
    score_bytes: bytes,
    sample: Mapping[str, Any],
    *,
    min_gq: float,
    min_depth: float,
    qc_policy_reference: str,
) -> dict[str, Any]:
    """Return a raw beta-weighted score only after exact full-coverage QC.

    This function does not authenticate sample identity or the origin of calls.
    Coordinates/alleles must already match the source's GRCh37 representation.
    """
    if not isinstance(sample, Mapping) or not isinstance(sample.get("sample_id"), str) or not sample["sample_id"].strip():
        raise ResearchScoreInputError("missing sample_id")
    if sample.get("genome_build") != "GRCh37":
        raise ResearchScoreInputError("CKB PRS4 asset requires GRCh37 calls; no liftover is performed")
    if not isinstance(qc_policy_reference, str) or not qc_policy_reference.strip():
        raise ResearchScoreInputError("missing QC policy reference")
    threshold_gq = _finite_number(min_gq, "minimum GQ", low=1, high=999)
    threshold_depth = _finite_number(min_depth, "minimum depth", low=1, high=1_000_000)
    loci = _read_score(score_bytes)
    raw_score = _score_calls(loci, sample.get("calls"), min_gq=threshold_gq,
                             min_depth=threshold_depth)
    return {
        "scope": "research_raw_score_only_not_percentile_absolute_risk_or_report_grade",
        "sample_id": sample["sample_id"],
        "score_id": SCORE_ID,
        "score_file_sha256": SCORE_FILE_SHA256,
        "source_pdf_sha256": SOURCE_PDF_SHA256,
        "source_build_assumption": "GRCh37; 60 SNP coordinate/allele pairs confirmed, 6 indels pending representation harmonization",
        "locus_count": len(loci),
        "raw_weighted_score": raw_score,
        "qc_policy_reference": qc_policy_reference,
    }
