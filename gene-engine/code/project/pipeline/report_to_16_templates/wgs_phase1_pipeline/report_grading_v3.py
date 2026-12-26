"""Category-specific presentation and audit checks for genomic report evidence.

Annotations and variant counts are not personal risk estimates. This module
checks the shape of a computed assessment; it does not validate a model or
authorize release. The generator obtains assessments from the pinned V4 model
registry and genotype calculator, not a user-supplied final risk value.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping, Sequence
import math
from typing import Any


ALGORITHM_VERSION = "evidence-bounded-v4.0.0"

RISK_RESULT_TYPES = {"common_disease_risk"}
RISK_LABELS = {"low": "低风险", "medium": "中风险", "high": "高风险"}
ABSOLUTE_RISK_MODEL_KINDS = {"integrated_absolute_risk", "calibrated_genetic_absolute_risk"}


def classify_calibrated_risk(assessment: Mapping[str, Any], *, condition_id: str) -> dict[str, Any] | None:
    """Classify a computed *absolute* risk; never derive one from annotations.

    Numeric cutoffs are supplied by a condition-specific, documented policy.
    The point estimate and condition-specific cutoffs determine one tier.
    An optional uncertainty interval is validated for the audit trail, but
    never creates a second user-facing status or changes the tier.
    This checks a handoff contract, not the truth of external attestations.
    Callers must independently establish model approval and sample provenance.
    """
    required_text = (
        "model_id", "model_version", "outcome", "horizon", "population_label",
        "validation_reference", "calibration_reference", "baseline_reference",
        "threshold_reference", "model_kind",
        "reviewer_id", "reviewed_at",
    )
    if not isinstance(assessment, Mapping) or any(
        not isinstance(assessment.get(key), str) or not assessment[key].strip()
        for key in required_text
    ):
        return None
    if assessment.get("condition_id") != condition_id or not condition_id:
        return None
    if assessment.get("model_kind") not in ABSOLUTE_RISK_MODEL_KINDS:
        return None
    if any(assessment.get(key) is not True for key in (
        "input_qc_pass", "external_validation_pass", "population_applicability_confirmed",
        "calibration_pass", "independent_review_complete",
    )):
        return None
    policy = assessment.get("threshold_policy")
    if not isinstance(policy, Mapping) or any(
        policy.get(key) != assessment.get(key) for key in ("condition_id", "outcome", "horizon", "population_label")
    ):
        return None
    def probability(value: Any) -> float | None:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return None
        number = float(value)
        return number if math.isfinite(number) and 0 <= number <= 1 else None

    point = probability(assessment.get("absolute_risk"))
    baseline = probability(assessment.get("baseline_risk"))
    low_cutoff = probability(policy.get("low_upper_bound"))
    high_cutoff = probability(policy.get("high_lower_bound"))
    if any(value is None for value in (point, baseline, low_cutoff, high_cutoff)):
        return None
    if not 0 < low_cutoff < high_cutoff < 1:
        return None
    has_interval = "risk_ci_lower" in assessment or "risk_ci_upper" in assessment
    lower = probability(assessment.get("risk_ci_lower")) if has_interval else None
    upper = probability(assessment.get("risk_ci_upper")) if has_interval else None
    if has_interval and (
        lower is None or upper is None or not lower <= point <= upper
        or not isinstance(assessment.get("uncertainty_method"), str)
        or not assessment["uncertainty_method"].strip()
    ):
        return None
    tier = "low" if point < low_cutoff else "medium" if point < high_cutoff else "high"
    return {
        "tier": tier,
        "absolute_risk": point,
        "baseline_risk": baseline,
        **({"risk_ci_lower": lower, "risk_ci_upper": upper} if has_interval else {}),
        "low_upper_bound": low_cutoff,
        "high_lower_bound": high_cutoff,
        "model_id": assessment["model_id"],
        "model_version": assessment["model_version"],
        "model_kind": assessment["model_kind"],
        **({"uncertainty_method": assessment["uncertainty_method"]} if has_interval else {}),
        "condition_id": condition_id,
        "outcome": assessment["outcome"],
        "horizon": assessment["horizon"],
        "population_label": assessment["population_label"],
        "validation_reference": assessment["validation_reference"],
        "calibration_reference": assessment["calibration_reference"],
        "baseline_reference": assessment["baseline_reference"],
        "threshold_reference": assessment["threshold_reference"],
        "reviewer_id": assessment["reviewer_id"],
        "reviewed_at": assessment["reviewed_at"],
        "input_qc_pass": True,
        "external_validation_pass": True,
        "population_applicability_confirmed": True,
        "calibration_pass": True,
        "independent_review_complete": True,
        "threshold_policy": dict(policy),
        "approval_reference": assessment.get("approval_reference"),
        "calculation": assessment.get("calculation"),
    }

CLINVAR_P_LP = {"pathogenic", "likely_pathogenic"}
UNTRUSTED_MAPPING_FLAGS = {
    "numbered_gene_or_component_mismatch",
    "condition_concordance_too_low",
    "clinvar_condition_not_directly_concordant",
}
SIGNAL_LABELS = {
    "monogenic_disease": ("有疾病数据库注释，待技术与临床复核", "有疾病名对应的 ClinVar 注释记录，但尚不能确认这个样本存在可报告的致病变异。"),
    "common_disease_risk": ("有研究关联，个人风险未计算", "找到项目相关的 GWAS 研究关联线索，但未建立适用人群的个人风险模型。"),
    "trait_association": ("有特征研究关联，方向未判定", "找到项目相关的研究关联线索，但尚不能判断个人特征的方向或强弱。"),
    "preference_association": ("有偏好研究关联，偏好未判定", "找到饮食偏好研究关联线索，但不能据此判断个人喜好或食物安全性。"),
    "pharmacogenomics": ("有用药数据库线索，反应未判读", "找到项目相关的药物数据库线索，但尚未完成等位基因型、功能表型及指南对应。"),
    "research_association": ("有研究关联，未形成个人结论", "找到项目相关的研究关联线索，但它不是经验证的个人预测结果。"),
}


def screen_evidence_signals(cards: Sequence[Mapping[str, Any]]) -> dict[str, int]:
    """Screen item-linked records for review priorities, never clinical findings."""
    signals: Counter[str] = Counter()
    for card in cards:
        evaluation = card.get("evaluation") or {}
        if not isinstance(evaluation, Mapping):
            continue
        if evaluation.get("mapping_method") != "deterministic_lexical":
            continue
        flags = evaluation.get("quality_flags") or []
        if any(flag in UNTRUSTED_MAPPING_FLAGS for flag in flags):
            continue
        try:
            concordance = float(evaluation.get("clinvar_condition_concordance_score") or 0)
            item_concordance = float(evaluation.get("condition_concordance_score") or 0)
            drug_concordance = float(evaluation.get("pharmgkb_condition_concordance_score") or 0)
            dosage = int(evaluation.get("alt_dosage") or 0)
        except (TypeError, ValueError):
            continue
        clinvar = card.get("clinvar") or {}
        significance = str(clinvar.get("significance") or "").strip().lower()
        if significance in CLINVAR_P_LP and concordance >= 0.72 and dosage > 0:
            signals["condition_matched_clinvar_annotation"] += 1
        if item_concordance >= 0.72 and dosage > 0 and evaluation.get("qualified_gwas_associations"):
            signals["gwas_association_annotation"] += 1
        if drug_concordance >= 0.72 and evaluation.get("decision") == "pharmacogenomic_context_only":
            signals["pharmacogenomic_database_annotation"] += 1
    return dict(signals)

RESULT_TYPES = {
    "遗传性疾病": "monogenic_disease",
    "健康风险": "common_disease_risk",
    "遗传倾向": "trait_association",
    "皮肤特性": "trait_association",
    "营养代谢": "trait_association",
    "体检分析助手": "measurement_context",
    "感染抗性": "infection_susceptibility",
    "运动基因": "trait_association",
    "药物指南": "pharmacogenomics",
    "全基因组WGS": "research_association",
    "暴露风险": "exposure_interaction",
    "饮食偏好": "preference_association",
    "研究项目": "research_association",
    "心理特质": "trait_association",
    "遗传特征": "trait_association",
    "生活指导": "lifestyle_context",
    "祖源分析": "ancestry",
}

UNREVIEWED_RESULT = {
    "monogenic_disease": (
        "monogenic_not_interpreted", "遗传病未完成临床判读",
        "相关基因区域或数据库注释不能单独证明存在致病变异。",
        "需核对变异致病性、基因与疾病对应关系、遗传方式及测序质量。",
    ),
    "common_disease_risk": (
        "risk_not_estimated", "个人风险未计算",
        "当前没有经过适用人群验证和校准的个人疾病风险模型。",
        "区域变异数量和单个研究关联位点不能换算为个人发病概率。",
    ),
    "infection_susceptibility": (
        "susceptibility_not_estimated", "感染易感性未评估",
        "当前关联注释不足以判断个人感染或重症概率。",
        "感染结局还取决于病原体、暴露、免疫状态和临床情况。",
    ),
    "exposure_interaction": (
        "exposure_not_assessed", "暴露影响未评估",
        "没有同时验证真实暴露与基因交互作用，不能据此判断暴露风险。",
        "基因区域重叠不是实际暴露记录。",
    ),
    "pharmacogenomics": (
        "drug_response_not_interpreted", "用药反应未判读",
        "数据库中的药物关联位点数量不能推导剂量或不良反应等级。",
        "需要完整等位基因型、功能表型及适用的用药指南。",
    ),
    "trait_association": (
        "trait_direction_not_estimated", "特征方向未判定",
        "现有注释只能作为研究关联背景，不能判断个人特征的方向或强弱。",
        "需要确定效应等位基因、效应方向与适用人群。",
    ),
    "preference_association": (
        "preference_not_estimated", "饮食偏好未判定",
        "当前关联记录不能证明个人喜欢、应避免或不能食用某种食物。",
        "饮食偏好不是食物安全性、过敏或疾病风险。",
    ),
    "measurement_context": (
        "measurement_not_assessed", "体检指标未评估",
        "基因关联不能代替实际体检或化验结果。",
        "具体指标以本人的检测值和临床解释为准。",
    ),
    "research_association": (
        "research_context_only", "仅有研究关联线索",
        "本项保留研究关联背景，不形成个人疾病风险或临床结论。",
        "关联位点不等于已经验证的个人预测模型。",
    ),
    "lifestyle_context": (
        "lifestyle_context_only", "仅供生活方式参考",
        "当前数据不足以产生个人医学等级或具体生活方式处方。",
        "建议结合个人实际情况，而非仅按基因关联调整行为。",
    ),
    "ancestry": (
        "ancestry_not_computed", "祖源未计算",
        "缺少经过验证的祖源参考数据与推断结果。",
        "疾病相关位点不能代替祖源推断。",
    ),
}


def _reviewed_finding(record: Mapping[str, Any], result_type: str) -> bool:
    """Accept only an explicit, independently reviewed clinical finding.

    This is a handoff contract, not an automatic ACMG/AMP classifier. Missing
    or ambiguous fields fail closed; region counts and ClinVar text are ignored.
    """
    return (
        result_type == "monogenic_disease"
        and all(
            isinstance(record.get(key), str) and bool(record[key].strip())
            for key in ("variant_id", "gene", "condition_id", "curation_source", "source_version", "reviewer_id", "reviewed_at")
        )
        and record.get("finding_type") in {"disease_related", "carrier"}
        and record.get("classification") in {"pathogenic", "likely_pathogenic"}
        and record.get("disease_match_confirmed") is True
        and record.get("gene_disease_validity_confirmed") is True
        and record.get("call_quality_pass") is True
        and record.get("inheritance_consistent") is True
        and record.get("clinical_review_complete") is True
        and record.get("confirmation_status") == "confirmed"
    )


def grade_report_item(
    template_name: str,
    *,
    observed_record_count: int = 0,
    evidence_cards: Sequence[Mapping[str, Any]] = (),
    reviewed_findings: Sequence[Mapping[str, Any]] = (),
    condition_id: str = "",
    risk_assessment: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Return category semantics; only a validated model handoff may give risk tiers."""
    if template_name not in RESULT_TYPES:
        raise ValueError(f"Unsupported report category: {template_name}")
    result_type = RESULT_TYPES[template_name]
    signal_counts = screen_evidence_signals(evidence_cards)
    applicable_signal = (
        "condition_matched_clinvar_annotation" if result_type == "monogenic_disease"
        else "pharmacogenomic_database_annotation" if result_type == "pharmacogenomics"
        else "gwas_association_annotation" if result_type in {
            "common_disease_risk", "trait_association", "preference_association", "research_association",
        }
        else None
    )
    has_applicable_signal = bool(applicable_signal and signal_counts.get(applicable_signal))
    record_count = max(0, int(observed_record_count), len(evidence_cards))
    confirmed = [row for row in reviewed_findings if isinstance(row, Mapping) and _reviewed_finding(row, result_type)]
    calibrated = (
        classify_calibrated_risk(risk_assessment, condition_id=condition_id)
        if result_type in RISK_RESULT_TYPES and risk_assessment else None
    )
    if calibrated:
        tier = calibrated["tier"]
        status = f"calibrated_{tier}_risk"
        level = RISK_LABELS[tier]
        reason = (
            f"该模型预计{calibrated['horizon']}内{calibrated['outcome']}的风险约为"
            f"{calibrated['absolute_risk']:.1%}，按该疾病的分级标准属于{level}。"
        )
        boundary = "这是风险预测，不是疾病诊断。"
        action = "请由专业人员结合模型来源、家族史及临床资料解释。"
        evidence_signal = "calibrated_model_handoff"
    elif confirmed:
        carrier_only = all(row["finding_type"] == "carrier" for row in confirmed)
        status = "reviewed_carrier_finding" if carrier_only else "reviewed_monogenic_finding"
        level = "发现经复核的携带者结果" if carrier_only else "发现经复核的遗传变异"
        reason = "存在独立复核且满足疾病对应、遗传方式和技术质控条件的致病或可能致病变异。"
        boundary = "该发现仍需结合临床表型、家族史及专业遗传咨询；不自动等于发病概率。"
        action = "请由遗传专科结合临床资料解释该发现。"
        evidence_signal = "independently_reviewed_finding"
    else:
        status, level, reason, boundary = UNREVIEWED_RESULT[result_type]
        evidence_signal = "item_linked_background" if record_count else "no_item_linked_record"
        if has_applicable_signal:
            level, reason = SIGNAL_LABELS[result_type]
            evidence_signal = applicable_signal
        if risk_assessment is not None and result_type in RISK_RESULT_TYPES:
            level = "个人风险暂不能分级"
            reason = "提交的模型结果未通过项目、质控、外部验证、校准、分级边界或不确定区间检查。"
            evidence_signal = "risk_model_handoff_rejected"
        action = "如需用于医疗决策，请进行相应的专业检测与判读。" if result_type in {
            "monogenic_disease", "common_disease_risk", "infection_susceptibility", "pharmacogenomics"
        } else "本项目前不支持仅凭遗传关联作个人决策。"
    return {
        "algorithm_version": ALGORITHM_VERSION,
        "result_type": result_type,
        "finding_status": status,
        "display_level": level,
        "evidence_status": "model_handoff_attested_review_only" if calibrated else "independently_reviewed" if confirmed else (
            "model_handoff_requires_review" if evidence_signal == "risk_model_handoff_rejected" else
            "database_signal_requires_validation" if has_applicable_signal else
            "database_context_only" if record_count > 0 else "not_established"
        ),
        "evidence_signal": evidence_signal,
        "signal_counts": signal_counts,
        "observed_record_count": record_count,
        "reviewed_finding_count": len(confirmed),
        "personal_risk_estimated": bool(calibrated),
        "risk_assessment": calibrated,
        "reason": reason,
        "boundary": boundary,
        "recommendation": action,
    }
