"""Execute new bands on real published weights and synthetic test genotypes only."""
import argparse
from collections import Counter
import copy
from decimal import Decimal, localcontext
import hashlib
import json
from pathlib import Path

from build_research_tiering_demo_v1 import synthetic_sample
from experimental_weight_grade_v1 import grade_weights_only, SCHEMA, SCOPE
from run_research_scores_v1 import _atomic_write


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workspace", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    if args.output.exists() and (not args.output.is_dir() or any(args.output.iterdir())):
        raise ValueError("output_must_be_new_or_empty")
    root = args.workspace / "deliverables"
    bindings = json.loads((root / "疾病模型实际接入_20261005/model_bindings.public.json").read_text())
    files = [root / "肺癌坐标映射修复_20261004/公开模型_v2/model.json",
        root / "其他疾病研究算分_20261001/公开模型/PGS005160/model.json",
        root / "其他疾病研究算分_20261001/公开模型/PGS004863/model.json",
        root / "通用疾病研究算分_20261001/坐标协调资产/model.json"]
    files += sorted((root / "疾病模型实际接入_20261005/admission").glob("*/model.json"))
    results, models = [], []
    for path in files:
        raw = path.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        spec = json.loads(raw)
        summary_path = path.parent / "asset.summary.json"
        if summary_path.exists():
            summary = json.loads(summary_path.read_text())
        elif spec["condition_id"] == "breast_cancer":
            # The older breast asset uses the separately pinned public binding.
            summary = {"model_sha256": bindings["breast_cancer"]["model_file_sha256"], "full_model_loci": 111}
        else:
            raise ValueError("source_model_has_no_pinned_asset_summary")
        if summary.get("model_sha256") != digest:
            raise ValueError("source_model_hash_does_not_match_pinned_asset")
        if len(spec["loci"]) != summary["full_model_loci"]:
            raise ValueError("source_model_count_does_not_match_pinned_asset")
        targets = [synthetic_sample(spec, 1, extreme="low"), synthetic_sample(spec, 2),
                   synthetic_sample(spec, 3, extreme="high")]
        # All one-copy calls make the exact algebraic midpoint, not an average
        # population genotype, and not evidence that most people grade medium.
        for locus, call in zip(spec["loci"], targets[1]["calls"]):
            other = locus["alternate_allele"] if locus["effect_allele"] == locus["reference_allele"] else locus["reference_allele"]
            call["genotype_alleles"] = [locus["effect_allele"], other]
        targets[1]["callset_sha256"] = hashlib.sha256(json.dumps(targets[1]["calls"], sort_keys=True).encode()).hexdigest()
        missing = copy.deepcopy(targets[1]); missing["calls"].pop()
        missing["callset_sha256"] = hashlib.sha256(json.dumps(missing["calls"], sort_keys=True).encode()).hexdigest()
        targets.append(missing)
        for target, expected in zip(targets, ("low", "medium", "high", None)):
            result = grade_weights_only(spec, target)
            if result["experimental_weight_grade"] != expected:
                raise ValueError("synthetic_expected_band_failed")
            if result["raw_score_exact_decimal"] is not None:
                by_id = {c["variant_id"]: c for c in target["calls"]}
                with localcontext() as ctx:
                    ctx.prec = 400
                    independent = sum((Decimal(str(l["weight"])) * by_id[l["variant_id"]]["genotype_alleles"].count(l["effect_allele"]) for l in spec["loci"]), Decimal(0))
                if independent != Decimal(result["raw_score_exact_decimal"]):
                    raise ValueError("independent_decimal_sum_failed")
            results.append(result)
        models.append({"condition_id": spec["condition_id"], "model_id": spec["model_id"],
            "locus_count": len(spec["loci"]), "path": str(path), "sha256": digest,
            "weights_changed": False, "independent_sum_checked": True})
    args.output.mkdir(parents=True, exist_ok=True)
    _atomic_write(args.output / "合成基因型_权重分级结果.json", {"schema_version": SCHEMA, "scope": SCOPE, "results": results})
    acceptance = {"scope": SCOPE, "models": models, "model_count": len(models), "case_count": len(results),
        "experimental_grade_counts": dict(Counter(r["experimental_weight_grade"] for r in results if r["experimental_weight_grade"])),
        "not_computed_count": sum(r["experimental_weight_grade"] is None for r in results),
        "published_weights_are_real": True, "all_genotypes_are_synthetic": True,
        "reference_population_simulated": False, "real_person_genotypes_read": False,
        "personal_risk_tiers_generated": False, "production_changed": False}
    _atomic_write(args.output / "工程验收.json", acceptance)
    print(json.dumps({k:v for k,v in acceptance.items() if k != "models"}, ensure_ascii=False))


if __name__ == "__main__":
    main()
