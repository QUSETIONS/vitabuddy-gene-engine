"""Independent full-source Decimal and rendered-file check; no patient export."""
from __future__ import annotations
import argparse
import csv
from decimal import Decimal
import gzip
import json
from pathlib import Path
from extend_single_sample_models_v1 import verify_preserved_results
from single_sample_all_templates_v1 import build_item_catalog,resolve,sha,build_single_sample_report
from run_research_scores_v1 import _atomic_write


def verify(args):
    root=args.prepared_run;final=root/"finalized";reports=final/"all_16_reports"
    registry=json.loads((final/"item_registry.public.json").read_text())
    round_data=json.loads((final/"round.private.json").read_text())
    old=json.loads((args.base_run/"genetic_round/round.private.json").read_text())
    preserved=verify_preserved_results(old,round_data,args.sample_alias)
    prepared=json.loads((root/"inputs/PGS019954/sample.calls.json").read_text())["pgs019954"]
    calls={r["variant_id"]:r for r in prepared["calls"]}
    crosswalk=json.loads((root/"models/PGS019954/coordinate.crosswalk.json").read_text())
    mappings={r["rsID"]:r for r in crosswalk["entries"]}
    with gzip.open(args.source_score,"rt") as stream:
        header=next(line for line in stream if not line.startswith("#"))
        rows=list(csv.DictReader(stream,fieldnames=header.strip().split("\t"),delimiter="\t"))
    assert len(rows)==12
    exact=Decimal(0)
    for source in rows:
        m=mappings[source["rsID"]]
        identity=f"{m['chrom']}:{m['position']}:{m['reference']}:{m['alternate']}"
        call=calls[identity];assert call["qc_pass"] is True
        assert source["effect_allele"]==m["effect_allele"] and source["effect_weight"]==m["source_weight_text"]
        exact+=Decimal(source["effect_weight"])*call["genotype_alleles"].count(source["effect_allele"])
    row=next(r for r in round_data["results"] if r["result"]["condition_id"]=="gastric_cancer")
    assert Decimal(row["result"]["score"]["raw_score_exact_decimal"])==exact
    templates={p.name:p.read_bytes() for p in (root/"current_templates").glob("*.json")}
    catalog=build_item_catalog(templates)
    manifest=json.loads((reports/"manifest.private.json").read_text())
    documents={p.name:json.loads(p.read_text()) for p in reports.glob("*.json") if p.name in templates}
    scores=grades=legacy=0
    for item in catalog["items"]:
        node=resolve(documents[item["template_name"]+".json"],item["path"])
        a=node["assessment"];assert a["item_id"]==item["item_id"] and a["semantic"]==item["semantic"]
        assert a["risk"] is None and a["absolute_risk"] is None and a["allow_user_delivery"] is False
        assert a["background_status"]=="deferred_by_request" and a["background_used_in_score"] is False
        legacy+=node["level"] is not None;scores+=a["score"] is not None;grades+=a["level"] is not None
    assert legacy==0
    expected,_,technical=build_single_sample_report(templates,registry,round_data,args.sample_alias)
    for name in templates:
        path=reports/name
        assert documents[name]==expected[name]
        assert sha(templates[name])==manifest["source_template_hashes"][name]
        assert sha(path.read_bytes())==manifest["output_hashes"][name]
        assert path.stat().st_mode & 0o777==0o600
    assert scores==technical["scored_item_count"] and grades==technical["graded_item_count"]
    receipt={"passed":True,"source_score_full_Decimal_sum_verified":True,"existing_results_preserved":preserved,
        "template_hashes_and_second_render_verified":len(templates),"leaf_items_verified":len(catalog["items"]),
        "registered_health_models":sum("binding" in r for r in registry["items"]),
        "executed_health_models":len(round_data["results"]),"scored_item_count":scores,"graded_item_count":grades,
        "legacy_levels_remaining":legacy,"patient_values_included":False,"allow_user_delivery":False}
    _atomic_write(final/"independent.verification.public.json",receipt);print(json.dumps(receipt),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("base-run","prepared-run","source-score"):parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--sample-alias",required=True)
    verify(parser.parse_args())


if __name__=="__main__":main()
