"""Build public item inventory and explicit model targets from current templates."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path

from single_sample_all_templates_v1 import build_item_catalog, build_item_registry


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--templates-directory",required=True,type=Path)
    parser.add_argument("--model-bindings",required=True,type=Path)
    parser.add_argument("--output-directory",required=True,type=Path)
    args=parser.parse_args(argv)
    templates={p.name:p.read_bytes() for p in args.templates_directory.glob("*.json")}
    catalog=build_item_catalog(templates)
    registry=build_item_registry(catalog,json.loads(args.model_bindings.read_text()))
    args.output_directory.mkdir(parents=True,exist_ok=False)
    (args.output_directory/"item_registry.public.json").write_text(json.dumps(registry,ensure_ascii=False,indent=2))
    (args.output_directory/"item_catalog.public.json").write_text(json.dumps(catalog,ensure_ascii=False,indent=2))
    with (args.output_directory/"项目算法接入清单.csv").open("w",encoding="utf-8-sig",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["模板","项目名称","项目唯一标识","项目含义","算法接入状态","模型条件","模型文件SHA256"])
        for item in registry["items"]:
            writer.writerow([item["template_name"],item["name_cn"],item["item_id"],item["semantic"],
                item["readiness"],item.get("binding",{}).get("condition_id",""),
                item.get("binding",{}).get("model_file_sha256","")])
    summary={k:catalog[k] for k in ["template_count","item_count","template_item_counts"]}
    summary.update(schema_version="all-template-public-coverage-v1",
        model_adapter_counts=dict(Counter(i["adapter_id"] for i in registry["items"])),
        patient_data_included=False,legacy_scores_or_labels_used=False)
    (args.output_directory/"catalog.technical.summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2))
    print(json.dumps(summary,ensure_ascii=False))


if __name__=="__main__":
    main()
