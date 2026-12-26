#!/usr/bin/env python3
"""Import the canonical 16-report output.zip into the redesigned report schema.

The archive remains the source of truth. The importer adds only compatibility
aliases needed by the existing API/frontend and keeps the complete original
item under ``sourceItem`` for lossless auditing.
"""

from __future__ import annotations

import argparse
import copy
import json
import subprocess
import sys
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, TextIO


LEVEL_MAP = {
    "elevated_genetic_evidence": "高风险",
    "moderate_genetic_evidence": "中风险",
    "supportive_gene_level_evidence_only": "低风险",
}


def sql_quote(value: Any) -> str:
    if value is None:
        return "NULL"
    text = str(value).replace("\\", "\\\\").replace("'", "''").replace("\x00", "")
    return f"'{text}'"


def json_sql(value: Any) -> str:
    return sql_quote(json.dumps(value, ensure_ascii=False, separators=(",", ":")))


def camel_variant(row: dict[str, Any]) -> dict[str, Any]:
    result = copy.deepcopy(row)
    result.update(
        {
            "variantId": row.get("variant_id"),
            "evidenceType": row.get("evidence_type"),
            "evidenceRole": row.get("evidence_role"),
            "causalityLevel": row.get("causality_level"),
            "sourceChain": [
                {
                    **copy.deepcopy(source),
                    "sourceDb": source.get("source_db"),
                    "matchedTerms": source.get("matched_terms") or [],
                    "matchedRsid": source.get("matched_rsid"),
                }
                for source in (row.get("source_chain") or [])
            ],
            "whyItMatters": row.get("why_it_matters"),
        }
    )
    return result


def camel_traceability(value: Any) -> dict[str, Any]:
    source = value if isinstance(value, dict) else {}
    return {
        **copy.deepcopy(source),
        "knowledgeBaseJson": source.get("knowledge_base_json"),
        "sourceDbs": source.get("source_dbs") or [],
        "keyEvidenceVariantCount": source.get("key_evidence_variant_count") or 0,
        "keyVariantsPreview": [
            camel_variant(row)
            for row in (source.get("key_variants_preview") or [])
            if isinstance(row, dict)
        ],
    }


def camel_validation(value: Any) -> dict[str, Any]:
    source = value if isinstance(value, dict) else {}
    return {
        **copy.deepcopy(source),
        "verdictReason": source.get("verdict_reason"),
        "manualReviewFlags": source.get("manual_review_flags") or [],
    }


def load_templates(archive: Path) -> list[dict[str, Any]]:
    with zipfile.ZipFile(archive) as zf:
        names = sorted(
            name
            for name in zf.namelist()
            if "/filled_templates/" in name and name.endswith(".json")
        )
        templates = [json.loads(zf.read(name)) for name in names]
        compatibility_manifests = []
        for name in zf.namelist():
            if name.rsplit("/", 1)[-1] != "generation_manifest.json":
                continue
            payload = json.loads(zf.read(name))
            if (
                payload.get("level_policy") == "evidence_bounded_v3"
                or payload.get("level_policy") == "omim_region_burden"
                or str(payload.get("exporter_version") or "").startswith("legacy-output-compat-")
                or payload.get("not_for_upload") is True
                or (payload.get("quality_gate") or {}).get("publishable") is False
            ):
                raise ValueError("review-only or unpublishable report archive cannot be imported")
            if str(payload.get("exporter_version") or "").startswith("legacy-output-compat-"):
                compatibility_manifests.append(payload)
    if len(templates) != 16:
        raise ValueError(f"expected 16 filled-template JSON files, found {len(templates)}")
    reject_legacy_evidence_grades(templates)
    total_items = sum(len(row.get("items") or []) for row in templates)
    if total_items != 9745:
        matching_manifest = next(
            (
                manifest
                for manifest in compatibility_manifests
                if int(manifest.get("published_item_count") or -1) == total_items
                and (manifest.get("quality_gate") or {}).get("publishable") is True
                and int((manifest.get("quality_gate") or {}).get("error_count") or 0) == 0
            ),
            None,
        )
        if matching_manifest is None:
            raise ValueError(
                "noncanonical item count requires a matching publishable legacy compatibility manifest; "
                f"found {total_items} report items"
            )
    labels = Counter(
        item.get("current_label")
        for template in templates
        for item in (template.get("items") or [])
    )
    unknown = set(labels) - set(LEVEL_MAP)
    if unknown:
        raise ValueError(f"unsupported canonical level labels: {sorted(unknown)}")
    return templates


def reject_legacy_evidence_grades(templates: list[dict[str, Any]]) -> None:
    """Old evidence-strength labels are not high/medium/low risk in any template."""
    for template in templates:
        if any(item.get("current_label") in LEVEL_MAP for item in (template.get("items") or [])):
            raise ValueError("legacy evidence-strength labels cannot become personal risk grades")


def canonical_raw(template: dict[str, Any], item: dict[str, Any], level: str) -> dict[str, Any]:
    traceability = camel_traceability(item.get("evidence_traceability"))
    validation = camel_validation(item.get("knowledge_base_validation"))
    return {
        "source": "canonical_output_zip",
        "format": "template_json_v1",
        "caseId": template.get("case_id"),
        "templateId": template.get("template_id"),
        "templateName": template.get("template_name_cn"),
        "templateItemCount": int(template.get("item_count") or len(template.get("items") or [])),
        "reportType": template.get("template_name_cn"),
        "templateTraitId": item.get("trait_id"),
        "templateTraitNameCn": item.get("trait_name_cn"),
        "templateTraitNameEn": item.get("trait_name_en"),
        "currentLabel": item.get("current_label"),
        "level": level,
        "fillMethod": item.get("fill_method"),
        "templateItemDefinition": item.get("template_item_definition"),
        "templateItemConclusion": item.get("template_item_conclusion"),
        "templateItemExplanation": item.get("template_item_explanation"),
        "customerSummary": item.get("template_item_conclusion"),
        "whyLevel": item.get("template_item_explanation"),
        "reportingBoundary": item.get("reporting_boundary"),
        "knowledgeBaseInputs": copy.deepcopy(item.get("knowledge_base_inputs") or {}),
        "knowledgeBaseValidation": validation,
        "evidenceTraceability": traceability,
        "sourceItem": copy.deepcopy(item),
    }


def write_sql(
    stream: TextIO,
    templates: Iterable[dict[str, Any]],
    report_id: int,
    user_id: int,
    relation_id: int,
) -> None:
    templates = list(templates)
    reject_legacy_evidence_grades(templates)
    stream.write("SET NAMES utf8mb4;\nSET time_zone = '+08:00';\nSTART TRANSACTION;\n")
    stream.write(
        "DELETE FROM gene_report_fact "
        f"WHERE user_id={user_id} AND relation_id={relation_id} AND fact_type='USER_GENE_RESULT';\n"
    )
    stream.write(f"DELETE FROM gene_report_section WHERE report_id={report_id};\n")

    for section_order, template in enumerate(templates):
        report_type = str(template.get("template_name_cn") or template.get("template_name") or "")
        items = template.get("items") or []
        level_counts = Counter(item.get("current_label") for item in items)
        aggregate = (
            "未计算"
            if not items
            else "高风险"
            if level_counts["elevated_genetic_evidence"]
            else "中风险"
            if level_counts["moderate_genetic_evidence"]
            else "低风险"
        )
        summary = json.dumps(
            {
                "source": "canonical_output_zip",
                "templateId": template.get("template_id"),
                "itemCount": len(items),
                "levelCounts": dict(level_counts),
                "knowledgeBaseValidationCounts": template.get("knowledge_base_validation_counts") or {},
            },
            ensure_ascii=False,
            separators=(",", ":"),
        )
        stream.write(
            "INSERT INTO gene_report_section "
            "(report_id,section_code,title,risk_level,sort_order,summary) VALUES "
            f"({report_id},{sql_quote(report_type)},{sql_quote(report_type)},"
            f"{sql_quote(aggregate)},{section_order},{sql_quote(summary)});\n"
            "SET @section_id=LAST_INSERT_ID();\n"
        )

        for item_order, item in enumerate(items):
            machine_level = str(item.get("current_label") or "")
            level = LEVEL_MAP[machine_level]
            trait_id = str(item.get("trait_id") or "")
            title = str(item.get("trait_name_cn") or item.get("trait_name_en") or trait_id)[:255]
            conclusion = str(item.get("template_item_conclusion") or "")
            explanation = str(item.get("template_item_explanation") or "")
            trace = item.get("evidence_traceability") or {}
            evidence_count = int(trace.get("key_evidence_variant_count") or 0)
            analysis = f"结果：{conclusion}\n原因：{explanation}\n证据：证据链记录 {evidence_count} 个关键变异。"
            raw = canonical_raw(template, item, level)
            structured = {
                "unit": "",
                "level": level,
                "indexId": trait_id,
                "rawDataJson": json.dumps(raw, ensure_ascii=False, separators=(",", ":")),
                "categoryName": report_type,
                "parentTraitId": str(template.get("template_id") or ""),
                "parentTraitName": report_type,
            }
            fact = {
                "snp": trait_id,
                "riskAvg": None,
                "geneName": title,
                "systemType": report_type,
                "userGenetype": level,
                "currentLabel": machine_level,
                "evidenceCount": evidence_count,
                "source": "canonical_output_zip",
            }
            stream.write(
                "INSERT INTO gene_report_content "
                "(section_id,item_id,content_type,title,content,structured_json,sort_order) VALUES "
                f"(@section_id,NULL,'BIO_RESULT',{sql_quote(title)},{sql_quote(analysis)},"
                f"{json_sql(structured)},{item_order});\n"
            )
            stream.write(
                "INSERT INTO gene_report_fact "
                "(user_id,relation_id,fact_type,category_code,fact_key,text_value,structured_json) VALUES "
                f"({user_id},{relation_id},'USER_GENE_RESULT',{sql_quote(report_type)},"
                f"{sql_quote(trait_id[:255])},{sql_quote(level)},{json_sql(fact)});\n"
            )
    stream.write("COMMIT;\n")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--report-id", type=int, required=True)
    parser.add_argument("--user-id", type=int, required=True)
    parser.add_argument("--relation-id", type=int, required=True)
    parser.add_argument("--mysql-container")
    parser.add_argument("--database", default="ry_v2_final")
    parser.add_argument("--sql-output", type=Path)
    args = parser.parse_args()
    templates = load_templates(args.archive)

    if args.sql_output:
        with args.sql_output.open("w", encoding="utf-8", newline="\n") as stream:
            write_sql(stream, templates, args.report_id, args.user_id, args.relation_id)
        return 0
    if not args.mysql_container:
        parser.error("provide either --mysql-container or --sql-output")

    command = [
        "docker",
        "exec",
        "-i",
        args.mysql_container,
        "sh",
        "-lc",
        f'mysql --binary-mode=1 -uroot -p"$MYSQL_ROOT_PASSWORD" {args.database}',
    ]
    process = subprocess.Popen(command, stdin=subprocess.PIPE, text=True, encoding="utf-8")
    assert process.stdin is not None
    try:
        write_sql(process.stdin, templates, args.report_id, args.user_id, args.relation_id)
    finally:
        process.stdin.close()
    return process.wait()


if __name__ == "__main__":
    sys.exit(main())
