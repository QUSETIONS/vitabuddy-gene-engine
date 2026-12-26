#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Attach same-sample complete locus evidence; preserve scores, bands and original reports."""
import argparse
import csv
import hashlib
import io
import json
import os
import re
import zipfile
from pathlib import Path


def normalize(row):
    chrom, pos, ref = (row.get(k, '').strip() for k in ('染色体_GRCh38', '位置_1起始', '参考等位基因'))
    located = bool(re.fullmatch(r'(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)', chrom) and pos.isdigit() and int(pos) > 0)
    gt = row.get('本次基因型', '').strip()
    alleles = re.split(r'[/|]', gt)
    valid = located and bool(re.fullmatch('[ACGT]+', ref)) and row.get('本次状态') == '合格' and len(alleles) in (1, 2) and all(re.fullmatch('[ACGT]+', a) for a in alleles)
    return {'gene': row.get('基因注释') or '未注释', 'id': row.get('位点标识') or (f'chr{chrom}:{pos}' if located else '未标注位点'),
            'coordinate': f'chr{chrom}:{int(pos)}' if located else '', 'reference_allele': ref,
            'genotype': gt or './.', 'zygosity': '未知' if not valid else '半合子' if len(alleles) == 1 else '纯合' if len(set(alleles)) == 1 else '杂合',
            'qualified': bool(valid), 'source_classification': row.get('来源分类', ''),
            'source_url': row.get('位点证据链接', ''), 'effect_allele': row.get('计分等位基因', ''),
            'source_weight': row.get('原规则权重', ''), 'observed_dose': row.get('本次指定等位基因份数', ''),
            'depth': row.get('本次深度DP', ''), 'genotype_quality': row.get('本次基因型质量GQ', ''),
            'evidence_status': 'full_sample_appendix', 'interpretation': row.get('本次状态', '未知')}


def build(source, archive, output):
    manifest = json.loads((source / 'manifest.json').read_text(encoding='utf-8'))
    sample = manifest.get('sample_alias', '')
    if not sample:
        raise ValueError('Sample alias missing')
    output.mkdir(mode=0o700, parents=True, exist_ok=False)
    cache, count, attached, full_rows = {}, 0, 0, 0
    with zipfile.ZipFile(archive) as z:
        for path in sorted(source.glob('template_*.json')):
            template = json.loads(path.read_text(encoding='utf-8'))
            for item in template['items']:
                count += 1
                report = item.get('report_v2', {})
                if report.get('sample_alias') != sample:
                    raise ValueError('Cross-sample report')
                member = report.get('appendix_csv')
                if not member or member not in z.namelist():
                    continue
                if member not in cache:
                    seen = {}
                    for row_index, row in enumerate(csv.DictReader(io.TextIOWrapper(z.open(member), encoding='utf-8-sig'))):
                        if row.get('样本代号') != sample:
                            raise ValueError('Cross-sample appendix')
                        value = normalize(row)
                        key = (value['coordinate'], value['reference_allele']) if value['coordinate'] and value['reference_allele'] else ('unresolved', str(row_index))
                        if key in seen:
                            old = seen[key]
                            old['gene'] = ';'.join(dict.fromkeys(re.split(r'[;,]', old['gene'] + ';' + value['gene'])))
                            if old['source_classification'] and value['source_classification'] and old['source_classification'] != value['source_classification']:
                                old['source_classification'] = 'conflicting_classifications'
                            if old['genotype'] != value['genotype'] or not value['qualified']:
                                old['qualified'] = False
                                old['evidence_status'] = 'conflicting_or_unqualified_duplicate'
                        else:
                            seen[key] = value
                    cache[member] = list(seen.values())
                full = cache[member]
                item['full_variant_evidence'] = {
                    'schema': 'VB_FULL_VARIANT_EVIDENCE_V1', 'item_id': item.get('canonical_item_id', item.get('trait_id')),
                    'sample_alias': sample, 'template': item.get('template_name'), 'source_model': item.get('source_model'),
                    'genome_build': 'GRCh38', 'complete': True, 'total_loci': len(full), 'rows': full,
                    'source_member': member, 'source_archive_sha256': hashlib.sha256(archive.read_bytes()).hexdigest() if attached == 0 else archive_sha,
                }
                archive_sha = item['full_variant_evidence']['source_archive_sha256']
                attached += 1
                full_rows += len(full)
            dest = output / path.name
            dest.write_text(json.dumps(template, ensure_ascii=False, separators=(',', ':')), encoding='utf-8')
            dest.chmod(0o600)
    manifest['full_variant_evidence'] = {'schema': 'VB_FULL_VARIANT_EVIDENCE_V1', 'attached_items': attached, 'total_rows_across_items': full_rows}
    (output / 'manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding='utf-8')
    (output / 'manifest.json').chmod(0o600)
    return {'items': count, 'attached_items': attached, 'unique_appendices': len(cache), 'full_rows_across_items': full_rows}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--appendix', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(build(args.source, args.appendix, args.output), ensure_ascii=False))


if __name__ == '__main__':
    main()
