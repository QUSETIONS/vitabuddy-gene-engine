#!/usr/bin/env python3
"""Convert the reviewed CSV to the exact-identity frontend copy registry."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

app = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument('csv_path', type=Path)
p.add_argument('--catalog', type=Path, default=app / 'src/features/gene/model/geneReportReaderCopy.json')
p.add_argument('--reviewed', type=Path, default=app / 'src/features/gene/model/geneReviewedResultCopy.json')
p.add_argument('--output', type=Path, default=app / 'src/features/gene/model/geneConsolidatedCopy.json')
a = p.parse_args()
raw = a.csv_path.read_bytes()
catalog = {x['id']: x for x in json.loads(a.catalog.read_text(encoding='utf-8'))['items']}
reviewed = {x['id']: x for x in json.loads(a.reviewed.read_text(encoding='utf-8'))['items']}
status_map = {'已标记通过': 'approved', '文案草稿': 'draft', '待核对': 'needs-source-definition'}
levels = ('低档', '中档', '高档')
items, seen = [], set()
with a.csv_path.open(encoding='utf-8-sig', newline='') as f:
    for line, row in enumerate(csv.DictReader(f), 2):
        ident = row['项目ID'].strip()
        if not ident or ident in seen or ident not in catalog or ident not in reviewed:
            raise ValueError(f'line {line}: duplicate, missing or unknown project ID')
        seen.add(ident)
        c, r = catalog[ident], reviewed[ident]
        if (row['大类'], row['项目名称']) != (c['template'], c['sourceName']) or (c['template'], c['sourceName']) != (r['template'], r['sourceName']):
            raise ValueError(f'line {line}: project identity does not match catalog')
        status = status_map.get(row['文案状态'])
        if not status or status != r['status']:
            raise ValueError(f'line {line}: unknown or changed review status')
        title, intro = row['文案标题'].strip(), row['项目介绍'].strip()
        bodies = {level: row[level].strip() for level in levels}
        if not title or not intro or (status == 'approved' and not all(bodies.values())):
            raise ValueError(f'line {line}: title, introduction or approved grade text missing')
        items.append({'id': ident, 'template': c['template'], 'sourceName': c['sourceName'],
                      'title': title, 'introduction': intro, 'status': status, 'bodies': bodies})
if seen != set(catalog) or seen != set(reviewed):
    raise ValueError('CSV does not cover exactly the catalog and review registry IDs')
out = {'schema': 'VB_GENE_CONSOLIDATED_COPY_V1', 'sourceSha256': hashlib.sha256(raw).hexdigest(), 'items': items}
a.output.parent.mkdir(parents=True, exist_ok=True)
a.output.write_text(json.dumps(out, ensure_ascii=False, separators=(',', ':')) + '\n', encoding='utf-8')
print(f"IMPORT_OK items={len(items)} full_bands={sum(all(x['bodies'].values()) for x in items)} pending_bands={sum(not all(x['bodies'].values()) for x in items)} sha256={out['sourceSha256']}")
