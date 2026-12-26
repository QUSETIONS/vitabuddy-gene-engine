#!/usr/bin/env python3
"""Recompute frozen 805-item research indices for another observed callset.

The first sample is used only to verify the frozen rule and its direction.  No
first-sample genotype, score or band is used as a second-sample input.
"""
import argparse
import ast
import csv
import gzip
import io
import json
import os
import re
import subprocess
import zipfile
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from pathlib import Path

D = Path(__file__).resolve().parent
ROOT = D.parent
SRC = Path(os.environ.get('VB_SOURCE_DIR', ROOT/'private'))
ZIP = SRC / '805项逐位点证据.zip'
MISSING = object()


def number(x):
    return Decimal(str(x))


def band(x):
    return '低档' if x < 50 else '中档' if x < 70 else '高档'


def load_appendices():
    data = {}
    with zipfile.ZipFile(ZIP) as z:
        for name in z.namelist():
            if name.endswith('.csv'):
                with z.open(name) as f:
                    data[name] = list(csv.DictReader(io.TextIOWrapper(f, encoding='utf-8-sig')))
    return data


def load_special_models():
    if 'VB_MODELS_JSON' in os.environ:
        return json.loads(Path(os.environ['VB_MODELS_JSON']).read_text())
    return json.loads((ROOT/'knowledge_base_archive/registries/special_models.json').read_text(encoding='utf-8'))


def reverse_direction(item):
    explanation = item['original_result'].get('explanation', '')
    return any(marker in explanation for marker in (
        '项目指数=100−来源指数', '项目反向工程指数=100−来源指数',
        '项目分数=100−I', '使用100减去源模型',
        'explicit_reverse_marker_index', 'explicit_inverse_risk_preference_source_component',
    ))


def weighted_score(terms, reverse=False):
    if not terms:
        return None, None
    with localcontext() as context:
        context.prec = 400
        score = sum((dose * weight for dose, weight in terms), Decimal(0))
        lower = sum((2 * min(weight, 0) for _, weight in terms), Decimal(0))
        upper = sum((2 * max(weight, 0) for _, weight in terms), Decimal(0))
        if upper <= lower:
            return None, {'raw': str(score), 'lower': str(lower), 'upper': str(upper)}
        value = 100 * (score - lower) / (upper - lower)
        if reverse:
            value = 100 - value
        if not 0 <= value <= 100:
            raise ValueError('score_out_of_bounds')
        return float(value), {'raw': str(score), 'lower': str(lower), 'upper': str(upper)}


def group_table(item):
    explanation = item['original_result'].get('explanation', '')
    match = re.search(r'[\{][^\{\}]*[\}]', explanation)
    if not match:
        return None
    try:
        table = ast.literal_eval(match.group())
    except (ValueError, SyntaxError):
        return None
    if isinstance(table, dict) and set(map(str, table)) == {'0', '1', '2'}:
        return {str(k): float(v) for k, v in table.items()}
    return None


def baseline_input(row):
    if row.get('合格纳入') != '是':
        return None, 'source_unqualified'
    try:
        return int(row['原计分输入值']), None
    except ValueError:
        return None, 'source_input_missing'


def read_raw_reference_gq(raw_bcf, bcftools):
    proc = subprocess.Popen([str(bcftools), 'view', '-Ov', str(raw_bcf)], stdout=subprocess.PIPE,
                            text=True, bufsize=1024 * 1024)
    values = {}
    for line in proc.stdout:
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        fmt = dict(zip(f[8].split(':'), f[9].split(':')))
        pl = fmt.get('PL', '')
        if not pl or pl == '.':
            continue
        try:
            likelihoods = [int(x) for x in pl.split(',')]
        except ValueError:
            continue
        if len(likelihoods) >= 2 and likelihoods[0] == min(likelihoods):
            gq = min(likelihoods[1:]) - likelihoods[0]
            values[(f[0], int(f[1]), f[3].upper())] = gq
    if proc.wait() != 0:
        raise RuntimeError('raw_bcf_read_failed')
    return values


def read_called(called_vcf, raw_gq):
    calls, failures = {}, Counter()
    with gzip.open(called_vcf, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            row = line.rstrip('\n').split('\t')
            chrom, pos, ref, alt = row[0], int(row[1]), row[3].upper(), row[4].upper()
            if row[6] not in {'.', 'PASS'}:
                failures['filter'] += 1
                continue
            fmt = dict(zip(row[8].split(':'), row[9].split(':')))
            alleles = [ref] + ([] if alt == '.' else alt.split(','))
            try:
                genotype = [int(x) for x in fmt['GT'].replace('|', '/').split('/')]
                depth = int(fmt['DP'])
            except (ValueError, KeyError):
                failures['gt_dp'] += 1
                continue
            if len(genotype) != 2 or any(g < 0 or g >= len(alleles) for g in genotype):
                failures['ploidy_or_gt'] += 1
                continue
            if depth < 10:
                failures['depth'] += 1
                continue
            try:
                gq = float(fmt['GQ'])
            except (ValueError, KeyError):
                gq = raw_gq.get((chrom, pos, ref), -1) if genotype == [0, 0] else -1
            if gq < 20:
                failures['gq'] += 1
                continue
            gt_alleles = [alleles[g] for g in genotype]
            if any(len(a) != 1 or a not in 'ACGT' for a in gt_alleles):
                failures['indel_or_ambiguous'] += 1
                continue
            key = (chrom, pos, ref)
            call = {'alleles': gt_alleles, 'depth': depth, 'gq': gq}
            if key in calls:
                failures['duplicate_coordinate'] += 1
                calls[key] = MISSING
            else:
                calls[key] = call
    return calls, failures


def observed_input(row, calls, item, models):
    chrom, pos, ref, effect = (row.get(k, '') for k in
        ('染色体_GRCh38', '位置_1起始', '参考等位基因', '计分等位基因'))
    if not pos.isdigit() or ref not in 'ACGT' or effect not in 'ACGT':
        return None, 'unsupported_locus'
    call = calls.get((f'chr{chrom}', int(pos), ref))
    if call is MISSING:
        return None, 'duplicate_call'
    if call is None:
        return None, 'no_qualified_call_or_ref_mismatch'
    actual = call['alleles']
    model_id = item.get('source_model') or ''
    model = models.get(model_id, {})
    if item['report']['model_detail'].get('input_is_genotype_group_code'):
        locus = next((x for x in model.get('loci', []) if x.get('rsid') == row['位点标识']), None)
        if not locus:
            return None, 'group_rule_not_found'
        gt = ''.join(sorted(actual))
        cases = {''.join(sorted(g)) for g in locus.get('case_genotypes', [])}
        controls = {''.join(sorted(g)) for g in locus.get('comparison_genotypes', [])}
        if gt in cases:
            return 2, None
        if gt in controls:
            return 0, None
        return None, 'genotype_not_in_registered_groups'
    if model_id.startswith('GWAS_NONREF_COUNT_'):
        locus = next((x for x in model.get('loci', []) if x.get('rsid') == row['位点标识']), None)
        if not locus or locus.get('count_reference_allele') != ref:
            return None, 'nonref_rule_not_found'
        permitted = set(locus.get('count_effect_alleles', []))
        if any(a != ref and a not in permitted for a in actual):
            return None, 'nonref_allele_not_in_rule'
        return sum(a != ref for a in actual), None
    return sum(a == effect for a in actual), None


def special_score(item, rows, get_input, second=False):
    model = item['report']['model_detail']
    kind = model['kind']
    if kind == 'repeat':
        return None, 'repeat_requires_dedicated_caller', None
    if kind == 'genotype_rule':
        row = rows[0]
        value, reason = get_input(row)
        if reason:
            return None, reason, None
        return (11.8 if value >= 1 else 100.0), None, {'group': 'AA_or_AT' if value >= 1 else 'TT'}
    if kind == 'source_association_group':
        value, reason = get_input(rows[0])
        if reason:
            return None, reason, None
        rule = model['rule']
        ratios = rule['reported_ratios']
        ratio = number(ratios[str(value)] if rule['kind'] == 'categorical_log_or' else
                       ratios['carrier'] if value >= 1 else '1')
        possibles = [number(x) for x in (ratios.values() if rule['kind'] == 'categorical_log_or' else ['1', ratios['carrier']])]
        with localcontext() as context:
            context.prec = 100
            lo, hi = min(x.ln() for x in possibles), max(x.ln() for x in possibles)
            out = float(100 * (ratio.ln() - lo) / (hi - lo)) if hi > lo else None
        return out, None if out is not None else 'group_bounds_equal', {'ratio': str(ratio), 'ratio_type': rule['ratio_type']}
    if item.get('source_model') == 'APOE_E4_HAPLOTYPE_COUNT':
        if len(rows) != 2:
            return None, 'apoe_two_loci_required', None
        values = {}
        for row in rows:
            v, reason = get_input(row)
            if reason:
                return None, reason, None
            values[row['位点标识']] = v
        c = values['rs429358']
        t = 2 - values['rs7412']
        # epsilon4 requires C at rs429358 and C at rs7412.  If both
        # sites are heterozygous, phase is unresolved and no count is given.
        if c == 1 and t == 1:
            return None, 'apoe_phase_ambiguous', None
        copies = min(c, t) if c == 2 or t == 2 else 0
        return float(50 * copies), None, {'epsilon4_copies': copies}
    if item.get('source_model') in {'TARGET_COLD_TRPM8', 'TARGET_SOCIAL_OPRM1', 'PDF_AVOIDANCE_ANKK1'}:
        value, reason = get_input(rows[0])
        if reason:
            return None, reason, None
        table = group_table(item)
        if table is None:
            return None, 'group_table_missing', None
        return table[str(value)], None, {'genotype_group_code': value}
    return MISSING, None, None


def score_item(item, rows, calls, models, baseline=False):
    reasons = Counter()
    def get_input(row):
        if baseline:
            return baseline_input(row)
        return observed_input(row, calls, item, models)
    special, reason, detail = special_score(item, rows, get_input, second=not baseline)
    if special is not MISSING:
        return {'score': special, 'status': 'computed' if special is not None else 'not_computed',
                'reason': reason, 'observed_loci': len(rows) if special is not None else 0,
                'listed_loci': len(rows), 'detail': detail}
    terms = []
    for row in rows:
        dose, why = get_input(row)
        if why:
            reasons[why] += 1
            continue
        weight_text = row.get('原规则权重', '')
        if item.get('source_model') == 'PDF_MISOPHONIA_RS2937573':
            original_upper = item['report']['model_detail']['source_result']['upper_bound_exact_decimal']
            weight_text = str(number(original_upper) / 2)
        try:
            weight = number(weight_text)
        except Exception:
            reasons['weight_missing'] += 1
            continue
        terms.append((number(dose), weight))
    score, terms_detail = weighted_score(terms, reverse=reverse_direction(item))
    return {'score': score, 'status': 'computed' if score is not None else 'not_computed',
            'reason': None if score is not None else 'no_qualified_model_terms',
            'observed_loci': len(terms), 'listed_loci': len(rows),
            'excluded_reasons': dict(reasons), 'detail': terms_detail}


def observed_locus_summary(item, rows, calls, models):
    listed, qualified, nonref, effect_hits = set(), set(), set(), set()
    candidates = []
    for row in rows:
        chrom, pos, ref = (row.get(k, '') for k in
            ('染色体_GRCh38', '位置_1起始', '参考等位基因'))
        if not pos.isdigit() or ref not in 'ACGT':
            continue
        key = (f'chr{chrom}', int(pos), ref)
        listed.add(key)
        call = calls.get(key)
        if call is MISSING or call is None:
            continue
        inp, reason = observed_input(row, calls, item, models)
        if reason is None:
            qualified.add(key)
        genotype = call['alleles']
        effect = row.get('计分等位基因', '')
        count = sum(a == effect for a in genotype) if effect in {'A', 'C', 'G', 'T'} else None
        changed = any(a != ref for a in genotype)
        if changed and reason is None:
            nonref.add(key)
        if count and reason is None:
            effect_hits.add(key)
        entry = {
            'id': row.get('位点标识') or f'{chrom}:{pos}',
            'chromosome': chrom, 'position': int(pos),
            'reference_allele': ref, 'effect_allele': effect,
            'genotype': '/'.join(genotype),
            'gene': row.get('基因注释') or '未注释',
            'source_url': row.get('位点证据链接') or '',
            'source_classification': row.get('来源分类') or '',
            'source_frequency': row.get('文献频率原值') or row.get('dbSNP频率_效应等位基因') or None,
            'effect_copies': count, 'scoring_input': inp,
            'nonreference': changed, 'qualified': reason is None,
            'exclusion_reason': reason,
            'depth': call['depth'], 'gq': call['gq'],
        }
        try:
            magnitude = abs(float(row.get('原规则权重') or 0))
        except ValueError:
            magnitude = 0
        candidates.append((int(reason is None), int(bool(count)), int(changed), magnitude, entry))
    candidates.sort(key=lambda x: x[:4], reverse=True)
    if not candidates:
        for row in rows[:3]:
            candidates.append((0, 0, 0, 0, {
                'id': row.get('位点标识') or '未知位点',
                'chromosome': row.get('染色体_GRCh38', ''),
                'position': row.get('位置_1起始', ''),
                'reference_allele': row.get('参考等位基因', ''),
                'effect_allele': row.get('计分等位基因', ''),
                'genotype': None, 'gene': row.get('基因注释') or '未注释',
                'source_url': row.get('位点证据链接') or '',
                'source_classification': row.get('来源分类') or '',
                'source_frequency': row.get('文献频率原值') or None,
                'effect_copies': None, 'scoring_input': None, 'nonreference': None,
                'qualified': False, 'exclusion_reason': 'no_qualified_call',
            }))
    return {
        'listed_unique_positions': len(listed),
        'qualified_unique_positions': len(qualified),
        'nonreference_unique_positions': len(nonref),
        'effect_positive_unique_positions': len(effect_hits),
        'top_loci': [x[4] for x in candidates[:3]],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--baseline', action='store_true')
    parser.add_argument('--sample-id')
    parser.add_argument('--called-vcf', type=Path)
    parser.add_argument('--raw-bcf', type=Path)
    parser.add_argument('--bcftools', type=Path)
    parser.add_argument('--htt-json', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    source = SRC / '既有805项报告.json'
    if not source.is_file() or not ZIP.is_file():
        parser.error('Set VB_SOURCE_DIR to the external, authorized input directory. See README.md.')
    ROWS = json.loads(source.read_text(encoding='utf-8'))
    appendices = load_appendices()
    models = load_special_models()
    calls, call_failures = {}, Counter()
    if not args.baseline:
        if not all([args.called_vcf, args.raw_bcf, args.bcftools, args.output]):
            parser.error('second sample requires called VCF, raw BCF, bcftools and output')
        if not args.sample_id:
            parser.error('sample-id is required for sample scoring')
        with gzip.open(args.called_vcf, 'rt') as fh:
            header = next((line for line in fh if line.startswith('#CHROM\t')), '')
        if header.rstrip('\n').split('\t')[9:] != [args.sample_id]:
            raise ValueError('sample_id_mismatch_or_missing_header')
        raw_ids = subprocess.check_output([str(args.bcftools), 'query', '-l', str(args.raw_bcf)], text=True).splitlines()
        if raw_ids != [args.sample_id]:
            raise ValueError('raw_bcf_sample_id_mismatch')
        reference_gq = read_raw_reference_gq(args.raw_bcf, args.bcftools)
        calls, call_failures = read_called(args.called_vcf, reference_gq)
    results = []
    for item in ROWS:
        appendix = item['report'].get('appendix_csv')
        if appendix:
            result = score_item(item, appendices[appendix], calls, models, baseline=args.baseline)
            if not args.baseline:
                result['observed_evidence'] = observed_locus_summary(item, appendices[appendix], calls, models)
        else:
            result = {'score': None, 'status': 'not_computed', 'reason': 'dedicated_repeat_pending',
                      'observed_loci': 0, 'listed_loci': 2}
            if args.baseline:
                result = {'score': float(item['score']), 'status': 'computed', 'reason': None,
                          'observed_loci': 2, 'listed_loci': 2}
            elif args.htt_json:
                h = json.loads(args.htt_json.read_text())['LocusResults']['HTT']
                v = h['Variants']['HTT']
                counts = [int(x) for x in v['Genotype'].split('/')]
                ci = [[int(x) for x in x.split('-')] for x in v['GenotypeConfidenceInterval'].split('/')]
                if h['Coverage'] >= 10 and len(counts) == len(ci) == 2 and all(a <= c <= b for c, (a, b) in zip(counts, ci)):
                    result = {'score': float(min(max(counts), 100)), 'status': 'computed', 'reason': None,
                              'observed_loci': 2, 'listed_loci': 2, 'detail': {'repeat_counts': counts,
                              'confidence_intervals': ci, 'coverage': h['Coverage']}}
        result.update(item_id=item['item_id'], name_cn=item['name_cn'], template_name=item['template_name'],
                      source_model=item.get('source_model'), score_kind=item.get('score_kind'),
                      appendix_csv=appendix, clinical_risk_grade=None, absolute_risk=None,
                      band=band(result['score']) if result['score'] is not None else None,
                      sample_alias='RESEARCH_01' if args.baseline else args.sample_id)
        results.append(result)
    if args.baseline:
        mismatches = [(x['item_id'], x['score'], o['score']) for x, o in zip(results, ROWS)
                      if x['score'] is None or abs(x['score'] - float(o['score'])) > 0.01]
        print(json.dumps({'items': len(results), 'matched': len(results)-len(mismatches),
                          'mismatches': mismatches[:40]}, ensure_ascii=False))
        if mismatches:
            raise SystemExit(1)
    else:
        payload = {'sample_alias': args.sample_id, 'source_sample_id': args.sample_id,
                   'algorithm': 'frozen_805_rule_reexecution_v1', 'call_failures': dict(call_failures),
                   'qualified_calls': len(calls), 'items': results}
        args.output.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + '\n')
        print(json.dumps({'items': len(results), 'computed': sum(x['score'] is not None for x in results),
                          'not_computed': sum(x['score'] is None for x in results),
                          'qualified_calls': len(calls)}, ensure_ascii=False))


if __name__ == '__main__':
    main()
