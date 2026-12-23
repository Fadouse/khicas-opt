#!/usr/bin/env python3
"""Compare exact integration on identical OxfordAQA inputs in fresh SH4 guests."""
import argparse
import csv
import hashlib
import statistics
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from oxford_math import compare, split_args
from oxfordaqa import PURE, load_cases
from compare import interleave
from run import build_dir, run

TARGET = 'khicas50'
METRICS = ('parse', 'ticks', 'allocations', 'peak')


def trial(directory, expr):
    try:
        return run(directory, TARGET, [expr], timeout=15)[0]
    except RuntimeError as error:
        if 'missing result' in str(error):
            return '!未返回结果'
        if 'VM timeout' in str(error):
            return '!运行超时'
        raise


def measure(samples, expr):
    """Require stable answers across trials. Keep no-result cases in the CSV."""
    results = [r for r in samples if not isinstance(r, str)]
    failures = [r for r in samples if isinstance(r, str)]
    if failures:
        if results or len(set(failures)) != 1:
            raise RuntimeError(f'inconsistent guest state: {expr}')
        return failures[0], dict.fromkeys(METRICS)
    if len({item.answer for item in results}) != 1:
        raise RuntimeError(f'nonrepeatable output: {expr}')
    metrics = {k: statistics.median(getattr(r, k) for r in results) for k in METRICS}
    return ''.join(results[0].answer.split()), metrics


def single(case, args):
    commands = {'int': f"int({case['args']})"}
    if args.steps:
        commands['intsteps'] = f"intsteps({case['args']})"
    rows = {k: dict(session=case['session'], unit=case['unit'], item=case['item'],
                    function=k, command=expr, runs=args.repetitions) for k, expr in commands.items()}
    samples = {k: interleave(args.baseline, args.dir, args.repetitions, lambda d: trial(d, expr))
               for k, expr in commands.items()}
    for i, label in enumerate(('old', 'new')):
        results = {k: measure(samples[k][i], expr) for k, expr in commands.items()}
        for cmd, (value, metrics) in results.items():
            row = rows[cmd]
            row[label+'_result'] = value
            # Old and new builds can group their working differently.
            answer = value
            if cmd == 'intsteps' and value.startswith('list[') and value.endswith(']'):
                answer = split_args(value[5:-1])[-1]
            row[label+'_check'] = compare(case['args'], case['reference'], answer)
            row.update({label+'_'+k: v for k, v in metrics.items()})
    for row in rows.values():
        row['ratio'] = round(row['old_ticks']/row['new_ticks'], 3) if (
            row['old_ticks'] and row['new_ticks']) else ''
    return list(rows.values())


def report(rows):
    for key in ('int', 'intsteps'):
        group = [r for r in rows if r['function'] == key]
        if not group:
            continue
        paired = [r for r in group if r['old_ticks'] is not None and r['new_ticks'] is not None]
        passed = [r for r in paired if r['old_check'] == r['new_check'] == '通过']
        print(f'{key}: {len(group)} tasks, {len(paired)} paired, {len(passed)} paired passing')
        if not paired:
            continue
        for field in ('ticks', 'parse', 'allocations'):
            old, new = (sum(r[side+'_'+field] for r in paired) for side in ('old', 'new'))
            change = f'{new/old-1:+.2%}' if old else 'n/a'
            print(f'  paired {field}: {old} -> {new} ({change})')
        for label, sample in (('paired', paired), ('paired passing', passed)):
            if not sample:
                continue
            old, new = ([r[side+'_ticks'] for r in sample] for side in ('old', 'new'))
            ratios = [b/a for a, b in zip(old, new)]
            print(f'  {label} eval: {sum(old)} -> {sum(new)}, {sum(old)/sum(new):.2f}x, '
                  f'medians {statistics.median(old)} -> {statistics.median(new)}, '
                  f'median change {statistics.median(ratios)-1:+.2%}, '
                  f'faster {sum(x < 1 for x in ratios)}/{len(sample)}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, required=True, help='prior add-in pair and matching VM driver')
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--csv', type=Path, required=True)
    parser.add_argument('--steps', action='store_true', help='include intsteps when both builds support it')
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--repetitions', type=int, default=3)
    args = parser.parse_args()
    if args.jobs < 1 or args.repetitions < 1 or not args.repetitions % 2:
        parser.error('jobs must be positive and repetitions must be a positive odd integer')
    for label, directory in (('old', args.baseline), ('new', args.dir)):
        for suffix in ('.g3a', '.ac2'):
            f = directory/(TARGET+suffix)
            print(label, f.name, hashlib.sha256(f.read_bytes()).hexdigest(), flush=True)
    cases = [c for c in load_cases() if c['unit'] in PURE]
    rows = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for i, group in enumerate(pool.map(lambda c: single(c, args), cases), 1):
            rows.extend(group)
            if i % 40 == 0:
                print(f'{i}/{len(cases)} tasks measured', flush=True)
    with args.csv.open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    report(rows)
    failures = [r['command'] for r in rows if r['new_check'] != '通过']
    if failures:
        raise SystemExit('new build failed: '+', '.join(failures))


if __name__ == '__main__':
    main()
