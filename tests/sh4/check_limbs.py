#!/usr/bin/env python3
"""Compare exact integer products and square roots on paired big-endian SH4 guests."""
import argparse
import hashlib
import json
from math import isqrt
from pathlib import Path
from random import Random

from check_simplify import hashes
from compare import compact, interleave, medians
from run import build_dir, run


def cases():
    """Keep both product factors below the libbf FFT cutoff of 100 words."""
    rng = Random(910187)
    for a, b in ((0, -7), (-19, 13), (46341, -46341), (2147483647, 2147483647)):
        yield 'small', f'({a})*({b})', a*b
    # libbf places the longer factor first. Odd inputs with their top bit set
    # occupy exactly n words, including all four possible loop prefixes.
    for n in (2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 31, 32, 33, 64, 95, 99):
        full = (1 << (32*n)) - 1
        yield 'carry', f'{full}*{full}', full*full
    for n, m in ((2, 2), (3, 2), (4, 3), (5, 2), (6, 5), (7, 4), (8, 7), (9, 8),
                 (15, 3), (16, 9), (17, 16), (29, 7), (32, 11), (47, 31), (65, 63), (99, 5)):
        a = rng.getrandbits(32*n) | (1 << (32*n-1)) | 1
        b = rng.getrandbits(32*m) | (1 << (32*m-1)) | 1
        if n % 2:
            a, b = -b, a
        yield 'mixed', f'({a})*{b}', a*b
    for n in (3, 4, 7, 17, 35):
        base = 1 << (32*n)
        # Independent literal operands force multiplication before cancellation.
        yield 'cancellation', f'{base+1}*{base-1}-{base*base}', -1
        yield 'cancellation', f'{base-1}*{base-1}+{2*base-1}-{base*base}', 0
    for n in (2, 3, 4, 5, 7, 8, 11, 16, 31):
        root = (1 << (32*n)) - 1 if n % 2 else (1 << (32*n-1)) + 13
        square = root*root
        yield 'sqrt', f'sqrt({square})', isqrt(square)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--dir', type=Path, default=build_dir())
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--repetitions', type=int, default=5)
    args = p.parse_args()
    if args.repetitions < 1 or not args.repetitions % 2:
        p.error('choose a positive odd repetition count')
    data = list(cases())
    commands = [expr for _, expr, _ in data]
    target = 'khicas50'
    dirs = (args.baseline, args.dir)
    images = [hashes(d, target) for d in dirs]

    def verify(directory):
        results = run(directory, target, commands, timeout=60)
        for (kind, expr, expected), result in zip(data, results, strict=True):
            if compact(result.answer) != str(expected):
                raise AssertionError((directory, kind, expr, expected, result.answer))
        return results

    samples = interleave(*dirs, args.repetitions, verify)
    if images != [hashes(d, target) for d in dirs]:
        raise AssertionError('images changed during the run')
    report = dict(repetitions=args.repetitions, images=images,
                  probe_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  input_sha256=hashlib.sha256('\0'.join(commands).encode()).hexdigest(),
                  rows=[], totals={})
    before, after = (list(medians(batch)) for batch in samples)
    for (kind, _, expected), a, b in zip(data, before, after, strict=True):
        report['rows'].append(dict(group=kind, expected=str(expected), before=vars(a), after=vars(b)))
    for group in sorted({kind for kind, _, _ in data}) + ['all']:
        rows = [r for r in report['rows'] if group == 'all' or r['group'] == group]
        summary = dict(cases=len(rows))
        for phase in ('before', 'after'):
            summary[phase] = dict(ticks=sum(r[phase]['ticks'] for r in rows),
                                  allocations=sum(r[phase]['allocations'] for r in rows),
                                  peak=max(r[phase]['peak'] for r in rows))
        summary['slower'] = sum(r['after']['ticks'] > r['before']['ticks'] for r in rows)
        summary['higher_peak'] = sum(r['after']['peak'] > r['before']['peak'] for r in rows)
        report['totals'][group] = summary
        a, b = summary['before'], summary['after']
        print(f"{group:13} {len(rows):2} cases, ticks {a['ticks']} -> {b['ticks']} "
              f"({b['ticks']/a['ticks']-1:+.2%}), peak {a['peak']} -> {b['peak']} B, "
              f"slower {summary['slower']}, higher peak {summary['higher_peak']}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    main()
