#!/usr/bin/env python3
"""Compare native formula views at identical key sequences under SH4 icount."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
from pathlib import Path
import statistics

from compare import interleave
from display import DRAFTS, VIEWS, capture
from run import build_dir


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, required=True)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--jobs', type=int, default=3)
    parser.add_argument('--repetitions', type=int, default=3)
    args = parser.parse_args()
    if args.jobs < 1 or args.repetitions < 1 or not args.repetitions % 2:
        parser.error('jobs must be positive and repetitions must be positive and odd')

    def check(item):
        name, (keys, expr) = item
        draft = name in DRAFTS
        a, b = interleave(args.baseline, args.dir, args.repetitions,
                          lambda d: capture(d, keys, expr, draft=draft))
        if any(sample[1:] != a[0][1:] for sample in a+b):
            raise AssertionError(f'pixels or soft keys changed for {name}')
        before, after = (statistics.median(frame[0] for frame in group) for group in [a, b])
        return dict(view=name, kind='input' if draft else 'result', keys=keys, expression=expr,
                    before=before, after=after, runs=args.repetitions,
                    sha256=hashlib.sha256(a[0][1]).hexdigest())

    with ThreadPoolExecutor(args.jobs) as pool:
        rows = list(pool.map(check, {**VIEWS, **DRAFTS}.items()))
    with args.out.open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print('Identical RGB565 and menu labels', Counter(row['kind'] for row in rows))
    for kind in ('result', 'input', 'all'):
        group = [r for r in rows if kind == 'all' or r['kind'] == kind]
        before, after = (sum(r[key] for r in group) for key in ('before', 'after'))
        print(kind, before, after, f'{after/before-1:+.2%}',
              'faster', sum(r['after'] < r['before'] for r in group), '/', len(group))


if __name__ == '__main__':
    main()
