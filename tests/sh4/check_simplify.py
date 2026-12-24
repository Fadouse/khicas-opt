#!/usr/bin/env python3
"""Check simplification structure, ownership and recovery in the linked SH4 add-in."""
import argparse
import hashlib
import json
import re
from pathlib import Path

from run import TARGETS, build_dir, guest, run

PROBES = ('structure', 'pairs', 'storage', 'budget', 'pressure', 'editor')


def verify(directory, target, rounds):
    commands = ['@simplify-' + name for name in PROBES] * rounds
    output = guest(directory, target, ['@profile', *commands], timeout=max(30, rounds * 3))
    rows = output.splitlines()
    if (rows[:2] != ['KHICAS-SH4', '@profile\tOK'] or rows[-1:] != ['DONE'] or
            len(rows) != 2 * len(commands) + 3):
        raise AssertionError(('unexpected VM response', output[-400:]))
    maxima = {name: {'stack': 0, 'heap': 0} for name in PROBES}
    for i, cmd in enumerate(commands):
        marker, data = rows[2+2*i:4+2*i]
        match = re.fullmatch(r'WATERMARK\t(\d+)\t(\d+)\t(\d+)\t', data)
        if marker != cmd + '\tOK' or not match:
            raise AssertionError((cmd, marker, data))
        stack, peak, growth = map(int, match.groups())
        if growth or stack >= 65536:
            raise AssertionError(('unbalanced heap or excessive stack', cmd, stack, growth))
        row = maxima[cmd.removeprefix('@simplify-')]
        row['stack'] = max(row['stack'], stack)
        row['heap'] = max(row['heap'], peak)
    # Keep intentional allocation failures in a separate guest. The regular
    # soak above requires zero failures and zero retained heap bytes.
    run(directory, target, ['@simplify-fragmentation'])
    print(f'{target} passed {rounds} rounds of {len(PROBES)} probes, zero retained heap bytes')
    return dict(rounds=rounds, watermarks_bytes=maxima,
                fragmentation='fallback succeeded, refusal preserved input, retry succeeded',
                scope='Observed SH4 guest watermarks. Pressure includes intentional arena reservation.')


def workloads():
    """Generated size series for comparison only. No history inputs."""
    for size in (1, 2, 4, 8, 16, 32):
        cells = [f'({1+k%5}*x+{(2*k)%7})^2-({1+k%5}*x)^2' for k in range(size)]
        row = '[' + ','.join(cells[:4]) + ']'
        for kind, expression in [
                ('arithmetic', '+'.join(cells)),
                ('matrices', '[' + ','.join([row] * size) + ']'),
                ('lists', '[' + ','.join(cells) + ']'),
                ('columns', '[' + ','.join('[' + cell + ']' for cell in cells) + ']')]:
            yield kind, size, 'simplify(' + expression + ')'


def compare(directory, baseline, target):
    series = list(workloads())
    before, after = (run(folder, target, (s[2] for s in series), timeout=60)
                     for folder in (baseline, directory))
    metrics = {}
    for (kind, n, _), old, new in zip(series, before, after, strict=True):
        if old.answer != new.answer or not old.answer or 'Error' in new.answer:
            raise AssertionError((kind, n, old.answer, new.answer))
        metrics.setdefault(kind, []).append(dict(
            size=n, before=old.ticks, after=new.ticks,
            alloc_before=old.allocations, alloc_after=new.allocations,
            heap_before=old.peak, heap_after=new.peak))
    for name, values in metrics.items():
        ratio = sum(v['after'] for v in values) / sum(v['before'] for v in values)
        print(f'{name} relative change in total SH4 evaluation ticks {ratio-1:+.2%}')
    return metrics


def hashes(directory, target):
    return {name: hashlib.sha256((directory / name).read_bytes()).hexdigest()
            for name in (target+'.g3a', target+'.ac2', 'vm-'+target+'.bin', 'vm-'+target+'.os.bin')}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--rounds', type=int, default=64)
    parser.add_argument('--baseline', type=Path, help='optional previous build with its own VM driver')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error('--rounds must be positive')
    report = {}
    for target in TARGETS:
        result = verify(args.dir, target, args.rounds)
        result['sha256'] = hashes(args.dir, target)
        if args.baseline:
            result['baseline_sha256'] = hashes(args.baseline, target)
            result['timings'] = compare(args.dir, args.baseline, target)
        report[target] = result
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
