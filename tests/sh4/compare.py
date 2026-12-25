#!/usr/bin/env python3
"""Compare two matching add-in/driver pairs under deterministic SH4 instruction counting."""
import argparse
import csv
import hashlib
import statistics
from pathlib import Path

from alevel import AREA, INTEGRAL, PRIMITIVE, R, VALUE
from run import HERE, build_dir, run

# Equivalent changes to the printed form are intentional. Treat all other
# differences in the general corpus as regressions requiring investigation.
EQUIVALENT = {
    # On the domain of the inverse (x^2 != 1), both diagonal entries
    # reduce to one. Only accept the change in the simplifying direction.
    'simplify([[x,1],[1,x]]*inv([[x,1],[1,x]]))': (
        '[[x^2/(x^2-1)-1/(x^2-1),0],[0,x^2/(x^2-1)-1/(x^2-1)]]', '[[1,0],[0,1]]'),
    'simplify(1-sin(x)^2)': ('-sin(x)^2+1', 'cos(x)^2'),
    'simplify(sin(x)/cos(x))': ('sin(x)/cos(x)', 'tan(x)'),
    'simplify(exp(x)*exp(y))': ('exp(x)*exp(y)', 'exp(x+y)'),
    'integrate(x^2*sin(x),x)': ('(-x^2+2)*cos(x)+2*x*sin(x)', '-x^2*cos(x)+2*x*sin(x)+2*cos(x)'),
}
POLAR = {
    f'int({R},x)': '4*ln(cosh(x))-2*atan(sinh(x))',
    f'int({AREA},x)': PRIMITIVE,
    INTEGRAL: VALUE,
    f'simplify({INTEGRAL})': VALUE,
}


def compact(text):
    return ''.join(text.split())


def interleave(old, new, repetitions, measure):
    """Alternate the first build in each pair of fresh SH4 guests."""
    runs = [[], []]
    for i in range(repetitions):
        for index in (i % 2, 1 - i % 2):
            runs[index].append(measure((old, new)[index]))
    return runs


def measure(directory, inputs):
    # Keep temporary precision local even on a baseline with a Digits leak.
    results = []
    start = 0
    for i, expression in enumerate(inputs):
        if expression.startswith('evalf('):
            results += run(directory, 'khicas50', inputs[start:i+1], timeout=90)
            start = i + 1
    if start < len(inputs):
        results += run(directory, 'khicas50', inputs[start:], timeout=90)
    return results


def medians(runs):
    for group in zip(*runs):
        if len({r.answer for r in group}) != 1:
            raise RuntimeError(f'non-repeatable result for {group[0].expr}')
        result = group[0]
        for field in ('parse', 'ticks', 'allocations', 'peak'):
            setattr(result, field, statistics.median(getattr(r, field) for r in group))
        yield result


def compare(old, new, repetitions):
    general = (HERE / 'bench.txt').read_text().strip().splitlines()
    for suite, inputs in [('general', general), ('polar', list(POLAR))]:
        paired = interleave(old, new, repetitions, lambda d: measure(d, inputs))
        before, after = (list(medians(runs)) for runs in paired)
        for a, b in zip(before, after):
            answers = compact(a.answer), compact(b.answer)
            if suite == 'general':
                if answers[0] != answers[1] and EQUIVALENT.get(a.expr) != answers:
                    raise AssertionError(f'{a.expr}: {answers}')
            elif answers[1] != POLAR[a.expr] or 'Error' in answers[0] or 'undef' in answers[0]:
                raise AssertionError(f'{a.expr}: {answers}')
            yield [suite, a.expr, a.parse, b.parse, a.ticks, b.ticks, a.allocations,
                   b.allocations, a.peak, b.peak, 'same' if answers[0] == answers[1] else 'reformatted']
        if suite == 'general':
            for field in ('parse', 'ticks', 'allocations'):
                left = sum(getattr(r, field) for r in before)
                right = sum(getattr(r, field) for r in after)
                print(f'{len(inputs)} cases, {field}: {left} -> {right} ({right/left-1:+.1%})')
            change = statistics.median(b.ticks/a.ticks-1 for a, b in zip(before, after))
            print(f'Median per-case evaluation change: {change:+.1%}')
        else:
            for a, b in zip(before, after):
                print(f'{a.expr}: {a.ticks} -> {b.ticks} ({a.ticks/b.ticks:.1f}x)')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, required=True, help='baseline add-in pair with matching SH4 test driver')
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--csv', type=Path)
    parser.add_argument('--repetitions', type=int, default=3)
    args = parser.parse_args()
    if args.repetitions < 1 or args.repetitions % 2 == 0:
        parser.error('choose an odd positive repetition count')
    for directory in (args.baseline, args.dir):
        for name in ('khicas50.g3a', 'khicas50.ac2', 'vm-khicas50.bin', 'vm-khicas50.os.bin'):
            print(directory / name, hashlib.sha256((directory / name).read_bytes()).hexdigest())
    rows = list(compare(args.baseline, args.dir, args.repetitions))
    if args.csv:
        with args.csv.open('w', newline='', encoding='utf-8-sig') as out:
            writer = csv.writer(out)
            writer.writerow(['suite', 'expression', 'old_parse_ticks', 'parse_ticks', 'old_eval_ticks',
                             'eval_ticks', 'old_heap_allocations', 'heap_allocations', 'old_extra_peak_bytes',
                             'extra_peak_bytes', 'form'])
            writer.writerows(rows)


if __name__ == '__main__':
    main()
