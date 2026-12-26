#!/usr/bin/env python3
"""Generated exact arithmetic, matrix, ownership and recovery checks on SH4.

No history or screenshot inputs. Each comparison uses the driver built with
that exact add-in. Matrix setup and printing are outside the product timing.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
import json
from math import isqrt
import operator
from pathlib import Path
from random import Random

from check_simplify import hashes
from compare import compact, interleave, medians
from run import TARGETS, build_dir, run
from stress import matrix

PROBES = ('@owners', '@buffers', '@pool', '@alias', '@fractions', '@simplify-storage')
REFUSALS = ('@owner-refusal', '@matrix-refusal', '@simplify-fragmentation')


def fractions():
    """Different component scales, common denominators and fallback to big integers."""
    for kind in ('small', 'mixed', 'asymmetric', 'common', 'wide'):
        rng = Random(230031)
        for i in range(80):
            if kind == 'small':
                a, b = (Fraction(rng.randrange(1, 257), rng.randrange(2, 257)) for _ in range(2))
            elif kind == 'mixed':
                a = Fraction(rng.randrange(-50000, 50000) or 1)
                b = Fraction(rng.randrange(1, 12000), rng.randrange(2, 12000))
            elif kind == 'asymmetric':
                a = Fraction(rng.randrange(40000, 2000000), rng.randrange(2, 110))
                b = Fraction(rng.randrange(1, 530), rng.randrange(2, 260))
            elif kind == 'common':
                d = 1 << rng.randrange(16, 31)
                a, b = (Fraction(rng.randrange(1, 1 << 24, 2), d) for _ in range(2))
            else:
                a, b = (Fraction(rng.randrange(1, 1 << 31), rng.randrange(2, 1 << 31))
                        for _ in range(2))
            if i % 2:
                a, b = b, a
            if i % 3 == 0:
                b = -b
            for op, expected in zip('+-*/', (a+b, a-b, a*b, a/b)):
                yield kind, f'({a}){op}({b})', str(expected)


def expression_trees():
    """Compose machine operations and large intermediate fractions at several depths."""
    rng = Random(7212345)
    operations = {'+': operator.add, '-': operator.sub, '*': operator.mul, '/': operator.truediv}

    def node(depth):
        if not depth:
            v = Fraction(rng.randint(-100, 100), rng.randint(1, 33))
            return str(v), v
        left, a = node(depth - 1)
        right, b = node(depth - 1)
        op = rng.choice('+-*/' if b else '+-*')
        return f'({left}){op}({right})', operations[op](a, b)

    for depth in range(2, 6):
        for _ in range(48):
            expr, expected = node(depth)
            yield 'nested', expr, str(expected)


def matrices():
    """Prepare M and N separately. Cover zeros, odd lengths and partial blocks."""
    def product(a, b):
        return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in zip(*b)]
                for row in a]

    for kind in ('dense', 'sparse', 'ternary', 'zero'):
        rng = Random(21987)

        def coefficient():
            if kind == 'sparse' and rng.randrange(10):
                return 0
            if kind == 'ternary':
                return rng.choice((-1, 0, 1))
            if kind == 'zero':
                return 0
            return rng.randint(-11, 11)

        for n in (1, 2, 3, 4, 5, 8, 9, 12, 16, 17, 20, 24, 31):
            a = [[coefficient() for _ in range(n)] for _ in range(n)]
            b = [[rng.randint(-12, 12) for _ in range(n)] for _ in range(n)]
            yield kind, matrix(a), matrix(b), matrix(product(a, b))

    # Adjacent magnitudes on both sides of count * left * right <= INT_MAX.
    # Include reinforcing and cancelling terms, with positive and negative signs.
    for n in range(1, 18):
        bound = isqrt(2147483647 // n)
        for v in (bound, bound + 1):
            a = [[v] * n, [-v] * n, [v if k % 2 else -v for k in range(n)]]
            b = [[v if (j+k) % 3 else -v for j in range(1 + n % 8)] + [v] for k in range(n)]
            yield 'boundary', matrix(a), matrix(b), matrix(product(a, b))

    # Last safe 64-bit bound and first general fallback, with positive,
    # negative and cancelling prefixes. Use unbounded Python arithmetic.
    for n in (2, 3, 5, 8, 17):
        bound = isqrt((2**63 - 1) // n)
        for v in (bound, bound + 1):
            a = [[v] * n, [-v] * n, [v if k % 2 else -v for k in range(n)]]
            b = [[v, -v, v if k % 2 else -v] for k in range(n)]
            yield 'wide_matrix', matrix(a), matrix(b), matrix(product(a, b))
    a = [[65536, 65536], [-65536, 65536]]
    b = [[-32768, 32767, 32768], [0, 1, -32768]]
    yield 'wide_matrix', matrix(a), matrix(b), matrix(product(a, b))


def workloads():
    """Use the same sequence in both guests. Check setup outputs too."""
    yield from fractions()
    for kind, left, right, expected in matrices():
        yield None, 'M:=' + left, left
        yield None, 'N:=' + right, right
        yield kind, 'M*N', expected
    yield from expression_trees()


def verify(directory, target, rows):
    result = run(directory, target, (expr for _, expr, _ in rows), timeout=120)
    for (kind, expr, expected), r in zip(rows, result, strict=True):
        if compact(r.answer) != expected:
            raise AssertionError((kind, expr[:100], expected[:200], r.answer[:200]))
    return result


def summarize(rows, results):
    groups = defaultdict(list)
    for (kind, _, _), r in zip(rows, results, strict=True):
        if kind:
            groups[kind].append(r)
    return {name: dict(cases=len(group), ticks=sum(r.ticks for r in group),
                       parse=sum(r.parse for r in group),
                       allocations=sum(r.allocations for r in group),
                       max_extra_heap_bytes=max(r.peak for r in group))
            for name, group in groups.items()}


def check(args, target):
    rows = list(workloads())
    run(args.dir, target, list(PROBES) * args.rounds, timeout=max(90, args.rounds * 3))
    for command in REFUSALS:
        run(args.dir, target, [command])
    report = dict(rounds=args.rounds, probes=PROBES, isolated_refusals=REFUSALS,
                  sha256=hashes(args.dir, target), repetitions=args.repetitions)
    if args.baseline:
        first, second = interleave(args.baseline, args.dir, args.repetitions,
                                   lambda path: verify(path, target, rows))
        report['baseline_sha256'] = hashes(args.baseline, target)
        report['baseline'] = summarize(rows, medians(first))
    else:
        second = [verify(args.dir, target, rows) for _ in range(args.repetitions)]
    report['candidate'] = summarize(rows, medians(second))
    for name, metrics in report['candidate'].items():
        msg = f"{name} ({metrics['cases']} cases) {metrics['ticks']} SH4 ticks"
        if args.baseline:
            delta = metrics['ticks'] / report['baseline'][name]['ticks'] - 1
            msg += f' ({delta:+.2%})'
        print(msg)
    print(f'{args.rounds} rounds of {len(PROBES)} probes, {len(REFUSALS)} refusal/retry guests passed')
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--baseline', type=Path)
    parser.add_argument('--rounds', type=int, default=64)
    parser.add_argument('--repetitions', type=int, default=3)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if args.rounds < 1 or args.repetitions < 1 or not args.repetitions % 2:
        parser.error('choose positive rounds and an odd positive repetition count')
    report = {target: check(args, target) for target in TARGETS}
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
