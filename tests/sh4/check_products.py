#!/usr/bin/env python3
"""Check the expanded coefficients of rectangular and cancelling products on SH4."""
import argparse
import hashlib
import json
from pathlib import Path
from random import Random
import re

from sympy import Poly, symbols

from check_simplify import hashes
from compare import interleave, medians
from run import build_dir, run

VARIABLES = symbols('x y z w')


def cases():
    for size in (7, 12, 20, 30):
        series = '+'.join(f'x^{i}' for i in range(size))
        yield 'dense', f'({series})^2'
        yield 'cancel', f'({series})*(x-1)'
    for power in (3, 4, 5, 6):
        yield 'multivariate', f'(x+y+z+w)^{power}'
    for expr in ('(x/3+2*y/7-z/11)*(x/5-y/3)', '(x-y+z)^3*(x+y+z)^3',
                 '(2147483647*x-y)*(2147483647*x+y)', '(x^221+x^73-1)*(x^149-x^73+1)',
                 '(x+y+z)*(x^2+y^2+z^2-x*y-x*z-y*z)'):
        yield 'mixed', expr
    rng = Random(41091)

    def polynomial(n, dim):
        powers = rng.sample(range(1, 5**dim), n)
        return '+'.join(str(rng.choice((-9, -2, 1, 7))) + ''.join(
            f'*{v}^{p // 5**i % 5}' for i, v in enumerate(VARIABLES[:dim]) if p // 5**i % 5)
            for p in powers).replace('+-', '-')

    for dim in (2, 3, 4):
        for a, b in ((2, 3), (5, 2), (3, 8), (7, 4), (9, 9)):
            yield 'rectangular', f'({polynomial(a, dim)})*({polynomial(b, dim)})'


def coefficients(expr):
    if not re.fullmatch(r'[xyzw0-9*^+/()\s-]+', expr):
        raise ValueError(expr)
    return Poly(expr.replace('^', '**'), *VARIABLES, domain='QQ').as_dict()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--dir', type=Path, default=build_dir())
    p.add_argument('--repetitions', type=int, default=5)
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    if args.repetitions < 1 or not args.repetitions % 2:
        p.error('choose a positive odd repetition count')
    target = 'khicas50'
    inputs = list(cases())
    commands = [f'expand({expr})' for _, expr in inputs]
    expected = [coefficients(expr) for _, expr in inputs]
    images = [hashes(d, target) for d in (args.baseline, args.dir)]
    results = interleave(args.baseline, args.dir, args.repetitions,
                         lambda d: run(d, target, commands, timeout=90))
    report = dict(repetitions=args.repetitions, images=images,
                  probe_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), rows=[])
    before, after = (list(medians(batch)) for batch in results)
    for (group, expr), ref, a, b in zip(inputs, expected, before, after, strict=True):
        if a.answer != b.answer or coefficients(b.answer) != ref:
            raise AssertionError((expr, a.answer, b.answer, ref))
        report['rows'].append(dict(group=group, terms=len(ref), before=vars(a), after=vars(b)))
    for group in sorted({key for key, _ in inputs}):
        rows = [r for r in report['rows'] if r['group'] == group]
        ticks = [sum(r[k]['ticks'] for r in rows) for k in ('before', 'after')]
        peak = [max(r[k]['peak'] for r in rows) for k in ('before', 'after')]
        print(group, len(rows), 'eval', ticks, 'max extra heap', peak)
    if images != [hashes(d, target) for d in (args.baseline, args.dir)]:
        raise AssertionError('images changed during the run')
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    main()
