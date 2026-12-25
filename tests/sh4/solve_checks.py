#!/usr/bin/env python3
"""Exact generated equation families and same-session solver refusal on SH4."""
import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

from check_simplify import hashes
from compare import compact
from decimal_checks import check_decimals

from oxford_math import split_args
from run import RESULT, build_dir, guest, run


def system(equations, variables):
    return f'solve([{",".join(equations)}],[{",".join(variables)}])'


def cyclic(n):
    # I + 2P is nonsingular for a cyclic permutation P. A null vector
    # would regain its initial component multiplied by (-2)^n.
    variables = [f'v{i}' for i in range(n)]
    answer = tuple(i % 7 - 3 for i in range(n))
    equations = [f'{v}+2*{variables[(i+1)%n]}={answer[i]+2*answer[(i+1)%n]}'
                 for i, v in enumerate(variables)]
    return system(equations, variables), [answer]


def equations():
    for a in (-21, -3, 2, 7, 19):
        for b in (-13, -2, 0, 5, 23):
            yield f'solve({a}*x={b},x)', [Fraction(b, a)]
    for a, b in ((-5, -1), (-2, 3), (1, 4), (7, 9)):
        yield f'solve(x^2-({a+b})*x+({a*b})=0,x)', [a, b]
        # Both pure second partials of xy vanish. The mixed derivative is 1.
        yield system([f'x*y={a*b}', f'x+y={a+b}'], ['x', 'y']), [(a, b), (b, a)]
        yield system([f'x*y={a*b}', f'x+y={a+b}', 'z+y=9'], ['x', 'y', 'z']), [
            (a, b, 9-b), (b, a, 9-a)]
    for n in (193, 256, 1024, 8192):
        # A sparse real binomial and a split product need no dense expansion.
        yield f'solve(x^{n}=1,x)', [1] if n % 2 else [-1, 1]
        yield f'solve(x^{n}+x=0,x)', [0] if n % 2 else [-1, 0]
        yield f'solve((x-3)^{n}*(x+1)^{n+1}=0,x)', [-1, 3]
    for n, a, b, rhs in product((193, 194, 8192, 1000001), (-3, 2), (-7, 5), (-1, 0, 1)):
        roots = (rhs,) if n % 2 or not rhs else (-1, 1) if rhs > 0 else ()
        base = f'({a}*x+({b}))^{n}'
        expected = [Fraction(u-b, a) for u in roots]
        for equation in (f'{base}={rhs}', f'{rhs}={base}'):
            yield f'solve({equation},x)', expected
    for n in (2, 3, 5, 7, 11):
        yield f'solve(x^(1/{n})=2,x)', [2**n]
    for n in (1000000, 2000001):
        for c in (0, 1):
            yield f'solve(x^(1/{n})={c},x)', [c]
    for r in (1, 2, 3, 4):
        # At x=r²-1 the two square roots are r and r+1. The sum is
        # strictly increasing on x >= -1, so this is the unique answer.
        yield f'solve(sqrt(x+1)+sqrt(x+{2*r+2})={2*r+1},x)', [r*r-1]
    for n in (2, 3, 5, 8, 14, 20, 28):
        yield cyclic(n)
    for n in (2, 3, 4, 5):
        variables = [f'v{i}' for i in range(n)]
        eq = [f'{v}^2={(i+1)**2}' for i, v in enumerate(variables)]
        yield system(eq, variables), list(product(*[(-k, k) for k in range(1, n+1)]))
    for c in (1, 5, 19):
        yield f'solve(x^2+{c}=0,x)', []


def limits():
    for n in (193, 512, 1024):
        yield f'solve((x+1)^{n}+x=0,x)'
        yield f'solve(x^{n}+x+1=0,x)'
    for n in (1000000, 2000001):
        root = f'x^(1/{n})'
        for form in (f'{root}=3', f'3={root}', f'{root}-3', f'3-{root}'):
            yield f'solve({form},x)'
    for func, widths in [('sqrt', (7, 9)), ('sin', (7, 10)), ('abs', (11, 13))]:
        for n in widths:
            lhs = '+'.join(f'{func}(x+{k})' for k in range(n))
            yield f'solve({lhs}={n},x)'
    for func, n in [('sin', 13), ('asin', 5), ('ln', 24)]:
        yield f'solve({(func+"(")*n}x{")"*n}=0,x)'
    yield cyclic(65)[0]
    for function in ('solve', 'fsolve'):
        for depth in (64, 92):
            yield function + '(' + 'sin(' * depth + 'x' + ')' * depth + '=0,x)'


def read_solutions(answer):
    text = ''.join(answer.split()).removeprefix('list')
    if not text.startswith('[') or not text.endswith(']'):
        raise ValueError(answer)
    if text == '[]':
        return []
    values = []
    for value in split_args(text[1:-1]):
        if value.startswith('[') and value.endswith(']'):
            values.append(tuple(map(Fraction, split_args(value[1:-1]))))
        else:
            values.append(Fraction(value))
    return sorted(values)


def dimension_checks(directory, target):
    """Check the caller and both triangular solvers with all RHS layouts."""
    cases = []
    for n in (2, 3, 5, 9):
        for upper in (False, True):
            matrix = [[1 if i == j else -2 if j == i + (1 if upper else -1) else 0
                       for j in range(n)] for i in range(n)]
            answer = list(range(-2, n-2))
            rhs = [sum(a*b for a, b in zip(row, answer, strict=True)) for row in matrix]
            for arg in (rhs, [rhs], [[v] for v in rhs], rhs[:-1], rhs + [1]):
                expected = None if len(arg) != n and arg != [rhs] else answer if arg == rhs else [answer]
                cases.append((f'linsolve({matrix},{arg})', expected))
        identity = [[int(i == j) for j in range(n)] for i in range(n)]
        perm = list(range(n))
        cases += [(f'linsolve({perm},{identity},{matrix},{rhs})', answer),
                  (f'linsolve({perm},{[r[:-1] for r in identity]},{matrix},{rhs})', None),
                  (f'linsolve({perm},{identity},{[r+[0] for r in matrix]},{rhs})', None)]
    for c in (-5, 1, 7):
        base = ['x+y=' + str(3*c), '2*x-y=0']
        for extra in (0, 1):
            eq = base + [f'3*y={6*c+extra}']
            cases.append((system(eq, ['x', 'y']), [] if extra else [[c, 2*c]]))
    requests = [compact(expr) for expr, _ in cases]
    results = run(directory, target, requests, timeout=30)
    for (expr, expected), row in zip(cases, results, strict=True):
        if expected is None:
            if 'Invalid dimension' not in row.answer:
                raise AssertionError((expr, row.answer))
        elif compact(row.answer).removeprefix('list') != compact(str(expected)):
            raise AssertionError((expr, row.answer, expected))
    return dict(total=len(cases), invalid=sum(expected is None for _, expected in cases))


def linear_checks(directory, target):
    """The augmented identity must have n rows at every supported dimension."""
    peak = {}
    for n in range(19, 65):
        expr, answer = cyclic(n)
        row, recovery = run(directory, target, [expr, 'solve(7*x=1,x)'])
        if read_solutions(row.answer) != answer or read_solutions(recovery.answer) != [Fraction(1, 7)]:
            raise AssertionError((n, row.answer[:200], recovery.answer))
        peak[n] = dict(heap=row.peak, ticks=row.ticks, allocations=row.allocations)
    # Independently validate both interfaces to row reduction. The global
    # identity constructor has a separate allocation limit.
    for n in (20, 38, 39, 40, 48, 64):
        expr, (values,) = cyclic(n)
        rows = [[1 if i == j else 2 if j == (i+1) % n else 0 for j in range(n)]
                + [v+2*values[(i+1) % n]] for i, v in enumerate(values)]
        ident = [[int(i == j) for j in range(n)] + [v] for i, v in enumerate(values)]
        # Assemble the two column blocks in the guest. At n=64 a single
        # literal would exceed the calculator's parser input length.
        left = compact(str([r[:n//2] for r in rows]))
        right = compact(str([r[n//2:] for r in rows]))
        solved, _, _, reduced = run(directory, target, ['lin' + expr, 'M:=' + left,
                                                        'N:=' + right, 'rref(augment(M,N))'])
        if compact(solved.answer) != compact(str(list(values))) or compact(reduced.answer) != compact(str(ident)):
            raise AssertionError((n, solved.answer[:110], reduced.answer[:110]))
    return peak


def timed_systems(directory, target):
    for n in (8, 14, 20, 28):
        expr, answer = cyclic(n)
        row, = run(directory, target, [expr])
        if read_solutions(row.answer) != answer:
            raise AssertionError((n, row.answer[:180]))
        yield n, dict(heap=row.peak, ticks=row.ticks, allocations=row.allocations)


def solve_checks(directory, baseline=None):
    # Local import also permits assurance.py to call this check.
    from assurance import PROFILE
    target = 'khicas50'
    cases = list(equations())
    results = run(directory, target, [expr for expr, _ in cases], timeout=45)
    for row, (expr, expected) in zip(results, cases, strict=True):
        if read_solutions(row.answer) != sorted(expected):
            raise AssertionError((expr, row.answer, expected))
    peak = next(row.peak for row in results if row.expr == cyclic(28)[0])
    if peak >= 131072:
        raise AssertionError(('28-variable streamed Hessian', peak))
    # Every rejected operation is immediately followed by an ordinary
    # solve, in the same guest, with the same settings and variable name.
    rejected = list(limits())
    recovery = 'solve(3*x=7,x)'
    requests = [item for expr in rejected for item in (expr, recovery)]
    log = guest(directory, target, ['@profile', *requests], timeout=35)
    answers, stats = list(RESULT.finditer(log)), list(PROFILE.finditer(log))
    if (not log.startswith('KHICAS-SH4\n@profile\tOK\n') or not log.endswith('DONE\n') or
            len(requests) != len(answers) or len(requests) != len(stats)):
        raise AssertionError(log[-500:])
    for i, (expr, row, stat) in enumerate(zip(requests, answers, stats, strict=True)):
        stopped = i % 2 == 0
        if (row.end() != stat.start() or row[5] != '0' or stat[3] != '0'
                or int(stat[4]) != int(stopped)):
            raise AssertionError((expr, row.groups(), stat.groups()))
        if stopped:
            if row[6] != '"CAS resource limit"':
                raise AssertionError((expr, row[6]))
        elif read_solutions(row[6]) != [Fraction(7, 3)]:
            raise AssertionError(('failed recovery after ' + requests[i-1], row[6]))
    matrix = linear_checks(directory, target)
    data = dict(exact=len(cases), refused=len(rejected), recoveries=len(rejected),
                linear28_batch_peak=peak, linear=matrix, linsolve_and_rref=12,
                decimals=check_decimals(directory, target),
                dimensions=dimension_checks(directory, target),
                sha256=hashes(directory, target))
    if baseline:
        data['baseline_sha256'] = hashes(baseline, target)
        data['baseline_linear'] = dict(timed_systems(baseline, target))
    return data


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--baseline', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    report = solve_checks(args.dir, args.baseline)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2) + '\n')
    summary = {k: v for k, v in report.items() if not isinstance(v, dict)}
    print(summary, len(report['linear']), 'cyclic systems')
    print('Decimals', report['decimals'])
    print('Dimensions', report['dimensions'], '28 variables', report['linear'][28])
