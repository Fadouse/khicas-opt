#!/usr/bin/env python3
"""Exercise the solver with a partially occupied CG50 CAS arena on big-endian SH4."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import re

from assurance import PROFILE
from check_simplify import hashes
from run import RESULT, build_dir, guest
from solve_checks import cyclic, read_solutions, system

TARGET = 'khicas50'
RECOVER = 'solve(7*x=1,x)'
LINEAR = (8, 12, 17, 19, 20, 25, 31, 32, 33, 37, 39, 40, 45, 52, 57, 60, 64)
ROOM = (36, 40, 48, 52, 56, 60, 64, 72, 80, 96, 112, 120, 128, 144, 160, 192, 224, 256, 280)


def nonlinear():
    for n, a in enumerate(('0.125', '-2.75', '1.1')):
        yield f'decimal-{n}', f'solve({a}x^2-3.75x-0.2)'
        yield f'decimal-explicit-{n}', f'solve({a}*x^2-3.75*x-0.2=0,x)'
    for n in (4, 6, 8, 10, 12):
        variables = [f'w{i}' for i in range(n)]
        yield f'quadratic-{n}', system([f'{x}^2={i+1}' for i, x in enumerate(variables)], variables)
    for n in (2, 4, 5, 6):
        terms = '+'.join(f'sqrt(x+{j})' for j in range(n))
        yield f'radicals-{n}', f'solve({terms}={n},x)'
    for n in (64, 192, 257, 65536):
        yield f'power-{n}', f'solve(x^{n}+x+1=0,x)'
    for n in (8, 12):
        yield f'trig-{n}', 'solve(' + 'sin('*n + 'x' + ')'*n + '=0,x)'


def evaluate(directory, expr, room):
    commands = ['@profile']
    if room:
        commands += [f'@reserve:{room*1024}', expr, '@reserve:0']
    else:
        commands.append(expr)
    log = guest(directory, TARGET, [*commands, RECOVER], timeout=90)
    rows, stats = list(RESULT.finditer(log)), list(PROFILE.finditer(log))
    if (len(rows) != 2 or len(stats) != 2 or not log.endswith('DONE\n') or
            not log.startswith('KHICAS-SH4\n@profile\tOK\n')):
        raise AssertionError((expr[:60], room, log[-170:]))
    if room:
        free = [int(x) for x in re.findall(r'^FREE\t(\d+)\t', log, re.M)]
        if len(free) != 2 or not (0 <= room*1024-free[0] < 32 and free[1] > free[0]):
            raise AssertionError((room, free))
    for r, s in zip(rows, stats, strict=True):
        if r.end() != s.start() or r[5] != '0' or s[3] != '0' or int(s[1]) >= 65536:
            raise AssertionError((room, r.groups()[:5], s.groups()))
    if stats[1][4] != '0' or read_solutions(rows[1][6]) != [Fraction(1, 7)]:
        raise AssertionError(('recovery', room, rows[1][6][:120]))
    answer = rows[0][6]
    stopped = answer == '"CAS resource limit"'
    if stats[0][4] != str(int(stopped)) or not answer or 'Error' in answer:
        raise AssertionError((room, expr[:60], answer[:90], stats[0][4]))
    return None if stopped else answer, int(rows[0][4]), int(stats[0][1])


def check(directory, jobs):
    source = hashes(directory, TARGET)
    cases = []
    for n, room in product(LINEAR, ROOM):
        expr, expected = cyclic(n)
        cases.append((f'linear-{n}', expr, expected, room))
    # For nonlinear work this is a consistency check against a fresh
    # full-arena evaluation, independent of the exact-oracle suite.
    for name, expr in nonlinear():
        reference, _, _ = evaluate(directory, expr, 0)
        for room in (40, 48, 64, 96, 128, 192, 384, 768):
            cases.append((name, expr, reference, room))

    def probe(case):
        name, expr, reference, room = case
        answer, heap, stack = evaluate(directory, expr, room)
        if answer is None:
            status = 'limit'
        elif isinstance(reference, list) and read_solutions(answer) == reference:
            status = 'exact'
        elif isinstance(reference, str) and answer == reference:
            status = 'unchanged'
        else:
            raise AssertionError((name, room, answer[:120], str(reference)[:120]))
        return dict(case=name, free_kib=room, status=status, heap=heap, stack=stack)

    with ThreadPoolExecutor(jobs) as pool:
        results = list(pool.map(probe, cases))
    counts = Counter(r['status'] for r in results)
    if not all(counts[k] for k in ('limit', 'exact', 'unchanged')) or source != hashes(directory, TARGET):
        raise AssertionError(counts)
    if any(not any(v['case'] == f'linear-{n}' and v['status'] == 'exact' for v in results)
           for n in LINEAR):
        raise AssertionError('A system was rejected at every memory level')
    return dict(sha256=source, counts=counts, recoveries=len(results), observations=results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--out', type=Path)
    parser.add_argument('--jobs', type=int, default=2)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    report = check(args.dir, args.jobs)
    print(report['counts'], report['recoveries'], 'successful same-session recoveries')
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2) + '\n')
