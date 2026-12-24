#!/usr/bin/env python3
"""Check the shipped SH4 evaluator against independent oracles and resource limits.

--corpus also checks completion and same-session recovery on the full history.
It deliberately does not turn an unchanged result, undef, or an unevaluated
integral into a mathematical pass.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import random
import re
import statistics

from oxford_math import calc, shapes_match, split_args
from registry import check as registry
from run import HERE, ROOT, RESULT, build_dir, guest, run

TARGET = 'khicas50'
RECOVERY = '13*17+2'
PROFILE = re.compile(r'PROFILE\t(\d+)\t(\d+)\t(\d+)\t(\d+)\t\n')


def compact(s):
    return ''.join(s.split())


def require(condition, detail):
    if not condition:
        raise AssertionError(detail)


def rational_cases():
    rng = random.Random(41507)
    bounds = (1, 7, 31, 32766, 32767, 32768, 65536, 2147483647, 2147483648)
    for n in bounds:
        for d in bounds:
            for sign in (-1, 1):
                yield f'({sign*n})/({-d})', str(Fraction(-sign*n, d))
    for _ in range(260):
        m = rng.choice((31, 32767, 32768, 2147483647))
        a = Fraction(rng.randint(-m, m), rng.randint(1, m))
        b = Fraction(rng.choice((-1, 1))*rng.randint(1, m), rng.randint(1, m))
        for op, expected in zip('+-*/', (a+b, a-b, a*b, a/b)):
            yield f'({a}){op}({b})', str(expected)
    for expr, value in [('1/0', 'oo'), ('0/0', 'undef'), ('(-2147483647-1)/(-1)', '2147483648'),
                        ('(-2147483647-1)/3', '-2147483648/3'), ('2/(-2147483647-1)', '-1/1073741824')]:
        yield expr, value


def derivative_cases():
    for k in (4, 7, 21, 28, 100, 256, 456, 2147483647):
        for n in (2, 3, 4, 8, 25, 100, 2147483647):
            if n <= k and (n > 256 or (n > 10 and k > 1000000)):
                continue
            c = math.prod(range(k-n+1, k+1)) if n <= k else 0
            suffix = '' if n >= k else '*x' if n == k-1 else f'*x^{k-n}'
            yield f'diff(x^{k},x,{n})', str(c)+suffix
    for fn, phases in [('sin', ('sin', 'cos', '-sin', '-cos')),
                       ('cos', ('cos', '-sin', '-cos', 'sin'))]:
        for n in (0, 1, 2, 3, 4, 41, 2147483644, 2147483645, 2147483646, 2147483647):
            yield f'diff({fn}(x),x,{n})', phases[n % 4]+'(x)'
    yield 'diff(exp(x),x,2147483647)', 'exp(x)'
    yield 'diff([1,x^3],x,2147483647)', '[0,0]'
    yield 'diff([[x^2,1],[2*x,3]],x,900)', '[[0,0],[0,0]]'


def periodic_cases():
    """Exact one-sided slopes, independent of the derivative's sign formula."""
    a, b = 'asin(sin(x))', 'acos(cos(x))'
    f = a+'+'+b
    q = 'cos(x)/sqrt(1-sin(x)^2)+sin(x)/sqrt(1-cos(x)^2)'
    result = '((sin(2*x)=0)? undef : sign(cos(x))+sign(sin(x)))'
    for expr in (f'diff({f},x)', f'simplify(diff({f},x))', f'simplify({q})',
                 f'simplify({q.replace("cos(x)^2", "cos(x)*cos(x)")})',
                 'simplify(cos(x)/abs(cos(x))+sin(x)/abs(sin(x)))'):
        yield expr, result

    # Measure both input and output in units of pi. The exact triangular
    # graphs are linear between half-integers. From the 1/12 grid neither
    # one-sided step of length 1/120 crosses a corner, even for 2*x+pi/3.
    def triangle(t):
        return 1-abs(t % 2-1)

    half = Fraction(1, 2)
    step = Fraction(1, 120)

    def arcsin_sin(t):
        return triangle(t+half)-half

    def both(t):
        return arcsin_sin(t)+triangle(t)

    for expr, graph in [
        (a, arcsin_sin), (b, triangle), (f, both), (b+'+'+a, both),
        (a+'-'+b, lambda t: arcsin_sin(t)-triangle(t)),
        ('asin(cos(x))+acos(sin(x))', lambda t: 1-both(t)),
        (f.replace('x', '2*x+pi/3'), lambda t: both(2*t+Fraction(1, 3))),
    ]:
        for k in range(-30, 31):
            t = Fraction(k, 12)
            left = (graph(t)-graph(t-step))/step
            right = (graph(t+step)-graph(t))/step
            expected = str(left) if left == right else 'undef'
            point = f'{k}*pi/12'
            yield f'diff({expr},x={point})', expected
            if expr == f:
                yield f'diff({expr},x,x={point})', expected
                yield f'eval(subst(simplify(diff({expr},x)),x={point}))', expected
                yield f'simplify(subst(diff({expr},x),x={point}))', expected
                yield f'eval(subst(simplify({q}),x={point}))', expected

    for expr, value in [
        ('diff(x^3,x=2)', '12'), ('diff(x^3,x,x=2)', '12'), ('diff(x^3,x,2)', '6*x'),
        ('diff(x^3,x=3,2)', '18'), ('diff(x^3,x,2,x=3)', '18'), ('diff(x^3,x=1/2)', '3/4'),
        ('diff(t^3,t=y)', '3*y^2'), ('diff([x^2,sin(x)],x=0)', '[0,1]'),
        ('diff(abs(x),x=0)', 'undef'), ('diff(1/x,x=0)', 'undef'),
        ('diff(piecewise(x<0,a*x,sin(x)),x=0)', '((a=1)?1:undef)'),
        (f'diff({f},x=pi/2-1/10^15)', '2'), (f'diff({f},x=pi/2+1/10^15)', '0'),
        (f'diff({f},x=pi/2.0)', 'undef'), (f'diff({f},x=0.5*pi)', 'undef'),
        (f'diff({f},x=-1.5*pi)', 'undef'), (f'diff({f},x,2,x=pi/2.0)', 'undef'),
        (f'diff({f},x=pi/2-1e-14)', '2'), (f'diff({f},x=pi/2+1e-14)', '0'),
        (f'diff({f},x=1e-14)', '2'), (f'diff({f},x=-1e-14)', '0'),
        (f'diff({f},x=-1001*pi/2)', 'undef'), (f'diff({f},x=i)', 'undef'),
        ('diff(x^2*sign(y),x=i)', '2*i*sign(y)'),
        (f'diff({f},x=pi/4,2)', '0'), (f'diff({f},x,2,x=pi/2)', 'undef'),
        (f'simplify(subst(diff({f},x),x=1))', '2'),
        (f'simplify(subst(diff({f},x),x=pi/7))', '2'),
        ('diff(asin(sin(x))+acos(sin(x)),x=pi/2)', '0'),
        ('diff(asin(cos(x))+acos(cos(x)),x=0)', '0'),
        ('diff(asin(sin(x^2+pi/2)),x=0)', '0'), ('diff(acos(cos(x^2)),x=0)', '0'),
        ('diff(asin(sin(x^2))+acos(cos(x^2)),x=sqrt(pi/2))', 'undef'),
        ('diff(asin(sin(2*x))+acos(cos(x)),x=pi/2)', '-1'),
        ('diff(acos(cos(x))^2,x=0)', '0'), ('diff(acos(cos(x))^2,x=pi)', 'undef'),
        ('diff(acos(cos(x^2))^2,x=sqrt(2*pi))', '0'),
        ('diff(acos(cos(x^2))^2,x=sqrt(pi))', 'undef'),
        ('diff(asin(sin(x))^2,x=pi/2)', 'undef'),
        ('int(acos(sin(x)),x,0,2*pi)', 'pi^2'), ('int(asin(sin(x)),x,0,pi)', '1/4*pi^2'),
        ('int(acos(cos(x)),x,0,2*pi)', 'pi^2'), ('int(asin(cos(x)),x,0,2*pi)', '0'),
    ]:
        yield expr, value
    for expr in ['cos(x)/sqrt(1-sin(y)^2)', 'cos(x)/sqrt(1-sin(x)^4)',
                 'sin(x)/sqrt(1-sin(x)^2)', 'cos(x)/abs(cos(y))', q.replace('cos(x)^2', 'cos(y)^2')]:
        yield f'simplify({expr})', expr


def point_modes(directory):
    # Run state changes and their consumers together in a fresh guest.
    f = 'asin(sin(x))+acos(cos(x))'
    cases = [('x:=7', '7'), ('diff(x^3,x=2)', '12'), (f'diff({f},x,x=pi/4)', '2'),
             ('x', '7'), ('purge(x)', '7'), ('b:=0', '0'),
             ('diff(x^2,x=(b:=b+1))', '2'), ('b', '1'), ('purge(b)', '1')]
    for mode, quarter in [(0, 90), (2, 100)]:
        cases.append((f'angle_radian({mode})', str(mode)))
        for k, value in enumerate(['2', '0', '-2', '0']):
            cases.append((f'diff({f},x={k*quarter})', 'undef'))
            cases.append((f'diff({f},x={(2*k+1)*quarter//2})', value))
    cases.extend([('angle_radian(1)', '1'), (f'diff({f},x=pi/2)', 'undef')])
    count = exact_checks(directory, cases)
    for mode in ['complex_mode', 'complex_variables']:
        replies = run(directory, TARGET, [f'{mode}(1)', f'diff({f},x)',
                  'simplify(cos(x)/sqrt(1-sin(x)^2))', f'{mode}(0)', RECOVERY])
        for r in replies[1:3]:
            require('sign(' not in r.answer and 'sqrt(' in r.answer, r)
        require(replies[-1].answer == '223', replies)
        count += 3
    return count


def floor_cases():
    # Split explicitly at every integer in t = ax+b and integrate the
    # corresponding polynomial separately. No block or prefix formula.
    for a, b in ((1, 0), (-2, 1), (3, -2)):
        t = 'x' if (a, b) == (1, 0) else f'({a}*x+({b}))'
        for low, high in [(-5, -1), (-4, 5), (8, -3), (0, Fraction(5, 2)),
                          (Fraction(-5, 3), Fraction(11, 4)), (Fraction(7, 3), Fraction(1, 3))]:
            start, stop = a*low+b, a*high+b
            l, h = sorted((start, stop))
            sign = 1 if stop >= start else -1
            for kind, k in [('floor', 1), ('pow', 1), ('pow', 2), ('pow', 5),
                            ('block', 2), ('block', 3), ('block', 7)]:
                expr = {'floor': f'floor({t})', 'pow': f'({t}-floor({t}))^{k}',
                        'block': f'floor({t})/{k}-floor(floor({t})/{k})'}[kind]
                area = Fraction()
                for i in range(math.floor(l), math.ceil(h)):
                    u, v = Fraction(max(i, l)-i), Fraction(min(i+1, h)-i)
                    if kind == 'pow':
                        area += (v**(k+1)-u**(k+1))/(k+1)
                    elif kind == 'floor':
                        area += (v-u)*i
                    else:
                        area += (v-u)*Fraction(i % k, k)
                yield f'int({expr},x,{low},{high})', str(sign*area/a)
    yield 'int(floor(x)/3-floor(floor(x)/3),x,0,2026)', '675'
    yield 'int((x-floor(x))^2,x,0,256)', '256/3'
    yield 'intsteps(floor(x),x,0,5/2)[-1]', '2'


def slice_cases():
    for n in (1, 5, 17):
        data = list(range(n))
        word = 'abcdefghijklmnopq'[:n]
        for start in (0, 1, n-1):
            for end in (1, n, 2147483647):
                for step in (1, 2, 2147483647):
                    request = f'[{start}:{end}:{step}]'
                    yield str(data)+request, str(data[start:end:step])
                    yield f'"{word}"'+request, f'"{word[start:end:step]}"'
        for step in (-1, -2, -2147483647):
            request = f'[{n-1}:-2000:{step}]'
            yield str(data)+request, str(data[::-abs(step)])
            yield f'"{word}"'+request, f'"{word[::-abs(step)]}"'
    yield '[[1,2],[3,4],[5,6]][2:-20:-1,0]', '[5,3,1]'
    yield '[[1,2],[3,4],[5,6]][0:2:2147483647,1]', '[2]'
    yield '[[1,2],[3,4],[5,6]][::-1,::-1]', '[[6,5],[4,3],[2,1]]'
    yield '[[[1,2],[3,4]],[[5,6],[7,8]]][1,0:2,1]', '[6,8]'
    yield '[][::-1]', '[]'
    yield '"cd"*3', '"cdcdcd"'
    yield '4*"ab"', '"abababab"'
    yield '""*2147483647', '""'


def exact_checks(directory, cases):
    pairs = list(cases)
    for j in range(0, len(pairs), 64):
        group = pairs[j:j+64]
        results = run(directory, TARGET, [expr for expr, _ in group])
        for r, (expression, expect) in zip(results, group, strict=True):
            require(compact(r.answer) == compact(expect), (expression, expect, r.answer))
    return len(pairs)


def differential_checks(directory):
    # Independent forward-mode arithmetic from oxford_math. Do not ask the
    # same CAS to differentiate its answer as the only acceptance check.
    functions = ['(x^2+1)^(sin(x)+1)', '(2+cos(x))^exp(x)', '(x^3+1)^sin(x)',
                 'sin(x)^cos(x)', '(3+sin(x))^tan(x)', '3^(x^2)', '(1+x)^x', '(x+2)^(x+2)',
                 'exp(x)*sin(x)*cos(x)*x^2', 'x^2*(x+2)*(3-x)', 'x^2/(x^2+2)']
    samples = 0
    for f in functions:
        expr = f'simplify(diff({f},x))'
        r = run(directory, TARGET, [expr])[0]
        for x in (.117, .295, .511, .756, .938, 1.11):
            expect = calc(f, dict(x=x))[1]
            got = calc(r.answer, dict(x=x))[0]
            require(math.isclose(expect, got, rel_tol=1e-10, abs_tol=1e-10), (expr, x, expect, got))
            samples += 1
    integrands = [
        '(x^28-1)/(x^7-1)', '(x^64-1)/(x^2-1)', '(x^30-1)/(x^5-1)',
        'tan(3*x+1)^5/sin(3*x+1)^2', 'tan(2*x)^6*csc(2*x)^2',
        '3*sin(20*x)*cos(23*x)+20*sin(43*x)', '(sin(x)+cos(x))*(sin(x)-cos(x))',
        '(sin(2*x)+cos(3*x))*(sin(3*x)+cos(2*x))',
        'sin(3*x)*cos(3*x)+cos(4*x)*cos(4*x+1)', 'cos(x)*sin(3*x)+sin(x)*cos(2*x)',
    ]
    for f in integrands:
        r = run(directory, TARGET, [f'int({f},x)'])[0]
        for x in (-.303, -.14, .117, .419, .673, .919, 1.05):
            expect = calc(f, dict(x=x))[0]
            got = calc(r.answer, dict(x=x))[1]
            require(math.isclose(expect, got, rel_tol=1e-9, abs_tol=1e-9), (f, x, expect, got))
            samples += 1
    for n in (1, 2, 3, 5, 12, 30):
        f = f'(-3/2)*ln(abs(x))^{n-1}/(x*(1+ln(abs(x))^{2*n}))'
        r = run(directory, TARGET, [f'intsteps({f},x)[-1]'])[0]
        for x in (-2.15, -.39, .17, .75, 1.52, 2.98):
            expect = calc(f, dict(x=x))[0]
            got = calc(r.answer, dict(x=x))[1]
            require(math.isclose(expect, got, rel_tol=1e-9, abs_tol=1e-10), (f, x, expect, got))
            samples += 1
    return samples


def pole_checks(directory):
    cases = []
    for a in [-3, 1, 2]:
        for b in [-1, 2]:
            for numerator in ['-5', f'-5*exp({a}*x)']:
                f = f'({numerator})/({b}*exp({a}*x)-({b}))'
                for lo, hi in [(-2, 0), (0, 3), (2, 0), (0, -3), (-1, 1), (1, -1)]:
                    answer = 'undef' if lo*hi < 0 else (
                        '+infinity' if (lo == 0) == (a*b < 0) else '-infinity')
                    cases.append((f'int({f},x,{lo},{hi})', answer))
    return exact_checks(directory, cases)


def branch_checks(directory):
    for sign, k in [(1, 1), (-1, 2)]:
        phase = 'x' if sign == 1 else '-x'
        g = f'exp({phase})*abs(exp({phase})-{k})/(1+exp({2*sign}*x))'
        answer = run(directory, TARGET, [f'simplify(int({g},x))'])[0].answer
        require(answer.startswith('piecewise('), answer)
        test, left, right = split_args(compact(answer)[10:-1])
        require(test.endswith('<0'), test)
        root = math.log(k)/sign
        for branch in [left, right]:
            require(abs(calc(branch, dict(x=root, pi=math.pi))[0]) < 1e-10, branch)
        for dx in (-1., -.1, -.001, .001, .1, 1.):
            env = dict(x=root+dx, pi=math.pi)
            branch = left if calc(test[:-2], env)[0] < 0 else right
            require(math.isclose(calc(branch, env)[1], calc(g, env)[0], abs_tol=1e-10), (dx, branch))
    return exact_checks(directory, [
        ('eval(subst(diff(min(sin(x),cos(x)),x),x,pi/4))', 'undef'),
        ('eval(subst(diff(min(sin(x),cos(x)),x),x,0))', '1'),
        ('eval(subst(diff(max(sin(x),cos(x)),x),x,pi/2))', '0'),
        ('eval(subst(diff(max(1-cos(x),0),x),x,0))', '0'),
        ('eval(subst(subst(diff(abs(x)^a,x),a,1),x,0))', 'undef'),
        ('eval(subst(subst(diff(abs(x)^a,x),a,3/2),x,0))', '0'),
        ('eval(subst(subst(diff(abs(x)^a,x),a,3),x,-2))', '-12'),
        ('eval(subst(subst(diff(piecewise(x<0,a*x,sin(x)),x),a,1),x,0))', '1'),
        ('eval(subst(subst(diff(piecewise(x<0,a*x,sin(x)),x),a,2),x,0))', 'undef'),
        ('eval(subst(simplify(sqrt(x)*sqrt(1/x)),x,-4))', '-1'),
        ('eval(subst(simplify(sqrt(1/x)*sqrt(x)),x,0))', 'undef'),
        ('eval(subst(simplify(sqrt(x)*sqrt(1/x)),x,4))', '1'),
        ('eval(subst(simplify(floor(x)+floor(-x)),x,-3/2))', '-1'),
        ('eval(subst(simplify(floor(-x)+floor(x)),x,-2))', '0'),
        ('simplify(sqrt(1/x))', 'sqrt(1/x)'),
        ('simplify(abs(exp(x)-1))', 'abs(exp(x)-1)'),
        ('simplify(sqrt(x*y)-sqrt(x)*sqrt(y))', 'sqrt(x*y)-sqrt(x)*sqrt(y)'),
        ('simplify([sqrt(x*y)-sqrt(x)*sqrt(y),x+x])', '[sqrt(x*y)-sqrt(x)*sqrt(y),2*x]'),
        ('int((x^2024-1)/(x^506-1),x)', 'x+x^507/507+x^1013/1013+x^1519/1519'),
        ('int(csc(x)^2*tan(x)^2024,x)', 'tan(x)^2023/2023'),
        ('int(tan(x)^2024/sin(x)^2,x)', 'tan(x)^2023/2023'),
        ('intsteps(tan(3*x+1)^55/sin(3*x+1)^2,x)[-1]', 'tan(3*x+1)^54/162'),
        ('int((x^12-1)/(x^3-1),x,0,2)', '4434/35'),
        ('int(tan(x)^2/sin(x)^2,x,pi/4,3*pi/4)', '+infinity'),
    ]) + 16


def moment_checks(directory):
    cases = []
    for d, q, n in [(1, 5, 2), (2, 32, 127), (3, 7, 6), (7, 4, 9), (2, 2, 200)]:
        m = d*q - 1
        expr = f'2^128*x^{m}*(1-x^{d})^{n}'
        # Independent binomial expansion integrated term by term.
        expected = 2**128 * sum(Fraction((-1)**j * math.comb(n, j), m+d*j+1)
                               for j in range(n+1))
        cases += [(f'int({expr},x,0,1)', str(expected)), (f'int({expr},x,1,0)', str(-expected))]
    for n in (1, 2, 3, 6, 9, 12):
        for a in (-2, -1, 0, 1, 4):
            expr = f'subst(int(x^a*ln(x)^{n},x,0,1),a,{a})'
            if a <= -1:
                expected = '-infinity' if n % 2 else '+infinity'
            else:
                expected = str(Fraction((-1)**n * math.factorial(n), (1+a)**(n+1)))
            cases.append((expr, expected))
    cases += [
        ('subst(int(x*exp(a*x),x),a,0)', 'x^2/2'),
        ('subst(int((exp(-x)-exp(-a*x))/x,x,0,+infinity),a,0)', '-infinity'),
        ('subst(int((exp(-x)-exp(-a*x))/x,x,0,+infinity),a,2)', 'ln(2)'),
        ('int((exp(-x)-exp(-3*x))/x,x,+infinity,0)', '-ln(3)'),
        ('int((exp(-x)-exp(x))/x,x,0,+infinity)', '-infinity'),
        ('int(sqrt(4-x^2)/(1+exp(3*x)),x,-2,2)', 'pi'),
        ('int(sqrt(1-x^2)/(1+exp(x)),x,-1,1)', 'pi/4'),
        ('int(ln(x)/sqrt(1-x^2),x,0,1)', '-pi*ln(2)/2'),
        ('int(sin(3*x)*sin(-2*x)/x^2,x,0,+infinity)', '-pi'),
        ('int(sin(2*x)*sin(5*x)/x^2,x,0,+infinity)', 'pi'),
        ('int(sin(3*x)^2/x^2,x,0,+infinity)', '3*pi/2'),
        ('int((cos(x)-cos(3*x))/x,x,-infinity,+infinity)', '0'),
        ('int((cos(x)-cos(3*x))/x,x,-infinity,0)', '-ln(3)'),
        ('int((cos(x)-cos(3*x))/x,x,0,+infinity)', 'ln(3)'),
        ('int(abs(x-1)/(abs(x-2)+abs(x-3)),x,0,4)', '(9*ln(3)-3*ln(5)+8)/4'),
        ('[assume(a>abs(b)),int(ln(a+b*cos(x)),x,0,2*pi)][1]', '2*pi*ln((a+sqrt(a*a-b*b))/2)'),
    ]
    return exact_checks(directory, cases)


def supplemental_checks(directory):
    data = json.loads((ROOT/'tests/acceptance-questions.json').read_text())
    checked = 0
    for case in data['cases']:
        for example in case.get('validation_inputs', []):
            expr, expected = example['input'], compact(example['expected'])
            result = compact(run(directory, TARGET, [expr])[0].answer)
            if result != expected and not shapes_match(expected, result):
                if case['id'] == 'BC22-D05':
                    # Both piecewise forms give 1 at their shared join.
                    tests = [(f'eval(subst({expr},x,{n}))', '1' if n <= 0 else f'cos({n})')
                             for n in (-2, 0, 2)]
                    exact_checks(directory, tests)
                else:
                    require(case['id'] == 'BC22-I16' and
                            math.isclose(calc(expected, {})[0], calc(result, {})[0], rel_tol=1e-13),
                            (expr, expected, result))
            checked += 1
    return checked


def profile(directory, expr, setup=(), pressure=False, timeout=18):
    commands = ['@profile', *setup]
    if pressure:
        commands.append('@reserve:24576')
    commands.append(expr)
    if pressure:
        commands.append('@reserve:0')
    commands.append(RECOVERY)
    log = guest(directory, TARGET, commands, timeout=timeout)
    require(log.startswith('KHICAS-SH4\n@profile\tOK\n') and log.endswith('DONE\n'), log[-240:])
    if pressure:
        free = [int(n) for n in re.findall(r'^FREE\t(\d+)\t', log, re.M)]
        require(len(free) == 2 and 20000 < free[0] < 32768 < free[1], free)
    answers = list(RESULT.finditer(log))
    stats = list(PROFILE.finditer(log))
    require(len(answers) == len(stats) == len(setup)+2, (expr, log[-250:]))
    for row, stat in zip(answers, stats, strict=True):
        require(row.end() == stat.start() and row[5] == stat[3] == '0', (expr, log[-250:]))
    require(answers[-1][6] == '223' and stats[-1][4] == '0', (expr, log[-250:]))
    row, stat = answers[-2], stats[-2]
    return dict(parse=int(row[1]), ticks=int(row[2]), allocations=int(row[3]),
                peak=int(row[4]), stack=int(stat[1]), interrupt=int(stat[4]), answer=row[6])


def recovery_checks(directory):
    restore = run(directory, TARGET, ['@buffers', '@pool', '@buffers', '@fractions', '@alias',
                                      '@cancel', RECOVERY, '@buffers', RECOVERY])
    require([r.answer for r in restore] == ['223', '223'], restore)
    pressure = ['simplify((x+1)^5)', 'solve(x^3-8=0,x)', 'factor(x^10-1)',
                '[[1,2],[3,4]]*[[5,6],[7,8]]', 'int(x^2*exp(x),x)', 'diff(sin(x^2),x)']
    for expr in pressure:
        r = profile(directory, expr, pressure=True)
        require(r['interrupt'] and r['answer'] == '"CAS resource limit"', (expr, r))
    log = guest(directory, TARGET, ['@reserve:49152', '"abc"*18000', '@reserve:0', RECOVERY])
    answers = list(RESULT.finditer(log))
    require(log.endswith('DONE\n') and [m[6] for m in answers] == ['"CAS resource limit"', '223']
            and all(m[5] == '0' for m in answers), log[-250:])
    deep = ['['*513+'1'+']'*513, 'sin('*256+'x'+')'*256, '^'.join(['y']*256),
            '1/('*256+'x'+')'*256, '(-('*256+'x'+'))'*256]
    for expr in deep:
        r = profile(directory, expr)
        require('Expression too deep' in r['answer'] and r['stack'] < 65536, r)
    wide = '['+','.join(['1']*400)+']'
    require(compact(profile(directory, wide)['answer']) == wide, 'wide input refused')
    invalid = ['[1,2][1e34]', 'idn(1e60)', '[1,2,3][1:2:0]', '"ab"*2147483647']
    for expr in invalid:
        r = profile(directory, expr)
        require('Error' in r['answer'], (expr, r))
    r = profile(directory, 'diff(ln(x),x,5000)')
    require(compact(r['answer']).endswith('/x^256,x,4744)'), r)
    return len(pressure)+len(deep)+len(invalid)+5


def corpus():
    data = json.loads((ROOT/'tests/acceptance-questions.json').read_text())
    for case in data['cases']:
        yield 'challenge', case['id'], case['input'], ()
    source = (ROOT/'docs/passed-tests.md').read_text()
    entries = re.findall(r'^\| `([^`]+)` \| `([^`]+)` \| `([^`]+)` \| ', source, re.M)
    require(len(entries) == 690 and len(data['cases']) == 48, 'check history extraction')
    for label, expr, _ in entries:
        yield 'history', label, expr, ()
    for i, expr in enumerate((HERE/'bench.txt').read_text().splitlines()):
        if expr and not expr.startswith('#'):
            setup = ('M:=ranm(20,20)', 'N:=ranm(20,20)') if expr == 'M*N' else ()
            yield 'general', str(i), expr, setup


def batch(directory, out, baseline, jobs):
    rows = []
    for version, folder in [('new', directory), ('old', baseline)]:
        if folder:
            for ext in ['.g3a', '.ac2', '.bin', '.os.bin']:
                name = ('' if ext in ('.g3a', '.ac2') else 'vm-') + TARGET + ext
                print(version, name, hashlib.sha256((folder/name).read_bytes()).hexdigest())

    def one(case):
        group, label, expr, setup = case
        row = dict(group=group, case=label, expr=expr)
        for version, folder in [('new', directory), ('old', baseline)]:
            if not folder:
                continue
            try:
                sample = profile(folder, expr, setup)
                row.update({version+'_'+k: v for k, v in sample.items()})
                row[version+'_status'] = 'interrupt' if sample['interrupt'] else 'returned'
            except (AssertionError, RuntimeError) as error:
                row[version+'_status'] = 'error'
                row[version+'_error'] = str(error)[:350]
        return row

    with ThreadPoolExecutor(jobs) as workers:
        for row in workers.map(one, corpus()):
            rows.append(row)
            if len(rows) % 100 == 0:
                print(len(rows), 'cases completed', flush=True)
    with out.open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        writer.writerows(rows)
    print('new recovery', Counter(r['new_status'] for r in rows))
    failed = [r['case'] for r in rows if r['new_status'] != 'returned'
              or 'CAS resource limit' in r['new_answer']]
    missing = [r['case'] for r in rows if r['group'] == 'history' and
               (r.get('new_answer') == 'undef' or 'integrate(' in r.get('new_answer', '')
                or 'Error:' in r.get('new_answer', ''))]
    print('history with no answer, error or residual integral', missing)
    if baseline:
        print('old recovery', Counter(r['old_status'] for r in rows))
        same = [r for r in rows if r['new_status'] == r['old_status'] == 'returned' and
                r['new_answer'] == r['old_answer']]
        print('identical output', len(same), 'of', len(rows))
        for field in ('parse', 'ticks', 'allocations', 'peak', 'stack'):
            a, b = [[r[v+'_'+field] for r in same] for v in ('old', 'new')]
            changes = [y/x-1 for x, y in zip(a, b) if x]
            print(field, sum(a), sum(b), f'{sum(b)/sum(a)-1:+.2%}',
                  'median per-case', f'{statistics.median(changes):+.2%}')
    require(not failed and not missing, (failed, missing))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--corpus', type=Path, metavar='CSV', help='also run the history and write details')
    parser.add_argument('--baseline', type=Path, help='optional comparison build with @profile support')
    parser.add_argument('--jobs', type=int, default=4)
    args = parser.parse_args()
    if args.jobs < 1 or (args.baseline and not args.corpus):
        parser.error('jobs must be positive and --baseline needs --corpus')
    d = args.dir
    print('registered names checked', len(registry(d)), flush=True)
    for case in (rational_cases, derivative_cases, periodic_cases, floor_cases, slice_cases):
        print(case.__name__, exact_checks(d, case()), flush=True)
    for check in (point_modes, differential_checks, pole_checks, branch_checks, moment_checks,
                  supplemental_checks, recovery_checks):
        print(check.__name__, check(d), flush=True)
    if args.corpus:
        batch(d, args.corpus, args.baseline, args.jobs)


if __name__ == '__main__':
    main()
