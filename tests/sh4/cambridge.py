#!/usr/bin/env python3
"""Small, separately reported Cambridge cross-check. This is not a coverage estimate."""
import argparse
import csv
import math
from pathlib import Path

from check_work import check_parts, items
from oxford_math import calc, close, compare, quadrature, split_args
from run import TARGETS, build_dir, run
from stress import check_change


# The source may be a question paper (2007) or a mark scheme. The entries
# below isolate the integration in a question, not the whole solution.
PAPERS = {
    '07F': ('2007-06 9231/01', 'https://www.cienotes.com/wp-content/uploads/2018/06/9231_s07_qp_1.pdf'),
    '24M': ('2024-06 9709/31', 'https://www.cambridgeinternational.org/Images/567740-june-2024-mark-scheme-paper-31.pdf'),
    '24F': ('2024-06 9231/21', 'https://www.cambridgeinternational.org/Images/567729-june-2024-mark-scheme-paper-21.pdf'),
    '26F': ('2026-06 9231/21', 'https://dynamicpapers.com/paper/2026/12/9231_s26_ms_21/'),
}
# Each marker is part of a reviewed teaching expression. Separately check
# derivatives, numerical endpoints, changes of variable and parts identities.
PROBES = [
    ('07F', '2', 2, '8*pi*sqrt(x)*sqrt((1-1/x)^2+4/x),x,1,4', '160*pi/3', 'sqrt(x)+1/sqrt(x)'),
    ('07F', '5', 3, 'exp(x)^2/2,x,0,pi/2', '(exp(pi)-1)/4', 'exp(2*x)/2'),
    ('07F', '9 · I1', 4, '1/(4-x^2),x,0,1', 'ln(3)/4', '1/(4*(x+2))'),
    ('07F', '9 · I2', 4, '1/(4-x^2)^2,x,0,1', '(3*ln(3)+4)/96', '8*integrate('),
    ('24M', '8', 11, 'sin(2*x)/sqrt(1-sin(x)),x,pi,3*pi/2', '8/3-4*sqrt(2)/3', 'u=(1-sin(x))'),
    ('24M', '10b', 13, 'x*atan(2*x),x,1/2,sqrt(3)/2', '5*pi/48-sqrt(3)/8+1/8', '1/4-1/(4*(1+4*x^2))'),
    ('24M', '11b · x', 15, '1/(x*(300-x)),x', '(ln(x)-ln(300-x))/300', '1/(300*(300-x))'),
    ('24M', '11b · t', 15, '1/1495,x', 'x/1495', ''),
    ('24F', '4b · I2', 9, 'sech(x)^2,x,0,ln(3)', '4/5', ''),
    ('24F', '4b · I4', 9, 'sech(x)^4,x,0,ln(3)', '236/375', '(3/5)^2*4/5'),
    ('24F', '7a', 12, 'x/sqrt(1+x^2),x', 'sqrt(1+x^2)', 'u=(1+x^2)'),
    ('24F', '7b · 1', 12, '-1/x,x', '-ln(abs(x))', ''),
    ('24F', '7b · 2', 12, 'asinh(x),x', 'x*asinh(x)-sqrt(1+x^2)', 'x*asinh(x)-integrate('),
    ('26F', '2b · I0', 0, 'sin(pi*x),x,0,1', '2/pi', ''),
    ('26F', '2b · I2', 0, '(1+x)^2*sin(pi*x),x,0,1', '5/pi-4/pi^3', '5*pi-2*integrate('),
    ('26F', '3a', 0, 'sinh(x)^3,x', 'cosh(x)^3/3-cosh(x)', 'u=(cosh(x))'),
    ('26F', '3b', 0, 'cosh(x)/sinh(x),x', 'ln(abs(sinh(x)))', ''),
]
# A recurrence is not a completed symbolic integral. Verify these separately.
RECURRENCES = [
    ('07F', '9', 4, '1/(4-x^2)^n,x,0,1', 1, '8*n*integrate('),
    ('24F', '4a', 8, 'sech(x)^n,x,0,ln(3)', 2, '(n-1)*integrate('),
    ('26F', '2a', 0, '(1+x)^n*sin(pi*x),x,0,1', 2, 'pi^2*integrate('),
]


def evaluate_work(text, env):
    """Evaluate held definite integrals independently of their SH4 values."""
    if text.startswith('diff('):
        expr, var = split_args(text[5:-1])
        if var != 'x':
            raise AssertionError(text)
        return calc(expr, env)[1]
    while 'integrate(' in text:
        pos = text.index('integrate(')
        start = pos+len('integrate(')
        depth = 1
        for i in range(start, len(text)):
            depth += (text[i] == '(')-(text[i] == ')')
            if not depth:
                break
        if depth:
            raise AssertionError(text)
        expr, var, lo, hi = split_args(text[start:i])
        if var != 'x':
            raise AssertionError(text)
        value = quadrature(expr, calc(lo, env)[0], calc(hi, env)[0], env)
        text = text[:pos]+f'({value!r})'+text[i+1:]
    return calc(text, env)[0]


def check_relations(first, indices):
    equations = [line.split('=', 1) for line in items(first) if '=' in line]
    if not equations:
        raise AssertionError(f'missing recurrence: {first}')
    for n in indices:
        for left, right in equations:
            for x in ((.15, .43, .92) if left.startswith('diff(') else (.43,)):
                env = dict(pi=math.pi, n=n, x=x)
                a, b = evaluate_work(left, env), evaluate_work(right, env)
                if not close(a, b):
                    raise AssertionError(f'n={n}: {left} -> {a} vs {right} -> {b}')


def check_cambridge(directory, target):
    commands = [f'{fn}({r[3]})' for r in PROBES for fn in ('intsteps', 'int')]
    commands.extend(f'intsteps({r[3]})' for r in RECURRENCES)
    results = run(directory, target, commands, timeout=60)
    clean = [''.join(r.answer.split()) for r in results]
    rows = []

    def record(code, question, page, command, ref, first, last, check):
        paper, link = PAPERS[code]
        if page:
            link += f'#page={page}'
        rows.append([paper, question, command, check, ref, first, last, link])

    for i, (code, q, page, args, ref, marker) in enumerate(PROBES):
        steps, direct = clean[2*i:2*i+2]
        fields = items(steps)
        source, _, *bounds = split_args(args)
        if len(fields) != (3 if bounds else 2) or marker not in fields[0]:
            raise AssertionError(f'{args}: {steps}')
        first, F, last = fields[0], fields[1], fields[-1]
        for value, primitive in ((last, False), (direct, False), (F, True)):
            if compare(args, ref, value, primitive) != '通过':
                raise AssertionError(f'{args}: {value} vs {ref}')
        if bounds:
            env = dict(x=1., pi=math.pi)
            observed = quadrature(source, *(calc(t, env)[0] for t in bounds), env)
            if not close(calc(ref, env)[0], observed):
                raise AssertionError(f'{args}: {ref} vs {observed}')
        if 'u=(' in marker:
            if not check_change(source, bounds, first):
                raise AssertionError(first)
        if 'atan(' in source or source == 'asinh(x)':
            check_parts(source, items(first), bounds)
        if ' · I' in q and '=' in first:
            check_relations(first, (2,))
        record(code, q, page, commands[2*i], ref, first, last, '答案和原函数通过')
    for i, (code, q, page, args, index, marker) in enumerate(RECURRENCES):
        first, _, _ = items(clean[2*len(PROBES)+i])
        if marker not in items(first)[index]:
            raise AssertionError(f'missing reduction for {args}')
        check_relations(first, (2, 3, 5, 8))
        record(code, q, page, f'intsteps({args})[0][{index}]', '', first,
               items(first)[index], '递推等式通过')
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--csv', type=Path)
    args = parser.parse_args()
    rows = check_cambridge(args.dir, TARGETS[0])
    print(f'Cas50: {len(PROBES)} integral probes, {len(RECURRENCES)} recurrence probes passed')
    if args.csv:
        with args.csv.open('w', encoding='utf-8-sig', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['考季与分卷', '题号与分项', '测试输入', '检查', '积分参考式', '机内第一项', '答案或递推式', '资料'])
            writer.writerows(rows)


if __name__ == '__main__':
    main()
