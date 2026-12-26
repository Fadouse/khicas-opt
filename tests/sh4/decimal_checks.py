"""Decimal solver families, independent root sets and direct console entry on SH4."""
from collections import Counter
from decimal import Decimal, localcontext
from itertools import product
import re

from run import RESULT, guest, run


def equations():
    # Vary signs, powers of two, non-binary fractions, spelling, and names.
    for n, (a, b, c) in enumerate(product(
            ('-4.75', '-0.2', '0.125', '0.5', '1.1', '2.375', '7.25', '9.8'),
            ('-3.75', '0.0', '0.2', '1.5'), ('-3.2', '0.0', '0.25', '1.03'))):
        x = 'xty'[n % 3]
        mul = '*' if n % 2 else ''
        expr = f'{a}{mul}{x}^2+{b}{mul}{x}+{c}'.replace('+-', '-')
        suffix = ('' if n // 2 % 2 else '=0') + ('' if n // 4 % 2 else ',' + x)
        yield f'solve({expr}{suffix})', (a, b, c)
    for a, b, c in (('0.5', '-1.0', '0.5'), ('-0.25', '1.0', '-1.0'),
                    ('2.25', '-3.0', '1.0'), ('0.75', '-3.0', '3.0')):
        expr = f'{a}*x^2+{b}*x+{c}'.replace('+-', '-')
        yield f'solve({expr},x)', (a, b, c)
    for b, c in product(('-5.75', '0.125', '1.1', '7.2'), ('-3.8', '0.2', '4.5')):
        expr = f'{b}x+{c}'.replace('+-', '-')
        yield f'solve({expr})', ('0', b, c)


def real_roots(coefficients):
    with localcontext() as ctx:
        ctx.prec = 70
        a, b, c = map(Decimal, coefficients)
        if not a:
            return [-c / b]
        d = b * b - 4 * a * c
        if d < 0:
            return []
        r = d.sqrt()
        return sorted({(-b - r) / (2 * a), (-b + r) / (2 * a)})


def compare(expr, answer, expected, digits=9):
    match = re.fullmatch(r'(?:list)?\[([^\[\]]*)\]', answer.strip())
    if not match:
        raise AssertionError((expr, answer))
    actual = [Decimal(t) for t in match[1].split(',')] if match[1].strip() else []
    # Each fixture is well conditioned. Compare *all* roots in display order,
    # allowing the last printed digit and a small absolute error near zero.
    tol = Decimal(10) ** (1 - digits)
    if len(actual) != len(expected) or any(
            not x.is_finite() or abs(x - r) > tol * max(1, abs(r))
            for x, r in zip(actual, expected)):
        raise AssertionError((expr, actual, expected, digits))


def check_decimals(directory, target):
    cases = [(expr, real_roots(abc)) for expr, abc in equations()]
    run(directory, target, ['@history'])
    run(directory, target, ['@tokens'])
    pages = (0, 0xa5, 0xff)
    for byte in pages:
        results = run(directory, target, ['@lookup', *(expr for expr, _ in cases)], page_byte=byte)
        for row, (expr, roots) in zip(results, cases, strict=True):
            compare(expr, row.answer, roots)

    # Run the same direct entry, EXE, formula view and EXIT loop as the
    # calculator. A new call must still see the correct history afterwards.
    calls = []
    for a, b, c in (('0.75', '1.125', '-0.375'), ('2.5', '-3.75', '-0.75')):
        body = f'{a}x^2 + {b}x + {c}'.replace('+ -', '- ')
        for syntax in (body, body + ',x', body.replace('x', '*x') + '=0,x'):
            calls.append(('solve(' + syntax + ')', real_roots((a, b, c))))
    checks = 0
    for digits, positive in ((9, False), (19, False), (28, False), (9, True)):
        setup = [f'Digits:={digits}']
        if positive:
            setup.append('assume(x>0)')
        recovery = 'solve(7*x=1,x)'
        batch = [*setup, *('@console:' + expr for expr, _ in calls), recovery]
        log = guest(directory, target, batch)
        rows = RESULT.findall(log)
        outputs = re.findall(r'^CONSOLE\t(.*)$', log, re.M)
        if (not log.endswith('DONE\n') or len(rows) != len(setup) + 1 or
                rows[0][5] != str(digits) or rows[-1][5] != 'list[1/7]' or
                any(row[4] != '0' for row in rows)):
            raise AssertionError(log[-480:])
        for answer, (expr, roots) in zip(outputs, calls, strict=True):
            compare(expr, answer, [r for r in roots if not positive or r > 0], digits)
            checks += 1
    # Vary the length of a single token independently of the equation.
    # The console must neither truncate the submitted line nor change its roots.
    expr, expected = calls[1]
    spaces = (124, 125, 126, 127, 128, 129, 254, 255, 256, 511, 1023, 1600)
    wide = [expr.replace('solve(', 'solve(' + ' ' * n, 1) for n in spaces]
    log = guest(directory, target, ['@console:' + line for line in wide])
    answers = re.findall(r'^CONSOLE\t(.*)$', log, re.M)
    if not log.endswith('DONE\n') or len(answers) != len(wide):
        raise AssertionError(('long console input', log[-240:]))
    for line, value in zip(wide, answers, strict=True):
        compare(line, value, expected)

    # Keep the same history, editor, allocator and CAS context while rolling
    # out old lines. The short-input steady state must not retain new blocks.
    block = ['@console:' + expr] * 16 + ['1+1']
    log = guest(directory, target, block * 8)
    outputs = re.findall(r'^CONSOLE\t(.*)$', log, re.M)
    probes = RESULT.findall(log)
    if (not log.endswith('DONE\n') or len(outputs) != 128 or len(probes) != 8 or
            any(row[4] != '0' or row[5] != '2' for row in probes)):
        raise AssertionError(log[-240:])
    for value in outputs:
        compare(expr, value, expected)
    heaps = [int(row[6]) for row in probes]
    if len(set(heaps[2:])) != 1:
        raise AssertionError(('growing console heap', heaps))
    return dict(equations=len(cases), root_counts=dict(Counter(len(r) for _, r in cases)),
                page_bytes=pages, comparisons=len(cases) * len(pages), console=checks,
                history_entries=len(outputs), long_entries=len(wide), heap_every_16=heaps)
