#!/usr/bin/env python3
"""Check printed SH4 quantiles independently with high-precision probability integrals."""

from mpmath import mp
from run import build_dir, run


def probability(family, params, x):
    if family == 'normal':
        return mp.erfc(-x / mp.sqrt(2)) / 2
    n = mp.mpf(params[0])
    if family == 'student':
        p = mp.betainc(n / 2, mp.mpf('.5'), 0, n / (n + x * x), regularized=True) / 2
        return p if x < 0 else 1 - p
    if family == 'chisquare':
        assert x >= 0
        return mp.gammainc(n / 2, 0, x / 2, regularized=True)
    m = mp.mpf(params[1])
    assert x >= 0
    return mp.betainc(n / 2, m / 2, 0, n * x / (n * x + m), regularized=True)


def verify():
    mp.dps = 45
    groups = {
        'normal': [()],
        'student': [(1,), (2,), (3,), (5,), (10,), (29,), (120,)],
        'chisquare': [(1,), (2,), (3,), (5,), (12,), (101,)],
        'snedecor': [(1, 10), (5, 10), (12, 9), (9, 7), (3, 1), (6, 1)],
    }
    errors = []
    for family, cases in groups.items():
        commands = []
        for values in cases:
            for p in ('.0001', '.001', '.025', '.1', '.5', '.95', '.975', '.99', '.999', '.9999'):
                args = ','.join([*map(str, values), p])
                commands.append((f'{family}_icdf({args})', values, p))
        results = run(build_dir(), 'khicas50', [t[0] for t in commands], timeout=45)
        for (_, values, p), r in zip(commands, results):
            try:
                x = mp.mpf(r.answer)
                # The default screen prints nine significant digits. The true
                # inverse must lie in the rounding cell of the displayed value.
                delta = mp.power(10, mp.floor(mp.log10(abs(x))) - 8) / 2 if x else mp.mpf('1e-12')
                a, b = x - delta, x + delta
                if family in ('chisquare', 'snedecor'):
                    a = max(0, a)
                if (
                    not probability(family, values, a)
                    <= mp.mpf(p)
                    <= probability(family, values, b)
                ):
                    errors.append((r.expr, r.answer, str(probability(family, values, x))[:20]))
            except (ValueError, AssertionError):
                errors.append((r.expr, r.answer))
        print(f'{family}: {len(results)} quantiles, {sum(r.ticks for r in results)} ticks')
    for err in errors:
        print(*err)
    assert not errors, len(errors)
    limits = [
        'student_icdf(9,0)',
        'student_icdf(9,1)',
        'normal_icdf(0)',
        'normal_icdf(1)',
        'chisquare_icdf(5,0)',
        'snedecor_icdf(3,5,0)',
    ]
    results = run(build_dir(), 'khicas50', limits)
    assert [r.answer for r in results] == ['-infinity', '+infinity'] * 2 + ['0', '0']
    invalid = [
        'student_icdf(0,0)',
        'chisquare_icdf(0,0)',
        'snedecor_icdf(0,3,1)',
        'normal_icdf(2,-1,.5)',
        'normal_cdf(1,0,3)',
    ]
    for result in run(build_dir(), 'khicas50', invalid):
        assert 'Error' in result.answer, result
    print('6 endpoints, 5 invalid arguments')


if __name__ == '__main__':
    verify()
