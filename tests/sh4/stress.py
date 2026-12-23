"""Independent checks for the SH4 short arithmetic and integration rules."""
from fractions import Fraction
import math
import random
import re

from oxford_math import GL8, calc, lesson_parts, split_args
from run import run


def matrix(rows):
    return '[' + ','.join('[' + ','.join(map(str, r)) + ']' for r in rows) + ']'


def eliminate(rows):
    """Exact rational row operations, independent of the integer minor code."""
    n = len(rows)
    a = [[Fraction(x) for x in row] + [Fraction(i == j) for j in range(n)]
         for i, row in enumerate(rows)]
    det = Fraction(1)
    for j in range(n):
        i = next((i for i in range(j, n) if a[i][j]), None)
        if i is None:
            return 0, None
        if i != j:
            a[i], a[j] = a[j], a[i]
            det = -det
        pivot = a[j][j]
        det *= pivot
        a[j] = [x/pivot for x in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    return det, [row[n:] for row in a]


def matrix_cases():
    rng = random.Random(49824)
    for n in range(1, 11):
        for bound in (1, 5, 100, 50000, 2147483647):
            for mode in range(4):
                a = [[rng.randint(-bound, bound) for _ in range(n)] for _ in range(n)]
                if mode == 1:
                    a[0][0] = 0
                elif mode == 2 and n > 1:
                    a[-1] = a[0]
                elif mode == 3:
                    for i in range(n-1):
                        a[i][0] = 0
                det, inverse = eliminate(a)
                yield f'det({matrix(a)})', str(det)
                if n in (2, 3) and inverse:
                    yield f'inv({matrix(a)})', matrix(inverse)
    for n in (2, 3):
        for _ in range(18):
            a = [[Fraction(rng.randint(-18, 18), rng.randint(1, 7)) for _ in range(n)]
                 for _ in range(n)]
            det, inverse = eliminate(a)
            if det:
                yield f'inv({matrix(a)})', matrix(inverse)
    # Exercise all residual column counts in the packed integer product.
    for width in range(1, 18):
        a = [[rng.randint(-100, 100) for _ in range(9)] for _ in range(5)]
        b = [[rng.randint(-100, 100) for _ in range(width)] for _ in range(9)]
        out = [[sum(x*y for x, y in zip(r, col)) for col in zip(*b)] for r in a]
        yield f'{matrix(a)}*{matrix(b)}', matrix(out)
    # The seed sequence and truncation of negative fractions must be unchanged.
    for seed in (1, 12, 9231, 1234567):
        for bounds in (None, (-17, 4), (-2147483647, 2147483647)):
            yield f'srand({seed})', str(seed)
            state, values = seed, []
            for _ in range(56):
                state = (1664525*state+1013904223) % 2**31
                if bounds:
                    lo, hi = bounds
                    values.append(lo+((hi-lo+1)*state)//2**31)
                else:
                    values.append(int(Fraction(200*state, 2**31)-100))
            suffix = f',{lo},{hi}' if bounds else ''
            yield f'ranm(7,8{suffix})', matrix([values[i:i+8] for i in range(0, 56, 8)])


def pole_cases():
    """Signs from each side of a known simple pole, with forward and reversed bounds."""
    def bound(q):
        return '0' if q == 0 else f'({q})*pi'

    for name, fn in [('tan', math.tan), ('sec', lambda x: 1/math.cos(x)),
                     ('cot', lambda x: 1/math.tan(x)), ('csc', lambda x: 1/math.sin(x))]:
        for multiple in (-2, 0, 1):
            z = Fraction(multiple) + (Fraction(1, 2) if name in ('tan', 'sec') else 0)
            half = Fraction(1, 2)
            spans = [(z-half, z), (z, z+half), (z-half, z+half), (z, z+1), (z, z+2)]
            for j, (lo, hi) in enumerate(spans):
                a = (-2, 1, 3)[(j+multiple) % 3]
                k = 3 if j % 2 else -2
                left, right = bound(lo/a), bound(hi/a)
                # Inspect both sides of every pole that belong to this open
                # interval. Only the sign is sampled, never the pole location.
                values = [fn((float(p)+eps)*math.pi) for p in (z, z+1, z+2)
                          for eps in (-.001, .001) if lo < float(p)+eps < hi]
                for n in (1, 2, 3, 4):
                    expr = f'({k})*{name}({a}*x)^{n}'
                    for direction, l, h in [(1, left, right), (-1, right, left)]:
                        signs = {direction*a*k*y**n > 0 for y in values}
                        answer = 'undef' if len(signs) == 2 else ('+infinity' if True in signs else '-infinity')
                        yield f'int({expr},x,{l},{h})', answer


def check_poles(directory, target):
    cases = list(pole_cases())
    cmds = [f'{name}({e[4:]}' for e, _ in cases for name in ('int', 'intsteps')]
    results = run(directory, target, cmds, timeout=90)
    for i, (expr, answer) in enumerate(cases):
        direct, steps = results[2*i:2*i+2]
        text = ''.join(steps.answer.split())
        if not text.startswith('list[') or not text.endswith(']'):
            raise AssertionError(f'{expr} returned {text}')
        work, primitive, _, last = lesson_parts(text, True)
        first = work[0]
        if answer != direct.answer or answer != last or not ('limit(' in first or first.endswith('=0')):
            raise AssertionError(f'{expr}: {text}, direct {direct.answer}, expected {answer}')
        for x in (.271, .503, 1.137):
            y = calc(primitive, dict(x=x, pi=math.pi))[1]
            expected = calc(split_args(expr[4:-1])[0], dict(x=x, pi=math.pi))[0]
            if not math.isclose(y, expected, rel_tol=1e-7, abs_tol=5e-8):
                raise AssertionError(f'{expr}, {primitive}, x={x}: {y} != {expected}')
    return len(cases)


def integrals():
    """Generate different coefficients, variables, signs and orientations."""
    for n in range(2, 11):
        for m in range(n+1):
            if n <= 6 or m in (0, 2, n-3, n):
                pieces = [f'{name}(2*x+1)^{power}' for name, power in
                          (('sin', m), ('cos', n-m)) if power]
                yield '*'.join(pieces), '1/5', '3/4'
    for n in range(1, 4):
        for name in ('sin', 'cos', 'exp'):
            yield f'(x^{n})*{name}(-2*x+1)', '-1/3', '2/3'
        yield f'(x^{n})*ln(2*x)', '3/8', '5/4'
        yield f'(2*x-3)^2*exp(-{n}*x)', '-1/4', '1/2'
        yield f'(5*x+3)^{n}/(2*x+3)', '1/4', '3/5'
        yield f'x^{n}*sqrt(5-2*x)', '2', '1/4'
        yield f'x^{2*n+1}/sqrt(2*x^2+1)', '3/2', '1/2'
        yield f'(x^{n})*cos(3*x)^2', '0', 'pi/3'
    for d in (2, 3, 4, 5, 6, 12):
        for k in (-d-1, -1, 1, d+1):
            yield f'(3*x^({k}/{d})-x^2+2)', '1/4', '7/4'
    for d in (3, 5):
        for n in (1, 2, 3):
            yield f'2/surd(x,{d})^{n}', '-3', '-1'
            yield f'surd(x,{d})^{n}', '-2', '-1/2'
    for a in (1, 2, 3):
        yield f'(2+{a}*cot(x/2))*csc(x/2)^4', 'pi/3', '2*pi/3'
        yield f'(1-{a}*tan(x)^2)^2*sec(x)^2', 'pi/4', '-pi/4'
        yield f'csc(x)^2/({a}+cot(x))^2', 'pi/6', 'pi/3'
        yield f'(2-{a}*csc(2*x))^2', '1/2', '1'
        yield f'(2+{a}*sec(x))^2', '-1/2', '1/3'
        yield f'cos(x)^3/({a}+sin(x))^(3/2)', '0', 'pi/2'
        yield f'{a}*sin(2*x)/(2+sin(x)^2)', 'pi/2', '0'
        yield f'{a}*cos(x)/(3+cos(x)^2)', 'pi/6', 'pi/2'
        yield f'({a}*sin(x)+2)^2', 'pi/6', 'pi/2'
        yield f'({a}*cos(x)-3)^2', '0', 'pi/2'
        yield f'({a}*cosh(2*x)+1)*cosh(2*x)', '-1/3', '2/3'
        yield f'(({a}*sinh(x)-3)/cosh(x))^2', 'ln(2)', 'ln(3)'
        yield f'({a}*x+1)/((2*x-3)*(x+4))', '-1', '1'
        yield f'(x+{a})/(4*x^2+4*x+5)', '0', '3/2'
        yield f'ln(3-{a}*x)^2', '-2', '1/4'
        yield f'{a}*sqrt(4*x^2+4)', '-1', '2'
        yield f'{a}*sqrt(1-x^2)', '-1/2', '3/4'
        yield f'{a}*x*acosh(x)/sqrt(x^2-1)', '5/4', '3'
        yield f'{a}*asin(x)/sqrt(1-x^2)', '-1/2', '1/2'
        yield f'{a}*sqrt(x+3)/(x-1)', '2', '6'
        yield f'{a}/(sqrt(2*x+3)+sqrt(2*x-1))', '1', '4'
        yield f'{a}/(x^2*sqrt(x^2-1))', '2', '4'
        yield f'{a}*sqrt(1+4/x^2)', '1', '3'
        yield f'2*exp({a}*x)*cosh(x)', '-1/4', '1/2'
        yield f'3*exp({a}*x)*sin(2*x)', '1/5', '1/2'
        yield f'{a}/(exp(2*x)+3)', '0', 'ln(2)'
    yield '(sqrt(x)*cos(3*x))^2', '0', 'pi/6'
    yield 'sqrt((2*x^2-x)^2+(sqrt(8)*x^(3/2))^2)', '1', '2'
    yield 'sqrt((3*x^(3/2))^2+(6*x^(11/4))^2)', '1/4', '1'
    yield '3*(x^2+1)*ln(x)+2/(x^2+1)', '1', '2'
    for a in (1, 2, 3):
        yield f'sin(2*x)/sqrt({a}-sin(x))', 'pi', '3*pi/2'
        yield f'3*sin(4*x)/sqrt({a}+cos(2*x))', 'pi/4', '0'
        yield f'cos(x)*sin(x)/sqrt({a}-sin(x))', 'pi', '3*pi/2'
        yield f'-3*x*atan({a}*x)', '-1', '1/2'
        yield f'2*asinh({a}*x+1)', '-2', '1'
        yield f'acosh({a}*x-1)', '3', '4'
        yield f'sqrt(x)*sqrt(1+{2*a}/x+{a*a}/x^2)', '4', '1'
    for n in range(3, 13):
        yield f'2*sech(2*x)^{n}', '0', 'ln(3)/2'
        yield f'-1/cosh(2*x)^{n}', '1/2', '0'
        if n % 2:
            yield f'3*sinh(x)^{n}', '-1/2', '1/3'
            yield f'-cosh(2*x)^{n}', '0', 'ln(2)/2'
    for n in (2, 3, 4, 5):
        yield f'1/(4-x^2)^{n}', '0', '1'
        yield f'2/(4+x^2)^{n}', '2', '-1'
    for n in range(9):
        yield f'(2*x+1)^{n}*sin(pi*x)', '0', '1'
        yield f'3*(x-2)^{n}*cos(2*pi*x)', '1/3', '-1/2'
    yield 'sqrt(x)*sqrt(1-4/x+4/x^2)', '1', '3'
    yield 'sqrt(x)*abs(1-2/x)', '3', '1'
    yield 'sqrt(x)*sqrt(1-4/x+4/x^2)', '1', '2'


def check_change(expr, limits, fields):
    """Verify each displayed change, including direction and transformed limits."""
    first = ','.join(fields)
    changes = 0
    for i, item in enumerate(fields):
        # A reduction may start with a derivative identity. A substitution
        # instead has a definition immediately before the differential.
        if not i or not item.startswith('diff('):
            continue
        if i + 1 >= len(fields) or not fields[i+1].startswith('integrate('):
            raise AssertionError(f'incomplete substitution: {first}')
        eq, rhs = fields[i-1].split('=', 1)
        diff, slope = item.split('=', 1)
        base, var = split_args(diff[5:-1])
        transformed, newvar, *bounds = split_args(fields[i+1][10:-1])
        reverse = eq == 'x'
        if (eq, var) != (('x', newvar) if reverse else (newvar, 'x')):
            raise AssertionError(first)

        def evaluate(text, name='x', at=1., derivative=False):
            symbol = 'x' if derivative else 'point'
            unified = re.sub(r'\b'+re.escape(name)+r'\b', symbol, text)
            return calc(unified, dict(pi=math.pi, point=at, x=at))[int(derivative)]

        def check(a, b):
            if not math.isclose(a, b, rel_tol=1e-7, abs_tol=5e-8):
                raise AssertionError(f'{expr} -> {first}: {a} != {b}')

        if bounds:
            if not limits or len(bounds) != 2:
                raise AssertionError(first)
            for old, new in zip(limits, bounds):
                t, u = evaluate(old), evaluate(new)
                check(evaluate(rhs, var, u if reverse else t), t if reverse else u)
        elif limits:
            raise AssertionError(f'missing change of bounds in {first}')
        if limits:
            l, h = (evaluate(z) for z in (bounds if reverse else limits))
            points = [l+(h-l)*k/11 for k in range(1, 11)]
        else:
            points = [.125, .25, .375, .5, .75, 1.25, 2.25, 2.5, 3.25, 4.5, 5.5]
        verified = 0
        for point in points:
            try:
                image = evaluate(rhs, var, point)
                check(image, evaluate(base, var, point))
                d = evaluate(slope, var, point)
                check(d, evaluate(base, var, point, True))
                old = evaluate(expr, 'x', image if reverse else point)
                new = evaluate(transformed, newvar, point if reverse else image)
                check(old*d if reverse else old, new if reverse else new*d)
                verified += 1
            except (ValueError, ArithmeticError):
                if limits:
                    raise
        if verified < 3:
            raise AssertionError(f'insufficient domain for {first}')
        changes += 1
    return changes


def check_angles(directory, target):
    """Table values at exact multiples of pi/12, including negative and large turns."""
    rows = []
    for k in (*range(-50, 51), 1000, -1000, 214748365, -214748365):
        for arg in (f'{k}*pi/12', f'({k}/12)*pi'):
            for name, f in [('sin', math.sin), ('cos', math.cos), ('tan', math.tan)]:
                pole = name == 'tan' and (k-6) % 12 == 0
                rows.append((f'{name}({arg})', None if pole else f((k % 24)*math.pi/12)))
    results = run(directory, target, (e for e, _ in rows))
    for result, (expr, expected) in zip(results, rows):
        if expected is None:
            ok = result.answer in ('oo', 'infinity')
        else:
            value = calc(result.answer, dict(pi=math.pi))[0]
            ok = math.isclose(value, expected, rel_tol=1e-8, abs_tol=1e-9)
        if not ok:
            raise AssertionError(f'{expr}: {result.answer} vs {expected}')
    return len(rows)


def check_reductions(directory, target):
    """Check high powers and the first displayed reduction before integration."""
    exprs = [f'{k}*{f}({a}*x+{b})^{n}'
             for k, a, b in [(1, 1, 0), (-3, 2, 1), (5, -2, 0), (-2, -3, 1)]
             for f in ('sec', 'csc', 'cot', 'tan') for n in range(1, 9)]
    results = run(directory, target, (f'intsteps({e},x)' for e in exprs))
    for expr, r in zip(exprs, results):
        text = ''.join(r.answer.split())
        if not text.startswith('list[') or not text.endswith(']'):
            raise AssertionError(f'{expr}: {text}')
        work, primitive, _, _ = lesson_parts(text, False)
        first = work[0]
        parts = re.fullmatch(r'(.+)([+-])integrate\((.+),x\)', first)
        change = check_change(expr, (), work)
        if int(expr[-1]) > 2 and not (change or parts):
            raise AssertionError(f'missing reduction for {expr}: {first}')
        for x in (.158, .23, .47, 1.124, 2.341):
            env = dict(x=x, pi=math.pi)
            expected = calc(expr, env)[0]
            values = [calc(primitive, env)[1]]
            if parts:
                product, sign, remainder = parts.groups()
                values.append(calc(product, env)[1]+(1 if sign == '+' else -1)*calc(remainder, env)[0])
            for y in values:
                if not math.isclose(y, expected, rel_tol=1e-6, abs_tol=1e-6):
                    raise AssertionError(f'{expr}: {text}, x={x}: {y} != {expected}')
    return len(results)


def check_rule(expr, lo, hi, outputs):
    env = dict(x=1., pi=math.pi)
    left, right = (calc(t, env)[0] for t in (lo, hi))
    answers = [''.join(r.answer.split()) for r in outputs]
    if not answers[0].startswith('list[') or not answers[0].endswith(']'):
        raise AssertionError(f'{expr} returned {answers[0]}')
    work, primitive, _, value = lesson_parts(answers[0], True)
    check_change(expr, (lo, hi), work)
    for i in range(1, 10):
        env['x'] = left+(right-left)*(i+.17)/11
        expected = calc(expr, env)[0]
        for formula in (primitive, answers[1]):
            derivative = calc(formula, env)[1]
            if not math.isclose(derivative, expected, rel_tol=1e-7, abs_tol=5e-8):
                raise AssertionError(f'{expr} -> {formula} at {env["x"]}: {derivative} vs {expected}')
    # Independent composite Gauss-Legendre quadrature on the stated interval.
    # All examples here have smooth integrands, including in reverse order.
    width = (right-left)/16
    total = []
    for j in range(16):
        center = left+(j+.5)*width
        for z, w in GL8:
            for sign in (-1, 1):
                env['x'] = center+sign*z*width/2
                total.append(w*calc(expr, env)[0])
    expected = math.fsum(total)*width/2
    for answer in (value, answers[2]):
        actual = calc(answer, env)[0]
        if not math.isclose(actual, expected, rel_tol=1e-7, abs_tol=5e-8):
            raise AssertionError(f'{expr}, {lo}..{hi} -> {answer}: {actual} vs {expected}')


def check_rules(directory, target):
    rows = list(integrals())
    commands = []
    for expr, lo, hi in rows:
        commands += [f'intsteps({expr},x,{lo},{hi})', f'int({expr},x)', f'int({expr},x,{lo},{hi})']
    results = run(directory, target, commands, timeout=90)
    for i, args in enumerate(rows):
        try:
            check_rule(*args, results[3*i:3*i+3])
        except (KeyError, ArithmeticError, ValueError, SyntaxError) as error:
            raise AssertionError(f'{args}: {[r.answer for r in results[3*i:3*i+3]]}') from error
    return len(rows)
