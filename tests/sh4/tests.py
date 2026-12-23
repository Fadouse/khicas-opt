#!/usr/bin/env python3
"""Regression, reference arithmetic, recovery and soak tests for the Cas50 add-in."""
import argparse
import math
import random
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path

from run import HERE, ROOT, TARGETS, build_dir, guest, run
from alevel import FORMS, check_integrals
from stress import check_angles, check_poles, check_reductions, check_rules, matrix_cases


CASES = [
    # Negative and unknown inputs must not acquire the wrong principal log
    # or lose the excluded denominator at x=1.
    ('simplify(ln(x)-ln(-x))', 'ln(x)-ln(-x)'),
    ('simplify(ln(abs(x^2-1))-ln(abs(x-1)))', 'ln(abs((x^2-1)/(x-1)))'),
    ('simplify([[ln(abs(x^2-1))-ln(abs(x-1)),ln(16)]])', '[[ln(abs((x^2-1)/(x-1))),4*ln(2)]]'),
    ('simplify([[],[]])', '[[],[]]'),
    ('int((1-cos(x))/x^2,x,0,+infinity)', 'pi/2'),
    ('int((cos(2*x)-cos(3*x))/x^2,x,0,+infinity)', 'pi/2'),
    ('int((exp(-2*x)-exp(-6*x))/x,x,0,+infinity)', 'ln(3)'),
    ('int(1/(2*x-3)^2,x,0,3)', '+infinity'),
    ('int(1/(2*x-3)^2,x,3,0)', '-infinity'),
    ('int(-1/(2*x-3)^2,x,0,3)', '-infinity'),
    ('int(1/(x-2)^2,x,2,4)', '+infinity'),
    ('int(1/(x-2)^2,x,-1,1)', '2/3'),
    ('Digits:=12', '12'),
    ('int(3/(k-2*x)^2,x,1,4)', '((((-2+k)*(-8+k))>0)?9/((-2+k)*(-8+k)):undef)'),
    ('Digits', '12'),
    ('simplify(0.5*x+0.5*x)', 'x'),
    ('Digits:=9', '9'),
    ('evalf(pi,20)', '3.141592653589793238462643383'),
    ('evalf(-sqrt(2),40)', '-1.41421356237309504880168872420969807856967187538'),
    ('Digits', '9'),
    ('int(1/x,x,-1,1)', 'undef'),
    ('simplify((x^2-1)/(x-1))', 'x+1'),
    ('simplify((x^2-y^2)/(x-y))', 'x+y'),
    ('simplify((x+1)^2-x^2-2*x-1)', '0'),
    ('simplify((x^2-1)/(x-1)=x+1)', 'x+1=(x+1)'),
    ('simplify((x+1)!/x!)', 'x+1'),
    ('simplify(0.5*x+0.5*x)', 'x'),
    ('simplify(1.5*x+2.5*x)', '4.0*x'),
    ('simplify(sin(x)^2+cos(x)^2)', '1'),
    ('simplify(sin(x)^2+cos(x)^2-1)', '0'),
    ('simplify(1-sin(x)^2)', 'cos(x)^2'),
    ('simplify(cos(x)^2-sin(x)^2)', 'cos(2*x)'),
    ('simplify(sin(x)^2-cos(x)^2)', '-cos(2*x)'),
    ('simplify(2*cos(x)*sin(x))', 'sin(2*x)'),
    ('simplify(sin(x)/cos(x))', 'tan(x)'),
    ('simplify(exp(x+y)/exp(x))', 'exp(y)'),
    ('simplify(exp(2*x)*exp(3*x))', 'exp(5*x)'),
    ('simplify(exp(x)*exp(-x))', '1'),
    ('simplify(exp(pi/2)^2)', 'exp(pi)'),
    ('simplify(exp(x)^2*exp(y))', 'exp(2*x+y)'),
    ('simplify(exp(x^2)^2)', 'exp(2*x^2)'),
    ('simplify(exp(2*x)^(-2))', 'exp(-4*x)'),
    ('simplify(ln(abs(x))-ln(abs(x+1)))', 'ln(abs(x/(x+1)))'),
    ('simplify(ln(2)/2+ln(3)/2)', 'ln(6)/2'),
    ('simplify(ln(1/2)+ln(1/3))', '-ln(6)'),
    ('simplify(3*ln(2)-2*ln(3))', 'ln(8/9)'),
    ('simplify((x+3)!/(x+1)!)', 'x^2+5*x+6'),
    ('simplify(x!/(x+1)!)', '1/(x+1)'),
    ('tan(atan(x))', 'x'), ('tan(-2*x)', '-tan(2*x)'), ('tan(pi*x)', 'tan(pi*x)'),
    ('angle_radian(0)', '0'), ('tan(45)', '1'), ('cos(60)', '1/2'), ('sin(30)', '1/2'),
    ('angle_radian(1)', '1'), ('tan(pi/4)', '1'),
    ('atan(26794919/100000000)', 'atan(26794919/100000000)'),
    ('atan(2-sqrt(3))','pi/12'),
    ('asin((-sqrt(2)+sqrt(6))/4)','pi/12'),
    ('acos((sqrt(2)+sqrt(6))/4)','1/12*pi'),
    ('1/7/(-4775/147)', '-21/4775'),
    ('simplify(ln(8)*exp(x)^2)', '3*exp(2*x)*ln(2)'),
    ('simplify(exp(x)^2*(sin(x)^2+cos(x)^2))', 'exp(2*x)'),
    ('simplify(sqrt(exp(2*x)))', 'exp(x)'),
    ('simplify(sqrt(exp(2*i*x)))', 'sqrt(exp(2*i*x))'),
    ('simplify(sqrt(8)+sqrt(18))', '5*sqrt(2)'),
    ('simplify(sqrt(12)*sqrt(3))', '6'),
    ('simplify(sqrt(x^2))', 'abs(x)'),
    ('simplify(ln(1/8))', '-3*ln(2)'),
    ('simplify(ln(2^124))', '124*ln(2)'),
    ('simplify(ln(3^40)/ln(3^10))', '4'),
    ('simplify(ln(8/27)/ln(2/3))', '3'),
    ('simplify(ln(4294967295^2))', '2*ln(4294967295)'),
    ('simplify(ln(18446744073709551615))', 'ln(18446744073709551615)'),
    ('simplify(ln(3^40+1))', 'ln(12157665459056928802)'),
    ('simplify(ln(3486784402))', 'ln(3486784402)'),
    ('simplify(ln(8/27))', '3*ln(2/3)'),
    ('simplify(ln(8/9))', 'ln(8/9)'),
    ('simplify(ln(27)/ln(9))', '3/2'),
    ('simplify(ln(8)/ln(2))', '3'),
    ('simplify(ln(12)-ln(3))', '2*ln(2)'),
    ('simplify(ln(2)+ln(3))', 'ln(6)'),
    ('simplify(ln(sqrt(8)))', '3*ln(2)/2'),
    ('simplify(ln(exp(x)/exp(y)))', 'x-y'),
    ('simplify(ln(exp(x)))', 'x'),
    ('simplify(ln(x^2))', '2*ln(abs(x))'),
    ('simplify(ln((x+1)^2))', '2*ln(abs(x+1))'),
    ('simplify(ln(-1/2))', 'i*pi-ln(2)'),
    ('simplify(ln(0))', '-infinity'),
    ('simplify(ln(2^(12*i)))', 'ln(2^(12*i))'),
    ('complex_mode(1)', '1'),
    ('simplify(ln(x^2))', 'ln(x^2)'),
    ('simplify(ln(1/x))', 'ln(1/x)'),
    ('simplify(ln(x)+ln(y))', 'ln(x)+ln(y)'),
    ('simplify(ln(exp(i*x)))', 'ln(exp(i*x))'),
    ('complex_mode(0)', '0'),
    ('complex_variables(1)', '1'),
    ('simplify(sqrt(exp(x)))', 'sqrt(exp(x))'),
    ('simplify(exp(2*i*x)^(1/3))', 'exp(2*i*x)^(1/3)'),
    ('subst(simplify(sqrt(exp(2*i*x))),x=pi)', '1'),
    ('simplify(ln(exp(x)))', 'ln(exp(x))'),
    ('simplify(ln(2^x))', 'ln(2^x)'),
    ('simplify(ln(1/x))', 'ln(1/x)'),
    ('simplify(ln(x)+ln(y))', 'ln(x)+ln(y)'),
    ('complex_variables(0)', '0'),
    ('simplify([x+x,ln(4),sqrt(2)^2])', '[2*x,2*ln(2),2]'),
    ('simplify([[ln(8),0.5*x+0.5*x],[sin(x)^2+cos(x)^2,(x^2-1)/(x-1)]])',
     '[[3*ln(2),x],[1,x+1]]'),
    ('simplify(matrix(2,2,[x+x,ln(4),sqrt(8),sin(x)^2+cos(x)^2]))',
     '[[2*x,2*ln(2)],[2*sqrt(2),1]]'),
    ('simplify([[0/0,1],[1,x+x]])', '[[undef,1],[1,2*x]]'),
    ('simplify([[1,2,3],[2,4,6]])', '[[1,2,3],[2,4,6]]'),
    ('rref([[1,2,3],[2,4,6]])', '[[1,2,3],[0,0,0]]'),
    ('simplify([[x,1],[1,x]]*inv([[x,1],[1,x]]))', '[[1,0],[0,1]]'),
    ('simplify([[cos(x),-sin(x)],[sin(x),cos(x)]]*[[cos(x),sin(x)],[-sin(x),cos(x)]])',
     '[[1,0],[0,1]]'),
    ('[[50000,-50000],[-100000,0]]*[[50000,50000],[50000,-50000]]',
     '[[0,5000000000],[-5000000000,-5000000000]]'),
    ('det([[2147483647,-2147483647],[2147483647,2147483647]])', '9223372028264841218'),
    ('A:=[[1/2,1/3],[1/4,2/3]]', '[[1/2,1/3],[1/4,2/3]]'),
    ('A*A', '[[1/3,7/18],[7/24,19/36]]'),
    ('A', '[[1/2,1/3],[1/4,2/3]]'),
    ('purge(A)', '[[1/2,1/3],[1/4,2/3]]'),
    ('A', 'A'),
    ('inv([[1,2],[3,4]])', '[[-2,1],[3/2,-1/2]]'),
    ('normal((x^3-1)/(x-1))', 'x^2+x+1'),
    ('factor(x^4-1)', '(x-1)*(x+1)*(x^2+1)'),
    ('expand((x+1)^4)', 'x^4+4*x^3+6*x^2+4*x+1'),
    ('expand((x+y)^3*(x-y))', 'x^4+2*x^3*y-2*x*y^3-y^4'),
    ('gcd(x^20-1,x^15-1)', 'x^5-1'),
    ('diff(ln(x^2+1),x)', '2*x/(x^2+1)'),
    ('integrate(x^2,x)', 'x^3/3'),
    ('integrate(x^2,x,0,3)', '9'),
    ('limit((1-cos(x))/x^2,x,0)', '1/2'),
    ('series(sin(x),x=0,5)', 'x-1/6*x^3+1/120*x^5+x^6*order_size(x)'),
    ('laplace(t^2,t,s)', '2/s^3'),
    ('ilaplace(1/s^2,s,t)', 't'),
    ('sum(k^2,k,1,100)', '338350'),
    ('solve(x^2-5*x+6=0,x)', 'list[2,3]'),
    ('solve([x+y=5,2*x-y=1],[x,y])', 'list[[2,3]]'),
    ('quartile1([1,2,3,4])', '1.0'),
    ('quartile3([1,2,3,4])', '3.0'),
    ('comb(-5,4)', '70'),
    ('comb(3,9)', '0'),
    ('nCr(10,2)', '45'),
    ('nPr(10,2)', '90'),
    ('1000!/999!', '1000'),
]


def matrix(rows):
    return '[' + ','.join('[' + ','.join(map(str, row)) + ']' for row in rows) + ']'


def reference_cases():
    rng = random.Random(50)
    for _ in range(60):
        m, n, p = (rng.randint(2, 5) for _ in range(3))
        bound, den = rng.choice([(12, 1), (100000, 1), (15, 7), (2, 1)])

        def numbers(height, width):
            return [[Fraction(rng.randint(-bound, bound), rng.randint(1, den))
                     for _ in range(width)] for _ in range(height)]

        a, b = numbers(m, n), numbers(n, p)
        product = [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]
        yield f'{matrix(a)}*{matrix(b)}', matrix(product)
    for _ in range(20):
        a, b, c, d = (rng.randint(-2147483647, 2147483647) for _ in range(4))
        yield f'det([[{a},{b}],[{c},{d}]])', str(a*d-b*c)
    for n in (0, 1, 2, 11, 12, 13, 20, 30, 50, 100):
        yield f'{n}!', str(math.factorial(n))
    for n in (1, 7, 12, 20, 50, 100, 500):
        for k in sorted({0, 1, n//2, n-1, n}):
            yield f'comb({n},{k})', str(math.comb(n, k))
            if n <= 100:
                yield f'perm({n},{k})', str(math.perm(n, k))
    for base in (2, 3, 5, 6, 10, 11):
        for n in range(2, 65):
            if base != 2 and base**n >= (1 << 64):
                break
            yield f'simplify(ln({base}^{n}))', f'{n}*ln({base})'


def integer_log_cases():
    # Probe the powers and their neighbours. The oracle tries all exponents
    # downwards and verifies each candidate with Python arbitrary precision.
    rng = random.Random(1958)
    samples = set()
    for _ in range(160):
        n = rng.randint(2, 47)
        value = rng.randint(2, int((2**64-1)**(1/n))) ** n
        samples.update((value-1, value, value+1))
    samples.update(rng.randrange(2**32, 2**64) for _ in range(110))
    samples.update([4294967295**2, 2**64-1, 2**63+1, 2**63-1, 4294967294**2, 2**32+1, 2**32-1])
    for value in sorted(samples):
        answer = f'ln({value})'
        for n in range(value.bit_length(), 1, -1):
            root = round(value**(1/n))
            if root > 1 and root**n == value:
                answer = f'{n}*ln({root})'
                break
        yield f'simplify(ln({value}))', answer


def check_results(results, cases):
    if len(results) != len(cases):
        raise AssertionError(f'{len(results)} results, expected {len(cases)}')
    for result, (expr, expected) in zip(results, cases):
        if result.expr != expr or ''.join(result.answer.split()) != ''.join(expected.split()):
            raise AssertionError(f'{expr}: got {result.answer!r}, expected {expected!r}')


def recovery(directory, target):
    invalid = ['evalf(1/3,20000000)', 'ranm(-1,2)', 'ranm(200000,200000)', 'ranm(999,999,1,3)', 'ranm(2,2,4,-2)',
               'randvector(-1,0,3)', 'randvector(200000,0,1)', 'randvector(4,1,-2)',
               'intsteps([[x,x]],x)', 'intsteps(x,2)', 'intsteps()', 'intsteps(x,x,1)',
               'det([])', 'det([[1,2],[3]])', 'rref([[],[]])', 'inv([[1,2],[2,4]])',
               'comb(4,-1)', 'expand((x+1)^100000)', 'expand((x+y+z)^500)',
               '('*1040+'3'+')'*1040, '1'+' '*6155, 'simplify(x+)', ']']
    expressions = ['@help', '@script', '@pool', '@pool', '@schur', '@alias', '@cancel', '2+2', '@reload', '@cancel']
    for expr in invalid:
        expressions += [expr, '2+2']
    results = run(directory, target, expressions)
    for result in results:
        if result.expr in invalid:
            if 'Error' not in result.answer and result.answer != 'undef':
                raise AssertionError(f'expected an error: {result}')
        elif result.answer != '4':
            raise AssertionError(f'failed to recover: {result}')
    return len(expressions)


def loading(directory, target):
    part = directory / (target + '.ac2')
    size = part.stat().st_size
    errors = [(2, dict(filename='missing')), (3, dict(size=-1)), (3, dict(size=0)),
              (3, dict(size=size-1)), (3, dict(size=size+1)), (3, dict(size=2500*1024)),
              (4, dict(read_error=-1)), (4, dict(read_error=1))]
    with tempfile.TemporaryDirectory() as tmp:
        damaged = Path(tmp) / 'damaged.ac2'
        data = bytearray(part.read_bytes())
        # An unrelated same-length companion must fail before any CAS code runs.
        other = Path(tmp) / 'different.ac2'
        other.write_bytes(data[len(data)//2:] + data[:len(data)//2])
        errors.append((4, dict(part=other)))
        data[-1] ^= 1
        damaged.write_bytes(data)
        errors.append((4, dict(part=damaged)))
        for code, options in errors:
            log = guest(directory, target, [], **options)
            if log != f'KHICAS-SH4\nLOAD_ERROR\t{code}\t\n':
                raise AssertionError(f'{target} {options}: expected loader error {code}, got {log!r}')
    return len(errors)


def soak(directory, target):
    batch = [('simplify([[x+x,ln(4)],[sqrt(8),sin(x)^2+cos(x)^2]])',
              '[[2*x,2*ln(2)],[2*sqrt(2),1]]'),
             ('normal((x^6-1)/(x-1))', 'x^5+x^4+x^3+x^2+x+1'),
             ('[[1,2],[3,4]]*[[5,6],[7,8]]', '[[19,22],[43,50]]'),
             ('comb(30,10)', '30045015'), ('simplify(0.5*x+0.5*x)', 'x'),
             ('intsteps(x^(-3/4),x,0,4)[2]', '4*sqrt(2)'),
             ('intsteps(x*sqrt(x-2),x,2,6)[-1]', '352/15'),
             ('intsteps([x,2*x+1],x,0,1)[2]', '[1/2,2]'),
             ('simplify(ln(abs(x))-ln(abs(x+1)))', 'ln(abs(x/(x+1)))'),
             ('intsteps(1/x^2,x,-3,5)[2]', '+infinity')]
    cases = batch * 200
    results = run(directory, target, (expr for expr, _ in cases))
    check_results(results, cases)
    for i in range(len(batch)):
        heaps = [r.heap for r in results[i::len(batch)]]
        # 4-byte block headers and reuse can slightly change alignment.
        if max(heaps)-min(heaps) > 32:
            raise AssertionError(f'growing heap for {batch[i][0]}: {min(heaps)}..{max(heaps)} B')
    return len(results)


def memory_test():
    with tempfile.TemporaryDirectory() as tmp:
        binary = str(Path(tmp) / 'memory-test')
        subprocess.run(['cc', '-std=c11', '-O2', '-fno-builtin',
                        '-fsanitize=address,undefined', '-fno-omit-frame-pointer',
                        str(ROOT / 'src/runtime/memory.c'), str(HERE / 'memory-test.c'),
                        '-o', binary], check=True)
        subprocess.run([binary], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    args = parser.parse_args()
    memory_test()
    cases = CASES + FORMS + list(reference_cases()) + list(integer_log_cases())
    cases += [('('*n+'x+1'+')'*n, 'x+1') for n in (47, 48, 49, 512, 980)]
    cases += [('simplify('+'x+'*200+'x)', '201*x')]
    cases += list(matrix_cases())
    for target in TARGETS:
        check_results(run(args.dir, target, (expr for expr, _ in cases)), cases)
        integrals = check_integrals(args.dir, target)
        additional = check_rules(args.dir, target)
        angles = check_angles(args.dir, target)
        reductions = check_reductions(args.dir, target)
        poles = check_poles(args.dir, target)
        recoveries = recovery(args.dir, target)
        for menu in ('@menu', '@menufile'):
            # Re-enter the CAS after the popup has returned to the editor.
            cases_after = [('simplify(ln(32)/ln(2))', '5')]
            check_results(run(args.dir, target, ['@graphics', menu, cases_after[0][0]]), cases_after)
        failures = loading(args.dir, target)
        repetitions = soak(args.dir, target)
        print(f'{target}: {len(cases)} results, {integrals} quadratures, {additional} rule checks, '
              f'{angles} exact angles, {reductions} reductions, {poles} pole checks, {recoveries} recovery checks, '
              f'{failures} load faults, {repetitions} soak evaluations passed')


if __name__ == '__main__':
    main()
