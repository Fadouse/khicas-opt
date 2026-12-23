#!/usr/bin/env python3
"""Exact checks on domains, signs and branch selection outside the exam examples."""

import sympy as sp
from paper_audit import clean, expression
from run import build_dir, run


def results(commands):
    return run(build_dir(), 'khicas50', commands, timeout=35)


def check():
    # For a polynomial of the stated degree, S(0)=0 and S(n)-S(n-1)=p(n)
    # determine the entire sum. Do not estimate it by probing a few n.
    n = sp.Symbol('n', real=True)
    r = sp.Symbol('r', real=True)
    terms = [
        '1',
        'r',
        'r^2',
        '(r-3)^3',
        'r^4+3*r-2',
        'r^5',
        '(3*r+2)^6',
        '(4*r+5)/(r*(r+1))*(1/5)^(r-2)',
        '7/((3*r+4)*(3*r+7))',
    ]
    for item, reply in zip(terms, results(f'sum({e},r,1,n)' for e in terms)):
        s, body = expression(clean(reply.answer)), expression(item)
        assert sp.simplify(s.subs(n, 0)) == 0, reply
        assert sp.simplify(s - s.subs(n, n - 1) - body.subs(r, n)) == 0, reply
    lower = [-6, -3, 0, 1, 7]
    bounds = [(p, a, a + 6) for a in lower for p in range(1, 7)]
    replies = results(f'sum(r^{p},r,{a},{b})' for p, a, b in bounds)
    for (p, a, b), reply in zip(bounds, replies):
        assert int(reply.answer) == sum(j**p for j in range(a, b + 1)), reply
    print(f'{len(terms)} symbolic differences and {len(bounds)} signed integer ranges checked')

    roots = {
        'solve((x^2-1)/(x-1)=2,x)': [],
        'solve((2*x-1)^2+1=0,x)': [],
        'solve(3*x^2+6*x+3,x)': [-1],
        'solve(-2*x^2+x+3,x)': [-1, sp.Rational(3, 2)],
        'solve((x+2)^3=0,x)': [-2],
        'solve(x^3-x,x)': [-1, 0, 1],
        'solve(x^3-2*x,x)': [-sp.sqrt(2), 0, sp.sqrt(2)],
        'solve(2*x^3+x^2-2*x-1=0,x)': [-1, -sp.Rational(1, 2), 1],
        'solve(x^2-3*x*sqrt(2)+4=0,x)': [sp.sqrt(2), 2 * sp.sqrt(2)],
        'solve(x+sqrt(2)=1,x)': [1 - sp.sqrt(2)],
        'csolve((x+1)^2+4=0,x)': [-1 + 2 * sp.I, -1 - 2 * sp.I],
        'csolve(z^2=-7+24*i,z)': [-3 - 4 * sp.I, 3 + 4 * sp.I],
        'csolve(z^2=4+4*sqrt(15)*i,z)': [
            sp.sqrt(10) + sp.I * sp.sqrt(6),
            -sp.sqrt(10) - sp.I * sp.sqrt(6),
        ],
    }
    for reply in results(roots):
        actual = expression(clean(reply.answer))
        expected = roots[reply.expr]
        assert len(actual) == len(expected) and set(actual) == set(expected), reply
    assert clean(results(['assume(x>0)', 'solve(x^2=4,x)'])[-1].answer) == '[2]'
    print(f'{len(roots)} root sets plus the positive-branch assumption checked')

    guarded = 'simplify(diff(t*acos(t),t)/diff(asin(t),t))'
    tail = 'int(exp(t*x)*exp(-2*x+3),x,1,+infinity)'
    cases = {
        'det([[3,k,2],[5,1,-2],[3*k+2,1,1]])': '-6*k^2-15*k+15',
        'det([[1+x,x],[x,1+x]])': '2*x+1',
        '(37*pi/7)/(pi/3)': '111/7',
        '(-pi)/(2*pi)': '-1/2',
        '(pi*x)/(3*pi)': 'pi*x/(3*pi)',
        '(2*pi+3)/pi': '(2*pi+3)/pi',
        'sqrt(1-(sqrt(51)/10)^2)': '7/10',
        '(3*sqrt(2)/7)^2': '18/49',
        '(x*sqrt(x))^2': '(x*sqrt(x))^2',
        '2146689000^(1/3)': '1290',
        '(2^30)^(1/30)': '2',
        '81^(1/4)': '3',
        '(16/81)^(1/4)': '2/3',
        '(32/81)^(1/4)': '(32/81)^(1/4)',
        '2^(1/3)': '2^(1/3)',
        'simplify(3*x^2+2*x^2)': '5*x^2',
        'simplify(1-tanh(x)^2)': 'sech(x)^2',
        'arg(0)': 'undef',
        '[arg(-1+i),arg(-1-i),arg(i),arg(-i)]': '[3*pi/4,-3*pi/4,pi/2,-pi/2]',
        'abs(1/2+i/3)': 'sqrt(13)/6',
        'cumSum([])': '[]',
        'cumsum([3,1,-2,3/2])': '[3,4,2,7/2]',
        'cumSum([[1,2],[2,3]])': '[[1,2],[3,5]]',
        'sum(3/(9*r^2+3*r-2),r,1,7)': '21/46',
        'sum(1/(r*(r-1)),r,1,4)': 'undef',
        'sum((3*r+5)/(r*(r+1))*(1/4)^(r+1),r,1,5)': '17461/61440',
        'implicitdiff(x^2-1,y,x)': 'undef',
        'subst(implicitdiff(x^2+y^2=25,y,x,2),[x,y],[3,4])': '-25/64',
        'subst(implicit_diff(x^2+y^2=25,x,y),[x,y],[3,4])': '-3/4',
        'subst(diff((2*x-1)*sqrt(3*x-2)-2,x),x,2/3)': 'undef',
        'diff(x^(5/2),x,2)': '15*sqrt(x)/4',
        'simplify(ln(a)+ln(b))': 'ln(a)+ln(b)',
        'simplify(cosh(x)-sinh(x))': 'exp(-x)',
        'simplify(int(2*sqrt(x)-x^(3/2)+5,x))': '-2*x^(5/2)/5+4*x^(3/2)/3+5*x',
        f'subst({guarded},t,-1)': 'undef',
        f'subst({guarded},t,1)': 'undef',
        f'subst({guarded},t,0)': '1/2*pi',
        f'subst({tail},t,1)': 'exp(2)',
        f'subst({tail},t,2)': '+infinity',
        f'subst({tail},t,3)': '+infinity',
        'int(x*sqrt(9/pi-4*x^2),x,3/(2*sqrt(pi)),0)': '-9/(4*pi^(3/2))',
    }
    for reply in results(cases):
        assert clean(reply.answer) == cases[reply.expr], reply
    for reply in results(
        ['implicitdiff(x=y,x,x)', 'implicitdiff(x=y,y,x,0)', 'implicitdiff(x=y,y,x,7)']
    ):
        assert 'Error' in reply.answer, reply
    print(f'{len(cases)} branch and presentation checks, 3 invalid requests rejected')

    # A closed interval need not exclude its zero or its convergence limit.
    # A parameter that cancels between log arguments can still be a hole.
    exp_tail = 'int(4*exp(t*x)*exp(-4*x+8),x,2,+infinity)'
    logs = 'simplify(ln(b^5/c)-ln(b^5/sqrt(c)))'
    limit = 'int(4/(2*x+1)^2,x,0,a)'
    edges = [
        (['assume(t<=4)', f'subst({exp_tail},t,4)'], '+infinity'),
        (['assume(t<4)', exp_tail], '4*exp(2*t)/(4-t)'),
        (
            ['assume(t<=k)', 'assume(k>0)', 'int(k*exp(t*x)*exp(-k*x),x,0,+infinity)'],
            '((k>t)?k/(k-t):+infinity)',
        ),
        (['assume(a>=-1/2)', limit], '(((2*a+1)>0)?2-2/(2*a+1):undef)'),
        (['assume(a>-1/2)', limit], '2-2/(2*a+1)'),
        (['assume(b>=0)', 'assume(c>0)', logs], 'ln(b^5/c)-ln(b^5/sqrt(c))'),
        (['assume(b>0)', 'assume(c>0)', logs], '-ln(c)/2'),
    ]
    for commands, expected in edges:
        last = results(commands)[-1]
        assert clean(last.answer) == expected, last
    print(f'{len(edges)} closed and open parameter bounds checked')


if __name__ == '__main__':
    check()
