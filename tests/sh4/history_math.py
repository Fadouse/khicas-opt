"""Independent checks of the historical integral answers in an assurance CSV.

Try literal equality or rational rearrangement first. Otherwise compare finite
definite values with the stored references, or take a numerical derivative of
the displayed primitive. Never execute text from the calculator as Python.
"""
import argparse
import ast
import csv
from collections import Counter
from functools import lru_cache
from pathlib import Path
import re

from mpmath import mp
from oxford_math import shapes_match, split_args
from run import ROOT

FUNCTIONS = {
    'sin': mp.sin, 'cos': mp.cos, 'tan': mp.tan, 'cot': mp.cot, 'sec': mp.sec,
    'csc': mp.csc, 'asin': mp.asin, 'atan': mp.atan, 'sinh': mp.sinh, 'cosh': mp.cosh,
    'asinh': mp.asinh, 'atanh': mp.atanh, 'ln': mp.log, 'exp': mp.exp, 'abs': abs,
    'im': mp.im, 'sign': mp.sign, 'floor': mp.floor, 'Gamma': mp.gamma,
    'Psi': lambda x, n=0: mp.psi(int(n), x), 'erf': mp.erf, 'erfc': mp.erfc,
    'Li2': lambda x: mp.polylog(2, x), 'Si': mp.si, 'Ei': mp.ei, 'Zeta': mp.zeta,
    'comb': mp.binomial, 'factorial': mp.factorial,
    'surd': lambda x, n: mp.sign(x)*mp.root(abs(x), int(n)),
}


def conditionals(s):
    # A KhiCAS nested conditional is enclosed by its own parentheses.
    while '?' in s:
        pivot = s.rindex('?')
        start, depth = pivot-1, 0
        while start >= 0:
            if s[start] == '(' and not depth:
                break
            depth += (s[start] == ')') - (s[start] == '(')
            start -= 1
        colon = s.index(':', pivot)
        end = colon+1
        while end < len(s):
            if s[end] == ')' and not depth:
                break
            depth += (s[end] == '(') - (s[end] == ')')
            end += 1
        if start < 0 or end == len(s):
            raise ValueError('malformed conditional')
        s = f'{s[:start]}piecewise({s[start+1:pivot]},{s[pivot+1:colon]},{s[colon+1:end]}){s[end+1:]}'
    return re.sub(r'(?<![<>=!])=(?!=)', '==', s)


@lru_cache(maxsize=1024)
def parse(text):
    return ast.parse(conditionals(text).replace('^', '**'), mode='eval').body


def value(tree, env):
    def get(t):
        return value(t, env)

    if isinstance(tree, ast.Constant) and type(tree.value) is int:
        return mp.mpf(tree.value)
    if isinstance(tree, ast.Name):
        if tree.id == 'undef':
            raise ValueError('undefined')
        return env[tree.id]
    if isinstance(tree, ast.UnaryOp) and isinstance(tree.op, (ast.UAdd, ast.USub)):
        return get(tree.operand) * (-1 if isinstance(tree.op, ast.USub) else 1)
    if isinstance(tree, ast.BinOp):
        a, b = get(tree.left), get(tree.right)
        if isinstance(tree.op, ast.Add):
            return a+b
        if isinstance(tree.op, ast.Sub):
            return a-b
        if isinstance(tree.op, ast.Mult):
            return a*b
        if isinstance(tree.op, ast.Div):
            return a/b
        if isinstance(tree.op, ast.Pow):
            if not mp.im(a) and mp.re(a) < 0 and not mp.isint(b):
                raise ValueError('outside real domain')
            return a**b
    if isinstance(tree, ast.Compare) and len(tree.ops) == 1:
        op, a, b = tree.ops[0], get(tree.left), get(tree.comparators[0])
        if isinstance(op, ast.Lt):
            return a < b
        if isinstance(op, ast.Gt):
            return a > b
        if isinstance(op, ast.LtE):
            return a <= b
        if isinstance(op, ast.Eq):
            return a == b
    if isinstance(tree, ast.Call) and isinstance(tree.func, ast.Name) and not tree.keywords:
        name = tree.func.id
        if name == 'piecewise' and len(tree.args) % 2:
            for i in range(0, len(tree.args)-1, 2):
                if get(tree.args[i]):
                    return get(tree.args[i+1])
            return get(tree.args[-1])
        args = list(map(get, tree.args))
        if name == 'sqrt' and len(args) == 1:
            if not mp.im(args[0]) and mp.re(args[0]) < 0:
                raise ValueError('outside real domain')
            return mp.sqrt(args[0])
        return FUNCTIONS[name](*args)
    raise TypeError(ast.dump(tree)[:100])


def evaluate(expr, reference, answer):
    if reference == answer:
        return 'literal', 0
    if shapes_match(reference, answer):
        return 'form', 0
    if expr.startswith('simplify('):
        expr = expr[9:-1]
    if expr.startswith('[assume('):
        expr = expr[expr.index('integrate('):expr.rindex('][')]
    assert expr.startswith('integrate(') and expr.endswith(')'), expr
    args = split_args(expr[10:-1])
    assert len(args) in (2, 4) and args[1] == 'x', args
    primitive = len(args) == 2
    target = parse(args[0] if primitive else reference)
    actual = parse(answer)
    tested = 0
    # Positive a,b with a>|b|, -1<r<1 and integral n satisfy the explicit
    # hypotheses in the historical series. Vary them, not only the variable x.
    grid = [-371, -219, -146, -75, -39, -14, 9, 17, 28, 47, 62, 83, 94, 111,
            121, 137, 169, 213, 248, 304, 366, 407, 513, 629]
    for j, k in enumerate(grid):
        x = mp.mpf(k)/100
        env = dict(x=x, pi=mp.pi, i=mp.j, euler_gamma=mp.euler,
                   a=mp.mpf(49+j*8)/50, b=mp.mpf(11+j)/50,
                   r=mp.mpf(j-11)/16, n=mp.mpf(j))
        if 'piecewise(a<=0' in reference or 'a^2+4=0' in answer:
            env['a'] = (mp.mpf(-2), -1, mp.mpf('0.3'), 1, 2)[j % 5]
        try:
            expected = value(target, env)
            if primitive:
                h = mp.mpf('1e-16')
                observed = (value(actual, dict(env, x=x+h))-value(actual, dict(env, x=x-h)))/(2*h)
            else:
                observed = value(actual, env)
        except (ArithmeticError, ValueError):
            continue
        if not (mp.isfinite(expected) and mp.isfinite(observed)):
            continue
        if abs(expected-observed) > mp.mpf('1e-18')*max(1, abs(expected), abs(observed)):
            raise AssertionError(f'x={x} expected {mp.nstr(expected,10)}, got {mp.nstr(observed,10)}')
        tested += 1
        if tested >= 8 and not primitive and not re.search(r'\b[abrn]\b', reference):
            break
    if tested < 3:
        raise AssertionError(f'only {tested} samples')
    return 'derivative' if primitive else 'value', tested


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('corpus', type=Path)
    cli.add_argument('--out', type=Path, required=True)
    args = cli.parse_args()
    mp.dps = 55
    raw = (ROOT/'docs/passed-tests.md').read_text()
    history = re.findall(r'^\| `([^`]+)` \| `([^`]+)` \| `([^`]+)` \| ', raw, re.M)
    with args.corpus.open(encoding='utf-8-sig') as src:
        records = [r for r in csv.DictReader(src) if r['group'] == 'history']
    counts = Counter()
    with args.out.open('w', encoding='utf-8-sig', newline='') as dst:
        writer = csv.writer(dst)
        writer.writerow(['case', 'expression', 'reference', 'answer', 'method', 'samples', 'error'])
        for (label, expr, ref), row in zip(history, records, strict=True):
            if label != row['case'] or expr != row['expr'] or row['new_status'] != 'returned':
                raise AssertionError((label, expr, row))
            method, samples, error = 'review', 0, ''
            try:
                method, samples = evaluate(*(''.join(s.split()) for s in (expr, ref, row['new_answer'])))
            except (AssertionError, KeyError, TypeError, ValueError, SyntaxError, ArithmeticError) as exc:
                error = str(exc)
                print(label, error[:120], flush=True)
            writer.writerow([label, expr, ref, row['new_answer'], method, samples, error])
            counts[method] += 1
    print(counts)
    if counts['review'] or sum(counts.values()) != 690:
        raise SystemExit('Review historical answers')


if __name__ == '__main__':
    main()
