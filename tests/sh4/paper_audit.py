#!/usr/bin/env python3
"""Run calculator steps from the two exam series against transcribed MS targets.

The inputs isolate computable operations. They do not score a proof, a sketch,
a modelling decision or the solution of the entire question. Needs SymPy.
"""

import argparse
import ast
import csv
import hashlib
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from decimal import Decimal, ROUND_HALF_UP
from functools import lru_cache
from pathlib import Path

import sympy as sp

from compare import interleave
from compare_integrals import measure
from oxford_math import shapes_match
from oxfordaqa import source
from run import HERE, TARGETS, build_dir, run

CAIE = {
    '9709': [
        (567738, 567744),
        (567739, 567745),
        (567740, 567746),
        (673787, 673793),
        (673789, 673795),
        (673791, 673797),
    ],
    '9231': [(567728, 567730), (567729, 567731), (643731, 643733), (673162, 673164)],
}
OXFORD = ('P1', 'P2', 'FP1', 'FP2', 'PSM1', 'FPSM1', 'M2', 'FM2', 'S2', 'FS2')
PASSED = ('精确相符', '舍入相符', '区间内', '采样相符', '导数相符')
FUNCTIONS = {
    name: getattr(sp, name)
    for name in 'exp cos sin tan cot sec csc acos asin atan cosh sinh tanh asinh acosh atanh sech '
    'sqrt log pi'.split()
    if name != 'pi'
}
FUNCTIONS.update(ln=sp.log, abs=sp.Abs, surd=sp.real_root, sign=sp.sign, conj=sp.conjugate)
X = sp.Symbol('x', real=True)


def paper_links(row):
    paper = row['paper']
    if paper in OXFORD:
        row.update(board='OxfordAQA', session='2026-01', unit=paper)
        qp, ms = (source(row['session'], paper, k) for k in ['QP', 'MS'])
    else:
        code, number = paper.split('_')
        idx = int(number[0]) - 1
        if not (0 <= idx < len(CAIE[code]) and number == str(idx + 1) + '1'):
            raise ValueError(paper)
        m, q = CAIE[code][idx]
        base = 'https://www.cambridgeinternational.org/Images/'
        qp = f'{base}{q}-june-2024-question-paper-{number}.pdf'
        ms = f'{base}{m}-june-2024-mark-scheme-paper-{number}.pdf'
        row.update(board='Cambridge', session='2024-06', unit=f'{code}/{number}')
    row.update(qp_url=qp + '#page=' + row['qp'], ms_url=ms + '#page=' + row['ms'])


def read_rows():
    with (HERE / 'papers.tsv').open(encoding='utf-8', newline='') as fd:
        rows = list(csv.DictReader(fd, delimiter='\t', quoting=csv.QUOTE_NONE))
    seen = set()
    for row in rows:
        key = (row['paper'], row['item'])
        row['check'], _, row['domain'] = row['check'].partition(':')
        if row['domain']:
            substitution(row['domain'])
        if (
            key in seen
            or not row['reference']
            or None in row
            or None in row.values()
            or min(int(row['qp']), int(row['ms'])) < 1
            or not row['note']
            or not re.fullmatch(
                r'value|roots|basis|primitive|series|written|dp[0-9]|sf[1-9]|range', row['check']
            )
            or (row['check'] == 'written') != (not row['command'])
        ):
            raise ValueError(row)
        seen.add(key)
        paper_links(row)
    return rows


def substitution(domain):
    """Parameterise a stated interval; do not extend a real identity past its branch."""
    m = re.fullmatch(r'([a-z])(>=?)(-?\d+(?:/\d+)?)', domain)
    if m:
        symbol, op, lower = m.groups()
        u = sp.Dummy('u', **{'nonnegative' if op == '>=' else 'positive': True})
        return {sp.Symbol(symbol, real=True): u + sp.Rational(lower)}
    m = re.fullmatch(r'(\d+)(<=?)([a-z])(<=?)(\d+)', domain)
    if m:
        lo, _, symbol, _, hi = m.groups()
        u = sp.Dummy('u', positive=True)
        t = sp.Symbol(symbol, real=True)
        return {t: (int(lo) + int(hi) * u) / (1 + u)}
    raise ValueError('unrecognised interval ' + domain)


def restricted(a, b, criterion, domain):
    mapping = substitution(domain)
    (u,) = next(iter(mapping.values())).free_symbols
    if criterion == 'primitive':
        a, b = sp.diff(a, X), sp.diff(b, X)

    def sign_of(x):
        q = sp.cancel(x)
        if q.is_positive or (q.subs(u, 0).is_positive and sp.diff(q, u).is_nonnegative):
            return 1
        if q.is_negative or (q.subs(u, 0).is_negative and sp.diff(q, u).is_nonpositive):
            return -1
        return sp.sign(q)

    def on_interval(e):
        t = e.subs(mapping)
        # Cancellation is used only to determine the sign inside an absolute value.
        t = t.replace(sp.sign, sign_of)
        return t.replace(sp.Abs, lambda x: x * sign_of(x))

    status = equivalent(on_interval(a), on_interval(b), 'value')
    if status in (None, '采样相符') and (a.has(sp.asinh) or b.has(sp.asinh)):
        status = equivalent(on_interval(a.rewrite(sp.log)), on_interval(b.rewrite(sp.log)), 'value')
    if status and '<=' in domain:
        lo, op1, var, op2, hi = re.fullmatch(r'(\d+)(<=?)([a-z])(<=?)(\d+)', domain).groups()
        for op, end in [(op1, lo), (op2, hi)]:
            if op != '<=':
                continue
            at = {sp.Symbol(var, real=True): int(end)}
            if not equivalent(a.subs(at), b.subs(at), 'value'):
                return None
    if criterion == 'primitive' and status == '精确相符':
        return '导数相符'
    return status


def build_tree(t):
    """No execution or evaluation of Python supplied by a paper or the guest."""
    if isinstance(t, ast.Constant) and type(t.value) in (float, int):
        return sp.Rational(str(t.value))
    if isinstance(t, ast.Name):
        if t.id in ('pi', 'i'):
            return sp.pi if t.id == 'pi' else sp.I
        if len(t.id) != 1 or not t.id.isascii():
            raise ValueError(t.id)
        return sp.Symbol(t.id, real=True)
    if isinstance(t, (ast.Tuple, ast.List)):
        return tuple(build_tree(a) for a in t.elts)
    if isinstance(t, ast.UnaryOp) and isinstance(t.op, (ast.UAdd, ast.USub)):
        e = build_tree(t.operand)
        return -e if isinstance(t.op, ast.USub) else e
    if isinstance(t, ast.BinOp):
        a, b = build_tree(t.left), build_tree(t.right)
        if isinstance(a, tuple) or isinstance(b, tuple):
            raise ValueError('unresolved array operation')
        if isinstance(t.op, ast.Add):
            return a + b
        if isinstance(t.op, ast.Sub):
            return a - b
        if isinstance(t.op, ast.Mult):
            return a * b
        if isinstance(t.op, ast.Div):
            return a / b
        if isinstance(t.op, ast.Pow) and (not b.is_number or abs(b) < 2000):
            return a**b
    if isinstance(t, ast.Call) and isinstance(t.func, ast.Name) and not t.keywords:
        if t.func.id in FUNCTIONS:
            return FUNCTIONS[t.func.id](*(build_tree(a) for a in t.args))
    raise ValueError('unparsed expression')


@lru_cache(maxsize=4096)
def expression(s):
    if len(s) > 1500:
        raise ValueError('expression too long')
    return build_tree(ast.parse(s.replace('^', '**'), mode='eval').body)


def rounded(a, b, criterion):
    actual = Decimal(str(a.evalf(32)))
    expected = Decimal(str(b.evalf(32)))
    places = int(criterion[2:])
    if criterion.startswith('sf'):
        places -= expected.adjusted() + 1
    return actual.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP) == expected


@lru_cache(maxsize=8192)
def equivalent(actual, ref, criterion):
    if criterion == 'range':
        return '区间内' if ref[0] <= actual <= ref[1] else None
    if criterion == 'basis':
        # Independent eigenvectors may be rescaled and returned in any order.
        def directions(data):
            m = sp.Matrix(data)
            if m.rows != m.cols or not m.det():
                raise ValueError('not a basis')
            return tuple(tuple(col / next(v for v in col if v)) for col in m.columnspace())

        return equivalent(directions(actual), directions(ref), 'roots')
    if isinstance(actual, tuple) or isinstance(ref, tuple):
        if not isinstance(actual, tuple) or not isinstance(ref, tuple) or len(actual) != len(ref):
            return None
        states = []
        remaining = list(actual)
        for target in ref:
            for j, got in enumerate(remaining if criterion == 'roots' else remaining[:1]):
                status = equivalent(got, target, 'value' if criterion == 'roots' else criterion)
                if status:
                    states.append(status)
                    remaining.pop(j)
                    break
            else:
                return None
        return max(states, key=PASSED.index, default='精确相符')
    if criterion[:2] in ('dp', 'sf'):
        return '舍入相符' if rounded(actual, ref, criterion) else None
    if actual == ref:
        return '精确相符'
    delta = actual - ref
    if criterion == 'primitive':
        delta = sp.diff(delta, X)
    if delta == 0 or (sp.count_ops(delta) < 110 and sp.simplify(delta) == 0):
        return '导数相符' if criterion == 'primitive' else '精确相符'
    # Identity checks outside simplifier coverage remain labelled as samples.
    # Probe independent positive dimensions and integers and avoid invalid data.
    if not delta.free_symbols or actual.free_symbols - ref.free_symbols:
        return None
    valid = 0
    for i in range(15):
        subs = {}
        for j, s in enumerate(sorted(delta.free_symbols, key=str)):
            if s.name in ('n', 'r', 'k'):
                subs[s] = 2 + (5 * i + 3 * j) % 13
            elif s.name == 'p':
                subs[s] = sp.Rational(5 + (i * 7 + 3 * j) % 86, 100)
            else:
                subs[s] = sp.Rational(7 + (i * (29 + 2 * j) + 31 * j) % 179, 43)
        a, b = (expr.subs(subs) for expr in (actual, ref))
        if b.is_finite is False or b.is_real is False:
            continue
        if a.is_finite is False or a.is_real is False:
            return None
        value = delta.evalf(32, subs=subs)
        if value.is_finite is not True:
            return None
        if abs(complex(value)) > 1e-20:
            return None
        valid += 1
    return '采样相符' if valid >= 7 else None


def clean(text):
    return re.sub(r'\b(?:list|matrix|vector)(?=\[)', '', ''.join(text.split()))


def select_constants(text, domain):
    """Read a printed ternary only if the comparison is decidable. Never eval it."""
    number = r'(?:\(-?\d+/\d+\)|-?\d+(?:/\d+)?)'
    start = re.compile(r'\(\((' + number + r'|[a-z]|\(abs\([a-z]\)\))([=<])(' + number + r')\)\?')
    while True:
        terms = list(start.finditer(text))
        if not terms:
            return text
        m = terms[-1]
        left, op, right = m.groups()
        left, right = expression(left), expression(right)
        compare = sp.Eq if op == '=' else sp.Lt
        if left.free_symbols and domain:
            original = left
            left = left.subs(substitution(domain))
            for end in re.finditer(r'(\d+)<=([a-z])|([a-z])<=(\d+)', domain):
                symbol = end[2] or end[3]
                point = original.subs(sp.Symbol(symbol, real=True), int(end[1] or end[4]))
                if compare(point, right) != compare(sp.factor(left - right), 0):
                    return text
        equal = compare(sp.factor(left - right), 0)
        if equal not in (sp.true, sp.false):
            return text
        depth = 0
        mid = None
        for end in range(m.end(), len(text)):
            ch = text[end]
            if ch == ':' and not depth:
                mid = end
            elif ch == '(':
                depth += 1
            elif ch == ')':
                if not depth:
                    break
                depth -= 1
        else:
            raise ValueError('unclosed conditional')
        if mid is None:
            raise ValueError('missing branch')
        selected = text[m.end() : mid] if equal else text[mid + 1 : end]
        text = text[: m.start()] + '(' + selected + ')' + text[end + 1 :]


def grade(row, answer):
    if not row['command']:
        return '书面作答', '—'
    expected, actual = clean(row['reference']), clean(answer)
    kind = row['check']
    if actual.startswith('!') or 'Error:' in actual or 'Stoppedbyuser' in actual:
        return '中止或报错', '—'
    if (
        actual == 'undef'
        or 'integrate(' in actual
        or any(
            op + '(' in actual
            for op in (
                'implicitdiff',
                'cumSum',
                'cumsum',
                'normal_cdf',
                'normal_icdf',
                'student_icdf',
                'chisquare_icdf',
            )
        )
    ):
        return '未求出', '—'
    if kind == 'series':
        actual = re.sub(r'\+[a-z]\^\d+\*order_size\([a-z]\)$', '', actual)
    if expected == '+infinity':
        return (
            ('精确相符', '同形') if actual in ('+infinity', 'infinity', 'oo') else ('需核对', '—')
        )
    try:
        guarded = '?' in actual
        if guarded:
            actual = select_constants(actual, row['domain'])
        a, b = expression(actual), expression(expected)
        # Use only assumptions explicitly entered into this guest.
        positive = re.findall(r'assume\(([a-z])>0\);', row['command'])
        if positive and not isinstance(a, tuple) and not isinstance(b, tuple):
            rules = {sp.Symbol(k, real=True): sp.Symbol(k, positive=True) for k in positive}
            a, b = a.xreplace(rules), b.xreplace(rules)
        status = restricted(a, b, kind, row['domain']) if row['domain'] else equivalent(a, b, kind)
    except (
        ValueError,
        ArithmeticError,
        SyntaxError,
        TypeError,
        AttributeError,
        NotImplementedError,
    ):
        return '需核对', '—'
    if not status:
        return '未相符', '—'
    if guarded:
        return status, '条件式'
    if kind.startswith(('dp', 'sf')) or kind == 'range':
        return status, '按精度'
    if kind == 'roots' and isinstance(a, tuple):
        left, right = (
            ast.parse(w.replace('^', '**'), mode='eval').body for w in (actual, expected)
        )
        if not hasattr(left, 'elts') or not hasattr(right, 'elts'):
            return status, '异形'
        remaining = list(right.elts)
        for val in left.elts:
            j = next(
                (
                    i
                    for i, v in enumerate(remaining)
                    if shapes_match(ast.unparse(v), ast.unparse(val))
                ),
                None,
            )
            if j is None:
                return status, '异形'
            remaining.pop(j)
        return status, '同形' if not remaining else '异形'
    return status, '同形' if shapes_match(expected, actual) else '异形'


def trial(folder, commands):
    try:
        answers = run(folder, TARGETS[0], commands, timeout=18)
        if any(r.answer == 'undef' or 'Error' in r.answer for r in answers[:-1]):
            return '!条件设置失败'
        # Sum instruction ticks for *all* commands including assignments. Peak
        # is the largest temporary increase of any one operation, not a sum.
        return replace(
            answers[-1],
            parse=sum(r.parse for r in answers),
            ticks=sum(r.ticks for r in answers),
            allocations=sum(r.allocations for r in answers),
            peak=max(r.peak for r in answers),
        )
    except RuntimeError as exc:
        if 'missing result' in str(exc):
            return '!未返回结果'
        if 'VM timeout' in str(exc):
            return '!运行超时'
        raise


def batch(row, args):
    if not row['command']:
        return {}
    steps = row['command'].split(';')
    samples = interleave(args.baseline, args.dir, args.repetitions, lambda d: trial(d, steps))
    result = {}
    for side, sample in zip(('old', 'new'), samples):
        value, stats = measure(sample, steps[-1])
        result[side] = dict(answer=value, **stats)
    return result


def check(row, values):
    for side in ['old', 'new']:
        result = values.get(side, {})
        value = result.get('answer', '')
        status, style = grade(row, value)
        row[side + '_value'] = value
        row[side + '_check'] = status
        row[side + '_form'] = style
        for f in ('parse', 'ticks', 'allocations', 'peak'):
            row[side + '_' + f] = result.get(f)
    return row


def summary(rows):
    measured = [r for r in rows if r['command']]
    pairs = [r for r in measured if all(r[f + '_check'] in PASSED for f in ('old', 'new'))]
    result = {'measured': len(measured), 'written': len(rows) - len(measured), 'paired': len(pairs)}
    for side in ('old', 'new'):
        result[side] = {
            k: sum(r[side + '_' + k] for r in pairs) for k in ('ticks', 'parse', 'allocations')
        }
        result[side].update(
            checks=dict(Counter(r[side + '_check'] for r in measured)),
            passed=sum(r[side + '_check'] in PASSED for r in measured),
            form=dict(Counter(r[side + '_form'] for r in measured)),
        )
    result['faster'] = sum(r['new_ticks'] < r['old_ticks'] for r in pairs)
    return result


def html_report(data, dest):
    template = (HERE / 'paper_audit.html').read_text(encoding='utf-8')
    payload = json.dumps(dict(data, passed=PASSED), ensure_ascii=False, separators=(',', ':'))
    (dest / 'papers.html').write_text(
        template.replace('__PAPERS__', payload.replace('<', '\\u003c')), encoding='utf-8'
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dir', type=Path, default=build_dir())
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--jobs', type=int, default=4)
    p.add_argument('--repetitions', type=int, default=3)
    p.add_argument('--paper', action='append')
    args = p.parse_args()
    if args.repetitions < 1 or args.repetitions % 2 == 0 or args.jobs < 1:
        p.error('positive job count and an odd positive repetition count are required')
    rows = [r for r in read_rows() if not args.paper or r['paper'] in args.paper]
    assert rows
    args.out.mkdir(exist_ok=True, parents=True)
    hashes = {}
    for k, d in [('old', args.baseline), ('new', args.dir)]:
        hashes[k] = {
            n: hashlib.sha256((d / n).read_bytes()).hexdigest()
            for n in ['khicas50.g3a', 'khicas50.ac2', 'vm-khicas50.bin', 'vm-khicas50.os.bin']
        }
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for row, b in zip(rows, pool.map(lambda r: batch(r, args), rows)):
            check(row, b)
            if row['command'] and row['new_check'] not in PASSED:
                print(
                    row['paper'], row['item'], row['new_check'], row['new_value'][:120], flush=True
                )
    with (args.out / 'papers.csv').open('w', encoding='utf-8-sig', newline='') as fd:
        w = csv.DictWriter(fd, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    by_paper = {
        unit: summary([r for r in rows if r['paper'] == unit])
        for unit in dict.fromkeys(r['paper'] for r in rows)
    }
    data = dict(
        images=hashes,
        repetitions=args.repetitions,
        summary=summary(rows),
        papers=by_paper,
        rows=rows,
    )
    html_report(data, args.out)
    (args.out / 'papers.json').write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps(data['summary'], ensure_ascii=False))
    if any(r['command'] and r['new_check'] not in PASSED for r in rows):
        raise SystemExit('unverified computation, see CSV')


if __name__ == '__main__':
    main()
