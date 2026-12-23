"""Arithmetic checks for the reviewed working in the OxfordAQA sample.

The annotations are reviewed separately. A numerical identity is not enough
to credit a method that the question did not permit.
"""
import ast
import math
import re
from collections import Counter

from oxford_math import calc, close, inputs, split_args
from stress import check_change


def integral(text):
    if not text.startswith('integrate(') or not text.endswith(')'):
        raise ValueError(text)
    return split_args(text[10:-1])


def annotated_lines(text):
    """The reviewed fixtures group substitutions for each summand."""
    if text.startswith('list[') and text.endswith(']'):
        return [line for part in split_args(text[5:-1]) for line in annotated_lines(part)]
    return [text]


def check_identity(source, rewrite, interval=None):
    samples = 0
    for env in inputs():
        if interval and not min(interval) < env['x'] < max(interval):
            continue
        try:
            a = calc(source, env)[0]
        except (ValueError, ArithmeticError):
            continue
        b = rewrite(env)
        if not close(a, b):
            raise AssertionError(f'{source}, x={env["x"]}: {a} vs {b}')
        samples += 1
    if samples < 3:
        raise AssertionError(f'too few samples for {source}')


def check_substitution(source, limits, fields, annotation):
    if not any('diff(' in line for line in fields):
        return 0
    if not annotation.startswith('list['):
        return check_change(source, limits, fields)
    groups = split_args(annotation[5:-1])
    if not any(part.startswith('list[') for part in groups):
        return check_change(source, limits, fields)
    # Use the annotation only to locate the summand boundary. Evaluate
    # the actual returned lines on each side, never the expected formulas.
    body = ast.parse(source.replace('^', '**'), mode='eval').body
    if not isinstance(body, ast.BinOp) or not isinstance(body.op, ast.Add) or len(groups) != 2:
        raise ValueError(f'cannot separate {source}: {fields}')
    cut = len(annotated_lines(groups[0]))
    return sum(check_substitution(ast.unparse(term), limits, lines, part)
               for term, lines, part in zip((body.left, body.right), (fields[:cut], fields[cut:]), groups))


def same_bounds(printed, limits):
    if len(printed) != len(limits):
        raise AssertionError(('missing or extra bounds', printed, limits))
    for shown, expected in zip(printed, limits):
        if shown == expected:
            continue
        for env in inputs():
            if not close(calc(shown, env)[0], calc(expected, env)[0]):
                raise AssertionError(('changed bound', shown, expected))


def original_integrand(text, limits):
    body, var, *bounds = integral(text)
    if var != 'x':
        raise AssertionError(('unexpected variable', text))
    same_bounds(bounds, limits)
    return body


def check_rewrite(source, fields, limits):
    text = next(x for x in fields if x.startswith('integrate('))
    terms = text.split(')-integrate(')
    if len(terms) == 2:
        lhs = original_integrand(terms[0]+')', limits)
        rhs = original_integrand('integrate('+terms[1], limits)
        check_identity(source, lambda env: calc(lhs, env)[0]-calc(rhs, env)[0])
    else:
        integrand = original_integrand(text, limits)
        check_identity(source, lambda env: calc(integrand, env)[0])


def check_parts(source, fields, limits):
    if fields[-1].startswith('2*integrate(') and '=' in fields[-1]:
        left, right = fields[-1].split('=', 1)
        if integral(left[2:]) != [source, 'x']:
            raise ValueError(fields)
        check_identity(source, lambda env: calc(right, env)[1]/2)
        return
    for text in fields:
        for op, sign in (('-integrate(', -1), ('+integrate(', 1)):
            if op in text:
                product, integral_text = text.split(op)
                remaining = original_integrand('integrate('+integral_text, limits)
                if limits:
                    # A definite product term is uv(upper) - uv(lower).
                    if not (product.startswith('(subst(') and product.endswith('))')):
                        raise ValueError(product)
                    upper, lower = product[7:-2].split('))-(subst(')
                    high, var, b = split_args(upper)
                    low, other, a = split_args(lower)
                    if high != low or var != 'x' or other != var:
                        raise AssertionError(product)
                    same_bounds([a, b], limits)
                    product = high
                check_identity(source, lambda env: calc(product, env)[1]+sign*calc(remaining, env)[0])
                break
        else:
            raise ValueError(text)


def check_limit(source, limits, fields):
    # Check endpoint placement and one-sided directions separately from
    # numerical convergence. The latter is not inferred from a finite sample.
    text = next(x for x in fields if x.startswith('limit('))
    pieces = text.split(')+limit(')
    if len(pieces) == 2:
        pieces = [pieces[0]+')', 'limit('+pieces[1]]
    if len(limits) != 2 or len(pieces) > 2:
        raise ValueError(text)
    env = next(inputs())
    ends = [math.inf if t == '+infinity' else calc(t, env)[0] for t in limits]
    direction = 1 if ends[1] > ends[0] else -1
    for j, piece in enumerate(pieces):
        inner, name, point, *side = split_args(piece[6:-1])
        if name not in inner or (point not in limits and not (len(pieces) == 2 and point == '0')):
            raise AssertionError(text)
        if point == '+infinity':
            if side:
                raise AssertionError(text)
        else:
            upper = j == 0 if len(pieces) == 2 else point == limits[1]
            if side != [str(-direction if upper else direction)]:
                raise AssertionError(text)
        if inner.startswith('integrate('):
            integrand, var, l, h = integral(inner)
            if len(fields) == 1:
                check_identity(source, lambda env: calc(integrand, env)[0])
            if var != 'x' or (l != name and h != name):
                raise AssertionError(text)
            if len(pieces) == 2:
                expected = (limits[0], name) if j == 0 else (name, limits[1])
                if (l, h) != expected:
                    raise AssertionError(text)
            elif (l, h) != tuple(name if end == point else end for end in limits):
                raise AssertionError(text)
        else:
            # For two cancelling singular terms the combined limit contains
            # F(h)-F(a) or F(b)-F(h), whose derivative is +/- the integrand.
            sign = 1 if point == limits[1] else -1
            formula = re.sub(r'\b'+re.escape(name)+r'\b', 'x', inner)
            check_identity(source, lambda env: sign*calc(formula, env)[1], ends)


def verify_work(rows):
    counts = Counter()
    for case, result in rows:
        source, _, *limits = split_args(case['args'])
        fields = result['work']
        method = case['observed']
        try:
            changes = check_substitution(source, limits, fields, case['first'])
            counts['changes'] += changes
            if result['step'].startswith('命中'):
                if method == 'U':
                    if not changes:
                        raise AssertionError('missing substitution')
                elif method == 'B':
                    check_parts(source, fields, limits)
                elif method == 'I':
                    check_limit(source, limits, fields)
                elif method in ('W', 'T', 'H', 'F'):
                    check_rewrite(source, fields, limits)
                else:
                    raise ValueError(method)
                counts['reviewed'] += 1
        except (AssertionError, ArithmeticError, KeyError, StopIteration, SyntaxError, ValueError) as exc:
            raise AssertionError(f'{case["session"]} {case["unit"]} {case["item"]}: {fields}') from exc
    return counts
