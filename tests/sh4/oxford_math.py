"""Independent real arithmetic for the OxfordAQA integration probes.

Interpret a small set of calculator expressions without eval/exec. A value
and its derivative travel together, so primitives can differ by a constant.
This is a finite check, not a proof of an identity or of convergence.
"""
import ast
import math
import re
from fractions import Fraction
from functools import lru_cache

# Each second function receives the argument and its function value.
FUNCTIONS = {
    'sqrt': (math.sqrt, lambda x, y: .5/y),
    'ln': (math.log, lambda x, y: 1/x),
    'exp': (math.exp, lambda x, y: y),
    'abs': (abs, lambda x, y: x/y),
    'sign': (lambda x: math.copysign(1, x), lambda x, y: 0),
    'sin': (math.sin, lambda x, y: math.cos(x)),
    'cos': (math.cos, lambda x, y: -math.sin(x)),
    'tan': (math.tan, lambda x, y: 1+y*y),
    'sec': (lambda x: 1/math.cos(x), lambda x, y: y*math.tan(x)),
    'cot': (lambda x: 1/math.tan(x), lambda x, y: -1-y*y),
    'csc': (lambda x: 1/math.sin(x), lambda x, y: -y/math.tan(x)),
    'sinh': (math.sinh, lambda x, y: math.cosh(x)),
    'cosh': (math.cosh, lambda x, y: math.sinh(x)),
    'tanh': (math.tanh, lambda x, y: 1-y*y),
    'sech': (lambda x: 1/math.cosh(x), lambda x, y: -y*math.tanh(x)),
    'asin': (math.asin, lambda x, y: 1/math.sqrt(1-x*x)),
    'acos': (math.acos, lambda x, y: -1/math.sqrt(1-x*x)),
    'atan': (math.atan, lambda x, y: 1/(1+x*x)),
    'asinh': (math.asinh, lambda x, y: 1/math.sqrt(1+x*x)),
    'acosh': (math.acosh, lambda x, y: 1/math.sqrt(x*x-1)),
    'atanh': (math.atanh, lambda x, y: 1/(1-x*x)),
}


def split_args(text):
    """Split at top-level commas only, including vectors and surd(x,3)."""
    parts = []
    depth = start = 0
    for i, char in enumerate(text):
        if char in '[{(':
            depth += 1
        elif char in ']})':
            depth -= 1
        elif char == ',' and depth == 0:
            parts.append(text[start:i])
            start = i+1
    return parts + [text[start:]]


def lesson_parts(text, definite):
    """Split a flat intsteps result into working, F, optional F(b)-F(a), and answer."""
    if not text.startswith('list[') or not text.endswith(']'):
        raise ValueError(f'expected a lesson: {text}')
    lines = split_args(text[5:-1])
    if len(lines) < 2 + int(definite) or any(not line or 'list[' in line for line in lines):
        raise ValueError(f'invalid or nested steps: {text}')
    last = lines[-1]
    if definite:
        lines.pop()
    # Only a held endpoint difference follows F. Integration by parts
    # retains an integral in the working, before F.
    end = lines[-1]
    endpoints = ''
    if (definite and len(lines) >= 3 and end.startswith('(') and ')-' in end
            and 'integrate(' not in end and '=' not in end):
        endpoints = lines.pop()
    primitive = lines.pop()
    return lines, primitive, endpoints, last


@lru_cache(maxsize=4096)
def parse(text):
    return ast.parse(text.replace('^', '**'), mode='eval').body


def dual(node, env):
    if isinstance(node, ast.Constant) and type(node.value) in (int, float):
        return float(node.value), 0.
    if isinstance(node, ast.Name):
        return env[node.id], float(node.id == 'x')
    if isinstance(node, ast.UnaryOp):
        x, u = dual(node.operand, env)
        if isinstance(node.op, ast.USub):
            return -x, -u
        if isinstance(node.op, ast.UAdd):
            return x, u
    if isinstance(node, ast.BinOp):
        x, u = dual(node.left, env)
        y, v = dual(node.right, env)
        if isinstance(node.op, ast.Add):
            return x+y, u+v
        if isinstance(node.op, ast.Sub):
            return x-y, u-v
        if isinstance(node.op, ast.Mult):
            return x*y, x*v+y*u
        if isinstance(node.op, ast.Div):
            return x/y, (u*y-x*v)/(y*y)
        if isinstance(node.op, ast.Pow):
            value = math.pow(x, y)
            return value, (u*y*value/x if u else 0) + (v*value*math.log(x) if v else 0)
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
        name = node.func.id
        if name == 'surd' and len(node.args) == 2:
            x, u = dual(node.args[0], env)
            n, d = dual(node.args[1], env)
            if d or not n.is_integer() or not n:
                raise ValueError('invalid root index')
            value = -math.pow(-x, 1/n) if x < 0 and n % 2 else math.pow(x, 1/n)
            return value, value*u/(n*x)
        if len(node.args) == 1 and name in FUNCTIONS:
            function, gradient = FUNCTIONS[name]
            x, u = dual(node.args[0], env)
            y = function(x)
            return y, gradient(x, y)*u if u else 0.
    raise ValueError('unsupported expression')


def calc(text, env):
    value, derivative = dual(parse(text), env)
    if not (math.isfinite(value) and math.isfinite(derivative)):
        raise ValueError('non-finite')
    return value, derivative


def inputs():
    # Positive parameter values are used for dimensions, rates and lengths.
    for i, x in enumerate((.113, .326, .479, .678, .823, .974, 1.123, 1.347, 1.76,
                           2.198, 2.437, 2.849, 3.17, 3.812, 4.29, 4.975, 5.648, 6.315)):
        yield dict(x=x, a=1.25+.17*i, b=.75+.03*i, k=4.5+.14*i, q=.55+.08*i,
                   m=3+.1*i, g=9.8, t=.13+.04*i, z=101+4*i, r=3.75+.11*i,
                   d=.6+.35*i, pi=math.pi)


def close(a, b):
    return math.isclose(a, b, rel_tol=1.e-8, abs_tol=2.e-8)


def compare(args, ref, answer, primitive=False):
    """Match a value, a primitive's derivative, or an entire vector."""
    if answer.startswith('!'):
        return 'VM 未返回'
    if 'Error:' in answer:
        return '命令报错'
    if ref.startswith('['):
        if not (answer.startswith('[') and answer.endswith(']')):
            return '未返回向量'
        original = split_args(split_args(args)[0][1:-1])
        expected, observed = split_args(ref[1:-1]), split_args(answer[1:-1])
        if len(original) != len(expected) or len(observed) != len(expected):
            return '向量维数不符'
        for e, r, v in zip(original, expected, observed):
            status = compare(e+',x', r, v, primitive)
            if status != '通过':
                return status
        return '通过'
    if 'integrate(' in answer:
        return '残留积分'
    if answer == 'undef':
        return '未定'
    # These particular exam questions ask whether the integral has a finite
    # value. An unsigned infinity answers that question, but undef does not.
    if answer in ('oo', 'infinity', '+infinity', '-infinity'):
        if not primitive and ref == '+infinity' and answer != '-infinity':
            return '通过'
        return '非有限值'
    if not primitive and ref == '+infinity':
        return '未标出发散'
    expr, _, *bounds = split_args(args)
    differentiate = primitive or not bounds
    # A zero exponential rate has a different primitive. Check that branch
    # against the original integrand too, independently of the default grid.
    branches = re.fullmatch(r'\(\(([a-wy-z])=([a-wy-z]|-?\d+)\)\?([^?:]+):([^?:]+)\)',answer)
    if branches and differentiate:
        name,rhs,equal,other=branches.groups()
        if name==rhs:
            return '待核对'
        for env in inputs():
            try:
                point=dict(env)
                point[name]=calc(rhs,env)[0]
                if not close(calc(equal,point)[1],calc(expr,point)[0]):
                    return '不匹配'
                if env[name]==point[name]:
                    continue
                if not close(calc(other,env)[1],calc(expr,env)[0]):
                    return '不匹配'
            except (KeyError,ValueError,ArithmeticError,SyntaxError):
                return '待核对'
        return '通过'
    total = 0
    for env in inputs():
        try:
            reference = calc(expr, env)[0] if differentiate else calc(ref, env)[0]
            if not bounds and not close(calc(ref, env)[1], reference):
                raise AssertionError(f'bad primitive in reference table for {expr}')
        except (ValueError, ArithmeticError):
            continue
        try:
            value = calc(answer, env)[int(differentiate)]
        except (KeyError, ValueError, ArithmeticError, SyntaxError):
            return '待核对'
        if not close(value, reference):
            return '不匹配'
        total += 1
    return '通过' if total >= 3 else '采样不足'


def form(node):
    """Canonicalize rational coefficients, order and sqrt notation only."""
    if isinstance(node, ast.Constant):
        return Fraction(node.value), ()
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        c, factors = form(node.operand)
        return (-c if isinstance(node.op, ast.USub) else c), factors
    if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Mult, ast.Div)):
        a, left = form(node.left)
        b, right = form(node.right)
        if isinstance(node.op, ast.Div):
            return a/b, tuple(sorted(left+tuple((-sign, v) for sign, v in right)))
        return a*b, tuple(sorted(left+right))
    if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
        def terms(t, sign):
            if isinstance(t, ast.BinOp) and isinstance(t.op, (ast.Add, ast.Sub)):
                yield from terms(t.left, sign)
                yield from terms(t.right, -sign if isinstance(t.op, ast.Sub) else sign)
            else:
                c, factors = form(t)
                yield sign*c, factors
        item = ('sum', tuple(sorted(terms(node, 1))))
    elif isinstance(node, ast.Name):
        item = ('var', node.id)
    elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
        item = ('pow', form(node.left), form(node.right))
    elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
        if node.func.id == 'sqrt':
            item = ('pow', form(node.args[0]), (Fraction(1, 2), ()))
        else:
            item = ('call', node.func.id, tuple(form(a) for a in node.args))
    elif isinstance(node, ast.List):
        item = ('vector', tuple(form(c) for c in node.elts))
    else:
        raise ValueError('unrecognised notation')
    return Fraction(1), ((1, item),)


def shapes_match(ref, answer):
    if ref == '+infinity':
        return answer in ('+infinity', 'oo', 'infinity')
    try:
        return form(parse(answer)) == form(parse(ref))
    except (ValueError, SyntaxError, ZeroDivisionError):
        return False


# Positive half of the eight-point Gauss-Legendre rule. Subdivide the
# integration interval so no endpoint or singular endpoint is sampled.
GL8 = ((.1834346424956498, .3626837833783620),
       (.5255324099163290, .3137066458778873),
       (.7966664774136267, .2223810344533745),
       (.9602898564975363, .1012285362903763))


def quadrature(expr, lo, hi, env):
    """Independent reference audit. None of these rewrites are sent to Giac."""
    def value(x):
        # Keep the two opposing exponential factors together in the tail.
        if expr == '(x-3)/exp(x)':
            return (x-3)*math.exp(-x)
        if expr == 'exp(t*x)*k*exp(-k*x)':
            return env['k']*math.exp((env['t']-env['k'])*x)
        if expr == '4*exp(t*x)*exp(-4*x+8)':
            return 4*math.exp((env['t']-4)*x+8)
        if expr == '(1+2*x)/(x+x^2)-sin(2*x)/(1-cos(2*x))':
            # Evaluate 1/x - cot(x) without catastrophic cancellation at zero.
            return 1/(1+x) + (x/3+x**3/45 if x < 1.e-3 else 1/x-1/math.tan(x))
        return calc(expr, dict(env, x=x))[0]

    if lo < 0 < hi and 'surd' in expr:
        return quadrature(expr, lo, 0, env) + quadrature(expr, 0, hi, env)

    def sample(u):
        if math.isinf(hi):
            return value(lo+u/(1-u))/(1-u)**2
        if hi == 0:
            return value(lo*(1-u)**3)*(hi-lo)*3*(1-u)**2
        # A multiple of 2, 3 and 4 regularizes the fractional powers at
        # zero. Sine also clusters nodes near the upper square-root endpoint.
        n = 12 if lo == 0 else 2
        angle = math.pi*u/2
        s = math.sin(angle)
        t = s**n
        derivative = n*s**(n-1)*math.cos(angle)*math.pi/2
        return value(lo+(hi-lo)*t)*(hi-lo)*derivative

    pieces = 64
    return math.fsum(weight*sample((i+.5+sign*node/2)/pieces)
                     for i in range(pieces) for node, weight in GL8 for sign in (-1, 1))/(2*pieces)


def verify_references(rows):
    """Check the transcription of the finite definite answer in each row."""
    count = 0
    for row in rows:
        parts = split_args(row['args'])
        if len(parts) != 4 or row['reference'] == '+infinity':
            continue
        integrand, _, a, b = parts
        env = list(inputs())[11]
        if row['unit'] == 'S2' and row['session'] == '2026-06':
            env['b'] = 6.
        lo = calc(a, env)[0]
        hi = math.inf if b == '+infinity' else calc(b, env)[0]
        expected = calc(row['reference'], env)[0]
        observed = quadrature(integrand, lo, hi, env)
        if not math.isclose(observed, expected, abs_tol=1.e-6, rel_tol=1.e-7):
            raise AssertionError(f'{row["args"]}: quadrature {observed} vs reference {expected}')
        count += 1
    return count
