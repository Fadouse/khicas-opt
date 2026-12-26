#!/usr/bin/env python3
"""Check the CAS contracts with CBMC, goto-cc, goto-instrument, Z3 and optionally Lean."""
import argparse
import hashlib
import json
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from identities import prove
from proof_tools import instrument, lean_proofs, require_induction
import simplify_contracts as simp
import solve_contracts as solve

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HEADER = ROOT / 'src/cas/cas_bounds.h'
POOL = HERE / 'pool.c'
BOUNDS = HERE / 'bounds.c'
BUFFERS = HERE / 'buffers.c'
CACHE = HERE / 'cache.c'
EXACT = HERE / 'exact.c'
PIXELS = HERE / 'pixels.c'
KERNEL = HEADER.with_name('cas_exact.h')
DISPATCH = HEADER.with_name('cas_fraction_dispatch.inc')
ADAPTER = HEADER.with_name('cas_buffers.inc')
POOLS = HEADER.with_name('cas_pools.inc')
OWNERS = HEADER.with_name('cas_owners.inc')
ASSIGN = HEADER.with_name('cas_assign.inc')
INDEX_ASSIGN = HEADER.with_name('cas_index_assign.inc')
EQUAL = HEADER.with_name('cas_equal.inc')
VISIT = HEADER.with_name('cas_visit.inc')
PLAIN = HEADER.with_name('cas_plain.inc')
PRODUCT = HEADER.with_name('cas_product.h')
COLLECT = HEADER.with_name('cas_collect.inc')
ROW = HEADER.with_name('cas_row.inc')
TERMS = HEADER.with_name('cas_row_terms.inc')
PAIR = HEADER.with_name('cas_row_pair.inc')
MEMORY = ROOT / 'src/runtime/memory.c'
LIMB = MEMORY.with_name('libbf_limb.inc')
RASTER = ROOT / 'src/ui/mathpixels.h'
HISTORY = ROOT / 'src/ui/console_history.inc'
TOKEN = ROOT / 'src/ui/console_token.inc'
MUTATION_INPUTS = [HEADER, POOLS, ADAPTER, OWNERS, ASSIGN, INDEX_ASSIGN, EQUAL, VISIT, DISPATCH, ROW, TERMS, PAIR, MEMORY, LIMB,
                   KERNEL, PRODUCT, COLLECT, PLAIN, RASTER, HISTORY, TOKEN, *simp.HEADERS, *solve.HEADERS]
LOOPS = {**simp.LOOPS, 'full_reduce': 1, 'full_row': 2, 'full_terms': 1, 'plain_row': 1,
         'wide_terms': 1, 'wide_pair': 1, 'wide_columns': 1, 'limb_span': 2}
ENTRY_UNWIND = {**simp.ENTRY_UNWIND, **solve.ENTRY_UNWIND, 'display_piece': 128, 'collect_terms': 8, 'plain_row': 6}
# Each adapter model starts with slot zero available or the cursor exhausted.
# Keep unwinding assertions here and check arbitrary 64-word bitmaps in pool.c.
UNWIND = {**simp.UNWIND, 'cache.c': 3, 'exact_loop.c': 6, 'buffers.c': 26, 'row_span.c': 6,
          'row_terms.c': 6, 'row_pair.c': 6, 'row_columns.c': 6, 'limb_span.c': 6}
POOLS_LEAN = HERE / 'Pools.lean'
POOLS_REQUIRED = {'empty_valid', 'reserve_valid', 'release_valid', 'exclusive', 'copy_live',
                  'failed_unchanged', 'grow_valid', 'neighbour', 'history_valid', 'never_reused',
                  'separated', 'console_owners', 'console_plateau'}
MATRIX_LEAN = HERE / 'Matrix.lean'
MATRIX_REQUIRED = {'drive_exact', 'term_bound', 'dot_bound', 'partial_bound',
                   'prefix_exact', 'single_safe', 'pair_safe', 'skip_inert', 'wide_safe', 'wide_guard',
                   'zero_product', 'wide_sentinel'}
EXACT_LEAN = HERE / 'Exact.lean'
EXACT_REQUIRED = {
    'factor_twos', 'split_unique', 'scale_gcd', 'odd_step', 'odd_correct', 'common_correct',
    'orient_positive', 'orient_exact', 'skip_unit',
    'cancel_exact', 'reduce_exact', 'cancel_positive', 'cancel_primitive', 'normal_form',
    'unique', 'idempotent', 'same_denominator', 'raw_composes', 'expression_sound',
    'expression_value', 'expression_normal_form', 'mixed_order',
    'pair_in_range', 'pair_once', 'run_sum', 'collect_exact',
    'limb_bounds', 'limb_length', 'limb_value',
}

SLOT_GROUPS = [(16, 64), (20, 34), (32, 9), (48, 3), (160, 1)]
if sorted((int(width), int(groups)) for groups, width in
        re.findall(r'^  X\((\d+),\s*(\d+)\)', POOLS.read_text(), re.M)) != SLOT_GROUPS:
    raise AssertionError('Review the full set of stride, cursor and capacity contracts')
LIFETIME = [
    (HERE / 'plain.c', 'plain_row', ('--z3', '--unsigned-overflow-check')),
    *((HERE / 'console_history.cpp', name, ('--unsigned-overflow-check',))
      for name in ('history_invalid', 'history_roll')),
    (HERE / 'gen_owner.cpp', 'gen_owner', ()),
    (BOUNDS, 'counted_tag', ()), (HERE / 'index_owner.cpp', 'index_owner', ()),
    *((CACHE, name, ()) for name in ('acquire', 'owner', 'delegated')),
    *((CACHE, 'slot_address', (f'-DSELECTED=pool{size}',)) for size, _ in SLOT_GROUPS),
    *((CACHE, f'migrate{size}', (f'-DSOURCE=pool{size}', f'-DMIGRATION=migrate{size}'))
      for size, _ in SLOT_GROUPS if size != 20),
    (BUFFERS, 'copy_slot', ()),
]
ARITHMETIC = [
    (HERE / 'limb.c', 'limb_step', ('--z3', '--unsigned-overflow-check')),
    (HERE / 'limb_span.c', 'limb_span', ('--unsigned-overflow-check',)),
    (HERE / 'product.c', 'product_keys', ('--unsigned-overflow-check',)),
    (HERE / 'product.c', 'product_head', ('--unsigned-overflow-check',)),
    (HERE / 'product.c', 'product_span', ('--unsigned-overflow-check',)),
    (HERE / 'product.c', 'product_space', ('--unsigned-overflow-check', '--z3')),
    (HERE / 'product.c', 'collect_terms', ('--unsigned-overflow-check',)),
    (HERE / 'fraction_dispatch.cpp', 'dispatch_order', ()),
    (HERE / 'fraction_dispatch.cpp', 'dispatch_domain', ()),
    (HERE / 'fraction_dispatch.cpp', 'dispatch_pair', ()),
    (HERE / 'fraction_dispatch.cpp', 'dispatch_integer', ()),
    (EXACT, 'products', ('--z3',)), (EXACT, 'narrow_ratio', ('--z3', '--conversion-check')),
    (EXACT, 'combine', ('--z3',)), (EXACT, 'factor_twos', ()), (EXACT, 'odd_step', ()),
    (EXACT, 'cancel', ('--z3',)), (EXACT, 'reduce_small', ()),
    (HERE / 'exact_loop.c', 'full_reduce', ('--z3',)),
]
MATRIX = [
    (HERE / 'row_pair.c', 'wide_pair', ('--z3', '--unsigned-overflow-check')),
    (HERE / 'row_columns.c', 'wide_columns', ('--z3', '--unsigned-overflow-check')),
    (HERE / 'row_terms.c', 'wide_terms', ('--z3', '--unsigned-overflow-check')),
    (HERE / 'row_arithmetic.c', 'wide_guard', ('--z3', '--unsigned-overflow-check')),
    (HERE / 'row_arithmetic.c', 'wide_add', ('--z3',)),
    (HERE / 'row_span.c', 'full_row', ('--z3', '--unsigned-overflow-check')),
    (HERE / 'row_terms.c', 'full_terms', ('--z3', '--unsigned-overflow-check')),
    (HERE / 'row_cell.c', 'row_cell', ()),
    (HERE / 'row_arithmetic.c', 'row_product', ('--z3',)),
    (HERE / 'row_arithmetic.c', 'row_sum', ('--z3',)),
]

# The maximum production bitmap is 64 words. The extra unwind checks that
# no path is cut off at the bound. Each active pool has a separate release check.
CHECKS = [
    (POOL, 'low_bit', ()), (POOL, 'take', ()),
    *((POOL, f'release{size}', (f'-Drelease=release{size}', f'-DSLOT_BYTES={size}', f'-DGROUPS={groups}'))
      for size, groups in SLOT_GROUPS),
    (BOUNDS, 'lookup', ()), (BOUNDS, 'resources', ()),
    (BOUNDS, 'arithmetic', ('--z3',)), (BOUNDS, 'degrees', ('--z3',)),
    (BOUNDS, 'slice_start', ()), (BOUNDS, 'slice_step', ()),
    (BOUNDS, 'repetition', ('--z3',)), (BOUNDS, 'ownership', ()), (BOUNDS, 'storage', ('--z3',)),
    *LIFETIME,
    *ARITHMETIC,
    *MATRIX,
    (HERE / 'equality.cpp', 'natural_identifier', ()),
    (HERE / 'equality.cpp', 'natural_identifier', ('-DGIAC_HAS_STO_38',)),
    (HERE / 'equality.cpp', 'integer_pair', ()),
    (HERE / 'equality.cpp', 'equality', ()), (HERE / 'equality.cpp', 'visit_tags', ()),
    (HERE / 'console_token.cpp', 'display_piece', ('--unsigned-overflow-check',)),
    (PIXELS, 'unpack', ()), (PIXELS, 'blend', ('--z3',)),
    (BUFFERS, 'fill_bytes', ()), (BUFFERS, 'copy_bytes', ()), (BUFFERS, 'move_bytes', ()),
    *simp.CHECKS,
    *solve.CHECKS,
]


def run_cbmc(source, function, flags=(), *, negative=False, timeout=420):
    unwind = UNWIND.get(source.name, 66)
    unwind = ENTRY_UNWIND.get(function, unwind)
    command = [
        'cbmc', '--ILP32', '--big-endian', '--unwind', str(unwind),
        '--unwinding-assertions', '--bounds-check', '--pointer-check',
        '--pointer-overflow-check', '--signed-overflow-check', '--div-by-zero-check',
        '--undefined-shift-check', '--slice-formula', '--drop-unused-functions',
        '--json-ui', '--function', function, *flags, str(source),
    ]
    with tempfile.TemporaryDirectory(prefix='khicas-cbmc-') as tmp:
        if function in LOOPS:
            command[-1] = str(instrument(source, function, Path(tmp)))
        run = subprocess.run(command, text=True, capture_output=True, cwd=ROOT, timeout=timeout)
    try:
        log = json.loads(run.stdout)
    except ValueError as error:
        raise RuntimeError((command, run.stderr, run.stdout[-500:])) from error
    properties = [p for message in log for p in message.get('result', [])]
    failed = [p['property'] for p in properties if p['status'] != 'SUCCESS']
    assertions = [p for p in properties if p['property'].startswith(function + '.assertion.')]
    require_induction(function, properties, LOOPS)
    if function in LOOPS:
        assertions += [p for p in properties if 'loop invariant is preserved' in p.get('description', '')]
    if negative:
        if run.returncode != 10 or not any(p['status'] == 'FAILURE' for p in assertions):
            raise AssertionError((function, 'mutant was not refuted', failed, run.stderr))
        return failed
    if (run.returncode or failed or not assertions or
            [m['cProverStatus'] for m in log if 'cProverStatus' in m] != ['success']):
        raise AssertionError((command, failed, log[-2:], run.stderr))
    label = ' '.join((function, *flags))
    print(f'{label} passed {len(properties)} checks', flush=True)
    return label, [p['property'] for p in properties]


def mutations(only=None, *, timeout=420):
    # Make a temporary broken copy to confirm the properties are reachable
    # and distinguish correct and incorrect implementations.
    edits = [
        ('display_piece', TOKEN, 'left >= CONSOLE_TOKEN_BYTES', 'left > CONSOLE_TOKEN_BYTES'),
        ('history_roll', HISTORY, 'console_free(oldest);', '(void)oldest;'),
        ('history_invalid', HISTORY, 'Line[Last_Line].str != Edit_Line', 'false'),
        ('limb_step', LIMB, 'b + carry + prev', 'b + prev'),
        ('limb_span', LIMB, 'carry = mp_add_limb(tabr, taba, i + 3',
         'mp_add_limb(tabr, taba, i + 3'),
        ('low_bit', HEADER, '>> 27', '>> 28'),
        ('take', HEADER, 'word | (word + 1)', 'word'),
        ('release16', HEADER, 'if (i < *first)', 'if (i > *first)'),
        ('release20', HEADER, '0xcccccccdu', '0xccccccceu'),
        ('release48', HEADER, '0xaaaaaaabu', '0xaaaaaaaau'),
        ('release160', HEADER, 'stride == 48 ? 4 : 5', 'stride == 48 ? 4 : 4'),
        ('lookup', HEADER, 'range->lo = mid + 1', 'range->lo = mid'),
        ('resources', HEADER, 'available < CAS_HEAP_RESERVE', 'available <= CAS_HEAP_RESERVE'),
        ('arithmetic', HEADER, 'order - remaining < 256', 'order - remaining <= 256'),
        ('degrees', HEADER, 'm % n == 0', 'm % n != 0'),
        ('slice_start', HEADER, 'end = length - 1', 'end = length'),
        ('slice_step', HEADER, 'step > s->span', 'step >= s->span'),
        ('repetition', HEADER, '(uint64_t)size * count <= limit', 'size * count <= limit'),
        ('migrate16', ADAPTER, 'if (larger) {', 'if (!larger) cas_buffer_free(p); else {'),
        ('migrate32', ADAPTER, 'capacity = CAS_STRIDE(pool32)', 'capacity = CAS_STRIDE(pool16)'),
        ('migrate48', ADAPTER, 'capacity = CAS_STRIDE(pool48)', 'capacity = CAS_STRIDE(pool32)'),
        ('ownership', HEADER, 'return n == 1;', 'return n == 2;'),
        ('storage', HEADER, 'bytes <= available - CAS_HEAP_RESERVE', 'bytes <= available'),
        ('slot_address', POOLS, 'slot < 0', 'slot <= 0'),
        ('acquire', ADAPTER, 'size <= CAS_STRIDE(pool16)', 'size < CAS_STRIDE(pool16)'),
        ('migrate160', ADAPTER, 'memcpy(larger, p, capacity);', 'memcpy(larger, p, 48);'),
        ('delegated', ADAPTER, 'return realloc(p, size);', 'return malloc(size);'),
        ('owner', OWNERS, 'n <= CAS_STRIDE(pool20)', 'n < CAS_STRIDE(pool20)'),
        ('gen_owner', ASSIGN, 'retain_gen(src);', ''),
        ('index_owner', INDEX_ASSIGN, 'return --old->ref_count ?', 'return --old->ref_count > 1 ?'),
        ('counted_tag', HEADER, '!immediate[type]', '!immediate[type & 254]'),
        ('copy_slot', MEMORY, '((const word_t *)s)[3]', '((const word_t *)s)[2]'),
        ('equality', EQUAL, 'type <= _SYMB', 'type < _SYMB'),
        ('natural_identifier', VISIT, 'n.val >= 0', 'n.val > 0'),
        ('integer_pair', VISIT, '!v.back().subtype', '!v.front().subtype'),
        ('visit_tags', VISIT, 'type >= _IDNT', 'type > _IDNT'),
        ('full_row', ROW, 'j += 4', 'j += 8'),
        ('full_terms', TERMS, 'if (!x)', 'if (x)'),
        ('wide_pair', PAIR, '*other = b;', '*other = a;'),
        ('wide_columns', PAIR, 'return *other;', 'return 0;'),
        ('wide_terms', TERMS, 'return sum;', 'return 0;'),
        ('wide_guard', ROW, 'low >> 32', 'low >> 31'),
        ('wide_add', ROW, 'sum + (int64_t)x * y', 'sum - (int64_t)x * y'),
        ('row_cell', ROW, 'dst[j].val =', 'dst[0].val ='),
        ('row_product', ROW, 'return x * a;', 'return x + a;'),
        ('row_sum', ROW, 'first + second', 'first - second'),
        ('plain_row', PLAIN, 'type > _DOUBLE_', 'type > _DOUBLE_ + 1'),
        ('product_keys', PRODUCT, 'x > 127', 'x > 128'),
        ('product_head', PRODUCT, 'head >= pending', 'head > pending'),
        ('product_span', PRODUCT, 'k - a + 1', 'k - a'),
        ('product_space', PRODUCT, 'a * b > 4096', 'a * b > 4097'),
        ('collect_terms', COLLECT, 'sum = sum +', 'sum = sum -'),
        ('products', KERNEL, 'left + right', 'left - right'),
        ('dispatch_order', DISPATCH, 'first ? n : r, first ? r : n', 'first ? r : n, first ? n : r'),
        ('dispatch_domain', DISPATCH, 'result = trial;', 'result = n;'),
        ('dispatch_pair', DISPATCH, 'cas_combine(left, right, op, &result))\n    return',
         'cas_combine(right, left, op, &result))\n    return'),
        ('dispatch_integer', DISPATCH, 'left = {i.val, 1}', 'left = {i.val, 2}'),
        ('narrow_ratio', KERNEL, 'raw.num < -INT_MAX', 'raw.num <= -INT_MAX'),
        ('combine', KERNEL, 'cas_products(a, b, op, &raw) &&', '!cas_products(a, b, op, &raw) ||'),
        ('factor_twos', HEADER, '0x077cb531u', '0x077cb530u'),
        ('odd_step', KERNEL, 'hi - lo;', 'hi - lo - 1;'),
        ('cancel', KERNEL, 'a.num = -a.num;', 'a.num = a.num;'),
        ('reduce_small', KERNEL, 'cas_cancel(a, g)', 'cas_cancel(a, 1)'),
        ('full_reduce', KERNEL, 'x == y ? x : 1u', 'x == y ? x + 1u : 1u'),
        ('unpack', RASTER, '0x0500', '0x0400'),
        ('blend', RASTER, 'a << 8', 'a << 7'),
        *simp.EDITS,
        *solve.EDITS,
    ]
    results = {}
    with tempfile.TemporaryDirectory(prefix='khicas-contract-') as tmp:
        for name, header, good, bad in edits:
            if only is not None and name not in only:
                continue
            source, function, flags = next(case for case in CHECKS if case[1] == name)
            folder = Path(tmp) / name
            folder.mkdir()
            for include in MUTATION_INPUTS:
                original = include.read_text()
                if include == header:
                    if original.count(good) != 1:
                        raise AssertionError(f'update the mutation for {function}')
                    original = original.replace(good, bad)
                (folder / include.name).write_text(original)
            changed = folder / source.name
            text = source.read_text()
            for subdir in ('cas', 'ui', 'runtime'):
                text = text.replace(f'../../src/{subdir}/', '')
            changed.write_text(text)
            results[function] = run_cbmc(changed, function, flags, negative=True, timeout=timeout)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--sh4', type=Path, help='check lookup, dot-product and unsigned multiply-add instructions in a packaged SH4 build')
    parser.add_argument('--lean', nargs='?', const='lean', metavar='PATH',
                        help='also require the Lean structural proof and axiom audit')
    parser.add_argument('--jobs', type=int, default=3)
    parser.add_argument('--timeout', type=int, default=420, metavar='SECONDS',
                        help='time limit per CBMC run, including negative controls (default 420)')
    args = parser.parse_args()
    if args.timeout < 1:
        parser.error('--timeout must be positive')
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    inputs = [*MUTATION_INPUTS, MEMORY.with_name('libbf.c'), MEMORY.with_name('libbf.h'),
              ROOT / 'src/ui/console.cc', ROOT / 'src/ui/console.h',
              HEADER.with_name('cas_owners.h'), HEADER.with_name('index.h'),
              HEADER.with_name('bf2gmp.h'), HEADER.with_name('poly.h'), HEADER.with_name('dispatch.h'),
              HEADER.with_name('cas_lexer_index.h'), HEADER.with_name('input_lexer.ll'),
              ROOT / 'src/generated/input_lexer.cc', ROOT / 'src/generated/lexer_tab_int.h',
              ROOT / 'tests/run-builtin-lookup.py', HERE / 'index_owner.cpp', HERE / 'equality.cpp', HERE / 'proof_tools.py',
              EXACT_LEAN, MATRIX_LEAN, POOLS_LEAN, HEADER.with_name('matrix.h'), HEADER.with_name('fraction.h'),
              *[HEADER.with_name(f) for f in ('zvecteur.cc', 'zprog.cc', 'ysym2poly.cc', 'zsolve.cc',
                                              'kgausspol.cc', 'zplot.cc', 'zseries.cc', 'zrpn.cc', 'zusual.cc')],
              *[source for source, _, _ in CHECKS],
              HERE / 'verify.py', HERE / 'identities.py', *simp.INPUTS, *solve.INPUTS]
    report = {'inputs': {str(f.relative_to(ROOT)): hashlib.sha256(f.read_bytes()).hexdigest()
                         for f in inputs},
              'versions': {s: subprocess.check_output([s, '--version'], text=True).strip()
                           for s in ['cbmc', 'goto-cc', 'goto-instrument', 'z3']}}
    if args.sh4:
        from sh4_lookup import prove_dispatch
        from sh4_product import prove_product
        from sh4_limb import prove_limb
        for name in ('tests/formal/sh4_lookup.py', 'tests/formal/sh4_product.py',
                     'tests/formal/sh4_limb.py', 'tools/repository.py'):
            report['inputs'][name] = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        for source in (LIMB, MEMORY.with_name('libbf.c'), MEMORY.with_name('libbf.h'), VISIT,
                       HEADER.with_name('ksymbolic.cc'), solve.LOOKUP, ROOT / 'src/cas/yidentificateur.cc',
                       ROW, TERMS, PAIR,
                       HEADER.with_name('matrix.h'), HEADER.with_name('zvecteur.cc')):
            if source.read_bytes() != (args.sh4 / source.name).read_bytes():
                raise AssertionError(('SH4 source mismatch', source))
        report['sh4_limb'] = prove_limb(args.sh4)
        print('SH4 unsigned multiply-add and carry chain verified in G3A', flush=True)
        report['sh4_product'] = prove_product(args.sh4)
        print('SH4 signed dot-product carry chain verified in AC2', flush=True)
        report['sh4_lookup'] = prove_dispatch(args.sh4)
        print('SH4 lookup dispatch verified for all 32-bit context values', flush=True)
    if args.lean:
        report['versions']['lean'] = subprocess.check_output([args.lean, '--version'], text=True).strip()
        report['lean'] = lean_proofs(args.lean, simp.LEAN, simp.REQUIRED)
        for module, required in [(EXACT_LEAN, EXACT_REQUIRED), (MATRIX_LEAN, MATRIX_REQUIRED),
                                 (solve.LEAN, solve.REQUIRED), (POOLS_LEAN, POOLS_REQUIRED)]:
            checked = lean_proofs(args.lean, module, required)
            report['lean'].update({module.stem + '.' + k: v for k, v in checked.items()})
    else:
        print('Lean proofs omitted. Pass --lean to require them.', flush=True)
    report['unwind'] = {fn: ENTRY_UNWIND.get(fn, UNWIND.get(src.name, 66))
                        for src, fn, flags in CHECKS}
    report['inductive_loops'] = LOOPS
    report['cbmc_timeout_seconds'] = args.timeout
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        checks = [pool.submit(run_cbmc, *case, timeout=args.timeout) for case in reversed(CHECKS)]
        report['identities'] = prove()
        report['negative_controls'] = mutations(timeout=args.timeout)
        report['cbmc'] = dict(job.result() for job in checks)
    for label, cases in [('lifetime', LIFETIME), ('exact', ARITHMETIC),
                         ('matrix', MATRIX), ('simplification', simp.CHECKS), ('solve', solve.CHECKS)]:
        names = {fn for _, fn, _ in cases}
        report[label] = {
            'target': 'ILP32 big-endian',
            'cbmc_checks': sum(len(v) for k, v in report['cbmc'].items() if k.split()[0] in names),
            'negative_controls': len(names.intersection(report['negative_controls'])),
        }
    lean = report.get('lean', {})
    report['exact']['lean_theorems'] = sum(k.startswith('Exact.') for k in lean)
    report['matrix']['lean_theorems'] = sum(k.startswith('Matrix.') for k in lean)
    report['lifetime']['lean_theorems'] = sum(k.startswith('Pools.') for k in lean)
    report['solve']['algebraic_lemmas'] = sum(k.startswith('solve_') for k in report['identities'])
    report['solve']['lean_theorems'] = sum(k.startswith('Solve.') for k in lean)
    report['simplification'].update(
        algebraic_lemmas=sum(k.startswith('simp_') for k in report['identities']),
        lean_theorems=sum(not k.startswith(('Exact.', 'Matrix.', 'Solve.', 'Pools.')) for k in lean))
    if any(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest
           for name, digest in report['inputs'].items()):
        raise AssertionError('Verification inputs changed during the run')
    print(report['simplification'], flush=True)
    print(report['solve'], flush=True)
    print(f"{sum(map(len, report['cbmc'].values()))} CBMC checks, "
          f"{len(report['identities'])} algebraic lemmas, "
          f"{len(report['negative_controls'])} mutants rejected")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
