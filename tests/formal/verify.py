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
ROW = HEADER.with_name('cas_row.inc')
TERMS = HEADER.with_name('cas_row_terms.inc')
MEMORY = ROOT / 'src/runtime/memory.c'
RASTER = ROOT / 'src/ui/mathpixels.h'
HISTORY = ROOT / 'src/ui/console_history.inc'
MUTATION_INPUTS = [HEADER, POOLS, ADAPTER, OWNERS, ASSIGN, INDEX_ASSIGN, EQUAL, VISIT, DISPATCH, ROW, TERMS, MEMORY,
                   KERNEL, RASTER, HISTORY, *simp.HEADERS, *solve.HEADERS]
LOOPS = {**simp.LOOPS, 'full_reduce': 1, 'full_row': 2, 'full_terms': 1}
ENTRY_UNWIND = {**simp.ENTRY_UNWIND, **solve.ENTRY_UNWIND}
UNWIND = {**simp.UNWIND, 'exact_loop.c': 6, 'buffers.c': 26, 'row_span.c': 6, 'row_terms.c': 6}
POOLS_LEAN = HERE / 'Pools.lean'
POOLS_REQUIRED = {'empty_valid', 'reserve_valid', 'release_valid', 'exclusive', 'copy_live',
                  'failed_unchanged', 'grow_valid', 'neighbour', 'history_valid', 'never_reused',
                  'separated', 'console_owners', 'console_plateau'}
MATRIX_LEAN = HERE / 'Matrix.lean'
MATRIX_REQUIRED = {'drive_exact', 'term_bound', 'dot_bound', 'partial_bound',
                   'prefix_exact', 'single_safe', 'pair_safe', 'skip_inert'}
EXACT_LEAN = HERE / 'Exact.lean'
EXACT_REQUIRED = {
    'euclid_correct', 'common_correct', 'orient_positive', 'orient_exact', 'skip_unit',
    'cancel_exact', 'reduce_exact', 'cancel_positive', 'cancel_primitive', 'normal_form',
    'unique', 'idempotent', 'same_denominator', 'raw_composes', 'expression_sound',
    'expression_value', 'expression_normal_form', 'mixed_order',
}

SLOT_GROUPS = [(16, 64), (20, 34), (32, 9), (48, 3), (160, 1)]
if sorted((int(width), int(groups)) for groups, width in
        re.findall(r'^static CAS_POOL\((\d+),\s*(\d+)\) pool\2;', POOLS.read_text(), re.M)) != SLOT_GROUPS:
    raise AssertionError('Review the full set of stride, cursor and capacity contracts')
LIFETIME = [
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
    (HERE / 'fraction_dispatch.cpp', 'dispatch_pair', ()),
    (HERE / 'fraction_dispatch.cpp', 'dispatch_integer', ()),
    (EXACT, 'products', ('--z3',)), (EXACT, 'narrow_ratio', ('--z3', '--conversion-check')),
    (EXACT, 'combine', ('--z3',)), (EXACT, 'euclid', ('--z3',)),
    (EXACT, 'cancel', ('--z3',)), (EXACT, 'reduce_small', ()),
    (HERE / 'exact_loop.c', 'full_reduce', ('--z3',)),
]
MATRIX = [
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
    (HERE / 'equality.cpp', 'equality', ()), (HERE / 'equality.cpp', 'visit_tags', ()),
    (PIXELS, 'unpack', ()), (PIXELS, 'blend', ('--z3',)),
    (BUFFERS, 'fill_bytes', ()), (BUFFERS, 'copy_bytes', ()), (BUFFERS, 'move_bytes', ()),
    *simp.CHECKS,
    *solve.CHECKS,
]


def run_cbmc(source, function, flags=(), *, negative=False):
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
        run = subprocess.run(command, text=True, capture_output=True, cwd=ROOT, timeout=420)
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


def mutations(only=None):
    # Make a temporary broken copy to confirm the properties are reachable
    # and distinguish correct and incorrect implementations.
    edits = [
        ('history_roll', HISTORY, 'console_free(oldest);', '(void)oldest;'),
        ('history_invalid', HISTORY, 'Line[Last_Line].str != Edit_Line', 'false'),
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
        ('visit_tags', VISIT, 'type >= _IDNT', 'type > _IDNT'),
        ('full_row', ROW, 'j += 4', 'j += 8'),
        ('full_terms', TERMS, 'if (!x)', 'if (x)'),
        ('row_cell', ROW, 'dst[j].val =', 'dst[0].val ='),
        ('row_product', ROW, 'return x * a;', 'return x + a;'),
        ('row_sum', ROW, 'first + second', 'first - second'),
        ('products', KERNEL, 'left + right', 'left - right'),
        ('dispatch_pair', DISPATCH, 'cas_combine(left, right, op, &result))\n    return',
         'cas_combine(right, left, op, &result))\n    return'),
        ('dispatch_integer', DISPATCH, 'left = {i.val, 1}', 'left = {i.val, 2}'),
        ('narrow_ratio', KERNEL, 'raw.num < -INT_MAX', 'raw.num <= -INT_MAX'),
        ('combine', KERNEL, 'cas_products(a, b, op, &raw) &&', '!cas_products(a, b, op, &raw) ||'),
        ('euclid', KERNEL, '*y = r;', '*y = *x;'),
        ('cancel', KERNEL, 'a.num = -a.num;', 'a.num = a.num;'),
        ('reduce_small', KERNEL, 'cas_cancel(a, g)', 'cas_cancel(a, 1)'),
        ('full_reduce', KERNEL, 'return y ? 1u : x;', 'return y ? 1u : x + 1u;'),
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
            results[function] = run_cbmc(changed, function, flags, negative=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--sh4', type=Path, help='also prove lookup dispatch in a packaged SH4 build')
    parser.add_argument('--lean', nargs='?', const='lean', metavar='PATH',
                        help='also require the Lean structural proof and axiom audit')
    parser.add_argument('--jobs', type=int, default=3)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    inputs = [*MUTATION_INPUTS, ROOT / 'src/ui/console.cc', ROOT / 'src/ui/console.h',
              HEADER.with_name('cas_owners.h'), HEADER.with_name('index.h'),
              HEADER.with_name('bf2gmp.h'), HEADER.with_name('poly.h'), HEADER.with_name('dispatch.h'),
              HERE / 'index_owner.cpp', HERE / 'equality.cpp', HERE / 'proof_tools.py',
              EXACT_LEAN, MATRIX_LEAN, POOLS_LEAN, HEADER.with_name('matrix.h'), HEADER.with_name('fraction.h'),
              *[HEADER.with_name(f) for f in ('zvecteur.cc', 'zprog.cc', 'ysym2poly.cc', 'zsolve.cc')],
              *[source for source, _, _ in CHECKS],
              HERE / 'verify.py', HERE / 'identities.py', *simp.INPUTS, *solve.INPUTS]
    report = {'inputs': {str(f.relative_to(ROOT)): hashlib.sha256(f.read_bytes()).hexdigest()
                         for f in inputs},
              'versions': {s: subprocess.check_output([s, '--version'], text=True).strip()
                           for s in ['cbmc', 'goto-cc', 'goto-instrument', 'z3']}}
    if args.sh4:
        from sh4_lookup import prove_dispatch
        for name in ('tests/formal/sh4_lookup.py', 'tools/repository.py'):
            report['inputs'][name] = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        for source in (solve.LOOKUP, ROOT / 'src/cas/yidentificateur.cc'):
            if source.read_bytes() != (args.sh4 / source.name).read_bytes():
                raise AssertionError(('lookup source mismatch', source))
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
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        checks = [pool.submit(run_cbmc, *case) for case in reversed(CHECKS)]
        report['identities'] = prove()
        report['negative_controls'] = mutations()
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
