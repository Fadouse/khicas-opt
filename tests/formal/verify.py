#!/usr/bin/env python3
"""Check the CAS contracts with CBMC, goto-cc, goto-instrument, Z3 and optionally Lean."""
import argparse
import hashlib
import json
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from identities import prove
import simplify_contracts as simp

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
ADAPTER = HEADER.with_name('cas_buffers.inc')
RASTER = ROOT / 'src/ui/mathpixels.h'

# The maximum production bitmap is 64 words. The extra unwind checks that
# no path is cut off at the bound. Each active pool has a separate release check.
CHECKS = [
    (POOL, 'low_bit', ()), (POOL, 'take', ()),
    *((POOL, 'release', (f'-DSLOT_BYTES={size}', f'-DGROUPS={groups}'))
      for size, groups in [(16, 64), (24, 32), (48, 16), (32, 28)]),
    (BOUNDS, 'lookup', ()), (BOUNDS, 'resources', ()),
    (BOUNDS, 'arithmetic', ('--z3',)), (BOUNDS, 'degrees', ('--z3',)),
    (BOUNDS, 'slice_start', ()), (BOUNDS, 'slice_step', ()),
    (BOUNDS, 'repetition', ('--z3',)), (BOUNDS, 'ownership', ()), (BOUNDS, 'storage', ('--z3',)),
    (CACHE, 'acquire', ()), (CACHE, 'migrate', ('--z3',)),
    (EXACT, 'combine', ('--z3',)), (EXACT, 'euclid', ('--z3',)),
    (EXACT, 'cancel', ('--z3',)), (EXACT, 'reduce_small', ()),
    (PIXELS, 'unpack', ()), (PIXELS, 'blend', ('--z3',)),
    (BUFFERS, 'fill_bytes', ()), (BUFFERS, 'copy_bytes', ()), (BUFFERS, 'move_bytes', ()),
    *simp.CHECKS,
]


def run_cbmc(source, function, flags=(), *, negative=False):
    unwind = simp.UNWIND.get(source.name, 26 if source.name == BUFFERS.name else 66)
    unwind = simp.ENTRY_UNWIND.get(function, unwind)
    command = [
        'cbmc', '--ILP32', '--big-endian', '--unwind', str(unwind),
        '--unwinding-assertions', '--bounds-check', '--pointer-check',
        '--pointer-overflow-check', '--signed-overflow-check', '--div-by-zero-check',
        '--undefined-shift-check', '--slice-formula', '--drop-unused-functions',
        '--json-ui', '--function', function, *flags, str(source),
    ]
    with tempfile.TemporaryDirectory(prefix='khicas-cbmc-') as tmp:
        if function in simp.LOOPS:
            command[-1] = str(simp.instrument(source, function, Path(tmp)))
        run = subprocess.run(command, text=True, capture_output=True, cwd=ROOT, timeout=420)
    try:
        log = json.loads(run.stdout)
    except ValueError as error:
        raise RuntimeError((command, run.stderr, run.stdout[-500:])) from error
    properties = [p for message in log for p in message.get('result', [])]
    failed = [p['property'] for p in properties if p['status'] != 'SUCCESS']
    assertions = [p for p in properties if p['property'].startswith(function + '.assertion.')]
    simp.require_induction(function, properties)
    if function in simp.LOOPS:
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


def mutations():
    # Make a temporary broken copy to confirm the properties are reachable
    # and distinguish correct and incorrect implementations.
    edits = [
        ('low_bit', HEADER, '>> 27', '>> 28'),
        ('take', HEADER, 'word & (word - 1)', 'word'),
        ('release', HEADER, 'if (i < *first)', 'if (i > *first)'),
        ('lookup', HEADER, 'range->lo = mid + 1', 'range->lo = mid'),
        ('resources', HEADER, 'available < CAS_HEAP_RESERVE', 'available <= CAS_HEAP_RESERVE'),
        ('arithmetic', HEADER, 'order - remaining < 256', 'order - remaining <= 256'),
        ('degrees', HEADER, 'm % n == 0', 'm % n != 0'),
        ('slice_start', HEADER, 'end = length - 1', 'end = length'),
        ('slice_step', HEADER, 'step > s->span', 'step >= s->span'),
        ('repetition', HEADER, '(uint64_t)size * count <= limit', 'size * count <= limit'),
        ('migrate', ADAPTER, 'if (larger) {', 'if (!larger) cas_buffer_free(p); else {'),
        ('ownership', HEADER, 'return n == 1;', 'return n == 2;'),
        ('storage', HEADER, 'bytes <= available - CAS_HEAP_RESERVE', 'bytes <= available'),
        ('acquire', ADAPTER, 'slot >= 0', 'slot > 0'),
        ('combine', KERNEL, 'a.num * b.den + b.num', 'a.num * b.den - b.num'),
        ('euclid', KERNEL, '*y = r;', '*y = *x;'),
        ('cancel', KERNEL, 'a.num = -a.num;', 'a.num = a.num;'),
        ('reduce_small', KERNEL, 'cas_orient(a), x', 'cas_orient(a), 1'),
        ('unpack', RASTER, '0x0500', '0x0400'),
        ('blend', RASTER, 'a << 8', 'a << 7'),
        *simp.EDITS,
    ]
    results = {}
    with tempfile.TemporaryDirectory(prefix='khicas-contract-') as tmp:
        for name, header, good, bad in edits:
            source, function, flags = next(case for case in CHECKS if case[1] == name)
            folder = Path(tmp) / name
            folder.mkdir()
            for include in (HEADER, ADAPTER, KERNEL, RASTER, *simp.HEADERS):
                original = include.read_text()
                if include == header:
                    if original.count(good) != 1:
                        raise AssertionError(f'update the mutation for {function}')
                    original = original.replace(good, bad)
                (folder / include.name).write_text(original)
            changed = folder / source.name
            changed.write_text(source.read_text().replace('../../src/cas/', '').replace('../../src/ui/', ''))
            results[function] = run_cbmc(changed, function, flags, negative=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--lean', nargs='?', const='lean', metavar='PATH',
                        help='also require the Lean structural proof and axiom audit')
    parser.add_argument('--jobs', type=int, default=3)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    inputs = [HEADER, ADAPTER, KERNEL, RASTER, ROOT / 'src/runtime/memory.c',
              BOUNDS, POOL, BUFFERS, CACHE, EXACT, PIXELS,
              HERE / 'verify.py', HERE / 'identities.py', *simp.INPUTS]
    report = {'inputs': {str(f.relative_to(ROOT)): hashlib.sha256(f.read_bytes()).hexdigest()
                         for f in inputs},
              'versions': {s: subprocess.check_output([s, '--version'], text=True).strip()
                           for s in ['cbmc', 'goto-cc', 'goto-instrument', 'z3']}}
    if args.lean:
        report['versions']['lean'] = subprocess.check_output([args.lean, '--version'], text=True).strip()
        report['lean'] = simp.lean_proofs(args.lean)
    else:
        print('Lean proofs omitted. Pass --lean to require them.', flush=True)
    report['unwind'] = {fn: simp.ENTRY_UNWIND.get(fn, simp.UNWIND[src.name])
                        for src, fn, flags in simp.CHECKS}
    report['inductive_loops'] = simp.LOOPS
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        checks = [pool.submit(run_cbmc, *case) for case in reversed(CHECKS)]
        report['identities'] = prove()
        report['negative_controls'] = mutations()
        report['cbmc'] = dict(job.result() for job in checks)
    new_names = {fn for _, fn, _ in simp.CHECKS}
    report['simplification'] = {
        'target': 'ILP32 big-endian',
        'cbmc_checks': sum(len(v) for k, v in report['cbmc'].items()
                           if k.split()[0] in new_names),
        'algebraic_lemmas': sum(k.startswith('simp_') for k in report['identities']),
        'negative_controls': len(new_names.intersection(report['negative_controls'])),
        'lean_theorems': len(report.get('lean', {})),
    }
    if any(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest
           for name, digest in report['inputs'].items()):
        raise AssertionError('Verification inputs changed during the run')
    print(report['simplification'], flush=True)
    print(f"{sum(map(len, report['cbmc'].values()))} CBMC checks, "
          f"{len(report['identities'])} algebraic lemmas, "
          f"{len(report['negative_controls'])} mutants rejected")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
