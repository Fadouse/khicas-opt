#!/usr/bin/env python3
"""Compare SH4 references, cache models and conditional branch directions."""
import argparse
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

from check_kernels import expression_trees, matrices
from check_simplify import hashes, workloads
from run import HERE, QEMU, TOOLS, build_dir, run

PROBE = HERE / 'cache_probe.c'
TARGET = 'khicas50'


def suites():
    yield 'general', (HERE / 'bench.txt').read_text().strip().splitlines()
    yield 'structural', [expr for _, _, expr in workloads()]
    yield 'nested', [expr for _, expr, _ in expression_trees()]
    yield 'expansion', [f'expand((a+b+c+d)^{power})' for power in (3, 4, 5, 6)]
    data = []
    for kind, a, b, _ in matrices():
        if kind in ('dense', 'sparse', 'ternary') and a.count('[') - 1 in (8, 17, 24, 31):
            data.extend(('M:=' + a, 'N:=' + b, 'M*N'))
    yield 'matrices_with_setup', data


def compile_probe(include, plugin):
    if not (include / 'qemu-plugin.h').is_file():
        raise RuntimeError('Missing qemu-plugin.h. See tests/sh4/CACHE.md for QEMU_PLUGINS=1.')
    flags = subprocess.check_output(['pkg-config', '--cflags', 'glib-2.0'], text=True)
    link = ['-dynamiclib', '-undefined', 'dynamic_lookup'] if sys.platform == 'darwin' else ['-shared', '-fPIC']
    subprocess.run(['cc', '-std=c11', '-O3', '-Wall', '-Werror', '-I', include, *shlex.split(flags),
                    *link, PROBE, '-o', plugin], check=True)


def image(folder):
    lines = (folder / 'khicasen.elf.symbols').read_text().splitlines()
    pcs = []
    for name in ('set_abort', 'clear_abort'):
        entries = [line.split()[0] for line in lines if line.endswith(f' giac::{name}()')]
        if len(entries) != 1:
            raise AssertionError((name, entries))
        pcs.append(entries[0])
    return dict(sha256=hashes(folder, TARGET), begin=pcs[0], end=pcs[1])


def observe(folder, qemu, plugin, info, cases):
    data = plugin.with_suffix('.counts')
    data.write_text('')
    args = ','.join(s.replace(',', ',,') for s in (
        f'file={plugin}', f'begin={info["begin"]}', f'end={info["end"]}', f'output={data}'))
    plain = run(folder, TARGET, cases, timeout=180, emulator=[qemu])
    observed = run(folder, TARGET, cases, timeout=180, emulator=[qemu, '-plugin', args])
    if plain != observed:
        raise AssertionError('Instrumentation changed the VM results or instruction timing')
    header, *rows = [list(map(int, row.split())) for row in data.read_text().splitlines()]
    count, depth, errors, instructions, reads, writes = header
    if (count, depth, errors) != (len(cases), 0, 0) or min(instructions, reads, writes) <= 0:
        raise AssertionError(header)
    count, taken, ambiguous, static, *misses = rows.pop()
    if not (0 < taken < count < instructions and 0 <= static <= count and
            len(misses) == 3 and all(0 < m < count for m in misses)):
        raise AssertionError((count, taken, ambiguous, static, misses))
    branches = dict(resolved=count, taken=taken, same_successor=ambiguous,
                    backward_taken_misses=static, bimodal_misses=dict(zip(('256', '1024', '4096'), misses)))
    models = {}
    for size, code, alloc, loads, bypass, bypass_loads in rows:
        if not (0 < code <= instructions and 0 < loads <= alloc <= reads + writes and
                0 < bypass_loads <= bypass <= reads + writes and
                max(loads, bypass_loads) <= reads and max(alloc-loads, bypass-bypass_loads) <= writes):
            raise AssertionError((size, code, alloc, loads, bypass, bypass_loads))
        models[str(size)] = dict(instruction_misses=code, data_misses=alloc, load_misses=loads,
                                 no_allocate_misses=bypass, no_allocate_load_misses=bypass_loads)
    if list(models) != ['8', '16', '32']:
        raise AssertionError(models)
    return [r.answer for r in plain], dict(instructions=instructions, reads=reads,
                                          writes=writes, models=models, branches=branches)


def aggregate(runs):
    """Weight every rate by actual events, never by suite count."""
    def total(rows):
        first = rows[0]
        if isinstance(first, dict):
            return {k: total([r[k] for r in rows]) for k in first}
        return sum(rows)

    stats = total(list(runs))
    refs = stats['reads'] + stats['writes']
    branches = stats['branches']
    accuracy = {k: 1 - misses / branches['resolved']
                for k, misses in branches['bimodal_misses'].items()}
    stats['rates'] = dict(
        branch_accuracy=accuracy,
        backward_taken_accuracy=1 - branches['backward_taken_misses'] / branches['resolved'],
        caches={size: dict(instruction_hit=1 - m['instruction_misses'] / stats['instructions'],
                           data_hit=1 - m['data_misses'] / refs,
                           load_hit=1 - m['load_misses'] / stats['reads'],
                           no_allocate_hit=1 - m['no_allocate_misses'] / refs)
                for size, m in stats['models'].items()})
    return stats


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--dir', type=Path, default=build_dir())
    p.add_argument('--qemu', type=Path, default=Path(QEMU))
    p.add_argument('--include', type=Path, default=TOOLS / 'include')
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    version = subprocess.check_output([args.qemu, '--version'], text=True).splitlines()[0]
    dirs = {'before': args.baseline, 'after': args.dir}
    images = {name: image(d) for name, d in dirs.items()}
    result = dict(qemu=version, images=images, probe_sha256=hashlib.sha256(PROBE.read_bytes()).hexdigest(),
                  assumptions='Separate 4-way LRU, 32 B lines, virtual addresses, cold per evaluation, KiB',
                  direction_model=('2-bit saturating counters, initially weakly not taken, '
                                   'PC/2 modulo size, cold per evaluation'),
                  suites={})
    with tempfile.TemporaryDirectory(prefix='khicas-cache-') as tmp:
        plugin = Path(tmp) / 'cache.so'
        compile_probe(args.include, plugin)
        for name, cases in suites():
            pair = dict(cases=len(cases), input_sha256=hashlib.sha256('\0'.join(cases).encode()).hexdigest())
            output = {}
            for label, folder in dirs.items():
                output[label], pair[label] = observe(folder, args.qemu, plugin, images[label], cases)
            if output['before'] != output['after'] or not all(output['after']):
                raise AssertionError(f'{name} changed answers')
            result['suites'][name] = pair
            for label in dirs:
                b = pair[label]['branches']
                rate = 1 - b['bimodal_misses']['1024'] / b['resolved']
                print(f"{name:20} {label:>6}  {b['resolved']} conditional branches, "
                      f"1024-entry model {rate:.3%} correct", flush=True)
            for size in ('8', '16', '32'):
                a, b = [pair[k]['models'][size] for k in dirs]
                print(f'{name:20} {size:>2} KiB  '
                      f'D {b["data_misses"]/a["data_misses"]-1:+.2%}  '
                      f'no-allocate {b["no_allocate_misses"]/a["no_allocate_misses"]-1:+.2%}  '
                      f'I {b["instruction_misses"]/a["instruction_misses"]-1:+.2%}', flush=True)
    result['totals'] = {label: aggregate(pair[label] for pair in result['suites'].values())
                        for label in dirs}
    for label, stats in result['totals'].items():
        print(f"{label:>6}  {stats['instructions']} instructions  "
              f"{stats['reads'] + stats['writes']} data references  "
              f"{stats['rates']['branch_accuracy']['1024']:.3%} predicted correctly")
    if images != {name: image(d) for name, d in dirs.items()}:
        raise AssertionError('Build changed while profiling')
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
