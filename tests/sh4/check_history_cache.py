"""Compare cold SH4 address traces in one fresh guest per historical input."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import threading

from assurance import corpus
from check_cache import PROBE, aggregate, compile_probe, image, observe
from run import build_dir


def subtract(full, prefix):
    """A prefix and the same prefix on its own start from the same cold state."""
    if isinstance(full, dict):
        assert full.keys() == prefix.keys()
        return {key: subtract(full[key], prefix[key]) for key in full}
    assert full >= prefix
    return full - prefix


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(args):
    if args.jobs <= 0:
        raise ValueError('Expected a positive job count')
    folders = {'before': args.baseline, 'after': args.dir}
    images = {k: image(d) for k, d in folders.items()}
    history = list(corpus())
    with args.csv.open(encoding='utf-8-sig') as f:
        replay = list(csv.DictReader(f))
    assert [(r['group'], r['case'], r['expr']) for r in replay] == [t[:3] for t in history]
    assert all(r['old_answer'] == r['new_answer'] and r['old_status'] == r['new_status'] == 'returned'
               for r in replay)
    metadata = dict(images=images, profile_probe_sha256=sha(PROBE), history_sha256=sha(args.csv),
                    runner_sha256=sha(Path(__file__)), qemu_sha256=sha(args.qemu),
                    qemu=subprocess.check_output([args.qemu, '--version'], text=True).splitlines()[0],
                    scope='Separate VM per input. Each run compared with plugin disabled. Setup excluded. '
                          'Same cold cache and branch models as check_cache.py.')
    stamp = hashlib.sha256(json.dumps(metadata, sort_keys=True).encode()).hexdigest()
    scratch = args.work / stamp
    scratch.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='khicas-corpus-cache-') as tmp:
        base = Path(tmp) / 'probe.so'
        compile_probe(args.include, base)

        def measure(index):
            group, label, expr, setup = history[index]
            source = replay[index]
            path = scratch / f'{index:04}.json'
            if path.exists():
                saved = json.loads(path.read_text())
                if (saved['group'], saved['case'], saved['expression']) == (group, label, expr):
                    return saved
            record = dict(group=group, case=label, expression=expr)
            plugin = base.with_name(f'{threading.get_ident()}.so')
            if not plugin.exists():
                shutil.copyfile(base, plugin)
            for side, folder in folders.items():
                try:
                    answers, stats = observe(folder, args.qemu, plugin, images[side], [*setup, expr])
                    if answers[-1] != source['new_answer']:
                        raise AssertionError((label, side, answers[-1], source['new_answer']))
                    if setup:
                        init, prefix = observe(folder, args.qemu, plugin, images[side], list(setup))
                        assert init == answers[:-1]
                        stats = subtract(stats, prefix)
                    record[side] = stats
                except Exception as exc:
                    raise RuntimeError((label, side, expr)) from exc
            staging = path.with_suffix('.partial')
            staging.write_text(json.dumps(record, ensure_ascii=False))
            staging.replace(path)
            return record

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            rows = []
            for i, row in enumerate(pool.map(measure, range(len(history))), 1):
                rows.append(row)
                if i % 50 == 0 or i == 1:
                    print(i, 'of', len(history), 'checked', flush=True)
    assert images == {k: image(d) for k, d in folders.items()}

    def results(items):
        return {side: aggregate(t[side] for t in items) for side in folders}

    suites = {}
    for group in sorted({r['group'] for r in rows}):
        members = [r for r in rows if r['group'] == group]
        suites[group] = dict(cases=len(members), **results(members))
    data = dict(**metadata, totals=results(rows), suites=suites, rows=rows)
    args.out.write_text(json.dumps(data, ensure_ascii=False, separators=(',', ':')) + '\n')
    print(len(rows), 'all inputs matched', flush=True)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--baseline', type=Path, required=True)
    cli.add_argument('--dir', type=Path, default=build_dir())
    cli.add_argument('--csv', type=Path, required=True)
    cli.add_argument('--work', type=Path, required=True)
    cli.add_argument('--out', type=Path, required=True)
    cli.add_argument('--qemu', type=Path, required=True)
    cli.add_argument('--include', type=Path, required=True)
    cli.add_argument('--jobs', type=int, default=2)
    main(cli.parse_args())
