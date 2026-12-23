#!/usr/bin/env python3
"""Replay rendered paper results and each OxfordAQA integration page through the UI."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import re

from display import capture, mode
from oxfordaqa import lesson_pages
from oxford_math import split_args
from run import build_dir


def jobs(papers, integrals):
    # Ordinary numeric answers stay on the console, so only request the
    # automatic formula view for compound results from the exam audit.
    for row in json.loads(papers.read_text())['rows']:
        if not row['command'] or re.fullmatch(
            r'[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?', row['new_value'], re.I
        ):
            continue
        *setup, expr = row['command'].split(';')
        yield row['unit'] + ' ' + row['item'], 'result', 'X', expr, setup, None
    with integrals.open(encoding='utf-8-sig', newline='') as src:
        for row in csv.DictReader(src):
            title = ' '.join(row[k] for k in ['考季', '分卷', '题号与分项'])
            expr = row['测试输入']
            setup = row['另测前先输入'].split('|') if row['末项核对'] == '未定' else []
            steps = row['机内单层列表']
            # F1 from the first page selects the value. Repeated F2 advances
            # through every individual line of the working.
            definite = len(split_args(expr[9:-1])) == 4
            pages = lesson_pages(steps, definite)
            for i, name in enumerate(pages):
                prev = len(pages) - i
                path = '1' * prev if prev < i else '2' * i
                yield title, name, path + 'X', expr, setup, (i + 1, len(pages))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--dir', type=Path, default=build_dir())
    cli.add_argument('--papers', required=True, type=Path)
    cli.add_argument('--integrals', required=True, type=Path)
    cli.add_argument('--out', required=True, type=Path)
    cli.add_argument('--jobs', type=int, default=5)
    args = cli.parse_args()

    def check(task):
        title, page, keys, expr, setup, expected = task
        row = dict(
            title=title,
            page=page,
            keys=keys,
            expr=expr,
            setup=';'.join(setup),
            softkeys='',
            view='error',
            ticks='',
            sha256='',
            error='',
        )
        try:
            ticks, frame, softkeys = capture(args.dir, keys, expr, setup)
            row['softkeys'] = '|'.join(softkeys)
            if expected and softkeys[0] != '< %d/%d' % expected:
                raise AssertionError(('wrong page', expected, softkeys))
            row.update(
                ticks=ticks,
                sha256=hashlib.sha256(frame).hexdigest(),
                view=mode(frame, softkeys),
            )
        except (AssertionError, RuntimeError, ValueError) as err:
            row['error'] = str(err)[:240]
        return row

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        rows = list(pool.map(check, jobs(args.papers, args.integrals)))
    with args.out.open('w', encoding='utf-8-sig', newline='') as dst:
        writer = csv.DictWriter(dst, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for key, group in [('papers', True), ('intsteps', False)]:
        print(key, Counter(r['view'] for r in rows if (r['page'] == 'result') == group))
    errors = [r for r in rows if r['view'] != 'math']
    if errors:
        for r in errors[:8]:
            print(r['title'], r['page'], r['error'][:110])
        raise SystemExit('Review failed displays in CSV')


if __name__ == '__main__':
    main()
