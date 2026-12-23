#!/usr/bin/env python3
"""Replay the OxfordAQA integration audit against intact packaged SH4 add-ins."""
import argparse
import csv
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from check_work import verify_work
from oxford_math import compare, shapes_match, split_args, verify_references
from run import HERE, TARGETS, build_dir, run

PURE = ('P1', 'P2', 'FP1', 'FP2')
METHOD = {'D': '直接积分', 'T': '恒等变形', 'B': '分部积分', 'I': '反常积分',
          'W': '代数整理', 'H': '拆项配方', 'U': '换元', 'F': '部分分式', 'V': '整向量'}
COLUMNS = {
    'session': '考季', 'unit': '分卷', 'item': '题号与分项', 'page': 'MS页',
    'method': '主要考点', 'command': '测试输入', 'reference': '积分环节参考式',
    'answer': '末项核对', 'shape': '末项同形', 'step': '首项对照',
    'first': '机内第一项', 'primitive': '机内原函数', 'last': '机内末项',
    'derivative': '求导回代', 'direct': 'int 核对', 'direct_value': 'int 输出',
    'simplified': 'simplify 核对', 'simplified_value': 'simplify(int) 输出',
    'assumptions': '另测前先输入', 'conditional': '带题设条件另测', 'conditional_value': '有条件时的末项',
    'hint': '解题提示（非机内输出）', 'qp': '试卷', 'ms': '评分标准',
}


def source(session, unit, kind):
    stamp = session[2:].replace('-', '_')
    if stamp != '26_06':
        return f'https://aqamat.alevelclouds.com/{stamp}_{kind}_{unit}.pdf'
    prefix = 'https://dynamicpapers.com/wp-content/uploads/2026/'
    if unit.startswith('F'):
        number = ('FP1', 'FPSM1', 'FP2', 'FS2', 'FM2').index(unit)+1
        return prefix + f'12/AQA-9665-Unit-{number}-FM0{number}-{kind}-JUN26.pdf'
    return prefix + f'11/2026-unit{unit.lower()}-2026-06-{unit}-{kind.lower()}.pdf'


def load_cases():
    with (HERE / 'oxfordaqa.tsv').open(encoding='utf-8', newline='') as stream:
        rows = list(csv.DictReader(stream, delimiter='\t', restval=''))
    seen = set()
    for r in rows:
        key = r['session'], r['unit'], r['item']
        parts = split_args(r['args'])
        if key in seen or len(parts) not in (2, 4) or parts[1] != 'x':
            raise ValueError(f'invalid test {key}')
        if r['observed'] and (not r['first'] or r['observed'] not in METHOD):
            raise ValueError(f'invalid method annotation {key}')
        seen.add(key)
    return rows


def measure(case, target, directory, timeout, setup=()):
    # No previous call can populate assumptions, change variables, or mask a
    # fault in the following call. Each expression starts in a fresh guest.
    result = []
    for template in ('intsteps({})', 'int({})', 'simplify(int({}))'):
        expr = template.format(case['args'])
        try:
            values = run(directory, target, [*setup, expr], timeout=timeout)
            if any('Error' in v.answer or v.answer == 'undef' for v in values[:-1]):
                raise AssertionError(f'failed setup: {setup}')
            result.append(''.join(values[-1].answer.split()))
        except RuntimeError as error:
            # Keep the failed row in the denominator. Broken VM setup is fatal.
            if 'missing result' in str(error):
                result.append('!未返回结果')
            elif 'VM timeout' in str(error):
                result.append('!运行超时')
            else:
                raise
    return result


def summarize(case, measurements):
    steps, direct, simplified = measurements
    args, ref = case['args'], case['reference']
    pieces = split_args(args)
    if steps.startswith('list[') and steps.endswith(']'):
        items = split_args(steps[5:-1])
        if len(items) != (2 if len(pieces) == 2 else 3):
            raise ValueError(f'unexpected step count for {args}')
        first, primitive, last = items[0], items[1], items[-1]
    else:
        first, primitive, last = '', '', steps
    # Store the human-reviewed first expression alongside its classification.
    # Future changes in presentation require a new review, never an auto-pass.
    observed = case['first']
    if observed == 'same':
        observed = 'integrate(' + ','.join(pieces) + ')'
    step = '不计'
    if observed:
        if first != observed:
            step = '待复核'
        elif case['observed']:
            step = '命中' + METHOD[case['observed']]
        else:
            step = '未命中'
    answer = compare(args, ref, last)
    return dict(case, method=METHOD[case['method']], command=f'intsteps({args})',
                first=first, primitive=primitive, last=last, answer=answer,
                shape='同形' if answer == '通过' and shapes_match(ref, last) else '异形或未完成',
                step=step, derivative=compare(args, ref, primitive or last, primitive=True),
                direct=compare(args, ref, direct), direct_value=direct,
                simplified=compare(args, ref, simplified), simplified_value=simplified,
                qp=source(case['session'], case['unit'], 'QP'),
                ms=source(case['session'], case['unit'], 'MS') + '#page=' + case['page'])


def report(rows, group):
    step = [r for r in rows if r['step'] != '不计']
    fields = ['answer', 'derivative', 'direct', 'simplified']
    counts = [sum(r[key] == '通过' for r in rows) for key in fields]
    shapes = sum(r['shape'] == '同形' for r in rows)
    hits = sum(r['step'].startswith('命中') for r in step)
    unreviewed = sum(r['step'] == '待复核' for r in step)
    print(f'{group:7} {len(rows):3}  {counts[0]:3} {counts[1]:3} {counts[2]:3} '
          f'{counts[3]:3} {shapes:3}   {hits}/{len(step)}  review={unreviewed}')


def display_steps(value, index='[0]'):
    """Return one calculator subscript per line without splitting function arguments."""
    prefix = 'list[' if value.startswith('list[') else '[' if value.startswith('[') else ''
    if not prefix or not value.endswith(']'):
        yield [index, value]
        return
    for i, item in enumerate(split_args(value[len(prefix):-1])):
        yield from display_steps(item, f'{index}[{i}]')


def lesson_pages(first, definite):
    """Keep public list indices while following the on-screen teaching order."""
    work = split_args(first[5:-1]) if first.startswith('list[') else [first]
    # A retained top-level difference of two endpoint values follows F.
    # A parts step also contains '-' but still includes a held integral.
    tail = work[-1]
    difference = (definite and len(work) > 1 and tail.startswith('(')
                  and ')-' in tail and 'integrate(' not in tail and '=' not in tail)
    pages = [f'work{i+1}' for i in range(len(work) - int(difference))]
    if definite:
        pages.append('primitive')
        if difference:
            pages.append('endpoints')
    pages.append('last')
    return pages


def export(rows, dest, identity, area):
    dest.mkdir(exist_ok=True, parents=True)
    with (dest / 'oxfordaqa-ms.csv').open('w', encoding='utf-8-sig', newline='') as output:
        writer = csv.writer(output)
        writer.writerow(COLUMNS.values())
        for row in rows:
            writer.writerow([row[col] for col in COLUMNS])
    template = (HERE / 'oxfordaqa.html').read_text(encoding='utf-8')
    data = {'images': identity, 'area': area, 'rows': []}
    for row in rows:
        item = {k: row[k] for k in COLUMNS}
        if row['first'].startswith(('list[', '[')):
            item['work'] = list(display_steps(row['first']))
        item['definite'] = len(split_args(row['args'])) == 4
        if 'work' in item and 'endpoints' in lesson_pages(row['first'], item['definite']):
            item['endpoints'] = item['work'].pop()
        data['rows'].append(item)
    payload = json.dumps(data, ensure_ascii=False, separators=(',', ':')).replace('<', r'\u003c')
    (dest / 'oxfordaqa-ms.html').write_text(template.replace('/*DATA*/null', payload),
                                            encoding='utf-8')


def check_area(target, opts):
    """Compare fixed strip counts at the requested precision, separately from intsteps."""
    with (HERE / 'oxford_area.tsv').open(encoding='utf-8', newline='') as stream:
        cases = list(csv.DictReader(stream, delimiter='\t', restval=''))
    results = run(opts.dir, target, [case['command'] for case in cases], timeout=opts.timeout)
    for case, result in zip(cases, results):
        n = int(case['strips'])
        method = case['method']
        count = n//2 if method == 'simpson' else n
        if not case['command'].endswith(f',{count},{method})'):
            raise AssertionError(f"incorrect strip count {case}")
        expected = case['reference']
        precision = len(expected.partition('.')[2])
        if round(float(result.answer), precision) != float(expected):
            raise AssertionError(f'{case}: got {result.answer}')
        case['value'] = result.answer
        case['ms'] = source(case['session'], case['unit'], 'MS') + '#page=' + case['page']
    print(f'{target} · {len(results)} fixed-strip results passed')
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', default=build_dir(), type=Path)
    parser.add_argument('--area-only', action='store_true', help='only run the 19 fixed-strip probes')
    parser.add_argument('--out', type=Path, help='optional CSV and offline HTML output directory')
    parser.add_argument('--target', choices=TARGETS, default=TARGETS[0])
    parser.add_argument('--unit', choices=PURE+('PSM1', 'FPSM1', 'M2', 'FM2', 'S2', 'FS2'))
    parser.add_argument('--jobs', type=int, default=3)
    parser.add_argument('--timeout', type=float, default=10)
    opts = parser.parse_args()
    if opts.jobs < 1 or opts.timeout <= 0:
        parser.error('jobs and timeout must be positive')
    cases = [r for r in load_cases() if not opts.unit or r['unit'] == opts.unit]
    target = opts.target
    if opts.area_only:
        if opts.out or opts.unit:
            parser.error('use --area-only without --unit or --out')
        check_area(target, opts)
        return
    print(f'{verify_references(cases)} finite definite reference values verified')
    identity = {}
    for suffix in ('.g3a', '.ac2'):
        path = opts.dir / (target+suffix)
        identity[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    print(f'{target} · {len(cases)} tasks', flush=True)
    with ThreadPoolExecutor(max_workers=opts.jobs) as pool:
        measured = list(pool.map(lambda c: measure(c, target, opts.dir, opts.timeout), cases))
    # Never let the second test with the given assumptions replace the raw result.
    condition_ids = [i for i, case in enumerate(cases) if case['assumptions']]
    conditioned = {i: measure(cases[i], target, opts.dir, opts.timeout,
                               cases[i]['assumptions'].split('|')) for i in condition_ids}
    rows = [summarize(case, m) for case, m in zip(cases, measured)]
    for i, row in enumerate(rows):
        row.update(conditional='', conditional_value='')
        if i in conditioned:
            checked = summarize(cases[i], conditioned[i])
            if any(checked[key] != '通过' for key in ('answer', 'direct', 'simplified', 'derivative')):
                raise AssertionError(f'failed with assumptions: {checked}')
            row.update(conditional='通过', conditional_value=checked['last'])
    checks = verify_work((case, row) for case, row in zip(cases, rows) if case['unit'] in PURE)
    print(f"{checks['reviewed']} reviewed steps checked, {checks['changes']} substitutions verified, "
          f"{len(condition_ids)} conditional cases checked separately")
    print('unit    all  last   F int simp form  step')
    for unit in dict.fromkeys(r['unit'] for r in rows):
        report([r for r in rows if r['unit'] == unit], unit)
    if not opts.unit:
        report([r for r in rows if r['unit'] in PURE], 'pure')
        report([r for r in rows if r['unit'] not in PURE], 'applied')
    area = [] if opts.unit else check_area(target, opts)
    if opts.out:
        export(rows, opts.out, identity, area)


if __name__ == '__main__':
    main()
