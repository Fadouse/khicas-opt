#!/usr/bin/env python3
"""Verify every linked RELEASE lookup against the independent name/target lists."""
import argparse
import csv
import os
import re
import struct
import subprocess
from pathlib import Path

from run import ROOT, TOOLS, build_dir, guest


def entries(directory):
    # Preprocess the actual RELEASE lists, including conditional aliases.
    def lines(name):
        gcc = os.getenv('SH_CC', str(TOOLS / 'bin/sh3eb-elf-gcc'))
        return subprocess.check_output(
            [gcc, '-E', '-P', '-DRELEASE', '-DFXCG', ROOT / 'src/generated' / name],
            text=True).splitlines()

    sources = lines('static_lexer.h')
    targets = lines('static_lexer_.h')
    renames = dict(re.findall(r'^#define at_(\w+) at_(\w+)',
                              (ROOT / 'src/cas/static.h').read_text(), re.M))
    if not sources or len(sources) != len(targets):
        raise AssertionError('invalid registration table lengths')
    nm = os.getenv('SH_NM', str(TOOLS / 'bin/sh3eb-elf-nm'))
    symbols = subprocess.check_output([nm, '-CS', directory / 'khicasen.elf'], text=True)
    address = {f: int(a, 16) for a, f in re.findall(
        r'^(\w+) 00000004 \w giac::at_(\w+)$', symbols, re.M)}
    image = (directory / 'khicas50.g3a').read_bytes()[0x7000:-4]
    part = (directory / 'khicas50.ac2').read_bytes()

    def read(address):
        for base, payload in [(0x300000, image), (0x8c200000, part)]:
            offset = address - base
            if 0 <= offset <= len(payload) - 4 and not (offset & 3):
                return struct.unpack_from('>I', payload, offset)[0]
        raise AssertionError(f'address outside image pair or misaligned {address:#x}')

    last = ''
    for line, target in zip(sources, targets, strict=True):
        match = re.fullmatch(r'\{"([^"]+)",\s*(0|1|0\s*\|\s*1),\s*0,\s*(-?\d+),\s*13\},', line.strip())
        if not match or not re.fullmatch(r'at_\w+,', target.strip()):
            raise AssertionError((line, target))
        name, flag, token = match.groups()
        if last >= name:
            raise AssertionError(f'unsorted or duplicate {last!r}, {name!r}')
        last = name
        symbol = target.strip()[3:-1]
        function = renames.get(symbol, symbol)
        value = read(read(address[function]))
        read(value & ~1)
        yield name, function, int(token) % 256 + 256, value | int('1' in flag)


def check(directory):
    log = guest(directory, 'khicas50', ['@registry', '17*13+2'])
    rows = re.findall(r'^ENTRY\t([^\t\n]+)\t(\d+)\t(\d+)\t(\d+)\t$', log, re.M)
    if not log.startswith('KHICAS-SH4\n') or not log.endswith('DONE\n') or '\t0\t223\nHEAP\t' not in log:
        raise AssertionError(f'incomplete registry run {log[-150:]}')
    expected = list(entries(directory))
    for (name, func, token, value), got in zip(expected, rows, strict=True):
        if got != (name, str(token), '13', str(value)):
            raise AssertionError(f'{name} -> at_{func}, {token}, {value:#x}, got {got}')
    return expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--csv', type=Path)
    args = parser.parse_args()
    checked = check(args.dir)
    if args.csv:
        with args.csv.open('w', encoding='utf-8-sig', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['name', 'release_symbol', 'token', 'resolved_address_with_flags'])
            for name, symbol, token, value in checked:
                writer.writerow([name, 'at_' + symbol, token, hex(value)])
    print(f'{len(checked)} names, {len({row[1] for row in checked})} distinct symbols verified')


if __name__ == '__main__':
    main()
