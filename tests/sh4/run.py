#!/usr/bin/env python3
"""Execute a packaged KhiCAS add-in on the local big-endian SH4 VM."""
import argparse
import os
import re
import struct
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TARGETS = ('khicas50',)
TOOLS = Path(os.environ.get('TOOLS_DIR', ROOT / 'toolchain/macos'))
QEMU = os.environ.get('QEMU_SH4EB', str(TOOLS / 'bin/qemu-system-sh4eb'))


@dataclass
class Result:
    expr: str
    parse: int
    ticks: int
    allocations: int
    peak: int
    failures: int
    answer: str
    heap: int


def build_dir():
    return ROOT / '.build/optimized'


def guest(directory, target, expressions, *, timeout=30, part=None, size=None,
          filename=None, read_error=0, emulator=None, page_byte=0xa5):
    """Run one fresh VM. The companion file is loaded by the real chk_ram2M."""
    directory = Path(directory)
    expressions = list(expressions)
    if target not in TARGETS:
        raise ValueError('invalid target')
    part = part or directory / (target + '.ac2')
    filename = filename or '\\\\fls0\\' + target + '.ac2'
    if size is None:
        size = part.stat().st_size
    if any(not e or any(c in e for c in '\r\n\t\0') for e in expressions):
        raise ValueError('each expression must be one non-empty line')
    data = struct.pack('>i56si', size, filename.encode(), read_error)
    data += ('\0'.join(expressions) + '\0\0').encode()
    if len(data) > 0x1000000:
        raise ValueError('input too large for VM')
    cmd = [*(emulator or [QEMU]), '-M', 'r2d', '-cpu', 'sh7785', '-display', 'none', '-serial', 'null',
           '-serial', 'stdio', '-monitor', 'none', '-nic', 'none', '-no-reboot',
           '-icount', 'shift=0,sleep=off']
    with tempfile.TemporaryDirectory(prefix='khicas-sh4-') as tmp:
        request = Path(tmp) / 'input'
        request.write_bytes(data)
        # R2D's reset page otherwise reads as zero. A null context then looks
        # like an empty Giac symbol table, masking real SH4 address errors.
        page = Path(tmp) / 'zero-page'
        page.write_bytes(bytes([page_byte]) * 4096)
        if '@menu' in expressions and '@menufile' in expressions:
            raise ValueError('Default and custom FMENU.py need separate guest sessions')
        if any(e in ('@menu', '@menufile', '@history') or e.startswith(('@draft:', '@console:'))
               for e in expressions):
            # Use the actual embedded defaults as the saved FMENU.py file.
            image = (directory / (target + '.g3a')).read_bytes()
            start = image.index(b'F1 algb\n')
            config = image[start:image.index(b'\0', start)]
            if '@menufile' in expressions:
                config = (b'F1 algebra\r\nsimplify(\r\nF2 extra-long-menu-heading\r\n'
                          + b'x'*90 + b'\r\nFunctionWithALongMenuEntry(x)')
            menu = Path(tmp) / 'FMENU.py'
            menu.write_bytes(config + b'\0')
            cmd += ['-device', f'loader,file={menu},addr=0x0d300000,force-raw=on']
        # The header ends 0x7000 bytes into the .g3a. The add-in's own
        # linker script places the code immediately following it at 0x300000.
        for address, f in [(0, page),
                           (0x002f9000, directory / (target + '.g3a')),
                           (0x00020070, directory / ('vm-' + target + '.os.bin')),
                           (0x0d000000, directory / ('vm-' + target + '.bin')),
                           (0x0e000000, request), (0x0f000000, part)]:
            path = str(f.resolve(strict=True)).replace(',', ',,')
            cmd += ['-device', f'loader,file={path},addr={address:#x},force-raw=on']
        cmd += ['-device', 'loader,addr=0x8d000000,cpu-num=0']
        try:
            proc = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True,
                                  timeout=timeout)
        except subprocess.TimeoutExpired as exc:
            raise RuntimeError(f'VM timeout after {timeout}s at {(exc.stdout or b"")[-200:]!r}') from exc
    if proc.returncode:
        raise RuntimeError(f'QEMU exited {proc.returncode}: {proc.stderr.decode(errors="replace")}')
    return proc.stdout.decode(errors='replace').replace('\r\n', '\n')


RESULT = re.compile(r'RESULT\t(\d+)\t(\d+)\t(\d+)\t(\d+)\t(\d+)\t(.*?)\nHEAP\t(\d+)\t\n', re.S)


def run(directory, target, expressions, **options):
    expressions = list(expressions)
    log = guest(directory, target, expressions, **options)
    start = 'KHICAS-SH4\n'
    if not log.startswith(start):
        raise RuntimeError(f'VM did not boot: {log[:400]}')
    pos = len(start)
    results = []
    for expr in expressions:
        special = expr.startswith('@')
        header = expr + '\tOK\n' if special else 'BEGIN\t' + expr + '\n'
        if not log.startswith(header, pos):
            raise RuntimeError(f'{expr}: unexpected VM response {log[pos:pos+300]!r}')
        pos += len(header)
        if special:
            continue
        match = RESULT.match(log, pos)
        if not match:
            raise RuntimeError(f'{expr}: missing result {log[pos:pos+300]!r}')
        result = Result(expr, *map(int, match.groups()[:5]), match[6], int(match[7]))
        if result.failures:
            raise RuntimeError(f'{expr}: {result.failures} failed heap allocations')
        results.append(result)
        pos = match.end()
    if log[pos:] != 'DONE\n':
        raise RuntimeError(f'VM did not finish: {log[pos:pos+300]!r}')
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--target', choices=TARGETS, default=TARGETS[0])
    parser.add_argument('--timeout', type=float, default=30)
    parser.add_argument('expressions', nargs='*', help='default: one expression per line on stdin')
    args = parser.parse_args()
    expressions = args.expressions or [s.strip() for s in sys.stdin if s.strip() and not s.startswith('#')]
    for result in run(args.dir, args.target, expressions, timeout=args.timeout):
        print(f'{result.expr} = {result.answer}\n'
              f'  parse {result.parse} ticks, eval {result.ticks} ticks, '
              f'{result.allocations} heap allocations, +{result.peak} B peak')


if __name__ == '__main__':
    main()
