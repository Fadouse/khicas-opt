#!/usr/bin/env python3
"""Capture normal CG50 formula views in the packaged big-endian guest."""

import argparse
import hashlib
import re
import struct
import zlib
from pathlib import Path

from run import build_dir, guest

WIDTH, HEIGHT = 384, 192  # user area, immediately below the 24 px OS status line
POLAR = 'intsteps((((4*sinh(x)-2)/cosh(x))^2-cosh(x)^2)/2,x,asinh(1),asinh(3))'
VIEWS = {
    'fraction': ('X', '1/3'),
    'negative': ('X', '-5/7'),
    'polar': ('1X', POLAR),
    'primitive': ('11X', POLAR),
    'work': ('X', POLAR),
    'bounds': ('22X', POLAR),
    'identity': ('X', 'intsteps(x*exp(x),x,0,1)'),
    'matrix': ('X', 'simplify([[x+x,ln(4)],[sqrt(8),sin(x)^2+cos(x)^2]])'),
    'column': ('X', '[[1],[4]]'),
    'radical': ('X', 'sqrt(x)'),
    'roots': ('X', 'solve(3*x^2+5*x-2=0,x)'),
    'vector': ('X', '[1/2,2,3]'),
    'complex': ('X', '(1+2*i)/(2-i)'),
    'exponent': ('X', 'exp(x^2)*sqrt(1+x^2)/(2*x+1)'),
    'greek': ('X', 'sin(theta)^2+pi/4'),
    'substitution': ('X', 'intsteps(2*x*exp(x^2),x,0,1)'),
    'zoom': ('5X', 'sqrt(x^2+1)/(x-1)'),
    'text': ('4X', 'sqrt(x^2+1)/(x-1)'),
    'integral': ('X', "'integrate(sin(x)/x,x,0,pi)'"),
    'derivative': ('X', "'diff(ln(x^2+1),x)'"),
    'sum': ('X', "'sum(k^2,k,1,n)'"),
    'product': ('X', "'product(k+1,k,1,n)'"),
    'limit': ('X', "'limit(sin(x)/x,x,0)'"),
    'improper': ('X', 'intsteps(x^(-3),x,4,+infinity)'),
    'diverges': ('1X', 'intsteps(1/x^2,x,-3,5)'),
    'condition': ('1X', 'intsteps(45/(3+2*x)^2,x,3,b)'),
    'piecewise': ('X', "'piecewise(x<0,-x,x<1,x^2,1/x)'"),
    'matrix_text': ('4X', '[[1/2,2],[sqrt(3),pi]]'),
    'matrix_back': ('44X', '[[1/2,2],[sqrt(3),pi]]'),
    'density': ('22X', 'intsteps(x*sqrt(4/pi-x^2),x,0,2/sqrt(pi))'),
    'implicit': ('X', 'implicitdiff(4*x+y=(x-y)^2,y,x)'),
    'eigen': ('X', 'egv([[6,0,0],[2,-1,0],[1,5,4]])'),
    'domain': ('X', 'diff((2*x-1)*sqrt(3*x-2)-2,x)'),
    'telescope': ('X', 'sum((3*r+4)/(r*(r+1))*(1/4)^(r+1),r,1,n)'),
    'conjugate': ('X', 'csolve(z^2=4-4*sqrt(15)*i,z)'),
    'iterate': ('X', '[1.5156,1.4940,1.4978,1.4971]'),
    'decimals': ('X', '[0.0724,-0.386,0.00000123,0.00001]'),
    'parameter': ('X', 'cart2param(x^2+y^2=1,[x,y],t)'),
    'parameter_raw': ('4X', 'cart2param(x^2+y^2=1,[x,y],t)'),
    'mgf': ('1X', 'intsteps(4*exp(t*x)*exp(-4*x+8),x,2,+infinity)'),
    'dydx': ('X', 'simplify(diff(t*acos(t),t)/diff(asin(t),t))'),
    'dy2': ('X', 'simplify(diff(-t+sqrt(1-t^2)*acos(t),t)/diff(asin(t),t))'),
}

DRAFTS = {
    'input_fraction': ('X', '1/3'),
    'input_algebra': ('X', 'sqrt(x^2+1)/(x-1)'),
    'input_text': ('4X', 'sqrt(x^2+1) / (x-1)'),
    'input_matrix': ('X', '[[1/2,2],[3^(1/2),pi]]'),
    'input_columns': ('X', '[[1,22,3],[123,4,-56]]'),
    'input_small': ('5X', '[[1,2],[3,4]]'),
    'input_half': ('2GGX', 'x^(1/2)'),
    'input_root': ('X', 'sqrt(x)'),
    'input_symbolic': ('X', 'x^(a/2)'),
    'input_third': ('X', 'x^(1/3)'),
    'input_index': ('X', 'res1[1]'),
    'input_subscripts': ('X', 'w[1,2]'),
    'input_map': ('X', 'map([1,16],t->10*sqrt(t)-2*t-8)'),
    'input_integral': ('X', 'int(sin(x)/x,x,0,pi)'),
    'input_steps': ('X', 'intsteps(sin(x)/x,x,0,pi)'),
    'input_diff': ('X', 'diff(ln(x^2+1),x)'),
    'input_sum': ('X', 'sum(k^2,k,1,n)'),
    'input_store': ('X', 'b:=(x+1)/sqrt(2*x)'),
    'input_area': ('X', POLAR),
}

# Reviewed RGB565 frames. The OS paints the soft keys, checked separately.
GOLDEN = {
    'fraction': '438de4980d0ba378',
    'polar': '6c0ba3555ee73645',
    'bounds': '2a1417240a477a5f',
    'matrix': '9b39175892e2689e',
    'matrix_text': 'c8e8ccdf7b927a59',
    'matrix_back': 'b08b1d3ef2cf3d8c',
    'column': '309aa219d01f5477',
    'radical': 'd6ac23cc84176d9d',
    'integral': '151ed74b6d7b3064',
    'derivative': '5b3696bbb8b76bfb',
    'sum': '2e90a0011baeb4c9',
    'condition': '7bbeb6757807abcf',
    'improper': 'e7a1e8a49c8aa60f',
    'decimals': '59d3e11b36d27d63',
    'parameter': '7c308ad9640eb0d1',
    'parameter_raw': 'f0416d32fb58da34',
    'input_algebra': '3a6487de24d849e4',
    'input_text': '26f32ac83419669b',
    'input_store': 'f01a81076beb47e2',
    'input_area': '8212657c8ae625a5',
    'input_columns': '1a93523df9865700',
    'input_small': '9accf8c561250bd3',
    'input_symbolic': '585fe37a185708ed',
    'input_third': 'e33fcb6e0f4f1ce7',
    'input_index': '83c5f9a01673b8d7',
    'input_subscripts': '89f4a4d7d4f7e77a',
    'input_map': 'c75147b4387c08d4',
}

# Different syntaxes and entry paths must produce identical pixels.
MATCH = {
    'input_fraction': 'fraction',
    'input_half': 'radical',
    'input_root': 'radical',
    'input_matrix': 'matrix_back',
    'input_integral': 'integral',
    'input_steps': 'integral',
    'input_diff': 'derivative',
    'input_sum': 'sum',
}


def capture(directory, keys, expr, setup=(), *, draft=False):
    action = '@draft:' if draft else '@view:'
    text = guest(directory, 'khicas50', [*setup, action + keys + ':' + expr], timeout=12)
    if (
        not text.startswith('KHICAS-SH4\n')
        or not text.endswith('\nDONE\n')
        or text.count('\nFRAME\t') != 1
        or text.count('\nSOFTKEYS\t') != 1
        or 'Error:' in text
    ):
        raise AssertionError((expr, text[:160], text[-60:]))
    ticks, *rle = map(int, text.split('\nFRAME\t')[1].splitlines()[0].strip().split('\t'))
    if len(rle) % 2:
        raise ValueError('truncated frame')
    bitmap = bytearray()
    for count, pixel in zip(rle[::2], rle[1::2]):
        if count < 1 or count > WIDTH * HEIGHT:
            raise ValueError('invalid pixel count')
        bitmap += struct.pack('>H', pixel) * count
    if len(bitmap) != WIDTH * HEIGHT * 2:
        raise ValueError('wrong display size')
    menu = text.split('\nSOFTKEYS\t')[1].splitlines()[0]
    if len(menu) > 42:
        raise AssertionError(('soft keys exceed native row', menu))
    return ticks, bytes(bitmap), tuple(s.strip() for s in menu.split('|'))


def mode(frame, keys):
    if len(keys) != 6 or keys[2] not in ('Edit', '') or keys[4:] != ('Size-', 'Size+'):
        raise AssertionError(('unexpected soft keys', keys))
    if keys[:2] != ('Auto', 'Copy'):
        m = re.fullmatch(r'< (\d+)/(\d+)', keys[0])
        if not m or keys[1] != 'Next' or not 1 <= int(m[1]) <= int(m[2]) <= 34:
            raise AssertionError(('page navigation', keys))
    # No custom title, divider, or antialiased soft keys. The OS double
    # records PrintMini arguments without drawing the proprietary font.
    if frame[: 2 * 3 * WIDTH].strip(b'\xff') or frame[2 * 174 * WIDTH :].strip(b'\xff'):
        raise AssertionError('paint outside the formula area')
    if frame[2 * 3 * WIDTH : 2 * 171 * WIDTH].count(bytes.fromhex('10e5')) < 2:
        raise AssertionError('empty formula')
    return {'Text': 'math', 'Math': 'text'}.get(keys[3], 'other')


def png(bitmap):
    def chunk(tag, data):
        return struct.pack('>I', len(data)) + tag + data + struct.pack('>I', zlib.crc32(tag + data))

    rgb = bytearray()
    for (pixel,) in struct.iter_unpack('>H', bitmap):
        rgb.extend(
            (255 * (pixel >> 11) // 31, 255 * ((pixel >> 5) & 63) // 63, 255 * (pixel & 31) // 31)
        )
    scanlines = b''.join(b'\0' + rgb[i : i + WIDTH * 3] for i in range(0, len(rgb), WIDTH * 3))
    return (
        b'\x89PNG\r\n\x1a\n'
        + chunk(b'IHDR', struct.pack('>IIBBBBB', WIDTH, HEIGHT, 8, 2, 0, 0, 0))
        + chunk(b'IDAT', zlib.compress(scanlines, 9))
        + chunk(b'IEND', b'')
    )


def controls(directory):
    # F2 Copy, F3 editor and EXIT, AC, EXE storing the full result. The
    # simulated OS does not paint the alternate editor's system font.
    test = '(x+1)/(x^2-1)'
    commands = ['@view:' + key + ':' + test for key in ('2X', '3X', 'A', 'E')]
    commands.append('subst(last,x,3)')
    commands += ['@view:212156RDLU44X:' + POLAR, '2+2'] * 12
    serial = guest(directory, 'khicas50', commands, timeout=40)
    heap = re.findall(r'^HEAP\t(\d+)\t', serial, re.M)
    answers = re.findall(r'^RESULT(?:\t\d+){5}\t([^\n]*)', serial, re.M)
    if (
        not serial.endswith('DONE\n')
        or len(heap) != 13
        or len(set(heap[2:])) != 1
        or answers != ['1/2'] + ['4'] * 12
    ):
        raise AssertionError((serial[-140:], heap, answers))
    print('16 key sequences, original result and stable repeated heap checked')

    # Preview an assignment without executing it or storing a result in last.
    # Long source lines cross the console's smaller expression print buffer.
    commands = [
        'b:=7', 'last:=41', '@draft:E:b:=3*7', '@draft:X:map([1,2],t->(b:=t))', '[b,last]',
        '@draft:2X:sqrt(x^2+1) / (x-1)', '@draft:A:intsteps(x,x,0,1)',
        '@draft:3X:x^2-1', '@draft:X:' + ' ' * 1900 + 'x+1', '2+3',
    ]
    serial = guest(directory, 'khicas50', commands, timeout=20)
    menus = re.findall(r'^SOFTKEYS\t(.*)', serial, re.M)
    answers = re.findall(r'^RESULT(?:\t\d+){5}\t([^\n]*)', serial, re.M)
    if (
        not serial.endswith('DONE\n')
        or len(menus) != 6
        or 'edit+-' not in menus[4]
        or answers != ['7', '41', '[7, 41]', '5']
    ):
        raise AssertionError((serial[-140:], menus, answers))
    # The parser stores some modes' array indices relative to zero. Keep
    # the original one-based spelling intact if it cannot be typeset.
    _, original, _ = capture(directory, '45X', 'w[2]', draft=True)
    _, fallback, keys = capture(directory, 'X', 'w[2]', ('xcas_mode(1)',), draft=True)
    if mode(fallback, keys) != 'text' or fallback != original:
        raise AssertionError('one-based index changed')
    print('8 G sequences, input, clipboard, F3, long line, last and index mode checked')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--out', type=Path)
    parser.add_argument('cases', nargs='*')
    args = parser.parse_args()
    if args.out:
        args.out.mkdir(exist_ok=True, parents=True)
    failed = []
    cases = {**VIEWS, **DRAFTS}
    for name in args.cases or cases:
        try:
            ticks, frame, keys = capture(args.dir, *cases[name], draft=name in DRAFTS)
            if args.out:
                (args.out / (name + '.png')).write_bytes(png(frame))
            digest = hashlib.sha256(frame).hexdigest()[:16]
            print(name, ticks, digest, '|'.join(keys))
            reference = MATCH.get(name, name)
            if reference in GOLDEN and digest != GOLDEN[reference]:
                raise AssertionError('reviewed pixels changed')
            expected = 'text' if name in ('text', 'matrix_text', 'parameter_raw', 'input_text') else 'math'
            if mode(frame, keys) != expected:
                raise AssertionError(('wrong display mode', keys))
        except (RuntimeError, AssertionError) as e:
            print(name, str(e)[:200])
            failed.append(name)
    if failed:
        raise SystemExit(f'Views not rendered: {failed}')
    if not args.cases:
        controls(args.dir)


if __name__ == '__main__':
    main()
