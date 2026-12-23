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

# Reviewed RGB565 frames. A top bar alone must never pass as a rendered formula.
GOLDEN = {
    'fraction': '96baedef57ab1ede',
    'polar': '0c4d0c54519abcd9',
    'bounds': 'fb9919b20c514991',
    'matrix': '48d71ba40ab9b907',
    'matrix_text': '445e81cca2a8f9bd',
    'matrix_back': 'b52c2d9520d8db24',
    'integral': '6b746e260b3a3176',
    'derivative': '7ecd7b56fb066f11',
    'sum': 'f9ef33e6883d4ba1',
    'condition': '99c1bee8514a86ee',
    'improper': 'aa8c2774d86ac665',
    'decimals': '8a3da53850c2db65',
    'parameter': 'e10d4863bf4b638f',
    'parameter_raw': 'e95df7aaa712d404',
}


def capture(directory, keys, expr, setup=()):
    text = guest(directory, 'khicas50', [*setup, '@view:' + keys + ':' + expr], timeout=12)
    if (
        not text.startswith('KHICAS-SH4\n')
        or not text.endswith('\nDONE\n')
        or text.count('\nFRAME\t') != 1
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
    return ticks, bytes(bitmap)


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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, default=build_dir())
    parser.add_argument('--out', type=Path)
    parser.add_argument('cases', nargs='*')
    args = parser.parse_args()
    if args.out:
        args.out.mkdir(exist_ok=True, parents=True)
    failed = []
    for name in args.cases or VIEWS:
        try:
            ticks, frame = capture(args.dir, *VIEWS[name])
            if args.out:
                (args.out / (name + '.png')).write_bytes(png(frame))
            digest = hashlib.sha256(frame).hexdigest()[:16]
            print(name, ticks, digest)
            if name in GOLDEN and digest != GOLDEN[name]:
                raise AssertionError('reviewed pixels changed')
            if (
                frame[:2] != bytes.fromhex('effe')
                or frame[2 * 25 * WIDTH : 2 * 170 * WIDTH].count(bytes.fromhex('10e5')) < 2
            ):
                raise AssertionError('no math view')
        except (RuntimeError, AssertionError) as e:
            print(name, str(e)[:200])
            failed.append(name)
    if failed:
        raise SystemExit(f'Views not rendered: {failed}')
    if not args.cases:
        controls(args.dir)


if __name__ == '__main__':
    main()
