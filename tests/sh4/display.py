#!/usr/bin/env python3
"""Capture normal CG50 formula views in the packaged big-endian guest."""

import argparse
import hashlib
import re
import struct
import zlib
from pathlib import Path

from run import build_dir, guest, run

WIDTH, HEIGHT = 384, 192  # user area, immediately below the 24 px OS status line
POLAR = 'intsteps((((4*sinh(x)-2)/cosh(x))^2-cosh(x)^2)/2,x,asinh(1),asinh(3))'
WIDE = 'x^2+2*x+1+3*x^3-7*x+1+sqrt(x^2+1)/(x-1)+sin(2*x)+exp(-x)'
GROUP = '[x^2+2*x+1,3*x^3-7*x+1,sqrt(x^2+1)/(x-1)]'
LONG_GROUP = GROUP[:-1] + ',ln(x)+x^5]'
VIEWS = {
    'fraction': ('X', '1/3'),
    'negative': ('X', '-5/7'),
    'polar': ('1X', POLAR),
    'primitive': ('22X', POLAR),
    'primitive_right': ('22RRRRX', POLAR),
    'work': ('X', POLAR),
    'work_right': ('RRRRRX', POLAR),
    'work_lower': ('DX', POLAR),
    'split_primitive': ('2X', POLAR),
    'bounds': ('222X', POLAR),
    'bounds_right': ('222RRRRX', POLAR),
    'limits_pi': ('2222X', 'intsteps(sec(x)^4,x,0,pi/4)'),
    'limits_a': ('22X', 'intsteps(sqrt(x),x,0,a)'),
    'default_x': ('X', 'intsteps(x^2)'),
    'default_primitive': ('2X', 'intsteps(x^2)'),
    'reverse': ('2X', 'intsteps(x^2,x,2,0)'),
    'pole': ('2X', 'intsteps(1/x,x,-1,1)'),
    'last_limit': ('X', 'intsteps(1/x,x,-1,1)'),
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
    'periodic_derivative': ('X', 'diff(asin(sin(x))+acos(cos(x)),x)'),
    'periodic_simplified': ('X', 'simplify(diff(asin(sin(x))+acos(cos(x)),x))'),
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
    'input_point': ('X', 'diff(asin(sin(x))+acos(cos(x)),x=pi/4)'),
    'input_point_long': ('X', 'diff(asin(sin(x))+acos(cos(x)),x,x=pi/4)'),
    'input_point_second': ('X', 'diff(x^3,x,2,x=2)'),
    'input_point_second_short': ('X', 'diff(x^3,x=2,2)'),
    'input_sum': ('X', 'sum(k^2,k,1,n)'),
    'input_store': ('X', 'b:=(x+1)/sqrt(2*x)'),
    'input_area': ('X', POLAR),
    'input_default': ('X', 'intsteps(x^2)'),
    'input_returned': ('X', 'list[integrate(x^2,x),x^3/3]'),
    'input_group': ('X', GROUP),
    'input_group_next': ('6666DX', GROUP),
    'input_group_large': ('X', LONG_GROUP),
    'input_group_last': ('DDDX', LONG_GROUP),
    'input_wide': ('X', WIDE),
    'input_wide_right': ('RRRRX', WIDE),
    'input_equations': ('DX', '[x^2+2*y=5,x-y^2=sin(x+y),3*x+2*y=sqrt(2*x+3)]'),
    'input_wide_matrix': ('RX', '[[123456,123456,123456,123456,123456,123456]]'),
    'input_hold': ('>X', 'sqrt(x^2+1)/(x-1)'),
}

# Reviewed RGB565 frames. The OS paints the soft keys, checked separately.
GOLDEN = {
    'fraction': '3d62dc1c43ad7b0a',
    'polar': '088cc0d23837a10a',
    'bounds': '0a8cca029624d186',
    'matrix': 'be63b46e9a91f8f2',
    'matrix_text': '6fd635f028c057c8',
    'matrix_back': '14b973429461c3d7',
    'column': '4f618b7a46113795',
    'radical': '56251b64d3bfbfc7',
    'integral': '2853eab52e5a1564',
    'derivative': '8e2d2f718af6c472',
    'periodic_derivative': 'dd4e1baac814ad23',
    'input_point': '72cf1831e82355c5',
    'input_point_second': 'd9ca4260a83a2d4d',
    'sum': 'f505c8b22a721b77',
    'condition': 'e0e12668c1e6a175',
    'improper': '35ad7ad1c05bed02',
    'decimals': '991826b8e23ef4a1',
    'parameter': '7bfa2c0e35f6567d',
    'parameter_raw': '5d9b485ad5d29074',
    'input_algebra': 'e176d743feec6b0e',
    'input_text': '9c8800c0ee4772b9',
    'input_store': 'd73d6bef6aa7035d',
    'input_area': '146ac53fbb44fafc',
    'input_columns': 'bb8a2b301bd7f0cb',
    'input_small': '21cb1d23d4bbb259',
    'input_symbolic': 'ad9fb13d79002168',
    'input_third': 'c09ceba3a2ea833e',
    'input_index': '4a486f67a3dd4965',
    'input_subscripts': '62e5c0a81118348f',
    'input_map': '6ba514453e1317ec',
    'primitive': 'ce64c38271df392b',
    'primitive_right': 'e67e4f4af612a1fe',
    'work': 'dc2cd0f2ce5c8cef',
    'work_right': '45ae6a2f4f63bea5',
    'work_lower': '502493fe41762bae',
    'split_primitive': 'a69348f928f8d90e',
    'bounds_right': '229eb4955da5b537',
    'limits_pi': '84b74785b45f08b0',
    'limits_a': '4c8305a2034d7752',
    'input_default': '15370c320a5a151f',
    'default_x': 'e6a399bbaf22ac92',
    'default_primitive': 'd9857e1a794317e9',
    'reverse': '6fd271f328ebf4e8',
    'pole': '50a2a278eb1202f0',
    'last_limit': '84009c45e6c39cba',
    'identity': '60b2edf129cc256a',
    'zoom': 'dc4b0e5ec96a5f50',
    'piecewise': '0267da8374f94e0f',
    'density': 'd2757edbb9dcf9ad',
    'input_group': 'c79fcfbc79492944',
    'input_group_next': '86afe57c41641ac1',
    'input_group_large': '2e0ff3772a68fabb',
    'input_group_last': '7e80490b07a7e07f',
    'input_wide': 'ef1e094f20b7ba2b',
    'input_wide_right': '1865ada7dc326080',
    'input_equations': 'a6858c3f6e637082',
    'input_wide_matrix': 'a60c29bd8ccf96a4',
    'input_hold': '1263eb8ff4fd3c83',
}

# Different syntaxes and entry paths must produce identical pixels.
MATCH = {
    'input_returned': 'default_x',
    'input_fraction': 'fraction',
    'input_half': 'radical',
    'input_root': 'radical',
    'input_matrix': 'matrix_back',
    'input_integral': 'integral',
    'input_steps': 'integral',
    'input_diff': 'derivative',
    'input_point_long': 'input_point',
    'input_point_second_short': 'input_point_second',
    'periodic_simplified': 'periodic_derivative',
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
    if keys[1] == 'Copy' and keys[0] != 'Auto':
        m = re.fullmatch(r'(\d+)/(\d+)', keys[0])
        if not m or not 1 <= int(m[1]) <= int(m[2]) <= 99:
            raise AssertionError(('row navigation', keys))
    elif keys[:2] != ('Auto', 'Copy'):
        m = re.fullmatch(r'< (\d+)/(\d+)', keys[0])
        if not m or keys[1] != 'Next' or not 1 <= int(m[1]) <= int(m[2]) <= 99:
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
        '@draft:3X:x^2-1', '@draft:X:' + ' ' * 1900 + 'x+1',
        '@draft:X:diff(x^3,x=(b:=3))', '[b,last]', '2+3',
    ]
    serial = guest(directory, 'khicas50', commands, timeout=20)
    menus = re.findall(r'^SOFTKEYS\t(.*)', serial, re.M)
    answers = re.findall(r'^RESULT(?:\t\d+){5}\t([^\n]*)', serial, re.M)
    if (
        not serial.endswith('DONE\n')
        or len(menus) != 7
        or 'edit+-' not in menus[4]
        or answers != ['7', '41', '[7, 41]', '[7, 41]', '5']
    ):
        raise AssertionError((serial[-140:], menus, answers))
    # The parser stores some modes' array indices relative to zero. Keep
    # the original one-based spelling intact if it cannot be typeset.
    _, original, _ = capture(directory, '4X', 'w[2]', draft=True)
    _, fallback, keys = capture(directory, 'X', 'w[2]', ('xcas_mode(1)',), draft=True)
    if mode(fallback, keys) != 'text' or fallback != original:
        raise AssertionError('one-based index changed')
    print('9 G sequences, input, point, clipboard, F3, long line, last and index mode checked')

    def frame(seq, expr, draft=False):
        _, image, keys = capture(directory, seq + 'X', expr, draft=draft)
        if mode(image, keys) != 'math':
            raise AssertionError((expr, seq, keys))
        return image, keys[0]

    # Treat a long sum as one expression. Distinct results reflow only at
    # the width threshold. Changing rows resets the horizontal position.
    joined = frame('', GROUP, True)
    # The entire exception, including the final zero, fits without scrolling.
    derivative = VIEWS['periodic_derivative'][1]
    assert frame('', derivative) == frame('R', derivative)
    assert joined[1] == 'Auto' and frame('6666D', GROUP, True)[1] == '2/3'
    assert frame('6666DD5555', GROUP, True) == joined
    assert frame('DDDD', LONG_GROUP, True)[1] == '4/4'
    assert frame('DRU', LONG_GROUP, True) == frame('', LONG_GROUP, True)
    assert frame('D', WIDE, True) == frame('', WIDE, True) != frame('R', WIDE, True)
    assert frame('RRRRD', POLAR) == frame('D', POLAR) != frame('', POLAR)
    assert frame('DU', POLAR) == frame('', POLAR)
    assert frame('D2', POLAR) == frame('2', POLAR)
    assert frame('111', POLAR) == frame('22', POLAR)
    assert frame('11', POLAR) == frame('222', POLAR)
    assert frame('>2', POLAR) == frame('2' + '6'*6, POLAR)
    assert frame('DDU', POLAR) == frame('D', POLAR)
    assert frame('DD', POLAR)[1] == '< 2/5'
    assert frame('22R60', POLAR) == frame('', POLAR)
    # The list shown on EXE, its unevaluated input-line preview and its
    # saved result share the same geometry, including signed integral terms.
    for expr, paths in (
        (POLAR, ('', 'R', 'RRRR', 'D', 'DD', 'DDD', 'DDDD', 'DDDDD', 'D66', 'D55')),
        (VIEWS['identity'][1], ('', '6666D', '6666DD')),
        ('intsteps(2*x/(x^2+9)-6/(3*x+2),x,0,+infinity)', ('', 'D')),
        ('intsteps((1+2*x)/(x+x^2)-sin(2*x)/(1-cos(2*x)),x,0,pi/4)', ('', 'D')),
        ('intsteps(2*x^3*(x^2+2)^4+1/sqrt(x^2+2),x)', ('', 'D', 'DD', 'DDD', 'DDDD')),
    ):
        stored = 'res1:=' + expr
        literal = run(directory, 'khicas50', [stored])[0].answer
        assert literal.startswith('list[') and 'list[' not in literal[5:]
        for path in paths:
            result, _ = frame(path, expr)
            saved = capture(directory, path + 'X', 'res1', (stored,))[1]
            assert result == frame(path, literal, True)[0] == saved, (expr, path)
    # Browsing and EXE preserve the whole flat list in last. An ordinary
    # nested list retains its original three top-level items.
    log = guest(directory, 'khicas50', ['@view:DD2E:' + POLAR, 'size(last)', 'last[-1]'])
    answers = re.findall(r'^RESULT(?:\t\d+){5}\t([^\n]*)', log, re.M)
    assert log.endswith('DONE\n') and answers == [
        '5', run(directory, 'khicas50', [POLAR + '[-1]'])[0].answer
    ]
    nested = 'list[list[x^2+2*x+1,2*x^2+1,4*x-3],x^2+sin(x),cos(x)-5]'
    assert frame('D', nested)[1] == frame('D', nested, True)[1] == '2/3'
    print('22 direct, G and saved list frames matched, last and nested data checked')
    # The guest holds the real F5/F6 key codes for 410 ms.
    assert frame('>', test) == frame('666666', test)
    assert frame('<', test) == frame('555555', test)
    assert frame('66+', test) == frame('666', test)
    assert len({frame('6'*i, test)[0] for i in range(9)}) == 9
    assert frame('>0', test) == frame('', test)
    assert frame('6'*105 + '0', test) == frame('5'*25 + '0', test) == frame('', test)
    print('Zoom, hold, reset, page order, independent rows and horizontal pan checked')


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
