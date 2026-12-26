"""Verify the signed multiply and carry chain in the packaged SH4 dot loop."""
import hashlib
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess

from sh4_lookup import ROOT, require, verify_pair


def pattern(words, offset, text):
    expected = tuple(int(w, 16) for w in text.split())
    require(words[offset:offset+len(expected)] == expected, ('unexpected SH4 sequence', offset))


def check_shape(main, pair, start):
    # The row end is SP+20 (A base) plus SP+24 (n*8), saved at SP+36.
    # SP+28 holds B. The interrupt fallthrough guarantees initial R1=0.
    # R5 is cleared explicitly. A false CMP/EQ sets T=0 at each iteration.
    pattern(main, start - 32, """
        53f3 e200 60a3 c901 5331 1f2e 1f37 e300 1f3f 52f5 53f6 1f0b 323c 1f29
        d125 410b 0009 d11c 6110 2118 8b1f d11b 6110 2118 8f1b 2ee8 8f3f 60a3
        50fb 2008 8d3b 60a3 53f7 e500 52f5 50f9 3020 8943 6732 7308 5772 6672 6722
        7208 367d 061a 070a 316e aff2 357e""")
    # The cached second sum occupies SP+56/60. Check the arguments, call,
    # INT64_MIN cancellation exit, narrow test and return to control_c.
    pattern(main, start + 59, """
        30e8 c801 55fe 8f0a 51ff d08e 61f3 7138 55f7 2f12 67e3 6683 400b 54f5
        6503 d28a 3520 8b01 2118 89c5 d388 e200 331e 325e 2228 8f13 e2fe 3326
        8910 2d12 7e01 3ae6 8d91 7d08""")
    # Review the entire two-lane kernel for byte strides, R2=end, R6=mid,
    # zero accumulators, both products, interruption, second-half backedge
    # and the two stores at *other. The last three 32-bit words are literals.
    pattern(pair, 0, """
        2f86 6263 2f96 4601 2fa6 4208 2fb6 4608 2fc6 322c 2fd6 366c 2fe6 4708
        dd1d 324c de1d 364c 4f02 4f12 377c e800 e300 e000 e100 3460 8913 6a52
        7508 6942 7408 5aa2 3a7c 6ba2 5aa2 39bd 0c1a 0b0a 39ad 31ce 30be 0a1a
        090a 0008 33ae afea 389e 3420 8908 66d0 2668 8b12 66e0 2668 8f0f 6623
        afe0 3460 52f9 2282 1231 4f16 4f06 6ef6 6df6 6cf6 6bf6 6af6 69f6 000b
        68f6 d003 aff3 e100""")


def dot_loop(folder):
    verify_pair(folder)
    tools = Path(os.environ.get('TOOLS_DIR', ROOT / 'toolchain/macos'))
    objdump = shutil.which('sh3eb-elf-objdump') or tools / 'bin/sh3eb-elf-objdump'
    elf = folder / 'khicasen.elf'
    listing = subprocess.check_output([objdump, '-C', '-h', '-t', elf], text=True)
    section = re.search(r'^\s*\d+ \.rominram\s+([\da-f]+)\s+([\da-f]+)\s+[\da-f]+\s+([\da-f]+)',
                        listing, re.M)
    require(section, 'missing .rominram')
    size, origin, offset = (int(v, 16) for v in section.groups())
    ac2 = (folder / 'khicas50.ac2').read_bytes()
    require(len(ac2) == size and ac2 == elf.read_bytes()[offset:offset + size], 'ELF / AC2 mismatch')
    functions = re.findall(r'^([\da-f]+)\s+\w+\s+F\s+\.rominram\s+([\da-f]+) giac::mmult\((.*)\)$',
                           listing, re.M)
    [(address, length)] = [(int(a, 16), int(n, 16)) for a, n, args in functions if args.count('&') == 3]
    base = address - origin
    require(0 <= base < base + length <= size and not (base | length) & 1, 'invalid mmult extent')
    words = struct.unpack_from(f'>{length // 2}H', ac2, base)
    match = re.findall(r'^([\da-f]+)\s+\w+\s+F\s+\.rominram\s+([\da-f]+) giac::cas_wide_pair\(',
                       listing, re.M)
    [(entry, extent)] = [(int(a, 16), int(n, 16)) for a, n in match]
    first = entry - origin
    require(extent == 160 and 0 <= first <= size - extent and not entry & 3, 'pair extent')
    pair = struct.unpack_from('>80H', ac2, first)
    [i] = [k for k in range(32, len(words)-93) if words[k:k+4] == (0x53f7, 0xe500, 0x52f5, 0x50f9)]
    check_shape(words, pair, i)

    def symbol(name):
        [value] = [int(line.split()[0], 16) for line in listing.splitlines() if line.rstrip().endswith(' ' + name)]
        return value

    def literal(pos):
        pc = address + 2*(i+pos)
        return struct.unpack_from('>I', ac2, (pc & ~3) + 4 + 4*(words[i+pos] & 255) - origin)[0]

    require(literal(-18) == symbol('control_c') and literal(-15) == symbol('ctrl_c') and
            literal(-11) == symbol('interrupted'), 'interrupt symbols')
    require(literal(64) == entry and literal(74) == 0x80000000 and
            literal(79) == 0x7fffffff, 'wrong pair target or bound')
    require(struct.unpack_from('>III', ac2, first+148) ==
            (symbol('ctrl_c'), symbol('interrupted'), 0x80000000), 'pair literals')
    for is_pair, pos, op in ((False, i-19, 0x1f28), (False, i+3, 0x50f8),
                             (True, 34, 0x5aa4), (True, 55, 0x8920)):
        original = pair if is_pair else words
        mutant = original[:pos] + (op,) + original[pos+1:]
        try:
            check_shape(words if is_pair else mutant, mutant if is_pair else pair, i)
        except AssertionError:
            continue
        raise AssertionError(('unchecked stack slot, column or poll', pos))
    return address + 2*i, words[i:i+18], entry, pair, hashlib.sha256(ac2).hexdigest()


def counterexample(program, lanes):
    # Interpret the arithmetic instructions between the reviewed loads
    # and the loop backedge (including its delay slot). Each DMULS result
    # is arbitrary, so all signed 32x32 products satisfy the same result.
    smt = ['(set-logic QF_BV)']
    regs = {}
    for h, l in lanes:
        for r in (h, l):
            regs[r] = f'r{r}'
            smt.append(f'(declare-const r{r} (_ BitVec 32))')
    carry, mac = '#b0', -1
    for k, word in enumerate(program):
        n, m = (word >> 8) & 15, (word >> 4) & 15
        if word & 0xf00f == 0x300d:
            mac += 1
            smt.append(f'(declare-const p{mac} (_ BitVec 64))')
        elif word & 0xf0ff in (0x001a, 0x000a):
            half = '31 0' if word & 16 else '63 32'
            regs[n] = f'((_ extract {half}) p{mac})'
        elif word == 0x0008:
            carry = '#b0'
        elif word & 0xf00f in (0x300e, 0x300c):
            cin = carry if word & 2 else '#b0'
            smt.append(f'(define-fun s{k} () (_ BitVec 33) '
                       f'(bvadd (bvadd (concat #b0 {regs[n]}) (concat #b0 {regs[m]})) '
                       f'((_ zero_extend 32) {cin})))')
            regs[n] = f'((_ extract 31 0) s{k})'
            if word & 2:
                carry = f'((_ extract 32 32) s{k})'
        else:
            require(word in (0xaff2, 0xafea, 0x0009), 'unexpected arithmetic opcode')
    require(mac + 1 == len(lanes), 'product count')
    checks = [f'(distinct (concat {regs[h]} {regs[l]}) (bvadd (concat r{h} r{l}) p{k}))'
              for k, (h, l) in enumerate(lanes)]
    query = '\n'.join(smt + ['(assert (or ' + ' '.join(checks) + '))', '(check-sat)'])
    result = subprocess.run(['z3', '-in', '-smt2'], text=True, input=query, capture_output=True,
                            check=True, timeout=10)
    require(not result.stderr and result.stdout.strip() in ('sat', 'unsat'), result)
    return result.stdout.strip() == 'sat'


def prove_product(folder):
    address, body, entry, pair, digest = dot_loop(folder)
    for code, lanes, edits in (
        (body[12:], [(5, 1)], [(5, 0x357c), (1, 0x060a)]),
        (pair[35:47], [(0, 1), (8, 3)], [(5, 0x30bc), (11, 0x389c), (8, 9), (6, 0x0a0a)]),
    ):
        require(not counterexample(code, lanes), 'incorrect carry propagation')
        for i, op in edits:
            mutant = list(code)
            mutant[i] = op
            require(counterexample(mutant, lanes), 'undetected wrong carry or MAC half')
    return dict(address=hex(address), code=''.join(f'{w:04x}' for w in body),
                pair_address=hex(entry), pair_code=''.join(f'{w:04x}' for w in pair[25:47]),
                ac2_sha256=digest, counterexample='unsat', rejected_mutants=10)
