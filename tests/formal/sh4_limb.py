"""Check every inlined unsigned add-multiply in the packaged SH4 mp_add_mul1."""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys

from sh4_lookup import ROOT, ROM, require, verify_pair

# GCC 7.3, big endian, -mhitachi. Word offset, A, old output, carry in,
# zero, low result, high result. R7 is the unsigned multiplier throughout.
CHAINS = ((22, 0, 9, 1, 10, 11, 12), (47, 8, 9, 1, 2, 10, 0),
          (58, 1, 9, 0, 2, 10, 8), (69, 1, 0, 8, 2, 10, 9),
          (81, 8, 0, 9, 2, 10, 1))


def load_limb(folder):
    verify_pair(folder)
    tools = Path(os.environ.get('TOOLS_DIR', ROOT / 'toolchain/macos'))
    objdump = shutil.which('sh3eb-elf-objdump') or tools / 'bin/sh3eb-elf-objdump'
    elf = folder / 'khicasen.elf'
    listing = subprocess.check_output([objdump, '-h', '-t', elf], text=True)
    section = re.search(r'^\s*\d+ \.text\s+([\da-f]+)\s+([\da-f]+)\s+[\da-f]+\s+([\da-f]+)',
                        listing, re.M)
    require(section, 'missing .text')
    size, origin, offset = (int(v, 16) for v in section.groups())
    image = (folder / 'khicas50.g3a').read_bytes()
    payload = image[0x7000:-4]
    require(origin == ROM and len(payload) >= size and
            payload[:size] == elf.read_bytes()[offset:offset+size], 'ELF / installed code mismatch')
    hits = re.findall(r'^([\da-f]+)\s+\w+\s+F\s+\.text\s+([\da-f]+) _?mp_add_mul1$', listing, re.M)
    require(len(hits) == 1, 'missing or ambiguous mp_add_mul1')
    address, length = (int(v, 16) for v in hits[0])
    require(not address & 1 and origin <= address and address + length <= origin + size
            and length == 210, 'unexpected mp_add_mul1 extent')
    return address, struct.unpack_from('>105H', payload, address-origin), hashlib.sha256(image).hexdigest()


def check_layout(words):
    # R4=out, R5=A, R6=n. Prefix length R3=n&3, postincrement loads
    # through R8 and R2, R1=carry=0, R10=0. The empty-prefix branch
    # at word 11 runs its delay slot, then BRA at 103 clears R1 in its slot.
    fixed = (
        (0, """2f86 e303 2f96 6063 2fa6 c803 2fb6 2369 2fc6 2fd6 4f02 8d5a 4f12
               6d33 4d08 3d5c 6853 e100 6243 ea00 6086 6926"""),
        # Store at R2-4. BF/S copies R12 to R1 on both paths. Advance
        # R4/R5 past the prefix, clear R2, load A[0] and out[0].
        (30, """6023 70fc 20b2 38d0 8ff0 61c3 3636 8b36 6233 4208 352c 342c e200
                0009 6852 7304 6942"""),
        # Each store precedes the next input loads, including for aliases.
        (55, '24a2 5151 5941'), (66, '14a1 5152 5042'), (77, '14a2 5853 7510 5043'),
        # Store out[3], loop while n>i, advance R4 in the delay slot.
        # The final carry in R1 is returned in R0, also for n=0.
        (89, '3636 14a3 8dcf 7410 4f16 4f06 6df6 6013 6cf6 6bf6 6af6 69f6 000b 68f6 afbb e100'),
    )
    for i, text in fixed:
        expected = tuple(int(v, 16) for v in text.split())
        require(words[i:i+len(expected)] == expected, ('unexpected limb loop or memory order', i))
    for i, src, old, carry, zero, lo, hi in CHAINS:
        def addc(m, n):
            return 0x300e | n << 8 | m << 4
        expected = (0x3705 | src << 4, 8, 0x001a | lo << 8, 0x000a | hi << 8,
                    addc(carry, lo), addc(zero, hi), addc(old, lo), addc(zero, hi))
        require(words[i:i+8] == expected, ('unexpected unsigned limb registers or opcode', i))


def counterexample(words, chain, *, reachable=False):
    # DMULU.L multiplies two unsigned 32-bit registers. For the carry
    # proof, allow every product up to (2^32-1)^2, including zero.
    # The upper bound matters: the first high ADDC must leave T clear.
    i, src, old, carry, zero, lo, hi = chain
    require(words[i] == (0x3705 | src << 4), 'wrong unsigned product operands')
    regs = {old: 'prev', carry: 'cin', zero: '#x00000000'}
    smt = ['(set-logic QF_BV)', '(declare-const product (_ BitVec 64))',
           '(assert (bvule product #xfffffffe00000001))', '(declare-const prev (_ BitVec 32))',
           '(declare-const cin (_ BitVec 32))', '(declare-const initial_t (_ BitVec 1))']
    if reachable:
        # Mutation witnesses use a realizable 32-by-32 product. The
        # positive proof above permits the full enclosing interval.
        smt += ['(declare-const a (_ BitVec 32))', '(declare-const b (_ BitVec 32))',
                '(assert (= product (bvmul ((_ zero_extend 32) a) ((_ zero_extend 32) b))))']
    t = 'initial_t'
    for k, w in enumerate(words[i+1:i+8]):
        n, m = (w >> 8) & 15, (w >> 4) & 15
        if w == 8:
            t = '#b0'
        elif w & 0xf0ff in (0x001a, 0x000a):
            half = '31 0' if w & 16 else '63 32'
            regs[n] = f'((_ extract {half}) product)'
        elif w & 0xf00f in (0x300e, 0x300c):
            bit = t if w & 2 else '#b0'
            smt.append(f'(define-fun s{k} () (_ BitVec 33) '
                       f'(bvadd (bvadd (concat #b0 {regs[n]}) (concat #b0 {regs[m]})) '
                       f'((_ zero_extend 32) {bit})))')
            regs[n] = f'((_ extract 31 0) s{k})'
            if w & 2:
                t = f'((_ extract 32 32) s{k})'
        else:
            require(w == 9, 'unknown limb instruction')
    smt += ['(define-fun want () (_ BitVec 65) (bvadd (concat #b0 product) '
            '(bvadd ((_ zero_extend 33) cin) ((_ zero_extend 33) prev))))',
            f'(assert (distinct (concat #b0 (concat {regs[hi]} {regs[lo]})) want))',
            '(check-sat)']
    run = subprocess.run(['z3', '-in', '-smt2'], input='\n'.join(smt), text=True,
                         capture_output=True, check=True, timeout=10)
    require(not run.stderr and run.stdout.strip() in ('sat', 'unsat'), run)
    return run.stdout.strip() == 'sat'


def prove_limb(build_dir):
    address, words, digest = load_limb(Path(build_dir))
    check_layout(words)
    rejected = 0
    for chain in CHAINS:
        i = chain[0]
        require(not counterexample(words, chain), ('bad unsigned limb addition', i))
        # Drop either carry separately, or take MACH instead of MACL.
        for pos, mask in ((i+5, 2), (i+7, 2), (i+2, 16)):
            mutant = words[:pos] + (words[pos] ^ mask,) + words[pos+1:]
            require(counterexample(mutant, chain, reachable=True), ('missed arithmetic mutant', pos))
            rejected += 1
    # Wrong zero sources, signed product, missing CLRT, wrong prefix carry,
    # stale array offset, carry register, store displacement and return.
    for pos, mask in ((19, 1), (42, 1), (22, 8), (48, 1), (35, 16), (56, 3),
                      (62, 16), (90, 1), (96, 16), (104, 1)):
        mutant = words[:pos] + (words[pos] ^ mask,) + words[pos+1:]
        try:
            check_layout(mutant)
        except AssertionError:
            rejected += 1
            continue
        raise AssertionError(('accepted limb mutant', pos))
    return dict(address=hex(address), image_sha256=digest, rejected_mutants=rejected,
                counterexample='unsat', chains=[hex(address+2*c[0]) for c in CHAINS],
                code_sha256=hashlib.sha256(struct.pack('>105H', *words)).hexdigest())


if __name__ == '__main__':
    print(json.dumps(prove_limb(sys.argv[1]), indent=2, sort_keys=True))
