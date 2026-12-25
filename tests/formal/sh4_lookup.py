"""Check the two SH4 tail calls in the actual Cas50 payload, after optimization."""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'tools'))
from repository import verify_pair

NAMES = ('identificateur::in_eval', 'lookup_default', 'lookup_scoped')
ROM = 0x300000


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


def load(folder):
    verify_pair(folder)
    payload = (folder / 'khicas50.g3a').read_bytes()[0x7000:-4]
    tools = Path(os.environ.get('TOOLS_DIR', ROOT / 'toolchain/macos'))
    cmd = 'sh3eb-elf-objdump'
    tool = shutil.which(cmd) or str(tools / 'bin' / cmd)
    obj = folder / 'khicasen.elf'
    listing = subprocess.check_output([tool, '-C', '-h', '-t', obj], text=True)
    section = re.search(r'^\s*\d+ \.text\s+([\da-f]+)\s+([\da-f]+)\s+[\da-f]+\s+([\da-f]+)', listing, re.M)
    require(section, 'Missing .text')
    size, origin, offset = (int(word, 16) for word in section.groups())
    require(origin == ROM and len(payload) >= size and
            payload[:size] == obj.read_bytes()[offset:offset + size], 'ELF / installed code mismatch')
    symbols = {}
    for name in NAMES:
        hits = re.findall(r'^([\da-f]+)\s+\w+\s+F\s+\.text\s+([\da-f]+) giac::' +
                          re.escape(name) + r'\(', listing, re.M)
        require(len(hits) == 1, ('missing or ambiguous lookup function', name))
        address, length = (int(word, 16) for word in hits[0])
        require(not address % 2 and origin <= address < address + length <= origin + size, name)
        symbols[name] = (address, length)
    require(len({a for a, n in symbols.values()}) == len(NAMES), 'aliased dispatch targets')
    entry, length = symbols[NAMES[0]]
    return symbols, payload[entry - ROM:entry - ROM + length]


def decode(entry, code):
    """Accept only a straight stack load, TST, BF/BT and two literal tail calls.

    SH-4A software manual, tables 3.4, 3.6, 3.8 and 3.9. With -mhitachi the
    receiver and args 1..3 occupy R4..R7. The context is the first word
    on the incoming stack. R0..R3 are scratch. No other load or store is
    admitted. In particular the delay slots must be NOP.
    """
    def read(pc, width=2):
        pos = pc - entry
        require(pc % width == 0 and 0 <= pos <= len(code) - width, ('read outside entry', hex(pc)))
        return int.from_bytes(code[pos:pos + width], 'big')

    mov, test, branch = (read(entry + k) for k in (0, 2, 4))
    tmp = (mov >> 8) & 15
    require(tmp < 4 and (mov & 0xf0ff) == 0x60f2, 'expected MOV.L @R15,Rn')
    require(test == 0x2008 | tmp << 8 | tmp << 4, 'expected TST Rn,Rn')
    op = branch >> 8
    require(op in (0x89, 0x8b), 'expected non-delayed BT or BF')
    displacement = int.from_bytes(code[5:6], 'big', signed=True)
    jump = entry + 8 + 2 * displacement
    fall = entry + 6

    def target(pc):
        load = read(pc)
        reg = (load >> 8) & 15
        require(load >> 12 == 13 and reg < 4, 'expected MOV.L @(disp,PC),Rn')
        require(read(pc + 2) == 0x402b | reg << 8, 'expected JMP @Rn')
        require(read(pc + 4) == 9, 'unsafe delay slot')
        literal = (pc & ~3) + 4 + 4 * (load & 255)
        return read(literal, 4)

    return op, target(jump), target(fall)


def counterexample(symbols, code):
    entry = symbols[NAMES[0]][0]
    op, taken, fall = decode(entry, code)
    default, scoped = (symbols[n][0] for n in NAMES[1:])
    condition = 't' if op == 0x89 else '(not t)'
    query = f"""(set-logic QF_BV)
(declare-const ctx (_ BitVec 32))
(define-fun t () Bool (= (bvand ctx ctx) #x00000000))
(define-fun dst () (_ BitVec 32) (ite {condition} #x{taken:08x} #x{fall:08x}))
(define-fun want () (_ BitVec 32) (ite (= ctx #x00000000) #x{default:08x} #x{scoped:08x}))
(assert (distinct dst want))
(check-sat)
"""
    result = subprocess.run(['z3', '-in', '-smt2'], text=True, input=query, capture_output=True,
                            check=True, timeout=10)
    require(not result.stderr and result.stdout.strip() in ('sat', 'unsat'), result)
    return result.stdout.strip() == 'sat'


def prove_dispatch(folder):
    symbols, code = load(folder)
    require(not counterexample(symbols, code), 'wrong lookup destination')
    changed = bytearray(code)
    changed[4] ^= 2  # invert BF <-> BT, retain both valid jump targets
    require(counterexample(symbols, changed), 'missed inverted branch')
    for offset in (0, 10):
        broken = bytearray(code)
        broken[offset:offset + 2] = bytes.fromhex('6112')  # MOV.L @R1,R1
        try:
            decode(symbols[NAMES[0]][0], broken)
        except AssertionError:
            continue
        raise AssertionError(('accepted unchecked pointer load', offset))
    return dict(symbols={key: hex(addr) for key, (addr, _) in symbols.items()}, code=code.hex(),
                image_sha256=hashlib.sha256((folder / 'khicas50.g3a').read_bytes()).hexdigest(),
                context_bits=32, counterexample='unsat', rejected_mutants=3)


if __name__ == '__main__':
    print(json.dumps(prove_dispatch(Path(sys.argv[1]) if len(sys.argv) > 1
                                    else ROOT / '.build/optimized'), indent=2))
