#!/usr/bin/env python3
"""Exercise the actual small-object allocator, including exhaustion and reuse."""

from repository import source_path, UPSTREAM
from pathlib import Path
import os, re, subprocess, tempfile

ROOT = Path(__file__).resolve().parents[1]


def block(s):
    return s[s.index("  struct eight_int {") : s.index("  unsigned hamdist(")]


old = block(
    subprocess.check_output(["git", "show", f"{UPSTREAM}:kgen.cc"], cwd=ROOT, text=True)
)
new = "\n".join(source_path(name).read_text() for name in (
    "cas_bounds.h", "cas_pools.inc", "cas_buffers.inc", "cas_owners.inc"))
for size in (16, 24, 32, 48):
    old = old.replace(
        f"if (!(freeslot{size}[i] || freeslot{size}[i+1]))",
        f"if ((probes+=2,!(freeslot{size}[i] || freeslot{size}[i+1])))",
    )
new, count = re.subn(r"word = (slots\[[0i]\]);", r"word = (++probes, \1);", new)
assert count == 3, "Count the first word, current word and full-word scans"
prefix = """
size_t probes = 0;
bool fail_alloc = false;
void *malloc(size_t n) { return fail_alloc ? nullptr : std::malloc(n); }
void *realloc(void *p, size_t n) { return fail_alloc ? nullptr : std::realloc(p, n); }
void free(void *p) { std::free(p); }
"""
with tempfile.TemporaryDirectory(prefix="khicas-pool-") as tmp:
    p = Path(tmp) / "pool.cc"
    p.write_text(
        "#include <cstdlib>\n#include <new>\n#include <cstdint>\n#include <cstring>\n#include <climits>\n"
        + "namespace baseline {\n"
        + prefix
        + old
        + "}\n#undef ALLOC48\nnamespace optimized {\n"
        + prefix
        + new
        + "}\n"
        + (ROOT / "tests/small_pool.cc").read_text()
    )
    for level in ("-O2", "-Os"):
        exe = Path(tmp) / f"pool{level}"
        cmd = [
            os.environ.get("CXX", "c++"),
            "-std=c++11",
            level,
            "-g",
            "-DNO_STDEXCEPT",
            "-fsanitize=address,undefined",
            "-fno-sanitize-recover=all",
            str(p),
            "-o",
            str(exe),
        ]
        subprocess.run(cmd, check=True)
        subprocess.run([str(exe)], check=True, timeout=60)
