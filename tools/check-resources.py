#!/usr/bin/env python3
"""Check actual CG50 build regions and report compiler stack frames (not runtime peaks)."""

import argparse, hashlib, json, re
from pathlib import Path
from repository import verify_pair

ROOT = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--build-dir", type=Path, default=ROOT / ".build/optimized")
p.add_argument("--report", type=Path, required=True)
a = p.parse_args()
d = a.build_dir
verify_pair(d)
mapping = (d / "khicasen.map").read_text()
regions = {
    name: (int(origin, 16), int(size, 16))
    for name, origin, size in re.findall(
        r"^(rom|ram|r8c2)\s+(0x[0-9a-f]+)\s+(0x[0-9a-f]+)", mapping, re.M
    )
}
sections = {
    name: (int(origin, 16), int(size, 16))
    for name, origin, size in re.findall(
        r"^(\.\w+)\s+(0x[0-9a-f]+)\s+(0x[0-9a-f]+)", mapping, re.M
    )
}
used = {
    "rom": (d / "khicasen.bin").stat().st_size,
    "r8c2": (d / "khicas50.ac2").stat().st_size,
    "ram": sum(sections[".bss"]) - regions["ram"][0],
}
assert used["r8c2"] == sections[".rominram"][1], "AC2 binary/map mismatch"
assert sections[".rominram"][0] == regions["r8c2"][0]
for name in regions:
    assert 0 < used[name] <= regions[name][1], f"{name} exceeds linked region"
# Verify every selected helper actually moved, including compiler clones.
selectors = re.findall(r"yintg\.o\(\.text\.\*(\w+)\*\)", (d / "prizm.ld").read_text())
definite_helpers = re.findall(
    r"zintgab\.o\(\.text\.\*(\w+)\*\)", (d / "prizm.ld").read_text()
)
derivative_helpers = re.findall(
    r"yderive\.o\(\.text\.\*(\w+)\*\)", (d / "prizm.ld").read_text()
)
simplify_helpers = re.findall(
    r"ksubst\.o\(\.text\.\*(\w+)\*\)", (d / "prizm.ld").read_text()
)
conditional_helpers = re.findall(
    r"zprog\.o\(\.text\.\*(\w+)\*\)", (d / "prizm.ld").read_text()
)
matrix_helpers = re.findall(
    r"zvecteur\.o\(\.text\.\*(\w+)\*\)", (d / "prizm.ld").read_text()
)
symbols = (d / "khicasen.elf.symbols").read_text()


def cas_layout():
    """Check actual linked addresses, padding and the target's hot code group."""
    source = d / "cas_pools.inc"
    if not source.exists():
        return {}
    pools = {}
    for words, width, label in re.findall(
        r"^static CAS_POOL\((\d+),\s*(\d+)\) (pool\d+);", source.read_text(), re.M
    ):
        rows = re.findall(
            r"^([0-9a-f]+)\s+\w+\s+O\s+\.bss\s+([0-9a-f]+) giac::" + label + "$",
            symbols, re.M,
        )
        assert len(rows) == 1, f"Missing unique zero-initialized pool {label}"
        address, size = (int(s, 16) for s in rows[0])
        count, stride = int(words) * 32, int(width)
        offset = ((int(words) + 1) * 4 + 31) & ~31
        assert not (address & 31) and not (stride & 3) and 0 < int(words) <= 64
        assert size == offset + stride * count
        assert sections[".bss"][0] <= address < address + size <= sum(sections[".bss"])
        pools[label] = dict(address=hex(address), payload=hex(address + offset),
                            bytes=size, slots=count, stride=stride, header_bytes=offset)
    assert set(pools) == {"pool16", "pool20", "pool32", "pool48", "pool160"}
    ordered = sorted(pools, key=lambda k: int(pools[k]["address"], 16))
    assert ordered == ["pool32", "pool48", "pool16", "pool160", "pool20"], (
        "Pool order changed. Recheck the cache profiles."
    )
    for a, b in zip(ordered, ordered[1:]):
        assert int(pools[a]["address"], 16) + pools[a]["bytes"] == int(pools[b]["address"], 16)
    lookups = {}
    for name, expected in (("cas_counted(unsigned char)::immediate", 256),
                           ("cas_low_bit(unsigned int)::bit", 32)):
        rows = re.findall(
            r"^([0-9a-f]+)\s+\w+\s+O\s+\.rodata\s+([0-9a-f]+) " + re.escape(name) + "$",
            symbols, re.M,
        )
        assert len(rows) == 1, name
        address, size = (int(v, 16) for v in rows[0])
        assert address % 32 == 0 and size == expected, name
        lookups[name] = dict(address=hex(address), bytes=size)
    bounds = {}
    for marker in ("cas_hot_begin", "cas_hot_end"):
        hit = re.findall(r"^([0-9a-f]+)\s+.*?\.text\s+0+ " + marker + "$", symbols, re.M)
        assert len(hit) == 1, f"Missing CAS text marker {marker}"
        bounds[marker] = int(hit[0], 16)
    lo, hi = bounds["cas_hot_begin"], bounds["cas_hot_end"]
    assert lo % 32 == 0 and regions["rom"][0] <= lo < hi <= sum(regions["rom"])
    for name in ("cas_owner_alloc", "cas_owner_free", "cas_buffer_resize", "cas_buffer_free",
                 "giac::gen::~gen()", "giac::gen::gen(giac::gen const&)",
                 "ustl::memblock::reserve(unsigned int, bool)"):
        hit = re.findall(r"^([0-9a-f]+)\s+.*?\bF\s+\.text\s+([0-9a-f]+) " + re.escape(name)
                         + "$", symbols, re.M)
        assert hit and all(lo <= int(a, 16) and int(a, 16) + int(s, 16) <= hi for a, s in hit), name
    return dict(pools=pools, pool_order=ordered, pool_bytes=sum(x["bytes"] for x in pools.values()),
                lookup_tables=lookups, hot_code_start=hex(lo), hot_code_bytes=hi - lo)


def solver_layout():
    if not (d / "solve_bounds.h").exists():
        return {}
    state = re.findall(
        r"^([0-9a-f]+)\s+\w+\s+O\s+\.bss\s+([0-9a-f]+) giac::solve_run$", symbols, re.M
    )
    assert len(state) == 1 and int(state[0][1], 16) == 12
    entries = {}
    for section, names in [
        (".text", ("school_affine_power", "solve_shape", "solve_inverse_size", "solve_tree",
                   "solve_rhs", "solve_combination", "solve_linear")),
        (".rominram", ("solve_stopped", "solve_row_at", "_solve", "_fsolve", "_linsolve", "gsolve")),
    ]:
        for name in names:
            hits = re.findall(
                r"^([0-9a-f]+)\s+.*?\bF\s+(\S+)\s+([0-9a-f]+) giac::" + name + r"\(",
                symbols, re.M,
            )
            assert len(hits) == 1 and hits[0][1] == section, name
            address, _, size = hits[0]
            entries[name] = dict(address=address, section=section, code_bytes=int(size, 16))
    return dict(state_address=state[0][0], state_bytes=int(state[0][1], 16), entries=entries)


moved = {}
conversion_names = (
    [
        "_" + name
        for name in (
            "cart2param",
            "cart2polar",
            "param2cart",
            "param2polar",
            "polar2cart",
            "polar2param",
        )
    ]
    if "kconvert.o(.text.*)" in (d / "prizm.ld").read_text()
    else []
)
conversion_helpers = (
    ["curve_conic_param", "curve_sign"]
    if "static bool curve_conic_param(" in (d / "kconvert.cc").read_text()
    else []
)
for name in (
    selectors
    + definite_helpers
    + conversion_names
    + conversion_helpers
    + derivative_helpers
    + simplify_helpers
    + conditional_helpers
    + matrix_helpers
):
    hits = re.findall(
        r"^([0-9a-f]+)\s+.*?\bF\s+(\S+)\s+([0-9a-f]+)\s+giac::" + name + r"\(",
        symbols,
        re.M,
    )
    assert hits, f"Missing helper: {name}"
    for address, section, size in hits:
        assert section == ".rominram" and regions["r8c2"][0] <= int(address, 16) < sum(
            regions["r8c2"]
        ), name
    moved[name] = sum(int(size, 16) for _, _, size in hits)
# These bounded rules intentionally remain in ROM to balance the two
# fixed code regions. Check the linked result, not just linker selectors.
rom_rules = {}
for name, source in [
    ("integrate_parameter_quadratic", "yintg.cc"),
    ("simplify_conjugate_roots", "ksubst.cc"),
]:
    if "static bool " + name + "(" not in (d / source).read_text():
        continue
    hits = re.findall(
        r"^([0-9a-f]+)\s+.*?\bF\s+(\S+)\s+([0-9a-f]+)\s+giac::" + name + r"\(",
        symbols,
        re.M,
    )
    assert len(hits) == 1 and regions["rom"][0] <= int(hits[0][0], 16) < sum(
        regions["rom"]
    ), name
    rom_rules[name] = {
        "address": hits[0][0],
        "code_bytes": int(hits[0][2], 16),
        "source": source,
    }
# Fail if a build with the checked simplifier silently omits a required
# call boundary or the target-specific checked vector allocation path.
linked_simplifier = {}
if (d / "simplify_bounds.h").exists():
    for name in ("_simplify", "simplify_checked", "simplify_scalar", "simplify_admitted",
                 "simplify_preflight", "simplify_data_vector", "tsimplify_impl",
                 "try_simplify_vector"):
        hits = re.findall(
            r"^([0-9a-f]+)\s+.*?\bF\s+(\S+)\s+([0-9a-f]+)\s+giac::" + name + r"\(",
            symbols, re.M,
        )
        assert len(hits) == 1 and int(hits[0][2], 16), f"Missing or duplicate {name}"
        address, section, size = hits[0]
        linked_simplifier[name] = dict(address=address, section=section, code_bytes=int(size, 16))
shared_walkers = {}
for name, header in [
    ("logarithmic_span_entire", "logarithmic_span.h"),
    ("conditional_pure_constant", "conditional_eval.h"),
]:
    if "inline bool " + name + "(" not in (d / header).read_text():
        continue
    hits = re.findall(
        r"^([0-9a-f]+)\s+.*?\bF\s+(\S+)\s+([0-9a-f]+)\s+giac::" + name + r"\(",
        symbols,
        re.M,
    )
    assert len(hits) == 1, f"COMDAT must retain exactly one {name} walker"
    if name == "conditional_pure_constant":
        assert hits[0][1] == ".rominram", "Shared condition walker must be in AC2"
    shared_walkers[name] = {
        "copies": len(hits),
        "address": hits[0][0],
        "code_bytes": int(hits[0][2], 16),
    }
for name in (
    "determinant_atoms",
    "determinant_polynomial_bound",
    "determinant_fraction",
):
    if not re.search(
        r"inline (?:bool|vecteur) " + name + r"\(",
        (d / "determinant_small.h").read_text(),
    ):
        continue
    hits = re.findall(
        r"^([0-9a-f]+)\s+.*?\bF\s+(\S+)\s+([0-9a-f]+)\s+giac::" + name + r"\(",
        symbols,
        re.M,
    )
    assert len(hits) == 1 and hits[0][1] == ".rominram", (
        "Shared fraction walker must be linked once in AC2: " + name
    )
    shared_walkers[name] = {
        "copies": 1,
        "address": hits[0][0],
        "code_bytes": int(hits[0][2], 16),
    }
# The calculator links zusual, so host extraction and provenance must use
# this implementation rather than the parallel, unlinked kusual copy.
assert "zusual.o" in (d / "Makefile").read_text()
linked_usual = {}
for name in ("sqrt", "acos", "_abs"):
    hits = re.findall(
        r"^([0-9a-f]+)\s+.*?\bF\s+(\S+)\s+([0-9a-f]+)\s+giac::"
        + name
        + r"\(giac::gen const&",
        symbols,
        re.M,
    )
    assert len(hits) == 1 and hits[0][1] == ".rominram", name
    linked_usual[name] = {
        "address": hits[0][0],
        "code_bytes": int(hits[0][2], 16),
        "source": "zusual.cc",
    }
assert "zvecteur.o" in (d / "Makefile").read_text()
det_hits = re.findall(
    r"^([0-9a-f]+)\s+.*?\bF\s+(\S+)\s+([0-9a-f]+)\s+giac::_det\(giac::gen const&",
    symbols,
    re.M,
)
assert len(det_hits) == 1, "The actual determinant entry must be linked once"
frames = []
for path in sorted(d.glob("*.su")):
    if path.name.startswith("vm-"):
        continue
    for line in path.read_text().splitlines():
        parts = line.rsplit("\t", 2)
        if len(parts) == 3 and parts[1].isdigit():
            frames.append(
                {"function": parts[0], "bytes": int(parts[1]), "kind": parts[2]}
            )
heap_sizes = {
    int(v, 16)
    for v in re.findall(
        r"ram3M.end\s*=\s*ram3M.start\s*\+\s*(0x[0-9a-f]+);",
        (d / "main.cc").read_text(),
    )
}
assert heap_sizes == {0x180000}, "Review CAS heap change separately"


def formula_section(name):
    rows = re.findall(
        rf"^ \.{name}\s+(0x[0-9a-f]+)\s+(0x[0-9a-f]+) zmathview\.o$", mapping, re.M
    )
    assert len(rows) == 1, f"Expected the formula view's {name} section"
    start, size = (int(v, 16) for v in rows[0])
    assert regions["rom"][0] <= start < start + size <= sum(regions["rom"])
    return {"address": hex(start), "bytes": size, "region": "rom"}


report = {
    "cas_layout": cas_layout(),
    "solver_layout": solver_layout(),
    "solver_frames": [r for r in frames if r["function"].startswith(("zsolve.cc:", "solve_"))],
    "formula_bitmap": formula_section("mathfont"),
    "formula_paint": formula_section("mathpaint"),
    "scope": "SH4 linker/binary capacity and single compiler stack frames; no CG50 runtime measurements",
    "regions": {
        name: {
            "origin": hex(origin),
            "used_bytes": used[name],
            "capacity_bytes": size,
            "remaining_bytes": size - used[name],
        }
        for name, (origin, size) in regions.items()
    },
    "configured_CAS_heap_bytes": 0x180000,
    "rom_rule_helpers": rom_rules,
    "shared_proof_walkers": shared_walkers,
    "linked_simplifier": linked_simplifier,
    "linked_usual_functions": linked_usual,
    "linked_determinant_entry": {
        "address": det_hits[0][0],
        "section": det_hits[0][1],
        "code_bytes": int(det_hits[0][2], 16),
        "source": "zvecteur.cc",
    },
    "moved_helpers": {name: moved[name] for name in selectors},
    "moved_conversion_entries": {name: moved[name] for name in conversion_names},
    "moved_conversion_helpers": {name: moved[name] for name in conversion_helpers},
    "moved_matrix_helpers": {name: moved[name] for name in matrix_helpers},
    "matrix_helper_frames": [
        r for r in frames if any(name + "(" in r["function"] for name in matrix_helpers)
    ],
    "moved_definite_helpers": {name: moved[name] for name in definite_helpers},
    "definite_helper_frames": [
        r
        for r in frames
        if any(name + "(" in r["function"] for name in definite_helpers)
    ],
    "moved_derivative_helpers": {name: moved[name] for name in derivative_helpers},
    "conversion_helper_frames": [
        r
        for r in frames
        if any(name + "(" in r["function"] for name in conversion_helpers)
    ],
    "moved_conditional_helpers": {name: moved[name] for name in conditional_helpers},
    "moved_simplify_helpers": {name: moved[name] for name in simplify_helpers},
    "derivative_frames": [r for r in frames if "derive" in r["function"]],
    "rule_frames": [
        r
        for r in frames
        if any(
            name + "(" in r["function"]
            for name in (
                "console_menu",
                "math_view",
                "surface::paint",
                "surface::band",
                "formula::layout",
                "formula::matrix",
                "formula::function",
                "formula::cases",
                "school_polar",
                "school_roots",
                "school_differentiate",
                "school_substitute",
                "school_collected_sum",
                "school_decay",
                "school_strict_bound",
                "affine_sign",
                "school_pi_factor",
                "school_surd_square",
                "school_sum",
                "refine_tail",
                "utpn_inverse",
                "try_simplify_vector",
                "simplify_data",
                "simplify_data_vector",
                "simplify_checked",
                "simplify_preflight",
                "simplify_shifts",
                "simplify_command",
                "simplify_impl",
                "simplify_scalar",
                "simplify_admitted",
                "tsimplify_impl",
                "simplify_special_core",
                "exact_lesson",
                "school_steps",
                "small_int_determinant",
                "affine_inverse_square",
                "_integrate_",
                "intgab",
                "intgab_r",
                "integrate_affine_trig_square",
                "integrate_affine_trig_square_interval",
                "integrate_quadratic_affine_root",
                "integrate_elliptic_quartic",
                "elliptic_first_rf",
                "_EllipticF",
                "derive_squared_affine_radical",
                "derive_minmax_contact",
                "simplify_minmax_clamp",
                "curve_quadratic_image",
            )
        )
    ],
    "largest_single_frames": sorted(frames, key=lambda v: v["bytes"], reverse=True)[
        :30
    ],
    "integration_helper_frames": [
        r for r in frames if any(name + "(" in r["function"] for name in selectors)
    ],
    "sha256": {
        name: hashlib.sha256((d / name).read_bytes()).hexdigest()
        for name in (
            "khicas50.g3a",
            "khicas50.ac2",
            "khicasen.elf",
            "prizm.ld",
            "prizmemu.ld",
            "zmathview.cc",
            "mathview.h",
            "formula_glyphs.h",
            "zmoyal.cc",
            "zsolve.cc",
            "zrpn.cc",
            "zti89.cc",
            "catalogen.cpp",
            "catalogfr.cpp",
            "main.cc",
            "kglobal.cc",
            "static_lexer_.h",
            "static_lexer.h",
            "static_extern.h",
            "usual.h",
            "dilogarithm.h",
            "yderive.cc",
            "zmaple.cc",
            "yintg.cc",
            "zintgab.cc",
            "ksubst.cc",
            "equation_normalize.h",
            "parametric_display.h",
            "kconvert.cc",
            "zprog.cc",
            "kusual.cc",
            "zusual.cc",
            "conditional_eval.h",
            "input_lexer.cc",
            "input_lexer.ll",
            "zvecteur.cc",
            "determinant_small.h",
            "logarithmic_span.h",
            "elliptic_first.h",
            "ksymbolic.cc",
            "zdisplay.cc",
            "input_parser.cc",
            "kgen.cc",
            *sorted(path.name for path in d.glob("cas_*.inc")),
            *sorted(path.name for path in d.glob("cas_*.h")),
            *sorted(path.name for path in d.glob("solve_*.inc")),
            "solve_bounds.h",
            "gen.h",
            "fraction.h",
            "ysym2poly.cc",
            "zlin.cc",
            "zschool.cc",
            "zhyper.cc",
            "hyper.h",
            "simplify.h",
            "simplify_bounds.h",
            *sorted(path.name for path in d.glob("simplify_*.inc")),
            "matrix.h",
            "scalar.h",
            "logsum.h",
            "circular.cc",
            "memory.c",
            "console.cc",
            "graphicsProvider.cpp",
            "raster_line.h",
            "part.h",
            "stamp-part.py",
            *sorted(path.name for path in d.glob("school_*.inc")),
        )
        if (d / name).exists()
    },
}
a.report.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
for name, row in report["regions"].items():
    print(
        f"{name}: {row['used_bytes']} / {row['capacity_bytes']} bytes; {row['remaining_bytes']} free"
    )
print(
    f"PASS: {len(selectors)} integration helpers and {len(conversion_names)} conversion entries placed in AC2; CAS heap configuration unchanged"
)
