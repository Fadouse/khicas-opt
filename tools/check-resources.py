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
    classes = [(int(n), int(w)) for n, w in re.findall(
        r"^  X\((\d+),\s*(\d+)\)", source.read_text(), re.M
    )]
    assert classes == [(34, 20), (9, 32), (3, 48), (1, 160), (64, 16)], (
        "Pool capacity or order changed. Recheck the cache profiles."
    )

    def object_span(name, section, expected, alignment):
        rows = re.findall(
            r"^([0-9a-f]+)\s+\w+\s+O\s+" + re.escape(section) + r"\s+([0-9a-f]+) "
            + re.escape(name) + "$", symbols, re.M,
        )
        assert len(rows) == 1, name
        address, size = (int(v, 16) for v in rows[0])
        assert address % alignment == 0 and size == expected, name
        assert sections[section][0] <= address < address + size <= sum(sections[section])
        return address, size

    # Matching the exact sum of field sizes excludes any internal padding.
    cells, payload = object_span("giac::cas_cells", ".bss", sum(n * 32 * w for n, w in classes), 32)
    maps, metadata = object_span("giac::cas_maps", ".bss", sum(4 * (n + 1) for n, _ in classes), 32)
    assert cells + payload == maps
    # The poll, interrupt flags and default context must fit in one line.
    runtime = {}
    for marker in ("cas_runtime_begin", "cas_runtime_end"):
        [value] = re.findall(r"^([0-9a-f]+)\s+.*?\.bss\s+0+ " + marker + "$", symbols, re.M)
        runtime[marker] = int(value, 16)
    start = runtime["cas_runtime_begin"]
    assert start % 32 == 0 and start + 32 == runtime["cas_runtime_end"] == cells
    state = {}
    for name, size in (
        ("giac::free_counter", 4), ("giac::outer_stack", 4), ("giac::cas_limit_hit", 1),
        ("esc_flag", 4), ("ctrl_c", 1), ("interrupted", 1), ("giac::context0", 4), ("bf_ctx_ptr", 4),
    ):
        address, _ = object_span(name, ".bss", size, size)
        assert start <= address < address + size <= cells, name
        state[name] = hex(address)
    pools = {}
    cursor, data = maps, cells
    for words, stride in classes:
        count, header = words * 32, (words + 1) * 4
        assert data % 32 == 0 and cursor % 32 <= 24
        pools[f"pool{stride}"] = dict(address=hex(cursor), payload=hex(data), slots=count,
                                      stride=stride, bytes=header + count * stride, header_bytes=header)
        cursor += header
        data += count * stride
    assert cursor == maps + metadata and data == cells + payload
    ordered = list(pools)
    lookups = {}
    for name, expected, alignment in (
        ("cas_counted(unsigned char)::immediate", 256, 32), ("cas_bit_index(unsigned int)::bit", 32, 32),
        ("giac::builtin_index", 234, 2), ("giac::keyword_index", 117, 1),
    ):
        address, size = object_span(name, ".rodata", expected, alignment)
        lookups[name] = dict(address=hex(address), bytes=size)
    bounds = {}
    for marker in ("cas_hot_begin", "cas_hot_end"):
        hit = re.findall(r"^([0-9a-f]+)\s+.*?\.text\s+0+ " + marker + "$", symbols, re.M)
        assert len(hit) == 1, f"Missing CAS text marker {marker}"
        bounds[marker] = int(hit[0], 16)
    lo, hi = bounds["cas_hot_begin"], bounds["cas_hot_end"]
    assert lo % 32 == 0 and regions["rom"][0] <= lo < hi <= sum(regions["rom"])
    for name in ("control_c", "cas_owner_alloc", "cas_owner_free", "cas_buffer_resize", "cas_buffer_free",
                 "giac::gen::~gen()", "giac::gen::gen(giac::gen const&)",
                 "void ustl::dtors<giac::gen*>(giac::gen*, giac::gen*)",
                 "ustl::memblock::reserve(unsigned int, bool)"):
        hit = re.findall(r"^([0-9a-f]+)\s+.*?\bF\s+\.text\s+([0-9a-f]+) " + re.escape(name)
                         + "$", symbols, re.M)
        assert hit and all(lo <= int(a, 16) and int(a, 16) + int(s, 16) <= hi for a, s in hit), name
    if (d / "cas_product.h").exists():
        for name in ("ustl::vector<giac::gen>::append_hole", "giac::new_ref_symbolic",
                     "giac::new_ref_vecteur", "giac::reduced_ratio", "giac::combine_fractions",
                     "giac::combine_integer", "giac::plain_ratio", "giac::gen::in_eval",
                     "giac::eval_VECT", "giac::in_eval_vect", "giac::gen::is_symb_of_sommet"):
            hit = re.findall(r"^([0-9a-f]+)\s+.*?\bF\s+\.text\s+([0-9a-f]+) " + re.escape(name)
                             + r"\(", symbols, re.M)
            assert hit and all(lo <= int(a, 16) and int(a, 16) + int(s, 16) <= hi for a, s in hit), name
        assert re.search(r"^\w+\s+\w+\s+O\s+\.bss\s+00014000 giac::tablogo$", symbols, re.M)
    inspection = {}
    cursor = None
    for name in ("ordered_ratio", "symbolic::eval", "simplify_summary", "taille"):
        [(address, length)] = re.findall(
            r"^([0-9a-f]+)\s+\w+\s+F\s+\.rominram\s+([0-9a-f]+) giac::" + name + r"\(",
            symbols, re.M,
        )
        address, length = int(address, 16), int(length, 16)
        if cursor is None:
            assert not address % 32
        else:
            assert address == cursor
        inspection[name] = dict(address=hex(address), bytes=length)
        cursor = address + length
    assert cursor == sum(sections[".rominram"])
    return dict(pools=pools, pool_order=ordered, pool_bytes=metadata + payload,
                bitmap_bytes=metadata, payload_bytes=payload, poll_line=state, ac2_tail=inspection,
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
            "lexer_tab_int.h",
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
