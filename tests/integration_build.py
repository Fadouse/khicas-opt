"""Build repository integration/normalization against the host Giac ABI."""

from repository import source_path
import os, re, shlex, subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = "checkpoint/equations"


def source(ref, name):
    if ref == "current":
        return (source_path(name)).read_text()
    git_ref = BASE if ref == "baseline" else ref
    path = str(source_path(name).relative_to(ROOT))
    legacy = subprocess.run(
        ["git", "show", f"{git_ref}:{name}"], cwd=ROOT, text=True, capture_output=True
    )
    if legacy.returncode == 0:
        return legacy.stdout
    return subprocess.check_output(
        ["git", "show", f"{git_ref}:{path}"], cwd=ROOT, text=True
    )


def function(s, signature):
    tokens = re.findall(r"\w+|[^\s]", signature)
    pattern = re.compile(r"(?<!\w)" + r"\s*".join(map(re.escape, tokens)))
    start = None
    for match in pattern.finditer(s):
        brace = s.find("{", match.end())
        if brace >= 0 and ";" not in s[match.end() : brace]:
            start = match.start()
            break
    if start is None:
        raise ValueError("Function definition not found: " + signature)
    line_start = s.rfind("\n", 0, start) + 1
    if not s[line_start:start].strip():
        start = line_start
    end = s.index("{", start) + 1
    depth = 1
    while depth:
        depth += (s[end] == "{") - (s[end] == "}")
        end += 1
    # Preserve the production GCC noinline/size attributes. Dropping them
    # lets the host compiler inline the branch guards into each recursive
    # derivative frame, invalidating the intended stack layout.
    prefix = re.search(
        r"(#if defined\(__GNUC__\) && !defined\(__clang__\)\s*"
        r'__attribute__\(\(noinline,\s*optimize\("Os"\)\)\)\s*'
        r"#endif\s*)$",
        s[:start],
    )
    return (prefix.group(1) if prefix else "") + s[start:end] + "\n"


def compiler_options():
    flags = [
        os.environ.get("CXX", "c++"),
        "-std=c++11",
        "-O1",
        "-g",
        "-DHAVE_CONFIG_H",
        "-DGIAC_GENERIC_CONSTANTS",
        "-Wno-deprecated-declarations",
        "-I",
        os.environ.get("GIAC_INCLUDE", "/usr/include/giac"),
    ]
    flags += shlex.split(os.environ.get("CXXFLAGS", ""))
    libs = shlex.split(os.environ.get("LDFLAGS", "")) + ["-lgiac"]
    libs += shlex.split(os.environ.get("GIAC_NUMERIC_LIBS", "-lgmp -lmpfr"))
    return flags, libs


def stage_school(directory, ref="current", *, integration=False):
    """Copy the actual command dependencies next to the extracted host probes."""
    names = ["hyper.h", "simplify.h", "scalar.h", "logsum.h", "circular.cc", "zhyper.cc"]
    subst = source(ref, "ksubst.cc")
    if '#include "school_forms.inc"' in subst:
        names.append("school_forms.inc")
    if '#include "simplify_bounds.h"' in subst:
        names += ["cas_bounds.h", "simplify_bounds.h", "simplify_scan.inc",
                  "simplify_columns.inc", "simplify_control.inc", "simplify_list.inc"]
        if '#include "cas_tree.inc"' in source(ref, "simplify_scan.inc"):
            names.append("cas_tree.inc")
    if '#include "simplify_ops.inc"' in source(ref, "simplify.h"):
        names.append("simplify_ops.inc")
    if integration:
        text = source(ref, "zschool.cc")
        if '#include "cas_bounds.h"' in text:
            names.append("cas_bounds.h")
        names.append("zschool.cc")
        names.extend(re.findall(r'^#include "(school_\w+\.inc)"', text, re.M))
    for name in dict.fromkeys(names):
        text = source(ref, name)
        # The host uses its own gen.h and needs the calculator's leaf predicate.
        if name == "simplify_ops.inc" and "cas_unit_weight(" in text:
            text = function(source(ref, "cas_visit.inc"), "static inline bool cas_unit_weight(") + text
        # The host ABI copies a vecteur into gen. Only the calculator
        # constructor supports taking ownership of the uSTL buffer.
        if name == "zschool.cc" or name.startswith("school_"):
            text = re.sub(r"\btake_vector\((\w+)\)", r"\1", text)
        (directory / name).write_text(text)
    return [str(directory / name) for name in names if name.endswith(".cc")]


def special_source(directory):
    """Link the real registered functions behind standalone FXCG probes."""
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "dilogarithm.h").write_bytes(
        (source_path("dilogarithm.h")).read_bytes()
    )
    stage_school(directory, integration=True)
    integral = source("current", "yintg.cc")
    # The simplifier, derivative and determinant now share zschool's algebra.
    # Its convergence rule uses the bounded affine reader from yintg.
    decay = "".join(
        function(integral, name)
        for name in (
            "static bool integration_affine_atom(",
            "bool school_strict_bound(",
            "static bool free_rate(",
            "bool school_decay(",
        )
    )
    path = directory / "special.cc"
    (directory / "elliptic_first.h").write_bytes(
        (source_path("elliptic_first.h")).read_bytes()
    )
    path.write_text(
        '#include "giacPCH.h"\n#include "dilogarithm.h"\n#include "elliptic_first.h"\n'
        '#include "circular.cc"\n#include "zhyper.cc"\n#include "zschool.cc"\n'
        'namespace giac {\n' + decay + '}\n'
    )
    return path


def build_validation_probe(directory):
    """Validate a printed result using only host Giac mathematical routines.

    The instrumentation source is shared, but no repository integration,
    normalization, or FXCG simplification implementation is linked here.
    Callers pass the computed result, never the original integration request.
    """
    directory.mkdir(parents=True, exist_ok=True)
    flags, libs = compiler_options()
    exe = directory / "host-validator"
    subprocess.run(
        flags
        + [str(ROOT / "tests/integration_probe.cc")]
        + libs
        + ["-pthread", "-o", str(exe)],
        check=True,
        timeout=60,
    )
    return exe


def derivative_source(ref="current"):
    """Compile the repository derivative engine, with only old-host ABI glue.

    The older host declares a different symb_derive return type. Give the
    repository's syntax constructors private names, preserving their bodies.
    Its missing vector symb_plus overload is the exact symbolic constructor
    from kusual.cc; no mathematical derivative rules are replaced.
    """
    s = source(ref, "yderive.cc")
    out = '#include "giacPCH.h"\n#include "equation_normalize.h"\nnamespace giac {\n'
    if '#include "conditional_eval.h"' in source(ref, "zprog.cc"):
        out = '#include "giacPCH.h"\n#include "equation_normalize.h"\n#include "conditional_eval.h"\nnamespace giac {\n'
        for sig in ("  gen _when(", "  gen _piecewise("):
            out += function(source(ref, "zprog.cc"), sig)
    if '#include "logarithmic_span.h"' in s:
        out = out.replace(
            '#include "equation_normalize.h"',
            '#include "equation_normalize.h"\n#include "logarithmic_span.h"',
        )
    headers = ''.join(f'#include "{name}"\n' for name in ("modpoly.h", "hyper.h", "cas_bounds.h")
                      if f'#include "{name}"' in s)
    out = out.replace('#include "giacPCH.h"\n', '#include "giacPCH.h"\n' + headers, 1)
    out += "extern const unary_function_ptr * const at_Li2;\nextern const unary_function_ptr * const at_EllipticF;\n"
    out += "gen symb_prog3(const gen &,const gen &,const gen &);\n"
    usual = source(ref, "zusual.cc")
    out += function(usual, "  gen _abs(")
    out += function(usual, "  gen sqrt(const gen & e,GIAC_CONTEXT)")
    out += function(usual, "  gen symb_acos(")
    out += function(usual, "  static gen asinasln(")
    if "symbolic_wave(" in usual:
        for sig in ("gen symb_asin(", "gen * normal_sin_pi_12_ptr_(",
                    "gen * normal_cos_pi_12_ptr_(", "static bool symbolic_wave(",
                    "gen asin(const gen & e0,GIAC_CONTEXT)"):
            out += function(usual, sig)
    out += function(usual, "  gen acos(const gen & e0,GIAC_CONTEXT)")
    out += "static gen derive_SYMB(const gen &,const identificateur &,GIAC_CONTEXT);\n"
    out += "gen host_symb_derive(const gen &);\ngen host_symb_derive(const gen &,const gen &);\ngen host_symb_derive(const gen &,const gen &,const gen &);\n"
    # clang-format may wrap the name after the return type.
    normalized = " ".join(s.split())
    for sig in (
        "   gen eval_before_diff(",
        "  bool depend(",
        "  static int count_noncst(",
        "  static bool derive_periodic(",
        "  static bool derive_real_composition(",
        "  static bool derive_piecewise_regular(",
        "  static bool derive_root_product(",
        "  static int derive_piecewise_oscillation(",
        "  static gen derive_piecewise_joints(",
        "  static gen derive_guarded_sum(",
        "  static bool derive_nonnegative_polynomial(",
        "  static bool derive_abs_analytic(",
        "  static bool derive_abs_composition(",
        "  static bool derive_magnitude_polynomial(",
        "  static bool derive_abs_power(",
        "  static bool derive_positive_part_power(",
        "  static bool derive_norm_cusp(",
        "  static bool derive_squared_affine_radical(",
        "  static bool derive_minmax_contact(",
        "  static bool derive_floor_phase(",
        "  static bool derive_floor_parts(",
        "  static gen derive_floor_periodic(",
        "  static bool derive_floor_weight(",
        "  static bool derive_floor_accumulation(",
        "  static gen derive_symbolic_plus(",
        "  static gen derive_symbolic_prod(",
        "  static gen derive_symbolic_pow(",
        "  static gen derive_symbolic_inv(",
        "  static gen derive_symbolic_other(",
        "  static gen derive_symbolic_point(",
        "  static bool derive_symbolic_dilog(",
        "  static gen derive_SYMB(",
        "  static gen derive_VECT(",
        "  gen derive(const gen & e,const identificateur & i,GIAC_CONTEXT)",
        "  static gen _VECTderive(",
        "  static gen derivesymb(",
        "  gen derive(const gen & e,const gen & vars,GIAC_CONTEXT)",
        "  static bool zero_derivative(",
        "  gen derive(const gen & e,const gen & vars,const gen & nderiv,GIAC_CONTEXT)",
        "  gen symb_derive(const gen & a)",
        "  gen symb_derive(const gen & a,const gen & b)",
        "  gen symb_derive(const gen & a,const gen & b,const gen &c)",
        "  static gen derivative_point(",
        "  static gen derive_prepared(",
        "  gen _derive(",
        "  gen _diff(",
    ):
        if sig.strip() not in normalized and sig in (
            "  static bool derive_periodic(",
            "  static bool zero_derivative(",
            "  static gen derivative_point(",
            "  static gen derive_prepared(",
            "  static bool derive_real_composition(",
            "  static bool derive_piecewise_regular(",
            "  static bool derive_root_product(",
            "  static int derive_piecewise_oscillation(",
            "  static gen derive_piecewise_joints(",
            "  static gen derive_guarded_sum(",
            "  static bool derive_nonnegative_polynomial(",
            "  static bool derive_abs_analytic(",
            "  static bool derive_abs_composition(",
        ):
            continue
        if "derive_symbolic_" in sig and sig.strip() not in normalized:
            continue
        if (
            "derive_minmax_contact(" in sig or "derive_squared_affine_radical(" in sig
        ) and sig.strip() not in normalized:
            continue
        out += (
            function(s, sig)
            .replace("symb_derive(", "host_symb_derive(")
            .replace("symb_plus(v)", "symbolic(at_plus,gen(v,_SEQ__VECT))")
            .replace("take_vector(w)", "w")
        )
    return out + "}\n"


def normalization_source(ref="current"):
    """Use the repository's exact rational normalization in isolated probes."""
    syms = source(ref, "ysym2poly.cc")
    normalized = '#include "giacPCH.h"\nnamespace giac {\n'
    for sig in (
        "  static bool sort_func(",
        "  static vecteur sort1(",
        "  gen ratnormal(const gen & e,GIAC_CONTEXT)",
        "  gen recursive_ratnormal(const gen & e,GIAC_CONTEXT)",
    ):
        normalized += function(syms, sig)
    return normalized + "}\n"


def simplification_source(ref="current"):
    """Prepare the real FXCG simplifier with all its local dependencies."""
    s = source(ref, "ksubst.cc")
    header = ""
    if '#include "equation_normalize.h"' in s:
        header = '#include "equation_normalize.h"\n'
    if '#include "conditional_eval.h"' in s:
        header += '#include "conditional_eval.h"\n'
    if '#include "hyper.h"' in s:
        header += '#include "hyper.h"\n'
    checked = '#include "simplify_bounds.h"' in s
    if checked:
        header += '#include "simplify_bounds.h"\n'
    simplified = (
        '#include "giacPCH.h"\n'
        + header
        + "#define FXCG\n#define NO_STDEXCEPT\nnamespace giac {\n"
    )
    simplified += "extern const unary_function_ptr * const at_Li2;\n"
    simplified += "gen ataninv2atan(const gen &,GIAC_CONTEXT);\ngen cklin(const gen &,GIAC_CONTEXT);\n"
    if checked:
        # Share the typed column adapter and call guards with the add-in.
        simplified += s[s.index('#include "simplify_control.inc"'):s.index("  gen checkanglemode(")]
        simplified += function(s, "  static gen simplify_shallow_leaf(")
    if '#include "simplify.h"' in s:
        simplified += '#include "simplify.h"\n'
    if '#include "school_forms.inc"' in s:
        simplified += '#include "school_forms.inc"\n'
    simplified += function(source(ref, "zprog.cc"), "  gen symb_prog3(")
    if "  static unsigned simplify_special_terms(" in s:
        if "  static bool simplify_preflight(" in s:
            simplified += function(s, "  static bool simplify_preflight(") + function(
                s, "  static gen simplify_shallow_leaf("
            )
        simplified += function(s, "  static unsigned simplify_special_terms(")
        simplified += function(s, "  static gen simplify_special_core(")
    if "  static bool simplify_minmax_clamp(" in s:
        simplified += function(s, "  static bool simplify_minmax_clamp(")
    if "  static bool simplify_conjugate_roots(" in s:
        simplified += function(s, "  static bool simplify_conjugate_roots(")
    if "  static bool simplify_atan_addition(" in s:
        simplified += function(s, "  static bool simplify_atan_addition(")
    if "  static bool simplify_root_domain(" in s:
        simplified += function(s, "  static bool simplify_root_domain(")
    if "principal_pair(" in s:
        simplified += function(s, "  static bool principal_pair(")
    simplified += function(source(ref, "zusual.cc"), "  gen expi(")
    simplified += "static gen cst_ipi(){return cst_pi*cst_i;}\n"  # newer constant accessor, same exact value on the older host ABI
    for sig in (
        "  static gen rewrite_strong_exp(",
        "  static bool ext_relation(",
        "  gen simplifypsi(",
        "  static bool decompose(" if checked else "  static void decompose(",
        "  static gen branch_evalf(",
        "  static gen expanded_ln(",
        "  static gen simplifylnarg(",
        "  static gen simplifylnexp(",
        "  gen tsimplify_common(",
        "  gen tsimplify_noexpln(",
        "  gen simplify(const gen & e_orig,GIAC_CONTEXT)",
        "  gen _simplify(",
    ):
        if checked:
            if "simplifypsi(" in sig:
                simplified += function(s, "  static gen simplify_shifts(")
                simplified += function(s, "  gen simplifyfactorial(")
            if "tsimplify_common(" in sig:
                simplified += function(s, "  static bool simplify_arguments(")
                simplified += function(s, "  static gen tsimplify_impl(")
            if "gen simplify(" in sig:
                simplified += function(s, "  static gen simplify_scalar(")
                simplified += function(s, "  static gen simplify_impl(")
            if "gen _simplify(" in sig:
                simplified += function(s, "  static gen simplify_admitted(")
                simplified += function(s, "  static gen simplify_command(")
        simplified += function(s, sig)
    return simplified + "}\n"


def build(directory, ref="current", target_simplify=False, target_derive=False):
    directory.mkdir(parents=True, exist_ok=True)
    text = source(ref, "yintg.cc").replace(
        "  // Left redimension p to degree n, i.e. size n+1",
        "  bool is_potential(const vecteur &,const vecteur &,gen &,GIAC_CONTEXT);\n"
        "  // Left redimension p to degree n, i.e. size n+1",
    )
    (directory / "yintg.cc").write_text(text)
    (directory / "zintgab.cc").write_text(source(ref, "zintgab.cc"))
    if '#include "integration_guard.h"' in text:
        (directory / "integration_guard.h").write_text(
            source(ref, "integration_guard.h")
        )
    if '#include "elliptic_first.h"' in text:
        (directory / "elliptic_first.h").write_text(source(ref, "elliptic_first.h"))
    if '#include "dilogarithm.h"' in text:
        (directory / "dilogarithm.h").write_text(source(ref, "dilogarithm.h"))
    if '#include "equation_normalize.h"' in text:
        (directory / "equation_normalize.h").write_text(
            source(ref, "equation_normalize.h")
        )
    if '#include "logarithmic_span.h"' in text:
        (directory / "logarithmic_span.h").write_text(source(ref, "logarithmic_span.h"))
    (directory / "normalize.cc").write_text(normalization_source(ref))
    extra = []
    if target_simplify:
        (directory / "equation_normalize.h").write_text(
            source(ref, "equation_normalize.h")
        )
        if '#include "conditional_eval.h"' in source(ref, "ksubst.cc"):
            (directory / "conditional_eval.h").write_text(source(ref, "conditional_eval.h"))
        (directory / "simplify.cc").write_text(simplification_source(ref))
        extra = [str(directory / "simplify.cc")]
    if '#include "hyper.h"' in text:
        extra.extend(stage_school(directory, ref, integration=True))
    if target_derive:
        if '#include "conditional_eval.h"' in source(ref, "zprog.cc"):
            (directory / "conditional_eval.h").write_text(
                source(ref, "conditional_eval.h")
            )
        (directory / "derivative.cc").write_text(derivative_source(ref))
        extra.append(str(directory / "derivative.cc"))
    if target_derive and '#include "determinant_small.h"' in source(ref, "zvecteur.cc"):
        (directory / "determinant_small.h").write_text(
            source(ref, "determinant_small.h")
        )
        matrix_source = '#include "giacPCH.h"\n#include "determinant_small.h"\n'
        if '#include "hyper.h"' in source(ref, "zvecteur.cc"):
            matrix_source += '#include "hyper.h"\n'
        matrix_source += 'namespace giac {\n'
        if '#include "matrix.h"' in source(ref, "zvecteur.cc"):
            matrix = source(ref, "matrix.h")
            if "cas_magnitude(" in matrix:
                matrix_source = '#include "cas_bounds.h"\n' + matrix_source
            matrix_source += function(matrix, "static bool int_matrix_bound(")
            matrix_source += function(matrix, "static bool small_int_determinant(")
        matrix_source += function(
            source(ref, "zvecteur.cc"),
            "  gen det_minor(const matrice & a,bool convert_internal,GIAC_CONTEXT)",
        )
        matrix_source += function(source(ref, "zvecteur.cc"), "  gen _det(")
        (directory / "matrix.cc").write_text(matrix_source + "}\n")
        extra.append(str(directory / "matrix.cc"))
    if re.search(r"sommet\s*==\s*at_EllipticF", source(ref, "ksymbolic.cc")):
        numeric = '#include "giacPCH.h"\n#include "plot.h"\nnamespace giac {\nextern const unary_function_ptr * const at_EllipticF;\ngen _EllipticF(const gen &,GIAC_CONTEXT);\n'
        numeric += function(source(ref, "ksymbolic.cc"), "  gen symbolic::evalf(")
        (directory / "numeric_evalf.cc").write_text(numeric + "}\n")
        extra.append(str(directory / "numeric_evalf.cc"))
    flags, libs = compiler_options()
    exe = directory / "probe"
    subprocess.run(
        flags
        + [
            "-DKHICAS_TEST_INTEGRATION_LIMITS",
            str(directory / "yintg.cc"),
            str(directory / "zintgab.cc"),
            str(directory / "normalize.cc"),
            str(ROOT / "tests/integration_probe.cc"),
        ]
        + extra
        + libs
        + ["-pthread", "-o", str(exe)],
        check=True,
        timeout=180,
    )
    return exe
