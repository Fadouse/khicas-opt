"""CG50 simplification contracts. No calculator input corpus is used."""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CAS = ROOT / 'src/cas'
BOUNDS = CAS / 'simplify_bounds.h'
PAIRS = CAS / 'simplify_pairs.inc'
COLUMNS = CAS / 'simplify_columns.inc'
LIST = CAS / 'simplify_list.inc'
CONTROL = CAS / 'simplify_control.inc'
SCAN = CAS / 'simplify_scan.inc'
STORAGE = CAS / 'simplify_storage.inc'
HEADERS = [BOUNDS, PAIRS, COLUMNS, LIST, CONTROL, SCAN, STORAGE]
LEAN = HERE / 'Simplify.lean'

# Every loop is checked with unwinding assertions. Small object layouts
# complement the unrestricted transition proofs in simplify.c and Lean.
UNWIND = {'simplify.c': 12, 'pairs.c': 7, 'columns.c': 6, 'lists.c': 9,
          'scope.cpp': 4, 'scan.cpp': 12,
          'list_span.c': 8, 'pair_span.c': 8, 'column_span.c': 8, 'storage_span.c': 8}
# The transformed loops have explicit base, inductive and ranking obligations.
# These counts prevent accidentally running an uninstrumented or partial check.
LOOPS = {'full_list_span': 1, 'full_align': 1, 'full_order': 2, 'full_find': 2, 'full_column': 1,
         'full_storage': 1}
ENTRY_UNWIND = {'scan_fraction': 16, 'scan_cycle': 36}
UNSIGNED = ('--unsigned-overflow-check',)
CHECKS = [
    *((HERE / 'simplify.c', name, UNSIGNED) for name in
      ('scan_step', 'simplify_scope', 'memo_slot', 'shift_limits', 'expansion', 'list_budget', 'pair_bounds',
       'retries', 'trig_split', 'scratch_span')),
    # cas_magnitude intentionally uses modular 32-bit subtraction at INT_MIN.
    (HERE / 'simplify.c', 'branch_index', ('--conversion-check',)),
    (HERE / 'simplify.c', 'powers', ('--z3',)),
    (HERE / 'simplify.c', 'degrees_and_shape', ('--z3', *UNSIGNED)),
    *((HERE / 'pairs.c', name, UNSIGNED) for name in ('align_pairs', 'order_pairs', 'find_pair')),
    (HERE / 'columns.c', 'column_read', UNSIGNED),
    (HERE / 'lists.c', 'list_map', UNSIGNED),
    (HERE / 'lists.c', 'list_invalid', UNSIGNED),
    (HERE / 'scope.cpp', 'scope_cpp', UNSIGNED),
    (HERE / 'list_span.c', 'full_list_span', ('--z3', *UNSIGNED)),
    (HERE / 'storage_span.c', 'full_storage', ('--z3', *UNSIGNED)),
    (HERE / 'column_span.c', 'full_column', ('--z3', *UNSIGNED)),
    *((HERE / 'pair_span.c', name, ('--z3', *UNSIGNED))
      for name in ('full_align', 'full_order', 'full_find')),
    *((HERE / 'scan.cpp', name, UNSIGNED) for name in
      ('scan_head', 'scan_atom', 'scan_descendants', 'scan_fraction', 'scan_container', 'scan_cycle')),
]

INPUTS = [*HEADERS, *[HERE / name for name in UNWIND], LEAN, Path(__file__).resolve(),
          CAS / 'kgen.cc', CAS / 'gen.h', CAS / 'kglobal.cc',
          CAS / 'ksubst.cc', CAS / 'ksymbolic.cc', CAS / 'simplify.h', CAS / 'scalar.h',
          ROOT / 'src/ui/main.cc', ROOT / 'src/ui/zdisplay.cc']

EDITS = [
    ('scratch_span', BOUNDS, '!cas_stack_alias(address + (bytes - 1))', '1'),
    ('branch_index', BOUNDS, 'rounded <= 2147483647.0', 'rounded < 2147483647.0'),
    ('trig_split', BOUNDS, 'e % 2', 'e % 3'),
    ('retries', BOUNDS, '--r->left;', 'r->left = r->left;'),
    ('full_list_span', LIST, 'scratch[i] = src[i];', 'scratch[i] = 0;'),
    ('full_order', PAIRS, 'cas_pair_swap(keys[j], keys[j + 1]);', ''),
    ('full_storage', STORAGE, 'cas_buffer_free(cells);', ''),
    ('full_column', COLUMNS, 'j < n ?', 'j <= n ?'),
    ('list_budget', BOUNDS, 's->left -= n;', 's->left -= 1;'),
    ('scan_step', BOUNDS, 's->used == CAS_SCAN_DEPTH', 's->used > CAS_SCAN_DEPTH'),
    ('simplify_scope', BOUNDS, 'if (!r->depth) {', 'if (r->depth <= 1) {'),
    ('memo_slot', BOUNDS, 'slot + 1', 'slot + 2'),
    ('shift_limits', BOUNDS, 'delta < old - CAS_SHIFT_LIMIT', 'delta <= old - CAS_SHIFT_LIMIT'),
    ('expansion', BOUNDS, 'product ? a * b', 'product ? a + b'),
    ('powers', BOUNDS, 'n >= 9', 'n >= 8'),
    ('align_pairs', PAIRS, 'j < supplied', 'j <= supplied'),
    ('order_pairs', PAIRS, 'cas_pair_swap(values[j], values[j + 1]);', ''),
    ('find_pair', PAIRS, 'return (int)j + 1;', 'return (int)j;'),
    ('column_read', COLUMNS, '!n || n > width', 'n > width'),
    ('list_map', LIST, 'return !cas_list_stopped(ctx);', 'return 1;'),
    ('list_invalid', LIST, 'capacity != n', 'capacity < n'),
    ('scope_cpp', CONTROL, 'field = saved;', '(void)saved;'),
    ('scan_container', SCAN, 'g.subtype == _LIST__VECT', 'false'),
    ('scan_fraction', SCAN, 'den.val == 2', 'den.val == 3'),
    ('scan_atom', SCAN, 'return !is_undef(g);', 'return true;'),
    ('scan_head', SCAN, 'arg._VECTptr->size() != 2', 'arg._VECTptr->size() > 2'),
    ('scan_descendants', SCAN, '&(*g._VECTptr)[index]', '&(*g._VECTptr)[0]'),
]


def instrument(source, function, folder):
    """Build the 32-bit big-endian GOTO program and check its target ABI."""
    original, inst = folder / 'input.gb', folder / 'checked.gb'
    sdk = []
    if sys.platform == 'darwin':
        root = subprocess.check_output(['xcrun', '--show-sdk-path'], text=True).strip()
        sdk = ['-isystem', root + '/usr/include']
    commands = [
        ['goto-cc', '-m32', '-mbig-endian', '--function', function, *sdk,
         str(source), '-o', str(original)],
        ['goto-instrument', '--apply-loop-contracts', str(original), str(inst)],
        ['goto-instrument', '--show-symbol-table', str(inst)],
    ]
    for cmd in commands:
        result = subprocess.run(cmd, cwd=ROOT, timeout=90, text=True, capture_output=True)
        if result.returncode:
            raise RuntimeError((cmd, result.stdout[-500:], result.stderr[-1000:]))
    for key, expected in [('pointer_width', 32), ('int_width', 32), ('long_int_width', 32),
                          ('endianness', 2)]:
        field = re.search(r'Symbol[.]+: __CPROVER_architecture_' + key +
                          r'\n(?:[^\n]+\n)*?Value[.]+: \(.*?\)(\d+)\n', result.stdout)
        if not field or int(field[1]) != expected:
            raise AssertionError(('wrong GOTO target', key, expected))
    return inst


def require_induction(function, properties):
    if function not in LOOPS:
        return
    for expected in ('loop invariant before entry', 'loop invariant is preserved',
                     'decreases clause', 'instrumentation was not truncated'):
        found = {p['sourceLocation']['line'] for p in properties
                 if expected in p.get('description', '')}
        if len(found) < LOOPS[function]:
            raise AssertionError((function, 'missing loop checks', expected, found))


def lean_proofs(executable):
    """Check every theorem and inspect its transitive axiom dependencies."""
    source = LEAN.read_text()
    names, namespace = [], []
    for kind, name in re.findall(r'^(namespace|end|theorem) (\w+)', source, re.M):
        if kind == 'namespace':
            namespace.append(name)
        elif kind == 'end':
            if namespace.pop() != name:
                raise AssertionError(('unbalanced namespace', name))
        else:
            names.append('.'.join([*namespace[1:], name]))
    required = {'rollback', 'same_position', 'held_unchanged', 'semantics', 'no_nested_call',
                'pairs_stay_together', 'duplicates_stable', 'ordered_lookup_domain',
                'align_index', 'call_fuel', 'scan_terminates', 'saturated_power',
                'shortcut', 'rebase', 'factorial_shift', 'scalar_shift', 'DataTree.nested_shape',
                'DataTree.nested_held', 'DataTree.nested_rollback', 'DataTree.flat_agreement'}
    if not required <= set(names):
        raise AssertionError(('missing structural contracts', required - set(names)))
    audit = ''.join(f'#print axioms Simplify.{name}\n' for name in names)
    with tempfile.TemporaryDirectory(prefix='khicas-lean-') as tmp:
        path = Path(tmp) / 'Simplify.lean'
        path.write_text(source + '\n' + audit)
        run = subprocess.run([executable, '-DwarningAsError=true', str(path)],
                             capture_output=True, text=True, cwd=ROOT, timeout=120)
    if run.returncode or run.stderr:
        raise AssertionError((run.stdout, run.stderr))
    deps = {}
    for name, axioms in re.findall(
            r"'Simplify\.([\w.]+)' (?:does not depend on any axioms|depends on axioms:\s*\[([^]]*)\])",
            run.stdout):
        used = set(axioms.replace(',', ' ').split())
        if not used <= {'propext', 'Classical.choice', 'Quot.sound'}:
            raise AssertionError((name, 'unexpected Lean axiom', used))
        deps[name] = sorted(used)
    if set(deps) != set(names):
        raise AssertionError(('incomplete axiom audit', run.stdout))
    print(f'Lean checked {len(deps)} theorems and their axiom dependencies', flush=True)
    return deps
