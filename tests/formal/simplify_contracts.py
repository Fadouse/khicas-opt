"""CG50 simplification contracts. No calculator input corpus is used."""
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
SUMMARY = CAS / 'simplify_ops.inc'
STORAGE = CAS / 'simplify_storage.inc'
TREE = CAS / 'cas_tree.inc'
HEADERS = [BOUNDS, TREE, PAIRS, COLUMNS, LIST, CONTROL, SCAN, SUMMARY, STORAGE]
LEAN = HERE / 'Simplify.lean'

# Every loop is checked with unwinding assertions. Small object layouts
# complement the unrestricted transition proofs in simplify.c and Lean.
UNWIND = {'simplify.c': 12, 'pairs.c': 7, 'columns.c': 6, 'lists.c': 9,
          'scope.cpp': 4, 'scan.cpp': 12, 'tree.cpp': 2, 'summary.cpp': 3,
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
    *((HERE / 'summary.cpp', name, ('--cpp11', *UNSIGNED))
      for name in ('summary_operators', 'summary_walk')),
    (HERE / 'list_span.c', 'full_list_span', ('--z3', *UNSIGNED)),
    (HERE / 'storage_span.c', 'full_storage', ('--z3', *UNSIGNED)),
    (HERE / 'column_span.c', 'full_column', ('--z3', *UNSIGNED)),
    *((HERE / 'pair_span.c', name, ('--z3', *UNSIGNED))
      for name in ('full_align', 'full_order', 'full_find')),
    *((HERE / 'tree.cpp', name, ('--cpp11', '--conversion-check', *UNSIGNED))
      for name in ('scan_enter', 'scan_saved', 'scan_single')),
    *((HERE / 'scan.cpp', name, ('--cpp11', *UNSIGNED)) for name in
      ('scan_head', 'scan_sorted', 'scan_atom', 'scan_descendants', 'scan_fraction', 'scan_container', 'scan_cycle')),
]

INPUTS = [*HEADERS, *[HERE / name for name in UNWIND], LEAN, Path(__file__).resolve(),
          CAS / 'kgen.cc', CAS / 'gen.h', CAS / 'kglobal.cc',
          CAS / 'ksubst.cc', CAS / 'ksymbolic.cc', CAS / 'simplify.h', CAS / 'scalar.h',
          ROOT / 'src/ui/main.cc', ROOT / 'src/ui/zdisplay.cc']

EDITS = [
    ('summary_operators', SUMMARY, 'op == at_surd || op == at_NTHROOT', 'op == at_surd'),
    ('summary_walk', SUMMARY, 'cost < 257 ? cost : 257', 'cost < 257 ? cost : 128'),
    ('scratch_span', BOUNDS, '!cas_stack_alias(address + (bytes - 1))', '1'),
    ('branch_index', BOUNDS, 'rounded <= 2147483647.0', 'rounded < 2147483647.0'),
    ('trig_split', BOUNDS, 'e % 2', 'e % 3'),
    ('retries', BOUNDS, '--r->left;', 'r->left = r->left;'),
    ('full_list_span', LIST, 'scratch[i] = src[i];', 'scratch[i] = 0;'),
    ('full_order', PAIRS, 'cas_pair_swap(keys[j], keys[j + 1]);', ''),
    ('full_storage', STORAGE, 'cas_buffer_free(cells);', ''),
    ('full_column', COLUMNS, 'j < n ?', 'j <= n ?'),
    ('list_budget', BOUNDS, 's->left -= n;', 's->left -= 1;'),
    ('scan_step', CAS / 'cas_bounds.h', 's->used == limit', 's->used > limit'),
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
    ('scan_sorted', SCAN, 'g.subtype == _SORTED__VECT && parent', 'false && parent'),
    ('scan_atom', SCAN, 'return !is_undef(g);', 'return true;'),
    ('scan_head', SCAN, 'arg._VECTptr->size() != 2', 'arg._VECTptr->size() > 2'),
    ('scan_enter', TREE, 'if (next < width)', 'if (next <= width)'),
    ('scan_saved', TREE, 'tree.functions = f.functions;', 'tree.functions = 0;'),
    ('scan_single', TREE, '&cursor, 1, limit', '&cursor, 0, limit'),
    ('scan_descendants', TREE, '&(*g._VECTptr)[index]', '&(*g._VECTptr)[0]'),
]


REQUIRED = {
    'rollback', 'same_position', 'held_unchanged', 'semantics', 'no_nested_call',
    'pairs_stay_together', 'duplicates_stable', 'ordered_lookup_domain',
    'SyntaxSpan.operator_bits', 'SyntaxSpan.capped_size', 'SyntaxSpan.cutoff',
    'SyntaxSpan.early_exit', 'SyntaxSpan.cost_bound', 'SyntaxSpan.cost_fits',
    'align_index', 'call_fuel', 'scan_terminates', 'saturated_power',
    'shortcut', 'rebase', 'factorial_shift', 'scalar_shift', 'DataTree.nested_shape',
    'DataTree.nested_held', 'DataTree.nested_rollback', 'DataTree.flat_agreement',
}
