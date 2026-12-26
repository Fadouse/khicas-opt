"""Device solver budgets, C++ scope integration and general Lean contracts."""
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAS = HERE.parents[1] / 'src/cas'
BOUNDS = CAS / 'solve_bounds.h'
CONTROL = CAS / 'solve_control.inc'
SHAPE = CAS / 'solve_shape.inc'
ROWS = CAS / 'solve_rows.inc'
AUGMENTED = CAS / 'solve_augmented.inc'
LOOKUP = CAS / 'identifier_lookup.inc'
HEADERS = [BOUNDS, CONTROL, SHAPE, ROWS, AUGMENTED, LOOKUP, CAS / 'solve_scan.inc']
ENTRY_UNWIND = {'solve_shape_cycle': 66, 'augmented': 6, 'lookup_null': 6, 'lookup_context': 6}
LEAN = HERE / 'Solve.lean'
INPUTS = [*HEADERS, CAS / 'zsolve.cc', CAS / 'zschool.cc', CAS / 'school_algebra.inc',
          CAS / 'yderive.cc', CAS / 'yidentificateur.cc', CAS / 'kglobal.cc', CAS / 'global.h',
          LEAN, Path(__file__).resolve()]
UNSIGNED = ('--unsigned-overflow-check',)
CHECKS = [
    (HERE / 'identifier_lookup.cpp', 'lookup_null', UNSIGNED),
    (HERE / 'identifier_lookup.cpp', 'lookup_context', UNSIGNED),
    (HERE / 'solve_augmented.cpp', 'augmented', UNSIGNED),
    (HERE / 'solve_bounds.c', 'solve_signs', UNSIGNED),
    (HERE / 'scan.cpp', 'solve_shape_head', ('--cpp11', *UNSIGNED)),
    (HERE / 'scan.cpp', 'solve_shape_cycle', ('--cpp11', *UNSIGNED)),
    (HERE / 'solve_rows.cpp', 'solve_row_read', UNSIGNED),
    *((HERE / 'solve_bounds.c', name, UNSIGNED)
      for name in ('solve_entry', 'solve_tree_step', 'solve_dense', 'solve_rhs_shape',
                   'solve_coefficients', 'solve_elimination')),
    *((HERE / 'solve_bounds.c', name, ('--z3', *UNSIGNED))
      for name in ('solve_branch', 'solve_rows', 'solve_integer', 'solve_storage', 'solve_workspace',
                   'solve_result')),
    (HERE / 'solve_scope.cpp', 'solve_scope_cpp', UNSIGNED),
]
EDITS = [
    ('lookup_null', LOOKUP, 'if (!contextptr)', 'if (contextptr)'),
    ('lookup_context', LOOKUP, 'python_compat(contextptr) ? 2 : 0', 'python_compat(contextptr) ? 1 : 0'),
    ('solve_result', BOUNDS, '(used + add) * width * 32', 'add * width * 32'),
    ('solve_coefficients', BOUNDS, 'degree + 1', 'degree'),
    ('solve_elimination', BOUNDS, 'branches > CAS_SOLVE_BRANCHES', 'branches >= CAS_SOLVE_BRANCHES'),
    ('solve_workspace', BOUNDS, '5 * 8 * cols', '4 * 8 * cols'),
    ('solve_storage', BOUNDS, 'vars >= CAS_SOLVE_NODES', 'vars > CAS_SOLVE_NODES'),
    ('solve_rhs_shape', BOUNDS, 'rows == 1 && width == n', 'rows == 1'),
    ('augmented', AUGMENTED, 'values[n] = x[i];', 'values[n] = x[0];'),
    ('solve_signs', BOUNDS, 'if (n % 2)', 'if (n % 3)'),
    ('solve_row_read', ROWS, 'i >= expected', 'i > expected'),
    ('solve_shape_head', SHAPE, 'arg._VECTptr->size() != 2', 'arg._VECTptr->size() > 2'),
    ('solve_entry', BOUNDS, 'if (!r->depth)', 'if (r->depth <= 1)'),
    ('solve_tree_step', BOUNDS, 'depth >= CAS_SOLVE_TREE', 'depth > CAS_SOLVE_TREE'),
    ('solve_dense', BOUNDS, '!(split && exponent > 0)', '1'),
    ('solve_branch', BOUNDS, '*cost *= factor;', '*cost = factor;'),
    ('solve_rows', BOUNDS, 'add > limit - used', 'add >= limit - used'),
    ('solve_integer', BOUNDS, 'base /= 2;', 'base /= 4;'),
    ('solve_scope_cpp', CONTROL, 'cas_limit_hit = true;', 'cas_limit_hit = false;'),
]
REQUIRED = {
    'lookup_prefix', 'lookup_all', 'lookup_bound', 'lookup_python', 'lookup_pair',
    'balanced', 'fuel', 'finite_calls', 'sticky', 'no_room', 'exhausted', 'at_capacity',
    'refuse_ne_empty', 'exact_success', 'branch_propagation', 'columns_equivalent',
    'detects_mixed', 'column_cells', 'bounded_product', 'branch_refusal', 'constant_skip',
    'augmented_equivalent', 'augmented_bounds', 'row_bounds', 'negative_power',
    'positive_power', 'sign_complete', 'signs_unique',
}
