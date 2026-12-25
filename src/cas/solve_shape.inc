#include "cas_tree.inc"

// Raw quoted arguments reach has_op, substitution and variable discovery
// before any algebraic cost estimate. Inspect their shape without evaluation.
static KHICAS_SOLVE_ROM __attribute__((noinline)) bool solve_shape(const gen & input) {
  const gen * pending[unsigned(CAS_SOLVE_TREE)];
  unsigned cursor[unsigned(CAS_SOLVE_TREE)];
  cas_scan scan = {1, CAS_SOLVE_NODES - 1};
  pending[0] = &input;
  cursor[0] = 0;
  while (scan.used) {
    unsigned top = scan.used - 1;
    const gen & g = *pending[top];
    if (!cursor[top] && g.type == _SYMB) {
      const unary_function_ptr & op = g._SYMBptr->sommet;
      const gen & arg = g._SYMBptr->feuille;
      if (!op.ptr() || ((op == at_equal || op == at_equal2 || op == at_same || op == at_pow ||
                         op == at_division || op == at_binary_minus) &&
                        (arg.type != _VECT || arg._VECTptr->size() != 2)))
        return false;
    }
    if (cas_tree_step(&scan, pending, cursor, CAS_SOLVE_TREE) == CAS_STOP)
      return false;
  }
  return true;
}
