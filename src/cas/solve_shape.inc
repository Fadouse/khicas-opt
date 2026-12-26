#include "cas_tree.inc"

// Raw quoted arguments reach has_op, substitution and variable discovery
// before any algebraic cost estimate. Inspect their shape without evaluation.
static KHICAS_SOLVE_ROM __attribute__((noinline)) bool solve_shape(const gen & input) {
  static_assert(CAS_SOLVE_NODES <= UINT16_MAX && CAS_SOLVE_TREE <= UCHAR_MAX,
                "solver frame fields");
  const gen * pending[unsigned(CAS_SOLVE_TREE) - 1];
  cas_frame stack[unsigned(CAS_SOLVE_TREE) - 1];
  cas_tree tree = {{1, CAS_SOLVE_NODES - 1}, 0, 0};
  const gen * node = &input;
  while (node) {
    const gen & g = *node;
    if (g.type == _SYMB) {
      const unary_function_ptr & op = g._SYMBptr->sommet;
      const gen & arg = g._SYMBptr->feuille;
      if (!op.ptr() || ((op == at_equal || op == at_equal2 || op == at_same || op == at_pow ||
                         op == at_division || op == at_binary_minus) &&
                        (arg.type != _VECT || arg._VECTptr->size() != 2)))
        return false;
      if (!cas_tree_unary(tree, CAS_SOLVE_TREE))
        return false;
      node = &arg;
    } else {
      node = cas_tree_next(tree, node, pending, stack, CAS_SOLVE_TREE);
    }
  }
  return !tree.scan.used;
}
