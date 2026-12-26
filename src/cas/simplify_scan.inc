#include "cas_tree.inc"

// A list can contain intentionally held computations. Accept a small,
// explicit scalar grammar at EVERY node. New operators are inert by default.
// The caller additionally validates binary arity for all modes.
static bool simplify_data_node(const gen & g, const gen * parent) {
  switch (g.type) {
  case _INT_:
    return !g.subtype;
  case _IDNT:
  case _DOUBLE_:
    return !is_undef(g);
  case _ZINT:
  case _FRAC:
  case _CPLX:
    return true;
  case _VECT:
    // The arithmetic collector marks sorted operands. A vector with the
    // same tag elsewhere is still opaque, including in held commands.
    return !g.subtype || g.subtype == _SEQ__VECT ||
           (g.subtype == _SORTED__VECT && parent &&
            (parent->is_symb_of_sommet(at_plus) || parent->is_symb_of_sommet(at_prod)));
  case _SYMB:
    break;
  default:
    return false;
  }
  const unary_function_ptr & op = g._SYMBptr->sommet;
  const gen & arg = g._SYMBptr->feuille;
  if (op == at_plus || op == at_prod)
    return arg.type == _VECT && !arg._VECTptr->empty();
  if (op == at_division || op == at_binary_minus || op == at_pow)
    return true;
  return arg.type != _VECT &&
         (op == at_neg || op == at_inv || op == at_sqrt || op == at_ln || op == at_exp ||
          op == at_abs || op == at_sin || op == at_cos || op == at_tan || op == at_asin ||
          op == at_acos || op == at_atan || op == at_sinh || op == at_cosh ||
          op == at_tanh || op == at_factorial);
}

// Inspect syntax before recursive preprocessing. The explicit DFS stack
// borrows gen pointers; it neither copies expressions nor expands powers.
// Heuristic recursion needs a tighter bound than a syntax-only depth limit.
static bool simplify_preflight(const gen & input, bool & large_power, bool data = false) {
  static_assert(CAS_SCAN_NODES <= UINT16_MAX && CAS_SCAN_DEPTH <= UCHAR_MAX &&
                    CAS_FUNCTION_DEPTH <= UCHAR_MAX,
                "simplifier frame fields");
  const gen * pending[unsigned(CAS_SCAN_DEPTH) - 1];
  cas_frame stack[unsigned(CAS_SCAN_DEPTH) - 1];
  cas_tree tree = {{1, CAS_SCAN_NODES - 1}, 0, 0};
  const gen *node = &input, *symbolic_parent = 0;
  bool variable_power = false, logarithm = false;
  large_power = false;
  while (node) {
    const gen & g = *node;
    if (data && !simplify_data_node(g, symbolic_parent))
      return false;
    if (g.type == _SYMB) {
      const unary_function_ptr & op = g._SYMBptr->sommet;
      const gen & arg = g._SYMBptr->feuille;
      if (!op.ptr() || ((op == at_pow || op == at_division || op == at_binary_minus ||
                         op == at_equal) && (arg.type != _VECT || arg._VECTptr->size() != 2)))
        return false;
      if (op == at_ln)
        logarithm = true;
      if (op != at_plus && op != at_prod && op != at_neg && op != at_inv && op != at_division &&
          op != at_equal) {
        if (++tree.functions > CAS_FUNCTION_DEPTH)
          return false;
      }
      if (op == at_pow) {
        const vecteur & p = *arg._VECTptr;
        if ((p[1].type == _IDNT || p[1].type == _SYMB) &&
            (p[0].type == _IDNT || p[0].type == _SYMB))
          variable_power = true;
        // Match a half using tags only. Structural equality could recurse
        // into an as yet uninspected fraction, outside the DFS budget.
        bool half = input.type == _SYMB && p[1].type == _FRAC &&
                    p[1]._FRACptr->num.type == _INT_ && p[1]._FRACptr->num.val == 1 &&
                    p[1]._FRACptr->den.type == _INT_ && p[1]._FRACptr->den.val == 2;
        if (half && p[0].is_symb_of_sommet(at_inv))
          large_power = true;
        // sqrt(a*b) and sqrt(a)*sqrt(b) can differ by a sign. Never
        // choose a branch for two symbolic factors from a test point.
        if (half && p[0].is_symb_of_sommet(at_prod) &&
            p[0]._SYMBptr->feuille.type == _VECT) {
          const vecteur & factors = *p[0]._SYMBptr->feuille._VECTptr;
          if (factors.size() > CAS_SCAN_NODES)
            return false;
          unsigned unknown = 0;
          for (unsigned j = 0; j < factors.size(); ++j)
            if ((factors[j].type == _IDNT || factors[j].type == _SYMB) && ++unknown > 1) {
              large_power = true;
              break;
            }
        }
        if (p[1].type == _INT_ && (p[1].val >= 64 || p[1].val <= -64) &&
            p[0].type == _SYMB)
          large_power = true;
      }
      if (!cas_tree_unary(tree, CAS_SCAN_DEPTH))
        return false;
      symbolic_parent = node;
      node = &arg;
    } else {
      symbolic_parent = 0;
      node = cas_tree_next(tree, node, pending, stack, CAS_SCAN_DEPTH);
    }
  }
  if (tree.scan.used)
    return false;
  // Keep factored logarithmic products with variable powers. Converting
  // u^v to exp(v*ln(u)) inside an existing product can duplicate v at
  // every level and change the domain of a real expression.
  if (variable_power && logarithm && input.is_symb_of_sommet(at_prod))
    large_power = true;
  return true;
}

static bool simplify_container(const gen & g) {
  return g.type == _VECT && (!g.subtype || g.subtype == _LIST__VECT ||
                             g.subtype == _VECTOR__VECT || g.subtype == _MATRIX__VECT);
}

static bool simplify_data_held(const gen *cell) {
  if (cell->type == _VECT)
    return !simplify_container(*cell);
  if (cell->type != _SYMB && cell->type != _FRAC)
    return true;
  bool large = false;
  return !simplify_preflight(*cell, large, true) || large;
}
