// Included inside namespace giac. Only ordinary scalar arithmetic can use
// ratnormal directly. Exclude programs, matrices, units and symbolic powers.
enum scalar_flags { scalar_exact = 0, scalar_decimal = 1, scalar_function = 2, scalar_other = 4 };

static unsigned classify_scalar(const gen & g, bool polynomial, unsigned & budget, unsigned depth) {
  if (!budget || depth > 32)
    return scalar_other;
  --budget;
  switch (g.type) {
  case _INT_:
    return g.subtype ? scalar_other : scalar_exact;
  case _ZINT:
    return scalar_exact;
  case _IDNT:
    return is_inf(g) || is_undef(g) || g == cst_pi ? scalar_other : scalar_exact;
  case _DOUBLE_:
    return is_inf(g) || is_undef(g) ? scalar_other : scalar_decimal;
  case _FRAC:
    return g._FRACptr->num.is_integer() && g._FRACptr->den.is_integer() ? scalar_exact
                                                                        : scalar_other;
  case _SYMB:
    break;
  default:
    return scalar_other;
  }
  const unary_function_ptr & op = g._SYMBptr->sommet;
  const gen & arg = g._SYMBptr->feuille;
  if (op == at_neg || (op == at_inv && !polynomial))
    return classify_scalar(arg, polynomial, budget, depth + 1);
  if (op == at_pow && arg.type == _VECT && arg._VECTptr->size() == 2) {
    const gen & n = arg._VECTptr->back();
    if (n.type == _INT_ && (!polynomial || n.val >= 0))
      return classify_scalar(arg._VECTptr->front(), polynomial, budget, depth + 1);
    if (n.type == _FRAC)
      return scalar_function | classify_scalar(arg._VECTptr->front(), false, budget, depth + 1);
    return scalar_other;
  }
  if ((op == at_prod || op == at_plus) && arg.type == _VECT) {
    unsigned kind = scalar_exact;
    const vecteur & v = *arg._VECTptr;
    for (const_iterateur it = v.begin(); it != v.end(); ++it) {
      kind |= classify_scalar(*it, polynomial, budget, depth + 1);
      if (kind & scalar_other)
        break;
    }
    return kind;
  }
  if (op == at_ln || op == at_exp || op == at_abs || op == at_sin || op == at_cos || op == at_tan)
    return scalar_function | classify_scalar(arg, false, budget, depth + 1);
  return scalar_other;
}

static unsigned scalar_kind(const gen & g, bool polynomial = false) {
  unsigned budget = 1024;
  return classify_scalar(g, polynomial, budget, 0);
}
