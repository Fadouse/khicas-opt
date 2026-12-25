#include "solve_shape.inc"

// Large denominators remain symbolic inverses until isolation.
static KHICAS_SOLVE_ROM bool solve_inverse_size(const gen & term, const gen & rhs) {
  if (rhs.type != _INT_)
    return true;
  const gen & root = term.is_symb_of_sommet(at_neg) ? term._SYMBptr->feuille : term;
  if (!root.is_symb_of_sommet(at_pow))
    return true;
  const gen & args = root._SYMBptr->feuille;
  if (args.type != _VECT || args._VECTptr->size() != 2)
    return true;
  const gen & power = args._VECTptr->back();
  if (power.type == _FRAC && power._FRACptr->num == 1 && power._FRACptr->den.type == _INT_)
    return cas_solve_literal(rhs.val, power._FRACptr->den.val);
  const gen * inverse = &power;
  if (power.is_symb_of_sommet(at_prod) && power._SYMBptr->feuille.type == _VECT) {
    const vecteur & terms = *power._SYMBptr->feuille._VECTptr;
    if (terms.size() == 2 && terms.front() == 1)
      inverse = &terms.back();
  }
  if (inverse->is_symb_of_sommet(at_inv) && inverse->_SYMBptr->feuille.type == _INT_)
    return cas_solve_literal(rhs.val, inverse->_SYMBptr->feuille.val);
  return true;
}

// Top-level products and positive powers are split by solve_cleaned.
// Only charge a power of a sum when a parent actually needs its expansion.
static KHICAS_SOLVE_ROM bool solve_tree(const gen & e, unsigned & left, unsigned depth,
                                        unsigned functions, bool split) {
  if (!cas_solve_node(&left, depth))
    return false;
  if (e.type == _SYMB) {
    const symbolic & s = *e._SYMBptr;
    const gen & f = s.feuille;
    if (s.sommet == at_pow && f.type == _VECT && f._VECTptr->size() == 2) {
      const gen &base = f._VECTptr->front(), &power = f._VECTptr->back();
      if (power.type == _INT_) {
        bool direct = split && power.val > 0;
        if (cas_solve_dense(base.is_symb_of_sommet(at_plus), split, power.val))
          return false;
        return solve_tree(base, left, depth + 1, functions, direct);
      }
    }
    if (s.sommet == at_plus && f.type == _VECT && f._VECTptr->size() == 2) {
      const gen &a = f._VECTptr->front(), &b = f._VECTptr->back();
      if (!solve_inverse_size(a, b) || !solve_inverse_size(b, a))
        return false;
    }
    // Inverse sine and cosine also introduce endpoint/domain tests.
    if (s.sommet == at_asin || s.sommet == at_acos)
      functions += 2;
    if (s.sommet != at_plus && s.sommet != at_prod && s.sommet != at_neg && s.sommet != at_pow &&
        ++functions > CAS_SOLVE_FUNCTIONS)
      return false;
    return solve_tree(f, left, depth + 1, functions,
                      split && (s.sommet == at_prod || s.sommet == at_neg));
  }
  if (e.type == _VECT) {
    const vecteur & v = *e._VECTptr;
    for (unsigned i = 0; i < v.size(); ++i)
      if (!solve_tree(v[i], left, depth + 1, functions, split))
        return false;
  }
  return true;
}

// lvarx lists distinct symbols depending on the requested variable.
// A lone symbol can be isolated. Bound combinations before rationalization.
static KHICAS_SOLVE_ROM __attribute__((noinline)) bool solve_combination(const vecteur & vars) {
  if (vars.size() < 2)
    return true;
  unsigned cost = 1, absolute = 0;
  for (unsigned i = 0; i < vars.size(); ++i) {
    if (vars[i].type != _SYMB)
      continue;
    const symbolic & s = *vars[i]._SYMBptr;
    int order = 1;
    if (s.sommet == at_sin || s.sommet == at_cos || s.sommet == at_tan)
      order = 2;
    if (s.sommet == at_abs && ++absolute > CAS_SOLVE_ABS)
      return false;
    if (!cas_solve_branch(&cost, order))
      return false;
  }
  return true;
}

// Auxiliary substitutions are stored in triples (base, order, expression).
static KHICAS_SOLVE_ROM bool solve_radicals(const vecteur & triples, const gen * expr = 0) {
  if (triples.size() % 3)
    return false;
  unsigned cost = 1;
  for (unsigned i = 1; i < triples.size(); i += 3) {
    if (triples[i].type != _INT_)
      return false;
    if (cas_solve_branch(&cost, triples[i].val))
      continue;
    // A single isolated chain never combines independent root choices.
    if (!triples[i].val || !expr || lvar(*expr).size() != 1)
      return false;
    for (unsigned j = 3; j < triples.size(); j += 3)
      if (!contains(triples[j], triples[j - 1]))
        return false;
    return true;
  }
#ifdef KHICAS_OWNER_SLOTS
  if (triples.size() > 3 && !cas_require_room(cas_solve_elimination(cost)))
    return false;
#endif
  return true;
}

static KHICAS_SOLVE_ROM bool solve_result_fits(unsigned used, unsigned add, unsigned width) {
  if (!add)
    return true;
  unsigned bytes = cas_solve_result(used, add, width);
#ifdef KHICAS_OWNER_SLOTS
  return bytes && cas_require_room(bytes);
#else
  return bytes;
#endif
}

// Numeric first derivatives have zero partials for every identifier.
// Otherwise inspect all mixed partials, retaining just one vector at a time.
static KHICAS_SOLVE_ROM __attribute__((noinline)) bool
solve_linear(const vecteur & equations, const vecteur & vars, GIAC_CONTEXT) {
  bool identifiers = abs_calc_mode(contextptr) != 38;
  for (unsigned i = 0; i < vars.size(); ++i)
    identifiers = identifiers && vars[i].type == _IDNT;
  const gen input(equations);
  for (unsigned j = 0; j < vars.size(); ++j) {
    if (solve_stopped())
      return false;
    gen column = derive(input, vars[j], contextptr);
    if (identifiers && column.type == _VECT) {
      const vecteur & values = *column._VECTptr;
      unsigned i = 0;
      while (i < values.size() && values[i].type == _INT_)
        ++i;
      if (i == values.size())
        continue;
    }
    for (unsigned k = 0; k < vars.size(); ++k)
      if (solve_stopped() || !is_zero(derive(column, vars[k], contextptr), contextptr))
        return false;
  }
  return true;
}

// Square systems and factored systems share the same input checks.
static KHICAS_SOLVE_ROM bool solve_rhs(const gen & rhs, unsigned n, vecteur & b, bool & matrix) {
  const vecteur & v = *rhs._VECTptr;
  matrix = ckmatrix(v);
  switch (cas_solve_rhs(n, v.size(), matrix ? v.front()._VECTptr->size() : 0)) {
  case RHS_VECTOR:
    b = vecteur(1, rhs);
    break;
  case RHS_ROW:
    b = v;
    break;
  case RHS_COLUMNS:
    b = mtran(v);
    break;
  default:
    return false;
  }
  return ckmatrix(b) && b.front()._VECTptr->size() == n;
}
