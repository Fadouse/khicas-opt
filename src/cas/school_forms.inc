// Read two or more c*sin(u)*cos(u) terms with exactly the same scalar
// factors. Keep the original denominator, including every excluded point.
static bool scaled_double_angles(const gen & e, gen & out, GIAC_CONTEXT) {
  if (!e.is_symb_of_sommet(at_plus) || e._SYMBptr->feuille.type != _VECT ||
      !angle_radian(contextptr))
    return false;
  const vecteur & sum = *e._SYMBptr->feuille._VECTptr;
  if (sum.size() < 2 || sum.size() > 6)
    return false;
  gen common, denominator, terms = 0;
  for (unsigned i = 0; i < sum.size(); ++i) {
    if (!sum[i].is_symb_of_sommet(at_prod) || sum[i]._SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & factors = *sum[i]._SYMBptr->feuille._VECTptr;
    if (factors.size() < 3 || factors.size() > 8)
      return false;
    gen k = 1, base = 1, den = 1;
    const gen *s = 0, *c = 0;
    for (const_iterateur p = factors.begin(); p != factors.end(); ++p) {
      if (p->is_symb_of_sommet(at_sin) && !s)
        s = &p->_SYMBptr->feuille;
      else if (p->is_symb_of_sommet(at_cos) && !c)
        c = &p->_SYMBptr->feuille;
      else if (p->is_symb_of_sommet(at_inv) && den == 1)
        den = p->_SYMBptr->feuille;
      else if (p->type == _INT_ && !p->subtype && p->val > 0)
        k = k * (*p);
      else if (scalar_kind(*p, true) == scalar_exact)
        base = base * (*p);
      else
        return false;
    }
    if (!s || !c || *s != *c || scalar_kind(*s, true) != scalar_exact || den == 1 ||
        is_exactly_zero(den) || (i && (common != base || denominator != den)))
      return false;
    if (!i) {
      if (scalar_kind(den) & (scalar_other | scalar_decimal))
        return false;
      common = base;
      denominator = den;
    }
    terms += k * symbolic(at_sin, 2 * (*s));
  }
  if (is_exactly_zero(terms))
    return false;
  out = symb_prod(common * terms, symb_inv(2 * denominator));
  return true;
}

// A real wave w divided by its magnitude is sign(w) only off its zeros.
// Match the actual denominator before any trigonometric cancellation.
static const gen * wave_ratio(const gen & g, GIAC_CONTEXT) {
  if (!g.is_symb_of_sommet(at_prod) || g._SYMBptr->feuille.type != _VECT)
    return 0;
  const vecteur & v = *g._SYMBptr->feuille._VECTptr;
  if (v.size() != 2 || !v[1].is_symb_of_sommet(at_inv))
    return 0;
  const gen & w = v[0];
  bool sine = w.is_symb_of_sommet(at_sin);
  if (!sine && !w.is_symb_of_sommet(at_cos))
    return 0;
  const gen & phase = w._SYMBptr->feuille;
  unsigned budget = 64;
  equation_polynomial_budget bound;
  if (!equation_polynomial_bound(phase, budget, 0, bound) || !is_zero(im(phase, contextptr)))
    return 0;
  const gen & d = v[1]._SYMBptr->feuille;
  if (d.is_symb_of_sommet(at_abs) && d._SYMBptr->feuille == w)
    return &w;
  if (!d.is_symb_of_sommet(at_pow))
    return 0;
  const gen & f = d._SYMBptr->feuille;
  if (f.type != _VECT || f._VECTptr->size() != 2 || f[1] != plus_one_half)
    return 0;
  gen other = symbolic(sine ? at_cos : at_sin, phase);
  return f[0] == 1 - symb_pow(other, 2) || f[0] == 1 - other * other ? &w : 0;
}

static bool simplify_wave_ratios(const gen & e, gen & out, GIAC_CONTEXT) {
  bool pair = e.is_symb_of_sommet(at_plus);
  const gen & f = e._SYMBptr->feuille;
  if (f.type != _VECT || f._VECTptr->size() != 2)
    return false;
  const gen * first = wave_ratio(pair ? f._VECTptr->front() : e, contextptr);
  if (!first)
    return false;
  gen test = *first, value = symbolic(at_sign, test);
  if (pair) {
    const gen * second = wave_ratio(f._VECTptr->back(), contextptr);
    if (!second || first->_SYMBptr->sommet == second->_SYMBptr->sommet ||
        first->_SYMBptr->feuille != second->_SYMBptr->feuille)
      return false;
    test = symbolic(at_sin, 2 * first->_SYMBptr->feuille);
    value += symbolic(at_sign, *second);
  }
  out = symb_when(symb_equal(test, 0), undef, value);
  return true;
}

// In a parametric derivative with x=asin(t), division by dx/dt often
// leaves an inverse of an inverse square root. Only cancel that root when
// every other denominator is known. Keep the open interval in the result.
static bool inverse_trig_term(const gen & e, const gen & t, const gen & root, unsigned depth = 0) {
  if (depth > 8)
    return false;
  if (school_number(e) || e == t || e == root)
    return true;
  if (e.type != _SYMB)
    return false;
  const gen & f = e._SYMBptr->feuille;
  if (e.is_symb_of_sommet(at_neg))
    return inverse_trig_term(f, t, root, depth + 1);
  if (e.is_symb_of_sommet(at_inv))
    return (school_number(f) && !is_exactly_zero(f)) || f == root;
  if (e.is_symb_of_sommet(at_asin) || e.is_symb_of_sommet(at_acos))
    return f == t;
  if (f.type != _VECT || f._VECTptr->empty())
    return false;
  const vecteur & v = *f._VECTptr;
  if (e.is_symb_of_sommet(at_pow))
    return v.size() == 2 && v[0] == root && v[1] == -1;
  if (!e.is_symb_of_sommet(at_plus) && !e.is_symb_of_sommet(at_prod))
    return false;
  for (unsigned i = 0; i < v.size(); ++i)
    if (!inverse_trig_term(v[i], t, root, depth + 1))
      return false;
  return true;
}

static bool inverse_trig_quotient(const gen & g, gen & out, GIAC_CONTEXT) {
  if (!g.is_symb_of_sommet(at_prod) || g._SYMBptr->feuille.type != _VECT ||
      !angle_radian(contextptr))
    return false;
  const vecteur & v = *g._SYMBptr->feuille._VECTptr;
  if (v.size() != 2 || !v[1].is_symb_of_sommet(at_inv) ||
      !v[1]._SYMBptr->feuille.is_symb_of_sommet(at_inv) ||
      (!has_op(v[0], *at_asin) && !has_op(v[0], *at_acos)))
    return false;
  const gen & root = v[1]._SYMBptr->feuille._SYMBptr->feuille;
  vecteur variables = lidnt(root);
  if (variables.size() != 1 || variables[0].type != _IDNT ||
      !is_assumed_real(variables[0], contextptr))
    return false;
  const gen & t = variables[0];
  if (root != symb_pow(1 - pow(t, 2, contextptr), plus_one_half) ||
      !inverse_trig_term(v[0], t, root))
    return false;
  gen value = ratnormal(v[0] * root, contextptr);
  if (is_undef(value) || is_inf(value) || taille(value, 64) >= 64)
    return false;
  out = symbolic(at_when, makesequence(symbolic(at_inferieur_strict, makesequence(symb_abs(t), 1)),
                                       value, undef));
  return true;
}

// A real exponential is positive, so the square root has no sign ambiguity.
static bool school_hyperbolic_pair(const gen & e, gen & out, GIAC_CONTEXT) {
  const gen * sum = &e;
  bool root = e.is_symb_of_sommet(at_pow);
  if (root) {
    const gen & f = e._SYMBptr->feuille;
    if (f.type != _VECT || f._VECTptr->size() != 2 || f._VECTptr->back() != plus_one_half)
      return false;
    sum = &f._VECTptr->front();
  }
  if (!sum->is_symb_of_sommet(at_plus) || sum->_SYMBptr->feuille.type != _VECT)
    return false;
  const vecteur & v = *sum->_SYMBptr->feuille._VECTptr;
  if (v.size() != 2)
    return false;
  unsigned j = v[0].is_symb_of_sommet(at_cosh) ? 0 : 1;
  if (!v[j].is_symb_of_sommet(at_cosh))
    return false;
  const gen & u = v[j]._SYMBptr->feuille;
  bool neg = v[1 - j].is_symb_of_sommet(at_neg);
  const gen & other = neg ? v[1 - j]._SYMBptr->feuille : v[1 - j];
  if (!other.is_symb_of_sommet(at_sinh) || other._SYMBptr->feuille != u ||
      scalar_kind(u, true) != scalar_exact || (root && !is_real(u, contextptr)))
    return false;
  gen t = neg ? -u : u;
  out = symb_exp(root ? t / 2 : t);
  return true;
}

// Linear combinations of logarithms of products of *known positive*
// variables. Keep exponents rational to handle exact square roots. No
// information about signs is inferred from the user's choice of variable.
struct log_monomials {
  gen name[6], exponent[6];
  int used;
  log_monomials() : used(0) {}

  bool collect(const gen & g, const gen & weight, GIAC_CONTEXT, unsigned depth = 0) {
    if (depth > 6 || !small_log_number(weight) || ctrl_c || interrupted)
      return false;
    if (g.type == _IDNT || (g.type == _INT_ && !g.subtype && g.val > 0)) {
      int j = 0;
      while (j < used && name[j] != g)
        ++j;
      if (j == used) {
        if (used == 6 || (g.type == _IDNT && !school_strict_bound(g, 0, true, contextptr)))
          return false;
        name[used++] = g;
      }
      exponent[j] += weight;
      return small_log_number(exponent[j]);
    }
    if (g.type != _SYMB)
      return false;
    const gen & f = g._SYMBptr->feuille;
    if (g.is_symb_of_sommet(at_inv))
      return collect(f, -weight, contextptr, depth + 1);
    if (f.type != _VECT || f._VECTptr->empty())
      return false;
    const vecteur & v = *f._VECTptr;
    if (g.is_symb_of_sommet(at_pow) && v.size() == 2 && v.front().type == _IDNT) {
      const gen & power = v.back();
      if (power != plus_one_half &&
          (power.type != _INT_ || power.subtype || power.val < -100 || power.val > 100))
        return false;
      return collect(v.front(), weight * power, contextptr, depth + 1);
    }
    if (!g.is_symb_of_sommet(at_prod) || v.size() > 6)
      return false;
    for (unsigned i = 0; i < v.size(); ++i)
      if (!collect(v[i], weight, contextptr, depth + 1))
        return false;
    return true;
  }

  bool read(const gen & g, gen & out, GIAC_CONTEXT) {
    const gen * sum = &g;
    gen scale = 1, base = 1;
    if (g.is_symb_of_sommet(at_prod) && g._SYMBptr->feuille.type == _VECT) {
      const vecteur & v = *g._SYMBptr->feuille._VECTptr;
      for (unsigned i = 0; i < v.size(); ++i) {
        const gen & p = v[i];
        if (p.is_symb_of_sommet(at_plus) && sum == &g)
          sum = &p;
        else if (small_log_number(p))
          scale = scale * p;
        else if (p.is_symb_of_sommet(at_inv)) {
          const gen & q = p._SYMBptr->feuille;
          if (small_log_number(q) && !is_exactly_zero(q))
            scale = scale / q;
          else if (q.is_symb_of_sommet(at_ln) && base == 1 && q._SYMBptr->feuille.type == _INT_ &&
                   q._SYMBptr->feuille.val > 1)
            base = q;
          else
            return false;
        } else
          return false;
      }
    }
    if (!sum->is_symb_of_sommet(at_plus) || sum->_SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & v = *sum->_SYMBptr->feuille._VECTptr;
    if (v.size() < 2 || v.size() > 6)
      return false;
    for (unsigned i = 0; i < v.size(); ++i) {
      gen k = 1, arg;
      if (!log_term(v[i], k, arg) || !collect(arg, k, contextptr))
        return false;
    }
    bool variables = false;
    for (int j = 0; j < used; ++j)
      variables |= name[j].type == _IDNT;
    if (!variables || !small_log_number(scale))
      return false; // rational logs already have a dedicated combiner
    // A change-of-base denominator calls for a single base-b logarithm
    // whenever the outer scale can be absorbed into small integer powers.
    if (base != 1) {
      for (int j = 0; j < used; ++j)
        exponent[j] = exponent[j] * scale;
      scale = 1;
    }
    unsigned nonzero = 0, last = 0;
    for (int j = 0; j < used; ++j)
      if (!is_exactly_zero(exponent[j])) {
        ++nonzero;
        last = j;
      }
    if (!nonzero) {
      out = 0;
      return true;
    }
    if (nonzero == 1) {
      out = school_scale(scale * exponent[last], symb_ln(name[last])) / base;
      return true;
    }
    gen num = 1, den = 1;
    gen common = base == 1 ? abs(exponent[last], contextptr) : plus_one;
    for (int j = 0; j < used; ++j)
      if (!is_exactly_zero(exponent[j]) && exponent[j] != common && exponent[j] != -common)
        common = 1;
    for (int j = 0; j < used; ++j) {
      gen p = exponent[j] / common;
      int limit = name[j].type == _INT_ ? 6 : 100;
      if (p.type != _INT_ || p.val < -limit || p.val > limit)
        return false;
      if (p.val > 0)
        num = name[j].type == _INT_ ? pow(name[j], p.val, contextptr) * num
                                    : num * pow(name[j], p.val, contextptr);
      if (p.val < 0)
        den = name[j].type == _INT_ ? pow(name[j], -p.val, contextptr) * den
                                    : den * pow(name[j], -p.val, contextptr);
    }
    out = school_scale(scale * common, symb_ln(num / den)) / base;
    return true;
  }
};
