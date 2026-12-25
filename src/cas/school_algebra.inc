// Shared fast paths for small real exam expressions. Inspect only bounded
// trees with rational coefficients. Do not cancel variable denominators.
namespace {
  bool school_scalar(const gen & x, GIAC_CONTEXT, bool allow_complex = false) {
    return x.type == _IDNT && x != cst_pi && !is_inf(x) && !is_undef(x) &&
           (allow_complex || (!complex_mode(contextptr) && !complex_variables(contextptr))) &&
           !approx_mode(contextptr) && !step_infolevel(contextptr) && !xcas_mode(contextptr) &&
           calc_mode(contextptr) != 1 && !ctrl_c && !interrupted;
  }

  bool unbound_symbol(const gen & x, GIAC_CONTEXT) {
    for (const context * c = contextptr; c; c = c->previous)
      if (c->tabptr && c->tabptr->find(x._IDNTptr->id_name) != c->tabptr->end())
        return false;
    return true;
  }

  // Limit the work before any expansion, even for unevaluated powers of
  // constants. Nested powers cost their full multiplicity.
  bool small_algebra(const gen & e, const gen & x, int & budget, bool halves, unsigned depth = 0) {
    if (depth > 9 || --budget < 0)
      return false;
    if (e.type == _INT_)
      return !e.subtype;
    if (e.type == _FRAC)
      return e._FRACptr->num.type == _INT_ && e._FRACptr->den.type == _INT_ &&
             e._FRACptr->den.val > 0;
    if (e.type == _IDNT)
      return e == x;
    if (e.type != _SYMB)
      return false;
    const unary_function_ptr & op = e._SYMBptr->sommet;
    const gen & f = e._SYMBptr->feuille;
    if (op == at_neg)
      return small_algebra(f, x, budget, halves, depth + 1);
    if (op == at_inv)
      return school_number(f) && !is_exactly_zero(f) &&
             small_algebra(f, x, budget, halves, depth + 1);
    if (f.type != _VECT || f._VECTptr->empty())
      return false;
    const vecteur & v = *f._VECTptr;
    if (op == at_pow && v.size() == 2) {
      const gen & n = v.back();
      if (halves && n.type == _FRAC)
        return v.front() == x && n._FRACptr->den == 2 && n._FRACptr->num.type == _INT_ &&
               n._FRACptr->num.val > 0 && n._FRACptr->num.val <= 59;
      if (n.type != _INT_ || n.subtype || n.val <= 0 || n.val > 30)
        return false;
      if (v.front() == x)
        return true;
      // Expanding (sqrt(x))^2 could erase a domain restriction.
      if (halves || n.val > 6)
        return false;
      int before = budget;
      if (!small_algebra(v.front(), x, budget, false, depth + 1))
        return false;
      budget -= (n.val - 1) * (before - budget);
      return budget >= 0;
    }
    if (op != at_plus && op != at_prod && (halves || op != at_binary_minus || v.size() != 2))
      return false;
    for (unsigned i = 0; i < v.size(); ++i)
      if (!small_algebra(v[i], x, budget, halves, depth + 1))
        return false;
    return true;
  }
} // namespace

bool school_differentiate(const gen & e, const gen & x, int order, gen & out, GIAC_CONTEXT) {
  if (e.type != _SYMB || order < 1 || order > 8 || !school_scalar(x, contextptr))
    return false;
  int budget = 56;
  if (!small_algebra(e, x, budget, true))
    return false;
  power_sum q;
  if (!q.read(e, x) || q.odd)
    return false;
  power_sum d;
  bool fractional = false;
  for (int i = 0; i < q.count; ++i) {
    int p = q.p[i];
    gen c = q.c[i];
    for (int k = 0; k < order; ++k) {
      if (!p) {
        c = 0;
        break;
      }
      c = c * rate(p);
      p -= unit_power;
    }
    if (p % unit_power)
      fractional = true;
    if (!d.add(c, p))
      return false;
  }
  if (q.fractional && !fractional)
    return false;
  out = d.expression(x, false, contextptr);
  return !is_undef(out);
}

bool school_substitute(const gen & e, const gen & x, const gen & a, gen & out, GIAC_CONTEXT) {
  if (e.type != _SYMB || (a.type != _INT_ && a.type != _FRAC) || !school_scalar(x, contextptr))
    return false;
  // A derivative may be guarded at a rational contact point. Resolve an
  // exact comparison first, so substitution never visits the other branch.
  if (e.is_symb_of_sommet(at_when) && e._SYMBptr->feuille.type == _VECT && school_number(a)) {
    const vecteur & branches = *e._SYMBptr->feuille._VECTptr;
    if (branches.size() == 3 && branches[0].type == _SYMB &&
        branches[0]._SYMBptr->feuille.type == _VECT) {
      const vecteur & cond = *branches[0]._SYMBptr->feuille._VECTptr;
      if (cond.size() == 2) {
        const unary_function_ptr & op = branches[0]._SYMBptr->sommet;
        if (op != at_equal && op != at_inferieur_strict && op != at_superieur_strict)
          return false;
        gen values[2];
        for (unsigned j = 0; j < 2; ++j) {
          if (cond[j] == x)
            values[j] = a;
          else if (cond[j].is_symb_of_sommet(at_abs) && cond[j]._SYMBptr->feuille == x)
            values[j] = abs(a, contextptr);
          else if (school_number(cond[j]))
            values[j] = cond[j];
          else
            return false;
        }
        bool take = op == at_equal ? values[0] == values[1]
                    : op == at_inferieur_strict
                        ? is_strictly_greater(values[1], values[0], contextptr)
                        : is_strictly_greater(values[0], values[1], contextptr);
        out = subst(branches[take ? 1 : 2], x, a, false, contextptr);
        return true;
      }
    }
  }
  int budget = 52;
  if (!small_algebra(e, x, budget, true) || !small_algebra(a, x, budget, true))
    return false;
  power_sum q;
  if (!q.read(e, x) || q.odd || (q.fractional && !is_positive(a, contextptr)))
    return false;
  gen s = 0;
  for (int i = 0; i < q.count; ++i) {
    if (q.p[i] < 0)
      return false;
    gen value = q.p[i] ? endpoint_power(a, q.p[i], contextptr) : gen(1);
    s += q.c[i] * value;
  }
  if (!school_number(s))
    return false;
  out = s;
  return true;
}

// Closed expressions in Q[i,sqrt(d)] only. This test must succeed before
// taking real and imaginary parts, which is costly on a general expression.
namespace {
  bool numeric_surd(const gen & g, unsigned depth = 0) {
    if (depth > 5)
      return false;
    if (g.type == _INT_)
      return !g.subtype && g.val >= -100000 && g.val <= 100000;
    if (g.type == _FRAC)
      return g._FRACptr->num.type == _INT_ && g._FRACptr->den.type == _INT_ &&
             g._FRACptr->den.val > 0;
    if (g.type == _CPLX)
      return numeric_surd(*g._CPLXptr, depth + 1) && numeric_surd(*(g._CPLXptr + 1), depth + 1);
    if (g.type != _SYMB)
      return false;
    const gen & f = g._SYMBptr->feuille;
    if (g.is_symb_of_sommet(at_inv))
      return f.type == _INT_ && !f.subtype && f.val;
    if (g.is_symb_of_sommet(at_neg))
      return numeric_surd(f, depth + 1);
    if (f.type != _VECT || f._VECTptr->empty() || f._VECTptr->size() > 5)
      return false;
    if (g.is_symb_of_sommet(at_pow))
      return f._VECTptr->size() == 2 && f._VECTptr->back() == plus_one_half &&
             f._VECTptr->front().type == _INT_ && f._VECTptr->front().val > 0 &&
             f._VECTptr->front().val <= 100000;
    if (!g.is_symb_of_sommet(at_plus) && !g.is_symb_of_sommet(at_prod))
      return false;
    for (const_iterateur i = f._VECTptr->begin(); i != f._VECTptr->end(); ++i)
      if (!numeric_surd(*i, depth + 1))
        return false;
    return true;
  }

  // Keep signs independently of squares. Each component must be a
  // rational multiple of at most one positive square root.
  bool surd_component(const gen & value, gen & square, bool & negative, GIAC_CONTEXT) {
    exact_product p;
    if (!p.read(value) || p.factors.size() > 1 || !school_number(p.k))
      return false;
    negative = is_strictly_positive(-p.k, contextptr);
    square = p.k * p.k;
    if (p.factors.empty())
      return true;
    gen d;
    if (!square_base(p.factors[0], d) || d.type != _INT_ || d.val <= 0 || d.val > 100000)
      return false;
    square = square * d;
    return school_number(square);
  }

  bool polar_factor(const gen & g, int direction, bool angle, gen & norm, int & turn, GIAC_CONTEXT,
                    unsigned depth = 0) {
    if (depth > 5 || ctrl_c || interrupted)
      return false;
    if (g.is_symb_of_sommet(at_inv))
      return polar_factor(g._SYMBptr->feuille, -direction, angle, norm, turn, contextptr,
                          depth + 1);
    if (g.is_symb_of_sommet(at_prod) && g._SYMBptr->feuille.type == _VECT) {
      const vecteur & v = *g._SYMBptr->feuille._VECTptr;
      for (unsigned i = 0; i < v.size(); ++i)
        if (!polar_factor(v[i], direction, angle, norm, turn, contextptr, depth + 1))
          return false;
      return !v.empty();
    }
    if (!numeric_surd(g))
      return false;
    gen a, b, x, y;
    bool left, lower;
    reim(g, a, b, contextptr);
    if (!surd_component(a, x, left, contextptr) || !surd_component(b, y, lower, contextptr) ||
        (is_exactly_zero(x) && is_exactly_zero(y)))
      return false;
    if (!angle) {
      norm = direction > 0 ? norm * (x + y) : norm / (x + y);
      return school_number(norm);
    }
    int k;
    if (is_exactly_zero(y))
      k = 0;
    else if (is_exactly_zero(x))
      k = 6;
    else if (x == y)
      k = 3;
    else if (x == 3 * y)
      k = 2;
    else if (3 * x == y)
      k = 4;
    else
      return false;
    if (left)
      k = 12 - k;
    turn += direction * (lower ? -k : k);
    return true;
  }

  bool complex_pair(const gen & e, const gen & x, gen & out, GIAC_CONTEXT) {
    if (!e.is_symb_of_sommet(at_equal))
      return false;
    const gen & f = e._SYMBptr->feuille;
    if (f.type != _VECT || f._VECTptr->size() != 2)
      return false;
    const gen &lhs = f._VECTptr->front(), &rhs = f._VECTptr->back();
    gen base, n;
    if (!split_power(lhs, base, n) || base != x || n != 2 || taille(rhs, 24) >= 24 ||
        !numeric_surd(rhs) || !has_i(rhs))
      return false;
    gen a, b;
    reim(rhs, a, b, contextptr);
    if (a.type != _INT_ || is_exactly_zero(b))
      return false;
    gen square;
    bool negative;
    if (!surd_component(b, square, negative, contextptr) || square.type != _INT_ || square.val <= 0)
      return false;
    gen norm2 = a * a + square;
    if (norm2.type != _INT_ || norm2.val <= 0 || norm2.val > 1000000)
      return false;
    gen r = sqrt(norm2, contextptr);
    if (r.type != _INT_)
      return false;
    gen u = sqrt((r + a) / 2, contextptr), v = sqrt((r - a) / 2, contextptr);
    gen z = negative ? u - cst_i * v : u + cst_i * v;
    out = gen(makevecteur(-z, z), _LIST__VECT);
    return true;
  }

  // Remove the common integer content of (-b +/- c sqrt(d)) / (2a)
  // before constructing the two roots.
  void reduce_discriminant(gen & den, gen & b, gen & root) {
    if (den.type != _INT_ || b.type != _INT_ || b.val == INT32_MIN || den.val == INT32_MIN ||
        !root.is_symb_of_sommet(at_prod))
      return;
    const gen & f = root._SYMBptr->feuille;
    if (f.type != _VECT || f._VECTptr->size() != 2 || f._VECTptr->front().type != _INT_)
      return;
    int k = f._VECTptr->front().val;
    if (k < 2)
      return;
    int d = gcd(gcd(__builtin_abs(den.val), k), __builtin_abs(b.val));
    if (d <= 1)
      return;
    gen reduced = (k / d) * f._VECTptr->back();
    root = reduced;
    den = den.val / d;
    b = b.val / d;
  }

  // Try x=t*sqrt(d). Carry one bit for the remaining sqrt(d) factor of
  // a complete subtree. Both sides must have the same factor, except zero.
  // No division by a variable and no squaring of equations is permitted.
  struct radical_scale {
    const gen & x;
    const gen & d;
    int budget;
    bool read(const gen & g, gen & value, bool & odd, unsigned depth = 0) {
      if (depth > 9 || --budget < 0 || ctrl_c || interrupted)
        return false;
      odd = false;
      if (school_number(g) || g == x) {
        value = g;
        odd = g == x;
        return true;
      }
      if (g.type != _SYMB)
        return false;
      const gen & f = g._SYMBptr->feuille;
      if (g.is_symb_of_sommet(at_inv) && school_number(f) && !is_exactly_zero(f)) {
        value = 1 / f;
        return true;
      }
      if (g.is_symb_of_sommet(at_neg)) {
        if (!read(f, value, odd, depth + 1))
          return false;
        value = -value;
        return true;
      }
      if (f.type != _VECT || f._VECTptr->empty())
        return false;
      const vecteur & v = *f._VECTptr;
      if (g.is_symb_of_sommet(at_pow) && v.size() == 2) {
        if (v[0] == d && v[1] == plus_one_half) {
          value = 1;
          odd = true;
          return true;
        }
        int cost = budget;
        if (v[1] != 2 || !read(v[0], value, odd, depth + 1))
          return false;
        budget -= cost - budget;
        if (budget < 0)
          return false;
        value = (odd ? d : plus_one) * value * value;
        odd = false;
        return true;
      }
      bool product = g.is_symb_of_sommet(at_prod);
      if (!product && !g.is_symb_of_sommet(at_plus))
        return false;
      if (!read(v[0], value, odd, depth + 1))
        return false;
      for (unsigned i = 1; i < v.size(); ++i) {
        gen next;
        bool tag;
        if (!read(v[i], next, tag, depth + 1))
          return false;
        if (product) {
          if (odd && tag)
            value = d * value;
          value = value * next;
          odd ^= tag;
        } else {
          if (odd != tag)
            return false;
          value += next;
        }
      }
      return true;
    }
  };

  bool scaled_equation(const gen & g, const gen & x, const gen & lhs, const gen * rhs,
                       polynomial & p, polynomial & q, gen & scale) {
    if (taille(g, 56) >= 56 || !has_op(g, *at_pow))
      return false;
    vecteur powers = lop(g, at_pow);
    gen d;
    for (unsigned i = 0; i < powers.size(); ++i) {
      if (square_base(powers[i], d) && d.type == _INT_ && d.val > 1 && d.val <= 10000) {
        gen a, b;
        bool u, v = false;
        radical_scale reader = {x, d, 56};
        if (!reader.read(lhs, a, u) || (rhs && !reader.read(*rhs, b, v)) ||
            (u != v && !is_exactly_zero(a) && !is_exactly_zero(b)))
          return false;
        scale = powers[i];
        return p.read(a, x) && q.read(b, x);
      }
    }
    return false;
  }
} // namespace

bool school_surd_square(const gen & g, gen & out, GIAC_CONTEXT) {
  bool negative;
  return !approx_mode(contextptr) && !step_infolevel(contextptr) && taille(g, 16) < 16 &&
         numeric_surd(g) && surd_component(g, out, negative, contextptr);
}

bool school_polar(const gen & g, bool angle, gen & out, GIAC_CONTEXT) {
  if ((g.type != _SYMB && g.type != _CPLX) || !angle_radian(contextptr) ||
      approx_mode(contextptr) || step_infolevel(contextptr) || taille(g, 48) >= 48 || !has_i(g))
    return false;
  gen norm = 1;
  int turn = 0;
  if (!polar_factor(g, 1, angle, norm, turn, contextptr))
    return false;
  if (angle) {
    // Principal argument in (-pi,pi], including the cut at the negative axis.
    turn %= 24;
    if (turn > 12)
      turn -= 24;
    if (turn <= -12)
      turn += 24;
    out = school_scale(gen(turn) / 12, cst_pi);
  } else {
    if (norm.type == _INT_ && norm.val > 0 && norm.val <= 1000000)
      out = sqrt(norm, contextptr);
    else if (norm.type == _FRAC && norm._FRACptr->num.type == _INT_ &&
             norm._FRACptr->den.type == _INT_ && norm._FRACptr->num.val <= 1000000 &&
             norm._FRACptr->den.val <= 1000000)
      out = sqrt(norm._FRACptr->num, contextptr) / sqrt(norm._FRACptr->den, contextptr);
    else
      return false;
  }
  return !is_undef(out);
}

// Preserve termwise coefficients of a short, already collected sum. The
// general normal form otherwise expands x^(k+1/2) and introduces a common
// denominator. Leave products, multiple logs and identities between
// functions to their own simplifiers.
bool school_collected_sum(const gen & e, gen & out, GIAC_CONTEXT) {
  if (!e.is_symb_of_sommet(at_plus) || e._SYMBptr->feuille.type != _VECT ||
      e._SYMBptr->feuille._VECTptr->size() > 8 || xcas_mode(contextptr) ||
      calc_mode(contextptr) == 1)
    return false;
  linear_sum terms;
  if (!terms.read(e, 1) || !terms.used)
    return false;
  bool keep = terms.constant.type == _FRAC ||
              terms.used + !is_exactly_zero(terms.constant) < e._SYMBptr->feuille._VECTptr->size();
  unsigned logs = 0;
  for (unsigned j = 0; j < terms.used; ++j) {
    const gen & t = terms.key[j];
    keep |= terms.weight[j].type == _FRAC;
    if (t == cst_pi || school_scalar(t, contextptr))
      continue;
    if (t.type != _SYMB || is_exactly_zero(terms.weight[j]))
      return false;
    const gen & f = t._SYMBptr->feuille;
    if (t.is_symb_of_sommet(at_pow) && f.type == _VECT && f._VECTptr->size() == 2) {
      const gen & b = f._VECTptr->front();
      const gen & p = f._VECTptr->back();
      int exponent;
      if (!power_index(p, exponent) || exponent <= 0)
        return false;
      if (p.type == _FRAC)
        keep = true;
      if (school_scalar(b, contextptr) ||
          (p == plus_one_half && b.type == _INT_ && b.val > 0 && b.val <= 10000))
        continue;
    }
    if (t.is_symb_of_sommet(at_ln)) {
      if (++logs > 1 || (!f.is_symb_of_sommet(at_abs) && !school_number(f)))
        return false;
      if (school_number(f) && is_strictly_positive(f, contextptr))
        continue;
      if (!f.is_symb_of_sommet(at_abs))
        return false;
      vecteur vars = lidnt(f);
      gen a, b;
      if (vars.size() != 1 || !affine(f._SYMBptr->feuille, vars[0], a, b))
        return false;
      continue;
    }
    if (t.is_symb_of_sommet(at_exp) || t.is_symb_of_sommet(at_sin) || t.is_symb_of_sommet(at_cos) ||
        t.is_symb_of_sommet(at_sinh)) {
      if (!school_number(f)) {
        vecteur vars = lidnt(f);
        gen a, b;
        if (vars.size() != 1 || !affine(f, vars[0], a, b) || !is_exactly_zero(b) ||
            f != school_scale(a, vars[0]))
          return false;
      }
      keep |= t.is_symb_of_sommet(at_exp);
      continue;
    }
    return false;
  }
  if (!keep)
    return false;
  out = terms.value();
  return !is_undef(out);
}

bool school_polynomial(const gen & e, gen & out, GIAC_CONTEXT) {
  if (e.type != _SYMB || taille(e, 96) >= 96)
    return false;
  vecteur vars = lidnt(e);
  if (vars.size() != 1 || !school_scalar(vars[0], contextptr))
    return false;
  int budget = 96;
  if (!small_algebra(e, vars[0], budget, false))
    return false;
  polynomial p;
  if (!p.read(e, vars[0]))
    return false;
  out = p.value(vars[0], contextptr);
  return !is_undef(out) && taille(out, 96) <= taille(e, 96);
}

// In real exact mode isolate a bounded rational affine base before
// a large positive power can trigger dense polynomial expansion.
static KHICAS_SOLVE_ROM bool school_affine_power(const gen & power, const gen & rhs, const gen & x,
                                                 gen & out, GIAC_CONTEXT) {
  if (rhs.type != _INT_ || rhs.subtype || rhs.val == INT_MIN || !power.is_symb_of_sommet(at_pow) ||
      power._SYMBptr->feuille.type != _VECT)
    return false;
  const vecteur & args = *power._SYMBptr->feuille._VECTptr;
  if (args.size() != 2 || args[1].type != _INT_ || args[1].subtype ||
      args[1].val <= CAS_SOLVE_DEGREE)
    return false;
  int budget = 36;
  gen a, b;
  if (!small_algebra(args.front(), x, budget, false) || !affine(args.front(), x, a, b) ||
      !school_number(a) || !school_number(b))
    return false;
  unsigned signs = cas_solve_signs(args[1].val, rhs.val);
  vecteur roots;
  if (signs) {
    gen r(rhs.val < 0 ? -rhs.val : rhs.val);
    if (r.val > 1)
      r = symb_pow(r, gen(1) / args[1]);
    if (signs == (SOLVE_NEGATIVE | SOLVE_POSITIVE)) {
      if (is_strictly_positive(a, contextptr))
        r = -r;
      roots.push_back((r - b) / a);
      r = -r;
    } else if (signs == SOLVE_NEGATIVE)
      r = -r;
    roots.push_back((r - b) / a);
  }
  out = gen(roots, _LIST__VECT);
  return true;
}

bool school_roots(const gen & e, const gen & x, gen & out, GIAC_CONTEXT) {
  bool complex = complex_mode(contextptr);
  if (e.type != _SYMB || !school_scalar(x, contextptr, complex) || !unbound_symbol(x, contextptr))
    return false;
  if (complex && complex_pair(e, x, out, contextptr))
    return true;
  int budget = 60;
  const gen *left = &e, *right = 0;
  if (e.is_symb_of_sommet(at_equal)) {
    const gen & f = e._SYMBptr->feuille;
    if (f.type != _VECT || f._VECTptr->size() != 2)
      return false;
    left = &f._VECTptr->front();
    right = &f._VECTptr->back();
  }
  if (right && !complex && !complex_variables(contextptr) &&
      (school_affine_power(*left, *right, x, out, contextptr) ||
       school_affine_power(*right, *left, x, out, contextptr)))
    return true;
  polynomial p, q;
  gen scale = 1;
  if (small_algebra(*left, x, budget, false) &&
      (!right || small_algebra(*right, x, budget, false))) {
    if (!p.read(*left, x) || (right && !q.read(*right, x)))
      return false;
  } else if (!scaled_equation(e, x, *left, right, p, q, scale))
    return false;
  if (p.degree > 3 || q.degree > 3)
    return false;
  gen a = p.c[2] - q.c[2], b = p.c[1] - q.c[1], c = p.c[0] - q.c[0];
  gen lead = p.c[3] - q.c[3], integer_root;
  if (!is_exactly_zero(lead)) {
    // A common factor-theorem exercise. The coefficient and trial bounds
    // keep the entire Horner evaluation inside a signed 32-bit integer.
    if (complex || scale != 1)
      return false;
    const gen * coeff[] = {&lead, &a, &b, &c};
    for (unsigned i = 0; i < 4; ++i)
      if (coeff[i]->type != _INT_ || coeff[i]->val < -100000 || coeff[i]->val > 100000)
        return false;
    for (int j = 0;; ++j) {
      if (j > 24)
        return false;
      int r = j % 2 ? (j + 1) / 2 : -j / 2;
      int u = lead.val * r + a.val, v = u * r + b.val;
      if (v * r + c.val == 0) {
        integer_root = r;
        a = lead;
        b = u;
        c = v;
        break;
      }
    }
  }
  vecteur roots;
  if (is_exactly_zero(a)) {
    if (is_exactly_zero(b))
      return false;
    roots.push_back(-c / b);
  } else {
    if (a.type == _FRAC || b.type == _FRAC || c.type == _FRAC) {
      int d = 1;
      const gen * coeff[] = {&a, &b, &c};
      for (unsigned j = 0; j < 3; ++j) {
        if (coeff[j]->type != _FRAC)
          continue;
        const gen & den = coeff[j]->_FRACptr->den;
        if (den.type != _INT_ || den.val < 1 || den.val > 10000)
          return false;
        d *= den.val / gcd(d, den.val);
        if (d > 10000)
          return false;
      }
      a = a * d;
      b = b * d;
      c = c * d;
    }
    gen D = b * b - 4 * a * c;
    if (!school_number(D))
      return false;
    if (is_exactly_zero(D))
      roots.push_back(-b / (2 * a));
    else if (complex || is_strictly_positive(D, contextptr)) {
      if (D.type != _INT_ || D.val > 1000000 || D.val < -1000000)
        return false;
      gen root = sqrt(D.val < 0 ? -D : D, contextptr);
      gen den = 2 * a;
      if (is_strictly_positive(-a, contextptr)) {
        den = -den;
        b = -b;
      }
      reduce_discriminant(den, b, root);
      if (D.val < 0)
        root = cst_i * root;
      roots.push_back((-b - root) / den);
      roots.push_back((-b + root) / den);
    }
  }
  if (!is_exactly_zero(lead)) {
    unsigned j = 0;
    for (; j < roots.size(); ++j) {
      if (!school_number(roots[j]))
        return false;
      if (!is_strictly_greater(integer_root, roots[j], contextptr))
        break;
    }
    if (j == roots.size() || roots[j] != integer_root)
      roots.insert(roots.begin() + j, integer_root);
  }
  if (scale != 1) {
    for (unsigned i = 0; i < roots.size(); ++i) {
      if (!school_number(roots[i]))
        return false;
      roots[i] = school_scale(roots[i], scale);
    }
  }
  out = gen(roots, _LIST__VECT);
  return true;
}

namespace {
  // With D(r)=A(r+z)(r+z+1), check the coefficient identity
  // P/D = d (1/(r+z) - u/(r+z+1)). Multiplication by u^(r+s)
  // leaves just the first and the omitted final term. Never cancel a pole.
  bool rational_telescope(const gen & term, const gen & x, const gen & n, gen & out, GIAC_CONTEXT) {
    if (term.type != _SYMB || term._SYMBptr->feuille.type != _VECT)
      return false;
    const gen * quotient = &term;
    gen u = 1, shift = 0;
    if (term.is_symb_of_sommet(at_prod)) {
      const vecteur & pair = *term._SYMBptr->feuille._VECTptr;
      if (pair.size() != 2)
        return false;
      int i = pair[0].is_symb_of_sommet(at_pow) ? 0 : 1;
      quotient = &pair[1 - i];
      if (!pair[i].is_symb_of_sommet(at_pow) || pair[i]._SYMBptr->feuille.type != _VECT)
        return false;
      const vecteur & power = *pair[i]._SYMBptr->feuille._VECTptr;
      gen slope;
      int budget = 10;
      if (power.size() != 2 || !small_algebra(power[1], x, budget, false) ||
          !affine(power[1], x, slope, shift) || slope != 1 || shift.type != _INT_ ||
          shift.val < -6 || shift.val > 6)
        return false;
      u = power[0];
      if (u.is_symb_of_sommet(at_division) && u._SYMBptr->feuille.type == _VECT) {
        const vecteur & ratio = *u._SYMBptr->feuille._VECTptr;
        if (ratio.size() != 2 || ratio[0].type != _INT_ || ratio[1].type != _INT_ ||
            ratio[0].val < 1 || ratio[0].val > 100 || ratio[1].val < 1 || ratio[1].val > 100)
          return false;
        gen value = ratio[0] / ratio[1];
        u = value;
      } else if (u.type != _INT_ || u.val < 1 || u.val > 100)
        return false;
    }
    if (!quotient->is_symb_of_sommet(at_division) || quotient->_SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & v = *quotient->_SYMBptr->feuille._VECTptr;
    int budget = 40;
    polynomial p, q;
    if (v.size() != 2 || !small_algebra(v[0], x, budget, false) ||
        !small_algebra(v[1], x, budget, false) || !p.read(v[0], x) || p.degree > 1 ||
        !q.read(v[1], x) || q.degree != 2 || is_exactly_zero(q.c[2]))
      return false;
    gen z = (q.c[1] / q.c[2] - 1) / 2, h = z + 1, k = p.c[0] - z * p.c[1];
    if (q.c[2] * z * h != q.c[0] || k * (1 - u) != p.c[1] || !is_strictly_positive(h, contextptr) ||
        is_exactly_zero(k))
      return false;
    gen d = k / q.c[2];
    if (u == 1) {
      out = ratnormal((d / h) * n / (n + h), contextptr);
    } else {
      gen scale = d * pow(u, shift.val, contextptr), last;
      if (u.type == _FRAC && u._FRACptr->num == 1)
        last = scale / (symb_pow(u._FRACptr->den, n + 1) * (n + h));
      else
        last = school_scale(scale, symb_pow(u, n + 1)) / (n + h);
      out = scale * u / h - last;
    }
    return !is_undef(out);
  }

  // S(0)=0 and S(n)-S(n-1)=p(n) determine the coefficients from
  // highest degree down. Extract small linear factors without adjoining
  // quadratic surds, which would make the result harder to read.
  bool polynomial_sum(polynomial & p, const gen & n, gen & out, GIAC_CONTEXT) {
    gen a[polynomial::limit + 2];
    int degree = p.degree + 1;
    for (int j = degree; j > 0; --j) {
      a[j] = p.c[j - 1] / j;
      int choose = 1;
      for (int i = 0; i < j - 1; ++i) {
        p.c[i] += ((j - i) % 2 ? -choose : choose) * a[j];
        choose = choose * (j - i) / (i + 1);
      }
    }
    gen factors = 1;
    for (int k = 0; k <= 3 && degree; ++k) {
      int power = 0;
      while (degree) {
        gen b[polynomial::limit + 1];
        b[degree - 1] = a[degree];
        for (int j = degree - 1; j > 0; --j)
          b[j - 1] = a[j] - k * b[j];
        if (a[0] != k * b[0])
          break;
        for (int j = 0; j < degree; ++j)
          a[j] = b[j];
        --degree;
        ++power;
      }
      if (power)
        factors = factors * pow(n + k, power, contextptr);
    }
    gen den = 1, remaining = 0;
    for (int i = 0; i <= degree; ++i)
      if (a[i].type == _FRAC)
        den = lcm(den, a[i]._FRACptr->den);
    for (int i = degree; i >= 0; --i)
      if (!is_exactly_zero(a[i]))
        remaining += (den * a[i]) * (i ? pow(n, i, contextptr) : plus_one);
    out = factors * remaining / den;
    return !is_undef(out);
  }
} // namespace

// Sum contiguous integer ranges by finite differences of k^(j+1).
// This identity is also valid on negative and zero-crossing intervals.
bool school_sum(const vecteur & v, gen & out, GIAC_CONTEXT) {
  if (v.size() != 4 || v[2].type != _INT_ || v[2].subtype || !school_scalar(v[1], contextptr) ||
      !unbound_symbol(v[1], contextptr))
    return false;
  bool symbolic = v[2].val == 1 && v[3] != v[1] && school_scalar(v[3], contextptr) &&
                  unbound_symbol(v[3], contextptr);
  if (symbolic) {
    if (rational_telescope(v[0], v[1], v[3], out, contextptr))
      return true;
  } else if (v[3].type != _INT_ || v[3].subtype || v[2].val > v[3].val || v[2].val < -1000000 ||
             v[3].val > 1000000)
    return false;
  int budget = 48;
  if (!small_algebra(v[0], v[1], budget, false))
    return false;
  polynomial p;
  if (!p.read(v[0], v[1]))
    return false;
  if (symbolic)
    return polynomial_sum(p, v[3], out, contextptr);
  gen sums[polynomial::limit + 1], a = 1, b = 1, s = 0;
  for (int j = 0; j <= p.degree; ++j) {
    a = a * v[2];
    b = b * (v[3] + 1);
    gen term = b - a;
    int choose = 1;
    for (int i = 0; i < j; i++) {
      term -= choose * sums[i];
      choose = choose * (j + 1 - i) / (i + 1);
    }
    sums[j] = term / (j + 1);
    s += p.c[j] * sums[j];
  }
  if (!school_number(s))
    return false;
  out = s;
  return true;
}
