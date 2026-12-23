// A difference of squared radii can be checked as two sector integrals.
// Show the two rewrites, their primitives and the endpoint subtraction.
// The combined primitive precedes endpoint evaluation in the public list.
bool split_sectors(lesson & s, const gen & endpoints, GIAC_CONTEXT) {
  exact_product p;
  if (!endpoints.is_symb_of_sommet(at_binary_minus) || taille(endpoints, 128) >= 128 ||
      !p.read(s.g) || p.factors.size() != 1 || !is_strictly_positive(p.k, contextptr))
    return false;
  const gen & sum = p.factors[0];
  if (!sum.is_symb_of_sommet(at_plus) || sum._SYMBptr->feuille.type != _VECT)
    return false;
  const vecteur & v = *sum._SYMBptr->feuille._VECTptr;
  if (v.size() != 2)
    return false;
  unsigned j = v.front().is_symb_of_sommet(at_neg) ? 0 : 1;
  if (!v[j].is_symb_of_sommet(at_neg))
    return false;
  gen terms[2] = {v[1 - j], v[j]._SYMBptr->feuille}, I[2], F[2];
  for (unsigned i = 0; i < 2; ++i) {
    gen base, n, rewrite;
    if (!split_power(terms[i], base, n) || n != 2)
      return false;
    gen part = school_scale(p.k, terms[i]);
    // The full Cosh-basis pass has already checked the real interval and
    // both squared terms. Its only denominators are powers of cosh.
    if (!trig_rewrite(part, rewrite, contextptr) ||
        !integrate_hyper(makevecteur(part, s.x), F[i], contextptr))
      return false;
    I[i] = s.held(common_fraction(rewrite, 2));
  }
  s.first =
      gen(makevecteur(I[0] - I[1], symbolic(at_binary_minus, makesequence(F[0], F[1])), endpoints),
          _LIST__VECT);
  return true;
}

// For J_n = integral of k*sech(a*x+b)^n use
// (n-1)J_n = k/a*[sech^(n-2)*tanh] + (n-2)J_(n-2).
// This identity is also useful with a symbolic index, without dividing by
// n-1 or assuming n is an integer. Only numeric indices are unrolled.
struct sech_bound {
  gen sec, tan, sinh_value;

  bool read(const gen & z, GIAC_CONTEXT) {
    gen c;
    if (hyper_log_values(z, sinh_value, c, contextptr)) {
      sec = 1 / c;
      tan = sinh_value / c;
      return true;
    }
    if (!school_number(z))
      return false;
    sec = symbolic(at_sech, z);
    tan = symbolic(at_tanh, z);
    sinh_value = symbolic(at_sinh, z);
    return true;
  }

  gen value(const gen & n, bool hold, GIAC_CONTEXT) const {
    if (is_exactly_zero(tan))
      return 0;
    if (is_exactly_zero(n))
      return tan;
    if (hold && n != 1)
      return gen(symb_pow(sec, n)) * tan;
    return pow(sec, n, contextptr) * tan;
  }
};

bool sech_power(lesson & s, GIAC_CONTEXT) {
  exact_product p;
  if (!p.read(s.g) || p.factors.size() != 1)
    return false;
  const gen & f = p.factors[0];
  bool inverted = f.is_symb_of_sommet(at_inv);
  const gen & power = inverted ? f._SYMBptr->feuille : f;
  if (!power.is_symb_of_sommet(at_pow) || power._SYMBptr->feuille.type != _VECT ||
      power._SYMBptr->feuille._VECTptr->size() != 2)
    return false;
  const vecteur & v = *power._SYMBptr->feuille._VECTptr;
  gen base = v[0], n = v[1];
  if (base.is_symb_of_sommet(at_inv)) {
    base = base._SYMBptr->feuille;
    inverted = !inverted;
  }
  if (!base.is_symb_of_sommet(at_cosh))
    return false;
  if (!inverted)
    n = -n;
  bool numeric = n.type == _INT_ && !n.subtype;
  if (numeric ? (n.val < 3 || n.val > 12)
              : (!s.teaching || n.type != _IDNT || n == s.x || is_inf(n) || is_undef(n) ||
                 n == cst_pi || !is_assumed_real(n, contextptr)))
    return false;
  const gen & angle = base._SYMBptr->feuille;
  gen a, b;
  if (!affine(angle, s.x, a, b))
    return false;
  sech_bound f0, l, h;
  f0.sec = symbolic(at_sech, angle);
  f0.tan = symbolic(at_tanh, angle);
  f0.sinh_value = symbolic(at_sinh, angle);
  if (s.definite && (!l.read(collect_terms(a * s.lo() + b), contextptr) ||
                     !h.read(collect_terms(a * s.hi() + b), contextptr)))
    return false;
  gen k = p.k / a;
  if (s.teaching) {
    gen m = n - 2, lower = school_scale(p.k, pow(f0.sec, m, contextptr));
    gen expr = school_scale(p.k, pow(f0.sec, n, contextptr));
    gen I = s.held(expr);
    gen endpoint = s.definite ? h.value(m, true, contextptr) - l.value(m, true, contextptr)
                              : f0.value(m, true, contextptr);
    gen boundary = school_scale(k, endpoint);
    gen split = s.held(lower * pow(f0.sec, 2, contextptr));
    gen parts =
        symb_equal(I, boundary + school_scale(m, s.held(lower * pow(f0.tan, 2, contextptr))));
    gen reduction = symb_equal(school_scale(n - 1, I), boundary + school_scale(m, s.held(lower)));
    s.first = gen(makevecteur(split, parts, reduction), _LIST__VECT);
    if (!numeric) {
      s.F = unevaluated_integral(expr, s.x);
      if (s.definite)
        s.answer = I;
      return true;
    }
  }
  bool show = !s.definite || s.teaching;
  gen F = 0, value = 0;
  if (n.val % 2) {
    if (show)
      F = symbolic(at_atan, f0.sinh_value);
    if (s.definite)
      value = atan(h.sinh_value, contextptr) - atan(l.sinh_value, contextptr);
  }
  for (int d = 2 + n.val % 2; d <= n.val; d += 2) {
    if (show)
      F = (f0.value(d - 2, false, contextptr) + (d - 2) * F) / (d - 1);
    if (s.definite) {
      gen boundary = h.value(d - 2, false, contextptr) - l.value(d - 2, false, contextptr);
      if (s.teaching && d == n.val)
        s.first._VECTptr->push_back(symb_equal(
            s.held(school_scale(p.k, pow(f0.sec, d - 2, contextptr))), school_scale(k, value)));
      value = (boundary + (d - 2) * value) / (d - 1);
    }
  }
  if (show)
    s.F = school_scale(k, F);
  if (s.definite)
    s.answer = school_scale(k, value);
  return true;
}

// Odd powers leave one differential factor. Keep the changed integral
// in sinh/cosh coordinates rather than expanding in exponentials.
bool hyper_odd(lesson & s, GIAC_CONTEXT) {
  exact_product p;
  gen base, n, a, b;
  if (!p.read(s.g) || p.factors.size() != 1 || !split_power(p.factors[0], base, n) ||
      n.type != _INT_ || n.val < 3 || n.val > 11 || !(n.val % 2))
    return false;
  bool odd = base.is_symb_of_sommet(at_sinh);
  if (!odd && !base.is_symb_of_sommet(at_cosh))
    return false;
  const gen & z = base._SYMBptr->feuille;
  if (!affine(z, s.x, a, b))
    return false;
  gen y = symbolic(odd ? at_cosh : at_sinh, z), l, h;
  if (s.definite) {
    for (int i = 2; i < 4; ++i) {
      gen angle = collect_terms(a * s.args[i] + b), sh, ch;
      if (!hyper_log_values(angle, sh, ch, contextptr)) {
        if (!school_number(angle))
          return false;
        sh = symbolic(at_sinh, angle);
        ch = symbolic(at_cosh, angle);
      }
      (i == 2 ? l : h) = odd ? ch : sh;
    }
  }
  power_sum q, unit;
  int m = (n.val - 1) / 2, sign = odd ? -1 : 1;
  if (!q.add(p.k / a, 0) || !unit.add(1, 2 * unit_power) || !unit.add(sign, 0))
    return false;
  for (int j = 0; j < m; ++j)
    if (!q.combine(unit, true))
      return false;
  if (s.definite)
    s.answer = collect_terms(q.expression(h, true, contextptr) - q.expression(l, true, contextptr));
  if (s.teaching || !s.definite)
    s.F = q.expression(y, true, contextptr);
  if (s.teaching) {
    gen u = s.variable(),
        g = school_scale(p.k / a, pow(pow(u, 2, contextptr) + sign, m, contextptr));
    s.substitution(u, y, school_scale(a, base), g, l, h);
    gen rewrite = school_scale(p.k, pow(pow(y, 2, contextptr) + sign, m, contextptr) * base);
    s.first._VECTptr->insert(s.first._VECTptr->begin(), s.held(rewrite));
  }
  return true;
}

// Real hyperbolic substitutions. The Cosh basis in integrate_hyper can
// certify a definite answer only with nonsingular factors and exact bounds.
bool hyper_lesson(lesson & s, GIAC_CONTEXT) {
  if (!has_op(s.g, *at_cosh) && !has_op(s.g, *at_sinh) && !has_op(s.g, *at_tanh))
    return false;
  const gen &g = s.g, &x = s.x;
  if (has_op(g, *at_pow) && (sech_power(s, contextptr) || hyper_odd(s, contextptr)))
    return true;
  if (g.is_symb_of_sommet(at_inv) && g._SYMBptr->feuille.is_symb_of_sommet(at_cosh)) {
    const gen & angle = g._SYMBptr->feuille._SYMBptr->feuille;
    gen a, b;
    if (affine(angle, x, a, b) &&
        (!s.definite || (school_number(s.lo()) && school_number(s.hi())))) {
      gen z = symb_exp(angle), lo, hi;
      s.F = school_scale(2 / a, symbolic(at_atan, z));
      if (s.definite) {
        gen l = a * s.lo() + b, h = a * s.hi() + b;
        lo = is_exactly_zero(l) ? plus_one : gen(symb_exp(l));
        hi = is_exactly_zero(h) ? plus_one : gen(symb_exp(h));
        s.answer =
            school_scale(2 / a, atan(hi, contextptr)) - school_scale(2 / a, atan(lo, contextptr));
      }
      if (s.teaching) {
        gen u = s.variable();
        s.substitution(u, z, school_scale(a, z),
                       school_scale(2 / a, 1 / (pow(u, 2, contextptr) + 1)), lo, hi);
      }
      return true;
    }
  }
  if (!s.definite && integrate_hyper(s.args, s.F, contextptr)) {
    if (s.teaching) {
      gen rewrite;
      if (trig_rewrite(g, rewrite, contextptr))
        s.present(rewrite);
    }
    return true;
  }
  gen endpoints;
  if (s.definite && integrate_hyper(s.args, s.answer, contextptr, s.teaching ? &endpoints : 0)) {
    if (!s.teaching)
      return true;
    gen rewrite;
    if (!integrate_hyper(makevecteur(g, x), s.F, contextptr))
      return false;
    if (!split_sectors(s, endpoints, contextptr) && trig_rewrite(g, rewrite, contextptr))
      s.present(rewrite);
    return true;
  }
  gen base;
  if (square_base(g, base) && base.is_symb_of_sommet(at_plus) &&
      base._SYMBptr->feuille.type == _VECT && base._SYMBptr->feuille._VECTptr->size() == 2) {
    const vecteur & v = *base._SYMBptr->feuille._VECTptr;
    unsigned pos = v.front() == 1 ? 0 : 1;
    gen h, n;
    if (v[pos] != 1 || !split_power(v[1 - pos], h, n) || n != 2 || !h.is_symb_of_sommet(at_sinh))
      return false;
    const gen & u = h._SYMBptr->feuille;
    gen a, b;
    if (!is_linear_wrt(u, x, a, b, contextptr) || !is_exactly_zero(b) || is_exactly_zero(a) ||
        !is_real(a, contextptr) || has_num_coeff(a) || is_undef(a) || is_inf(a))
      return false;
    gen scale = inv(a, contextptr);
    if (s.definite) {
      if (!is_real(s.lo(), contextptr) || !is_real(s.hi(), contextptr) || s.lo() != -s.hi() ||
          has_num_coeff(s.lo()) || is_inf(s.hi()) || contains(s.hi(), x))
        return false;
      s.answer = 2 * scale * sinh(s.hi() / scale, contextptr);
    }
    s.F = scale * h;
    if (s.teaching)
      s.present(symbolic(at_cosh, u));
    return true;
  }
  return false;
}
