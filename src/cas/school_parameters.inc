// Keep parameters real and symbolic. In particular sqrt(a^2) is |a|.
// If there is a non-integrable power at zero, accept only scaled copies
// of the same square, with the nonzero condition visible in intsteps.
bool parameter(const gen & g, const gen & x, GIAC_CONTEXT) {
  return g.type == _IDNT && g != x && g != cst_pi && !is_inf(g) && !is_undef(g) &&
         is_assumed_real(g, contextptr);
}

// Prove the sign of m*end+offset, including a possible zero at a closed bound.
bool affine_sign(const gen & m, const gen & end, const gen & offset, bool positive, GIAC_CONTEXT) {
  if (school_number(end))
    return school_strict_bound(offset, -m * end, positive, contextptr);
  if (school_number(offset))
    return school_strict_bound(end, -offset / m, is_strictly_positive(m, contextptr) == positive,
                               contextptr);
  return school_strict_bound(offset, 0, positive, contextptr) &&
         is_positive(positive ? m * end : -m * end, contextptr);
}

// For an affine denominator the whole closed interval avoids the pole iff
// its endpoint values have the same strict sign, in either orientation.
// Keep a symbolic domain test when the assumptions do not prove that sign.
bool affine_inverse_square(lesson & s, GIAC_CONTEXT) {
  if (!has_op(s.g, *at_pow))
    return false;
  exact_product terms;
  gen u, n, m, offset;
  if (!terms.read(s.g) || terms.factors.size() != 1 || is_exactly_zero(terms.k) ||
      !split_power(terms.factors[0], u, n) || n != -2 || !u.is_symb_of_sommet(at_plus) ||
      u._SYMBptr->feuille.type != _VECT || u._SYMBptr->feuille._VECTptr->size() != 2)
    return false;
  const vecteur & parts = *u._SYMBptr->feuille._VECTptr;
  if (!affine(u, s.x, m, offset)) {
    unsigned j = parameter(parts[0], s.x, contextptr) ? 0 : 1;
    if (!parameter(parts[j], s.x, contextptr) || !affine(parts[1 - j], s.x, m, offset) ||
        !is_exactly_zero(offset))
      return false;
    offset = parts[j];
  }
  gen lower, upper;
  if (s.definite) {
    if ((!school_number(s.lo()) && !parameter(s.lo(), s.x, contextptr)) ||
        (!school_number(s.hi()) && !parameter(s.hi(), s.x, contextptr)))
      return false;
    lower = m * s.lo() + offset;
    upper = m * s.hi() + offset;
    gen denominator = lower * upper;
    if (school_number(denominator) && !is_strictly_positive(denominator, contextptr)) {
      if (!school_number(s.lo()) || !school_number(s.hi()) || s.hi() == s.lo())
        return false;
      bool forward = is_strictly_greater(s.hi(), s.lo(), contextptr);
      s.answer = is_strictly_positive(terms.k, contextptr) == forward ? plus_inf : minus_inf;
      if (s.teaching)
        s.first = s.held(s.g);
    } else {
      gen value;
      if (school_number(offset) && school_number(lower) && !school_number(upper)) {
        // A fixed lower limit and a variable upper limit give a CDF.
        // Leave the two endpoint terms visible when the shift is numeric.
        gen coefficient = terms.k / m;
        value = coefficient.is_integer()
                    ? coefficient / lower - coefficient / upper
                    : school_scale(coefficient, inv(lower, contextptr) - inv(upper, contextptr));
      } else
        value = terms.k * (s.hi() - s.lo()) / denominator;
      if (school_number(denominator) ||
          (affine_sign(m, s.lo(), offset, true, contextptr) &&
           affine_sign(m, s.hi(), offset, true, contextptr)) ||
          (affine_sign(m, s.lo(), offset, false, contextptr) &&
           affine_sign(m, s.hi(), offset, false, contextptr)))
        s.answer = value;
      else
        s.answer =
            symbolic(at_when, makesequence(symb_superieur_strict(denominator, 0), value, undef));
    }
  }
  if (!s.definite || s.teaching)
    s.F = power_primitive(u, n, terms.k / m, contextptr);
  if (s.teaching && !is_inf(s.answer)) {
    gen t = s.variable();
    s.substitution(t, u, m, school_scale(terms.k / m, inv(pow(t, 2, contextptr), contextptr)),
                   lower, upper);
  }
  return true;
}

struct parameter_bound {
  gen symbol, scale;
  bool square;
  parameter_bound() : scale(1), square(false) {}

  bool read(const gen & t, const gen & x, GIAC_CONTEXT) {
    exact_product p;
    if (!p.read(t) || p.factors.size() != 1 || !is_strictly_positive(p.k, contextptr))
      return false;
    gen n;
    const gen & z = p.factors[0];
    if (split_power(z, symbol, n)) {
      if (n != 2)
        return false;
      square = true;
    } else
      symbol = z;
    if (!parameter(symbol, x, contextptr))
      return false;
    scale = sqrt(p.k, contextptr);
    return school_number(scale);
  }
};

bool parameter_value(const gen & t, const power_sum & q, const gen & x, gen & out, GIAC_CONTEXT) {
  if (school_number(t)) {
    if (q.fractional && is_strictly_positive(-t, contextptr))
      return false;
    gen sum = 0;
    for (int i = 0; i < q.count; ++i) {
      int e = q.p[i] + unit_power;
      sum += school_scale(q.c[i] / rate(e), endpoint_power(t, e, contextptr));
    }
    out = collect_terms(sum);
    return true;
  }
  parameter_bound b;
  if (!b.read(t, x, contextptr))
    return false;
  if (q.odd) {
    if (b.square || b.scale != 1)
      return false;
    out = q.expression(b.symbol, true, contextptr);
    return true;
  }
  gen ordinary = 0, half = 0;
  for (int i = 0; i < q.count; ++i) {
    int e = q.p[i] + unit_power;
    if (e % (unit_power / 2))
      return false;
    int n = e / (unit_power / 2);
    gen k = q.c[i] * pow(b.scale, n, contextptr) / rate(e);
    if (b.square)
      ordinary += school_scale(k, pow(n % 2 ? gen(symb_abs(b.symbol)) : b.symbol, n, contextptr));
    else if (n % 2)
      half += school_scale(k, n == 1 ? plus_one : pow(b.symbol, n / 2, contextptr));
    else
      ordinary += school_scale(k, pow(b.symbol, n / 2, contextptr));
  }
  out = ordinary;
  if (!is_exactly_zero(half)) {
    gen root = symb_pow(b.symbol, plus_one_half);
    out += school_number(half) ? school_scale(half, root) : root * half;
  }
  return true;
}

bool parameter_bounds(const power_sum & q, lesson & s, GIAC_CONTEXT) {
  if (!q.count || is_inf(s.lo()) || is_inf(s.hi()) ||
      (school_number(s.lo()) && school_number(s.hi())))
    return false;
  if (q.p[q.count - 1] > -unit_power) {
    gen l, h;
    if (!parameter_value(s.lo(), q, s.x, l, contextptr) ||
        !parameter_value(s.hi(), q, s.x, h, contextptr))
      return false;
    s.answer = h - l;
    if (s.teaching && q.fractional) {
      vecteur steps;
      for (int j = 2; j <= 3; ++j) {
        parameter_bound b;
        if (b.read(s.args[j], s.x, contextptr) && !b.square)
          steps.push_back(symb_superieur_egal(b.symbol, zero));
      }
      if (!steps.empty()) {
        steps.push_back(s.first);
        gen upper = q.expression(s.hi(), true, contextptr),
            lower = q.expression(s.lo(), true, contextptr);
        if (taille(upper, 44) < 44 && taille(lower, 44) < 44)
          steps.push_back(symbolic(at_binary_minus, makesequence(upper, lower)));
        s.first = gen(steps, _LIST__VECT);
      }
    }
    if (s.teaching && q.p[q.count - 1] < 0 &&
        (is_exactly_zero(s.lo()) || is_exactly_zero(s.hi()))) {
      // A direction is provable here only when the other bound is a square.
      parameter_bound end;
      if (end.read(is_exactly_zero(s.lo()) ? s.hi() : s.lo(), s.x, contextptr) && end.square)
        s.improper(is_exactly_zero(s.hi()), false, is_exactly_zero(s.lo()),
                   is_exactly_zero(s.hi()));
    }
    return true;
  }
  parameter_bound l, h;
  if (!l.read(s.lo(), s.x, contextptr) || !h.read(s.hi(), s.x, contextptr) || !l.square ||
      !h.square || l.symbol != h.symbol)
    return false;
  gen sum = 0;
  for (int i = 0; i < q.count; ++i) {
    int e = q.p[i] + unit_power;
    if (e % (unit_power / 2))
      return false;
    if (!e) {
      sum += school_scale(2 * q.c[i], ln(h.scale / l.scale, contextptr));
      continue;
    }
    int n = e / (unit_power / 2);
    gen k = q.c[i] * (pow(h.scale, n, contextptr) - pow(l.scale, n, contextptr)) / rate(e);
    gen base = n % 2 ? gen(symb_abs(l.symbol)) : l.symbol;
    if (n > 0)
      sum += school_scale(k, pow(base, n, contextptr));
    else
      sum += over(k, pow(base, -n, contextptr));
  }
  s.answer = sum;
  if (s.teaching)
    s.first = gen(makevecteur(symbolic(at_different, makesequence(l.symbol, zero)), s.first),
                  _LIST__VECT);
  return true;
}

// A parameter times a nonnegative integral power, e.g. a*x^2 in a sum.
bool parameter_term(lesson & s, GIAC_CONTEXT) {
  factored f;
  if (!f.read(s.g) || f.root || f.count != 2)
    return false;
  unsigned i = f.base[0] == s.x ? 0 : 1;
  if (f.base[i] != s.x || f.p[i] < unit_power || f.p[i] % unit_power ||
      (f.p[1 - i] != unit_power && f.p[1 - i] != -unit_power) ||
      !parameter(f.base[1 - i], s.x, contextptr))
    return false;
  const gen & a = f.base[1 - i];
  bool reciprocal = f.p[1 - i] < 0;
  int m = f.p[i] / unit_power + 1;
  if (s.definite) {
    if (!rational_bound(s.lo()) || !rational_bound(s.hi()) ||
        (reciprocal && (s.lo() == s.hi() || (m % 2 == 0 && s.lo() == -s.hi()))))
      return false;
    gen coefficient = f.k * (pow(s.hi(), m, contextptr) - pow(s.lo(), m, contextptr)) / m;
    s.answer = reciprocal ? over(coefficient, a) : school_scale(coefficient, a);
  }
  gen power = pow(s.x, m, contextptr);
  s.F = reciprocal ? school_scale(f.k, power) / (m * a) : school_scale(f.k / m, a * power);
  return true;
}

// Read a*x+b*p with the same independent parameter p in both factors.
bool parameter_line(const gen & g, const gen & x, gen & a, gen & b, gen & p, GIAC_CONTEXT) {
  if (!g.is_symb_of_sommet(at_plus) || g._SYMBptr->feuille.type != _VECT)
    return false;
  const vecteur & v = *g._SYMBptr->feuille._VECTptr;
  if (v.size() != 2)
    return false;
  for (unsigned j = 0; j < 2; ++j) {
    exact_product t;
    if (!t.read(v[j]) || t.factors.size() != 1)
      return false;
    const gen & z = t.factors[0];
    if (z == x)
      a = t.k;
    else if (parameter(z, x, contextptr) && (is_exactly_zero(p) || p == z)) {
      p = z;
      b = t.k;
    } else
      return false;
  }
  return !is_exactly_zero(a) && !is_exactly_zero(b);
}

bool parameter_fractions(lesson & s, const factored & f, GIAC_CONTEXT) {
  if (s.definite || f.count != 2 || f.p[0] != -unit_power || f.p[1] != -unit_power || f.root)
    return false;
  gen a, b, c, d, p;
  const gen &L = f.base[0], &M = f.base[1];
  if (!parameter_line(L, s.x, a, b, p, contextptr) || !parameter_line(M, s.x, c, d, p, contextptr))
    return false;
  gen det = a * d - b * c;
  if (is_exactly_zero(det))
    return false;
  gen k = f.k / det;
  s.F = school_scale(k, log_abs(L / M)) / p;
  if (s.teaching) {
    gen split = over(k * a, p * L) - over(k * c, p * M);
    s.first = gen(makevecteur(symbolic(at_different, makesequence(p, zero)),
                              unevaluated_integral(split, s.x)),
                  _LIST__VECT);
  }
  return true;
}
