// Partial fractions over the rationals. For definite integrals require
// strict same-sign endpoint values for every linear denominator.
bool safe_ratio(const gen & lo, const gen & hi, gen & r, GIAC_CONTEXT) {
  int l, h;
  if (!exact_sign(lo, l, contextptr) || !exact_sign(hi, h, contextptr) || !l || h != l)
    return false;
  r = exact_reduce(hi / lo, contextptr);
  return !is_undef(r) && !is_inf(r);
}

gen log_multiple(gen k, gen ratio, GIAC_CONTEXT) {
  if (is_exactly_zero(k) || ratio == 1)
    return 0;
  if (is_strictly_positive(-k, contextptr)) {
    k = -k;
    ratio = 1 / ratio;
  }
  if (school_number(ratio) && k.type == _INT_ && k.val > 1 && k.val <= 4 && taille(ratio, 6) < 6 &&
      ratio.type != _ZINT) {
    gen power = pow(ratio, k, contextptr);
    if (power.type == _INT_ || (power.type == _FRAC && power._FRACptr->num.type == _INT_ &&
                                power._FRACptr->den.type == _INT_))
      return ln(power, contextptr);
  }
  return school_scale(k, ln(ratio, contextptr));
}

bool partial_pair(lesson & s, const polynomial & num, const gen & k, const gen & L, const gen & M,
                  GIAC_CONTEXT) {
  gen a, b, c, d;
  if (num.degree > 1 || !affine(L, s.x, a, b) || !affine(M, s.x, c, d))
    return false;
  gen det = a * d - b * c;
  if (is_exactly_zero(det))
    return false;
  gen p = k * (a * num.c[0] - b * num.c[1]) / det, q = k * (d * num.c[1] - c * num.c[0]) / det;
  gen m = p / a, n = q / c;
  if (s.definite) {
    gen r, t;
    if (!safe_ratio(a * s.lo() + b, a * s.hi() + b, r, contextptr) ||
        !safe_ratio(c * s.lo() + d, c * s.hi() + d, t, contextptr))
      return false;
    if (m == -n)
      s.answer = log_multiple(m, r / t, contextptr);
    else if (m == n)
      s.answer = log_multiple(m, r * t, contextptr);
    else
      s.answer = log_multiple(m, r, contextptr) + log_multiple(n, t, contextptr);
  }
  if (s.teaching)
    s.present(over(p, L) + over(q, M));
  // Keep ln|x| separate at an explicit coordinate-axis singularity.
  if (m == -n && L != s.x && M != s.x) {
    bool positive = is_strictly_positive(m, contextptr);
    s.F = school_scale(positive ? m : n, log_abs(positive ? L / M : M / L));
  } else
    s.F = school_scale(m, log_abs(L)) + school_scale(n, log_abs(M));
  return true;
}

bool rational_change(lesson & s, const factored & f, GIAC_CONTEXT) {
  const gen *D = 0, *other = 0;
  polynomial num;
  gen offset = 0;
  num.c[0] = 1;
  for (unsigned i = 0; i < f.count; ++i) {
    if (f.p[i] == -unit_power) {
      if (!D)
        D = &f.base[i];
      else if (!other)
        other = &f.base[i];
      else
        return false;
    } else {
      polynomial q;
      if (f.p[i] < unit_power || f.p[i] > polynomial::limit * unit_power || f.p[i] % unit_power)
        return false;
      if (!q.read(f.base[i], s.x)) {
        // In (P(x)+k)/(ax+b) a constant parameter changes the remainder
        // only. Restrict this shortcut to a single, additive parameter.
        const gen & g = f.base[i];
        if (f.count != 2 || f.p[i] != unit_power || !g.is_symb_of_sommet(at_plus) ||
            g._SYMBptr->feuille.type != _VECT)
          return false;
        const vecteur & parts = *g._SYMBptr->feuille._VECTptr;
        gen rest = 0;
        for (unsigned j = 0; j < parts.size(); ++j) {
          const gen & t = parts[j];
          if (is_exactly_zero(offset) && t.type == _IDNT && t != s.x && t != cst_pi && !is_inf(t) &&
              !is_undef(t) && is_assumed_real(t, contextptr))
            offset = t;
          else
            rest += t;
        }
        q = polynomial();
        if (is_exactly_zero(offset) || !q.read(rest, s.x))
          return false;
      }
      for (int j = 0; j < f.p[i] / unit_power; ++j)
        if (!num.multiply(q))
          return false;
    }
  }
  if (!D)
    return false;
  if (other)
    return partial_pair(s, num, f.k, *D, *other, contextptr);
  polynomial den;
  if (!den.read(*D, s.x) || !den.degree)
    return false;
  if (den.degree != 1 && !is_exactly_zero(offset))
    return false;
  const gen & x = s.x;
  if (den.degree == 1) {
    gen a = den.c[1], b = den.c[0];
    polynomial poly;
    poly.degree = num.degree ? num.degree - 1 : 0;
    for (int i = num.degree; i > 0; --i) {
      poly.c[i - 1] = num.c[i] / a;
      num.c[i - 1] -= b * poly.c[i - 1];
      poly.c[i - 1] = poly.c[i - 1] * f.k;
    }
    gen k = f.k * (offset + num.c[0]);
    if (s.definite) {
      gen ratio;
      if (!safe_ratio(a * s.lo() + b, a * s.hi() + b, ratio, contextptr))
        return false;
      s.answer = poly.integral(s.hi(), contextptr) - poly.integral(s.lo(), contextptr) +
                 log_multiple(k / a, ratio, contextptr);
    }
    s.F = poly.integral(x, contextptr) +
          (is_exactly_zero(offset) ? school_scale(k / a, log_abs(*D)) : k * log_abs(*D) / a);
    if (s.teaching)
      s.present(poly.value(x, contextptr) + over(k, *D));
    return true;
  }
  if (den.degree == 3 && !num.degree && is_exactly_zero(den.c[2]) && is_exactly_zero(den.c[0]) &&
      is_strictly_positive(den.c[1] * den.c[3], contextptr)) {
    gen d = den.c[1] / den.c[3], k = f.k * num.c[0] / den.c[1];
    gen Q = pow(x, 2, contextptr) + d;
    if (s.definite) {
      gen r;
      if (!school_number(s.lo()) || !school_number(s.hi()) ||
          !safe_ratio(s.lo(), s.hi(), r, contextptr))
        return false;
      s.answer =
          log_multiple(k / 2, r * r * (s.lo() * s.lo() + d) / (s.hi() * s.hi() + d), contextptr);
    }
    s.F = school_scale(k, log_abs(x)) - school_scale(k / 2, symb_ln(Q));
    if (s.teaching)
      s.present(over(k, x) - school_scale(k, x / Q));
    return true;
  }
  if (den.degree != 2 || num.degree > 1)
    return false;
  gen a = den.c[2], b = den.c[1], c = den.c[0];
  gen disc = b * b - 4 * a * c, k = f.k * num.c[1] / (2 * a), rem = f.k * num.c[0] - b * k;
  if (is_exactly_zero(rem)) {
    if (s.definite) {
      if (!school_number(s.lo()) || !school_number(s.hi()))
        return false;
      gen ratio, lo = den.value(s.lo(), contextptr), hi = den.value(s.hi(), contextptr);
      if (!safe_ratio(lo, hi, ratio, contextptr))
        return false;
      if (!is_strictly_positive((2 * a * s.lo() + b) * (2 * a * s.hi() + b), contextptr) &&
          !is_strictly_positive(-disc, contextptr))
        return false;
      s.answer = log_multiple(k, ratio, contextptr);
    }
    s.F = school_scale(k, is_strictly_positive(-disc, contextptr)
                              ? symb_ln(is_strictly_positive(a, contextptr) ? *D : -*D)
                              : log_abs(*D));
    if (s.teaching)
      s.present(school_scale(k, (school_scale(2 * a, x) + b) / (*D)));
    return true;
  }
  if (is_strictly_positive(disc, contextptr)) {
    gen d = sqrt(disc, contextptr);
    if (!school_number(d))
      return false;
    gen r = (-b + d) / (2 * a), t = (-b - d) / (2 * a);
    gen m = r.type == _FRAC ? r._FRACptr->den : plus_one;
    gen n = t.type == _FRAC ? t._FRACptr->den : plus_one;
    if (!num.degree && is_strictly_positive(r, contextptr))
      m = -m;
    if (!num.degree && is_strictly_positive(t, contextptr))
      n = -n;
    gen L = school_scale(m, x) - m * r, M = school_scale(n, x) - n * t;
    return partial_pair(s, num, f.k * m * n / a, L, M, contextptr);
  }
  if (!is_strictly_positive(-disc, contextptr) || !is_strictly_positive(a, contextptr))
    return false;
  gen A = sqrt(a, contextptr);
  if (!school_number(A))
    return false;
  gen B = b / (2 * A), d = sqrt(c - B * B, contextptr);
  if (!school_number(d))
    return false;
  gen u = school_scale(A, x) + B;
  s.F = school_scale(k, symb_ln(*D)) + school_scale(rem / (A * d), symbolic(at_atan, u / d));
  if (s.definite) {
    if (!real_endpoint(s.lo(), contextptr) || !real_endpoint(s.hi(), contextptr))
      return false;
    gen value = school_scale(rem / (A * d), atan((A * s.hi() + B) / d, contextptr) -
                                                atan((A * s.lo() + B) / d, contextptr));
    if (!is_exactly_zero(k))
      value += log_multiple(k, den.value(s.hi(), contextptr) / den.value(s.lo(), contextptr),
                            contextptr);
    s.answer = collect_terms(value);
  }
  if (s.teaching)
    s.present(school_scale(k, (school_scale(2 * a, x) + b) / (*D)) +
              over(rem, pow(u, 2, contextptr) + d * d));
  return true;
}
