// Evaluate exp(a*t) exactly when t is a rational multiple of a logarithm.
// Positive real arguments are required before combining any endpoint logs.
bool positive_log(const gen & g, gen & base, gen & weight, GIAC_CONTEXT) {
  if (is_exactly_zero(g)) {
    base = 1;
    weight = 1;
    return true;
  }
  exact_product p;
  if (!p.read(g) || p.factors.size() != 1 || !p.factors[0].is_symb_of_sommet(at_ln))
    return false;
  base = p.factors[0]._SYMBptr->feuille;
  weight = p.k;
  return school_number(base) && is_strictly_positive(base, contextptr);
}

bool exact_exp_at(const gen & a, const gen & t, gen & value, GIAC_CONTEXT) {
  if (real_endpoint(t, contextptr)) {
    gen z = school_scale(a, t);
    value = displayed_exp(school_number(z) ? z : ratnormal(z, contextptr));
    return true;
  }
  gen q, m;
  if (!positive_log(t, q, m, contextptr))
    return false;
  gen n = m * a;
  if (n.type != _INT_ || n.val > 16 || n.val < -16)
    return false;
  value = pow(q, n, contextptr);
  return school_number(value);
}

bool exponential_ratio(lesson & s, const gen & wave, const gen & a, GIAC_CONTEXT) {
  factored f;
  if (!f.read(s.g) || f.root || !f.count || f.count > 2)
    return false;
  unsigned i = f.p[0] == -unit_power ? 0 : 1;
  if (i >= f.count || f.p[i] != -unit_power ||
      (f.count == 2 && (f.p[1 - i] != unit_power || f.base[1 - i] != wave)))
    return false;
  const gen & Q = f.base[i];
  gen B, A;
  if (!affine(Q, wave, B, A))
    return false;
  bool top = f.count == 2;
  // B*(exp(a*x)-1) vanishes only at zero. With or without exp(a*x)
  // above the line, the simple pole has residue k/(a*B). Do not take
  // a principal value when opposite one-sided infinities meet.
  if (A == -B && s.definite && school_number(s.lo()) && school_number(s.hi()) && s.lo() != s.hi()) {
    bool left = is_exactly_zero(s.lo()), right = is_exactly_zero(s.hi());
    bool crosses =
        !left && !right &&
        is_strictly_positive(s.lo(), contextptr) != is_strictly_positive(s.hi(), contextptr);
    if (!left && !right && !crosses)
      return false;
    gen residue = f.k / (a * B);
    s.answer = crosses ? undef
                       : (left == is_strictly_positive(residue, contextptr) ? plus_inf : minus_inf);
    if (s.teaching) {
      s.F = school_scale(residue, log_abs(Q));
      if (!top)
        s.F += school_scale(f.k / A, s.x);
      s.improper(is_strictly_greater(s.lo(), s.hi(), contextptr), crosses, left, right);
    }
    return true;
  }
  if (!is_strictly_positive(A, contextptr) || !is_strictly_positive(B, contextptr))
    return false;
  gen c = top ? f.k / (a * B) : f.k / (a * A), l, h;
  if (s.definite) {
    gen lo, hi;
    if (!exact_exp_at(a, s.lo(), lo, contextptr) || !exact_exp_at(a, s.hi(), hi, contextptr) ||
        !school_number(lo) || !school_number(hi))
      return false;
    l = A + B * lo;
    h = A + B * hi;
    s.answer = log_multiple(c, top ? h / l : (hi * l) / (lo * h), contextptr);
  }
  s.F =
      top ? school_scale(c, symb_ln(Q)) : school_scale(f.k / A, s.x) - school_scale(c, symb_ln(Q));
  if (s.teaching) {
    gen u = s.variable();
    s.substitution(u, Q, school_scale(a * B, wave), top ? over(c, u) : over(f.k / a, u * (u - A)),
                   l, h);
  }
  return true;
}

bool exponential_sum(lesson & s, GIAC_CONTEXT) {
  if (s.g.type != _SYMB || !has_op(s.g, *at_exp))
    return false;
  vecteur waves = lop(s.g, at_exp), rates, replace;
  if (waves.empty() || waves.size() > 6)
    return false;
  gen slope = 0;
  for (unsigned i = 0; i < waves.size(); ++i) {
    gen a, b;
    if (!affine(waves[i]._SYMBptr->feuille, s.x, a, b) || !is_exactly_zero(b))
      return false;
    if (waves.size() == 1 && exponential_ratio(s, waves[i], a, contextptr))
      return true;
    rates.push_back(a);
    gen m = abs(a, contextptr);
    if (!i || is_strictly_greater(slope, m, contextptr))
      slope = m;
  }
  if (waves.size() == 1) {
    exact_product product;
    if (product.read(s.g) && product.factors.size() == 2) {
      const gen & other = product.factors[product.factors[0] == waves[0] ? 1 : 0];
      gen base;
      if ((product.factors[0] == waves[0] || product.factors[1] == waves[0]) &&
          square_base(other, base) && school_number(base) &&
          is_strictly_positive(base, contextptr)) {
        gen k = school_scale(product.k / rates[0], other), l, h;
        if (s.definite) {
          if (!exact_exp_at(rates[0], s.lo(), l, contextptr) ||
              !exact_exp_at(rates[0], s.hi(), h, contextptr))
            return false;
          s.answer = k * (h - l);
        }
        s.F = k * waves[0];
        return true;
      }
    }
  }
  gen u = s.variable();
  for (unsigned i = 0; i < rates.size(); ++i) {
    gen m = rates[i] / slope;
    if (m.type != _INT_ || m.val > 8 || m.val < -8)
      return false;
    replace.push_back(pow(u, m, contextptr));
  }
  gen replaced = subst(s.g, waves, replace, true, contextptr);
  power_sum t;
  if (!t.read(replaced, u) || t.odd || t.fractional || !t.count)
    return false;
  gen F = 0, value = 0, rewrite = 0;
  for (int j = 0; j < t.count; ++j) {
    gen a = rate(t.p[j]) * slope;
    if (is_exactly_zero(a)) {
      F += school_scale(t.c[j], s.x);
      if (s.teaching)
        rewrite += t.c[j];
      if (s.definite) {
        gen l, h, m, n;
        if (positive_log(s.lo(), l, m, contextptr) && positive_log(s.hi(), h, n, contextptr)) {
          gen d = (m.type == _FRAC ? m._FRACptr->den : plus_one) *
                  (n.type == _FRAC ? n._FRACptr->den : plus_one);
          m = m * d;
          n = n * d;
          if (m.type != _INT_ || n.type != _INT_ || m.val > 12 || m.val < -12 || n.val > 12 ||
              n.val < -12)
            return false;
          value +=
              log_multiple(t.c[j] / d, pow(h, n, contextptr) / pow(l, m, contextptr), contextptr);
        } else if (real_endpoint(s.lo(), contextptr) && real_endpoint(s.hi(), contextptr))
          value += school_scale(t.c[j], s.hi() - s.lo());
        else
          return false;
      }
    } else {
      gen wave = symb_exp(school_scale(a, s.x));
      F += school_scale(t.c[j] / a, wave);
      if (s.teaching)
        rewrite += school_scale(t.c[j], wave);
      if (s.definite) {
        gen l, h;
        if (!exact_exp_at(a, s.lo(), l, contextptr) || !exact_exp_at(a, s.hi(), h, contextptr))
          return false;
        value += school_scale(t.c[j] / a, h - l);
      }
    }
  }
  s.F = F;
  if (s.teaching)
    s.present(rewrite);
  if (s.definite)
    s.answer =
        has_op(value, *at_ln) ? collect_terms(value) : common_fraction(collect_terms(value), 2);
  return true;
}
