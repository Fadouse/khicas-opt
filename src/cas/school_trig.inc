// Only accept a sign that follows from rational comparisons. For a single
// radical, compare the squares of its two opposing terms exactly.
bool exact_sign(const gen & g, int & sign, GIAC_CONTEXT) {
  if (school_number(g)) {
    sign = is_exactly_zero(g) ? 0 : is_strictly_positive(g, contextptr) ? 1 : -1;
    return true;
  }
  if (g == cst_pi) {
    sign = 1;
    return true;
  }
  if (g.type == _SYMB && contains(g, cst_pi) && taille(g, 16) < 16) {
    gen multiple = ratnormal(g / cst_pi, contextptr);
    if (school_number(multiple))
      return exact_sign(multiple, sign, contextptr);
  }
  linear_sum t;
  gen d, e;
  if (!t.read(g, 1) || t.used != 1 || !split_power(t.key[0], d, e) || e != plus_one_half ||
      !school_number(d) || !is_strictly_positive(d, contextptr))
    return false;
  int a, b;
  if (!exact_sign(t.constant, a, contextptr) || !exact_sign(t.weight[0], b, contextptr))
    return false;
  if (!a || a == b)
    sign = b;
  else {
    gen gap = t.constant * t.constant - d * t.weight[0] * t.weight[0];
    sign = is_exactly_zero(gap) ? 0 : is_strictly_positive(gap, contextptr) ? a : b;
  }
  return true;
}

// Unwrap (1/cos(t))^n, cos(t)^(-n), etc. Keep products and angle changes
// opaque so mixed frequencies cannot be combined.
bool wave_degree(const gen & g, gen & wave, int & n, unsigned depth = 0) {
  if (depth > 4 || g.type != _SYMB)
    return false;
  if (harmonic(g)) {
    wave = g;
    n = 1;
    return true;
  }
  gen base, k;
  if (!split_power(g, base, k) || k.type != _INT_ || k.val > 8 || k.val < -8 || !k.val ||
      !wave_degree(base, wave, n, depth + 1))
    return false;
  n *= k.val;
  return n >= -8 && n <= 8;
}

gen exact_reduce(const gen & value, GIAC_CONTEXT) {
  if (school_number(value) || is_inf(value) || is_undef(value))
    return value;
  // A linear sum of already reduced positive roots and pi needs only
  // coefficient collection. Avoid constructing their joint number field.
  linear_sum t;
  if (t.read(value, 1)) {
    bool simple = true;
    for (unsigned i = 0; i < t.used && simple; ++i) {
      gen a, n;
      simple = t.key[i] == cst_pi ||
               (split_power(t.key[i], a, n) && n == plus_one_half && a.type == _INT_ && a.val > 0);
    }
    if (simple)
      return common_fraction(t.value(), 2);
  }
  gen r = normal(value, contextptr);
  return is_undef(r) || is_inf(r) ? value : r;
}

// At a rational multiple of a single square root, even powers are rational
// and odd powers are rational multiples of the root. Evaluate both parts
// together. This also avoids forming a field containing both endpoints.
gen integral_at(const polynomial & q, const gen & x, GIAC_CONTEXT) {
  if (school_number(x))
    return q.integral(x, contextptr);
  linear_sum v;
  gen d, n;
  if (!v.read(x, 1) || v.used != 1 || !is_exactly_zero(v.constant) ||
      !split_power(v.key[0], d, n) || n != plus_one_half || d.type != _INT_ || d.val <= 0)
    return exact_reduce(q.integral(x, contextptr), contextptr);
  gen even = 0, odd = 0, weight = v.weight[0], square = weight * weight * d, power = 1;
  for (int i = 0; i <= q.degree; ++i) {
    if (i % 2)
      power = power * square;
    if (is_exactly_zero(q.c[i]))
      continue;
    gen t = power * q.c[i] / (i + 1);
    if (i % 2)
      even += t;
    else
      odd += t;
  }
  return school_scale(odd * weight, v.key[0]) + even;
}

// Convert a polynomial in tan/cot times an even power of sec/csc.
// The entire angle interval must lie in one component between poles.
bool tangent_lesson(lesson & s, const exact_product & p, unsigned i, const gen & wave, int degree,
                    const gen & a, const gen & b, GIAC_CONTEXT) {
  bool cot = wave.is_symb_of_sommet(at_sin);
  const gen & arg = wave._SYMBptr->feuille;
  const vecteur & v = p.factors;
  if (degree != -1 && (degree > -2 || degree % 2))
    return false;
  if ((degree == -2 && v.size() == 1) || (degree == -1 && v.size() != 2))
    return false;
  gen displayed = symbolic(cot ? at_cot : at_tan, arg);
  gen y = cot ? symb_cos(arg) / symb_sin(arg) : displayed;
  gen k = (cot ? -p.k : p.k) / a, lo, hi;
  if (s.definite) {
    gen l = a * s.lo() + b, h = a * s.hi() + b;
    if (!pole_free_angle(l, h, !cot, contextptr))
      return false;
    if (cot) {
      l = ratnormal(cst_pi / 2 - l, contextptr);
      h = ratnormal(cst_pi / 2 - h, contextptr);
    }
    lo = tan(l, contextptr);
    hi = tan(h, contextptr);
    if (is_inf(lo) || is_inf(hi) || is_undef(lo) || is_undef(hi) || has_op(lo, *at_tan) ||
        has_op(hi, *at_tan))
      return false;
  }
  if (degree == -1) {
    gen base, n;
    if (!split_power(v[1 - i], base, n) || base != y || n.type != _INT_ || n.val < 3 || n.val > 7 ||
        !(n.val % 2))
      return false;
    // d(sec t)=sec t tan t dt, d(csc t)=-csc t cot t dt.
    polynomial q, r;
    q.c[0] = k;
    r.degree = 2;
    r.c[0] = -1;
    r.c[2] = 1;
    for (int j = 1; j < n.val; j += 2)
      if (!q.multiply(r))
        return false;
    displayed = symbolic(cot ? at_csc : at_sec, arg);
    s.F = q.integral(displayed, contextptr);
    if (s.definite) {
      lo = exact_reduce(subst(displayed, s.x, s.lo(), false, contextptr), contextptr);
      hi = exact_reduce(subst(displayed, s.x, s.hi(), false, contextptr), contextptr);
      if (is_inf(lo) || is_inf(hi) || is_undef(lo) || is_undef(hi))
        return false;
      s.answer = exact_reduce(q.integral(hi, contextptr) - q.integral(lo, contextptr), contextptr);
    }
    if (s.teaching) {
      gen u = s.variable();
      gen D = school_scale(cot ? -a : a, displayed * symbolic(cot ? at_cot : at_tan, arg));
      s.substitution(u, displayed, D, q.value(u, contextptr), lo, hi);
    }
    return true;
  }
  polynomial q, r;
  q.c[0] = k;
  r.degree = 2;
  r.c[0] = r.c[2] = 1;
  for (int j = -2; j > degree; j -= 2)
    if (!q.multiply(r))
      return false;
  for (unsigned j = 0; j < v.size(); ++j) {
    if (i == j)
      continue;
    polynomial factor;
    if (factor.read(v[j], y) && q.multiply(factor))
      continue;
    // (A+B*tan t)^n or (A+B*cot t)^n in the denominator.
    gen base, n, m, c;
    if (v.size() != 2 || degree != -2 || !split_power(v[j], base, n) || n.type != _INT_ ||
        n.val >= 0 || n.val < -8 || !affine(base, y, m, c))
      return false;
    gen change = school_scale(m, displayed) + c;
    if (s.definite) {
      lo = exact_reduce(m * lo + c, contextptr);
      hi = exact_reduce(m * hi + c, contextptr);
      int sl, sh;
      if (!exact_sign(lo, sl, contextptr) || !exact_sign(hi, sh, contextptr) || !sl || sl != sh)
        return false;
      gen value = n == -1 ? school_scale(k / m, ln(exact_reduce(hi / lo, contextptr), contextptr))
                          : school_scale(k / (m * (n + 1)),
                                         pow(hi, n + 1, contextptr) - pow(lo, n + 1, contextptr));
      s.answer = collect_terms(exact_reduce(value, contextptr));
    }
    s.F = power_primitive(change, n, k / m, contextptr);
    if (s.teaching) {
      gen u = s.variable();
      gen D = school_scale((cot ? -a : a) * m,
                           pow(gen(symbolic(cot ? at_csc : at_sec, arg)), 2, contextptr));
      s.substitution(u, change, D, over(k / m, pow(u, -n, contextptr)), lo, hi);
    }
    return true;
  }
  if (!s.definite || s.teaching)
    s.F = q.integral(displayed, contextptr);
  gen upper, lower;
  if (s.definite) {
    upper = integral_at(q, hi, contextptr);
    lower = integral_at(q, lo, contextptr);
    s.answer = common_fraction(exact_reduce(upper - lower, contextptr), 2, 4, true);
  }
  if (s.teaching) {
    gen u = s.variable();
    gen D =
        school_scale(cot ? -a : a, pow(gen(symbolic(cot ? at_csc : at_sec, arg)), 2, contextptr));
    s.substitution(u, displayed, D, q.value(u, contextptr), lo, hi);
    if (v.size() == 1 && degree == -4) {
      gen sec = symbolic(cot ? at_csc : at_sec, arg);
      gen rewrite =
          school_scale(p.k, (1 + pow(displayed, 2, contextptr)) * pow(sec, 2, contextptr));
      s.first._VECTptr->insert(s.first._VECTptr->begin(), unevaluated_integral(rewrite, s.x));
      if (s.definite) {
        s.first._VECTptr->push_back(symbolic(at_binary_minus, makesequence(upper, lower)));
      }
    }
  }
  return true;
}

// For a single power of sec, csc, tan or cot at exact multiples of pi,
// decide convergence from the order and signs of the poles. Never combine
// opposite infinite limits into a Cauchy principal value.
bool circular_lesson(lesson & s, GIAC_CONTEXT) {
  // sin and tan are odd. In (-tan(t))^n, moving the sign out requires
  // knowing the parity of n. Read integer powers before testing the poles.
  factored p;
  if (!p.read(s.g) || p.root || !p.count || p.count > 2 || is_exactly_zero(p.k) ||
      p.p[0] % unit_power)
    return false;
  gen den;
  int n;
  bool ratio = p.count == 2 || p.base[0].is_symb_of_sommet(at_tan);
  if (p.count == 1 && ratio) {
    n = p.p[0] / unit_power;
    den = symb_cos(p.base[0]._SYMBptr->feuille);
  } else {
    unsigned j = p.p[0] < 0 ? 0 : 1;
    if (j >= p.count || !harmonic(p.base[j]))
      return false;
    den = p.base[j];
    n = -p.p[j] / unit_power;
    if (p.count == 2) {
      // cot(t) is evaluated as cos(t)/sin(t). Check both arguments.
      const gen & top = p.base[1 - j];
      if (!harmonic(top) || p.p[1 - j] != -p.p[j] || top._SYMBptr->sommet == den._SYMBptr->sommet ||
          top._SYMBptr->feuille != den._SYMBptr->feuille)
        return false;
    }
  }
  if (n <= 0 || n > 8)
    return false;
  gen a, b;
  if (!affine(den._SYMBptr->feuille, s.x, a, b))
    return false;
  if (!ratio && n >= 4 && !(n % 2)) {
    // (-csc(t))^4 has the same polynomial substitution as csc(t)^4.
    // The sign and any coefficient have already been folded into p.k.
    exact_product canonical;
    canonical.k = p.k;
    canonical.factors.push_back(den);
    if (tangent_lesson(s, canonical, 0, den, -n, a, b, contextptr))
      return true;
    if (!s.definite)
      return false;
  }
  if (!s.definite) {
    s.F = circular_power(s.x, den, a, p.k, n, ratio, s.teaching ? &s.first : 0, contextptr);
    if (s.teaching && n <= 2)
      s.first = first_step(s.g, s.x, contextptr);
    return true;
  }
  if (!is_exactly_zero(b))
    return false;
  bool cosine = den.is_symb_of_sommet(at_cos);
  gen shift = cosine ? plus_one_half : zero;
  gen l, h;
  for (int i = 2; i <= 3; ++i) {
    const gen & end = s.args[i];
    if (is_exactly_zero(end))
      (i == 2 ? l : h) = -shift;
    else {
      exact_product t;
      if (!t.read(end) || t.factors.size() != 1 || t.factors[0] != cst_pi)
        return false;
      (i == 2 ? l : h) = a * t.k - shift;
    }
  }
  if (l == h)
    return false;
  bool flip = is_strictly_greater(l, h, contextptr);
  if (flip)
    swapgen(l, h);
  bool reverse = flip != is_strictly_positive(-a, contextptr);
  gen first = -_floor(-l, contextptr), last = _floor(h, contextptr);
  if (first.type != _INT_ || last.type != _INT_ || first.val > last.val)
    return false;
  bool left = l == first, right = h == last;
  bool interior = !is_strictly_greater(first + int(left), last - int(right), contextptr);
  bool positive = is_strictly_positive(p.k, contextptr) != reverse;
  if (n % 2 && (interior || (ratio && left && right)))
    s.answer = undef;
  else {
    // On one component, a ratio changes sign across its midpoint.
    // The sign of sec/csc throughout it follows from the parity of the
    // left pole. At an interior pole any odd power changes sign.
    bool even = left ? first.val % 2 == 0 : first.val % 2 != 0;
    if (n % 2 && ((ratio ? left : even) == cosine))
      positive = !positive;
    s.answer = positive ? plus_inf : minus_inf;
  }
  if (!s.teaching)
    return true;
  s.F = circular_power(s.x, den, a, p.k, n, ratio, 0, contextptr);
  int direction = reverse ? -1 : 1;
  if (first == last) {
    if (left || right)
      s.improper(reverse, false, flip ? right : left, flip ? left : right);
    else {
      gen point = school_scale((first + shift) / a, cst_pi);
      s.first =
          s.limiting(s.lo(), point, false, -direction) + s.limiting(point, s.hi(), true, direction);
    }
  } else if (left && right && !interior) {
    gen mid = school_scale(((first + last) / 2 + shift) / a, cst_pi);
    s.first = s.limiting(s.lo(), mid, true, direction) + s.limiting(mid, s.hi(), false, -direction);
  } else
    s.first = symb_equal(den, zero);
  return true;
}

bool trig_lesson(lesson & s, GIAC_CONTEXT) {
  if (s.g.type != _SYMB ||
      (!has_op(s.g, *at_cos) && !has_op(s.g, *at_sin) && !has_op(s.g, *at_tan)))
    return false;
  if (circular_lesson(s, contextptr))
    return true;
  exact_product p;
  if (!p.read(s.g))
    return false;
  for (unsigned i = 0; i < p.factors.size(); ++i) {
    gen wave, a, b;
    int degree;
    if (!wave_degree(p.factors[i], wave, degree) || degree >= 0)
      continue;
    if (p.factors.size() == 1 && (degree == -1 || degree == -2)) {
      // Direct sec/csc powers use the same pole checks as a general
      // trigonometric polynomial. There is no substitution to construct.
      if (s.definite && s.lo() == s.hi())
        return false;
      if (!integrate_hyper(s.args, s.definite ? s.answer : s.F, contextptr))
        return false;
      if (s.teaching) {
        if (s.definite && !integrate_hyper(makevecteur(s.g, s.x), s.F, contextptr))
          return false;
        s.first = first_step(s.g, s.x, contextptr);
      }
      return true;
    }
    if (affine(wave._SYMBptr->feuille, s.x, a, b) &&
        tangent_lesson(s, p, i, wave, degree, a, b, contextptr))
      return true;
  }
  return false;
}
