// Local primitives only. A cancelled denominator still excludes its zeros,
// and a tangent substitution must never jump across a pole.
int power_minus_one(const gen & g, const gen & x) {
  if (!g.is_symb_of_sommet(at_plus) || g._SYMBptr->feuille.type != _VECT)
    return 0;
  const vecteur & sum = *g._SYMBptr->feuille._VECTptr;
  if (sum.size() != 2)
    return 0;
  unsigned i = sum[0].type == _INT_ ? 1 : 0;
  if (sum[1 - i].type != _INT_ || sum[1 - i].subtype || sum[1 - i].val != -1)
    return 0;
  const gen & term = sum[i];
  if (term == x)
    return 1;
  if (!term.is_symb_of_sommet(at_pow) || term._SYMBptr->feuille.type != _VECT)
    return 0;
  const vecteur & p = *term._SYMBptr->feuille._VECTptr;
  return p.size() == 2 && p[0] == x && p[1].type == _INT_ && !p[1].subtype ? p[1].val : 0;
}

bool sparse_powers(lesson & s, GIAC_CONTEXT) {
  if (!s.g.is_symb_of_sommet(at_prod) || s.g._SYMBptr->feuille.type != _VECT)
    return false;
  const vecteur & v = *s.g._SYMBptr->feuille._VECTptr;
  if (v.size() != 2)
    return false;
  for (unsigned i = 0; i < 2; ++i) {
    const gen &f = v[i], &g = v[1 - i];
    if (g.is_symb_of_sommet(at_inv) && f.is_symb_of_sommet(at_plus)) {
      int m = power_minus_one(f, s.x);
      int n = power_minus_one(g._SYMBptr->feuille, s.x);
      int count = cas_geometric_count(m, n);
      if (count < 2 || count > 64)
        continue;
      // (x^m - 1)/(x^n - 1) = sum of x^(j*n). Each j*n <= m-n.
      gen primitive = s.x, expanded = 1;
      for (int j = 1; j < count; ++j) {
        if (ctrl_c || interrupted)
          return false;
        int degree = j * n;
        primitive += pow(s.x, degree + 1, contextptr) / (degree + 1);
        if (s.teaching)
          expanded += pow(s.x, degree, contextptr);
      }
      s.F = primitive;
      s.present(expanded);
      return true;
    }
    if (!f.is_symb_of_sommet(at_pow) || f._SYMBptr->feuille.type != _VECT)
      continue;
    const vecteur & p = *f._SYMBptr->feuille._VECTptr;
    gen base, n;
    if (p.size() != 2 || !p[0].is_symb_of_sommet(at_tan) || p[1].type != _INT_ || p[1].subtype ||
        p[1].val < 2 || !split_power(g, base, n))
      continue;
    if (n == 2 && base.is_symb_of_sommet(at_inv))
      base = base._SYMBptr->feuille;
    else if (n != -2)
      continue;
    const gen & angle = p[0]._SYMBptr->feuille;
    gen a, b;
    if (!base.is_symb_of_sommet(at_sin) || base._SYMBptr->feuille != angle ||
        !affine(angle, s.x, a, b))
      continue;
    // tan(t)^k csc(t)^2 = tan(t)^(k-2) sec(t)^2 on the original domain.
    int degree = p[1].val - 1;
    s.F = pow(p[0], degree, contextptr) / (a * degree);
    if (s.teaching) {
      gen u = s.variable();
      s.substitution(u, p[0], a * pow(gen(symbolic(at_sec, angle)), 2),
                     pow(u, degree - 1, contextptr) / a, 0, 0);
    }
    return true;
  }
  return false;
}

// Linearity plus the addition identities avoid expanding harmonics into
// high-degree polynomials. Only affine sine/cosine terms are entire here.
bool wave_sum(lesson & s, GIAC_CONTEXT) {
  if (s.g.type != _SYMB || s.g._SYMBptr->feuille.type != _VECT)
    return false;
  const vecteur & v = *s.g._SYMBptr->feuille._VECTptr;
  const vecteur *left = &v, *right = 0;
  if (s.g.is_symb_of_sommet(at_prod) && v.size() == 2 && v[0].is_symb_of_sommet(at_plus) &&
      v[1].is_symb_of_sommet(at_plus) && v[0]._SYMBptr->feuille.type == _VECT &&
      v[1]._SYMBptr->feuille.type == _VECT) {
    left = v[0]._SYMBptr->feuille._VECTptr;
    right = v[1]._SYMBptr->feuille._VECTptr;
  } else if (!s.g.is_symb_of_sommet(at_plus))
    return false;
  unsigned m = left->size(), n = right ? right->size() : 1;
  if (!m || !n || m > 8 || n > 8 || m * n > 8 ||
      (s.definite && (!real_endpoint(s.lo(), contextptr) || !real_endpoint(s.hi(), contextptr))))
    return false;
  gen primitive = 0;
  for (unsigned i = 0; i < m * n; ++i) {
    exact_product p;
    if (!p.read((*left)[i / n]) || (right && !p.read((*right)[i % n])) || p.factors.empty() ||
        !harmonic(p.factors[0]))
      return false;
    const gen & f = p.factors[0];
    gen a, b, value;
    if (p.factors.size() == 1 && affine(f._SYMBptr->feuille, s.x, a, b))
      value = wave(f.is_symb_of_sommet(at_sin), f._SYMBptr->feuille, a, s.x, p.k, contextptr);
    else if (p.factors.size() != 2 || !harmonic(p.factors[1]) ||
             !mixed_waves(f, p.factors[1], s.x, p.k, value, contextptr))
      return false;
    primitive += value;
  }
  s.F = collect_terms(primitive);
  if (s.definite)
    s.answer = collect_terms(subst(s.F, s.x, s.hi(), false, contextptr) -
                             subst(s.F, s.x, s.lo(), false, contextptr));
  if (s.teaching)
    s.first = s.first_step();
  return true;
}

// Continuous area across unit intervals. For t = n + f, n = floor(t),
// 0 <= f < 1, sum the full cells once and add the last partial cell.
// Use only exact finite endpoints. No evaluation of arbitrary functions
// at representative sample points, even for a negative affine slope.
bool floor_area(lesson & s, GIAC_CONTEXT) {
  if (!s.definite || !school_number(s.lo()) || !school_number(s.hi()))
    return false;
  gen base = s.g, t, a, b;
  int power = 1;
  if (s.g.is_symb_of_sommet(at_pow)) {
    gen exponent;
    if (!split_power(s.g, base, exponent) || exponent.type != _INT_ || exponent.subtype ||
        exponent.val < 1 || exponent.val > 32)
      return false;
    power = exponent.val;
  }
  if (power == 1 && base.is_symb_of_sommet(at_floor)) {
    t = base._SYMBptr->feuille;
    if (!affine(t, s.x, a, b))
      return false;
    s.F = base * (2 * t - base - 1) / (2 * a);
  } else {
    if (!base.is_symb_of_sommet(at_plus) || base._SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & sum = *base._SYMBptr->feuille._VECTptr;
    // The parser flattens a*x+b-floor(a*x+b) into three terms. Keep
    // their order and require the very same phase under the floor.
    if (sum.size() < 2 || sum.size() > 8)
      return false;
    unsigned i = 0;
    while (i < sum.size() && !(sum[i].is_symb_of_sommet(at_neg) &&
                               sum[i]._SYMBptr->feuille.is_symb_of_sommet(at_floor)))
      ++i;
    if (i == sum.size())
      return false;
    const gen & q = sum[i]._SYMBptr->feuille;
    const gen & u = q._SYMBptr->feuille;
    if (sum.size() == 2) {
      if (sum[1 - i] != u)
        return false;
    } else {
      if (!u.is_symb_of_sommet(at_plus) || u._SYMBptr->feuille.type != _VECT)
        return false;
      const vecteur & phase = *u._SYMBptr->feuille._VECTptr;
      if (phase.size() != sum.size() - 1)
        return false;
      for (unsigned j = 0; j < phase.size(); ++j)
        if (phase[j] != sum[j + (j >= i)])
          return false;
    }
    if (affine(u, s.x, a, b))
      s.F = (q + pow(base, power + 1, contextptr)) / (a * (power + 1));
    else {
      // frac(floor(t)/m). Blocks of m whole cells contribute (m-1)/2.
      // Euclidean remainders stay nonnegative for negative endpoints.
      exact_product p;
      if (power != 1 || !p.read(u) || p.factors.size() != 1 ||
          !p.factors[0].is_symb_of_sommet(at_floor) || p.k.type != _FRAC ||
          p.k._FRACptr->num != 1 || p.k._FRACptr->den.type != _INT_ || p.k._FRACptr->den.val < 2)
        return false;
      const gen &n = p.factors[0], &m = p.k._FRACptr->den;
      t = n._SYMBptr->feuille;
      if (!affine(t, s.x, a, b))
        return false;
      gen r = n - m * q;
      s.F = (q * (m - 1) + r * (r - 1 + 2 * (t - n)) / m) / (2 * a);
    }
  }
  s.answer =
      subst(s.F, s.x, s.hi(), false, contextptr) - subst(s.F, s.x, s.lo(), false, contextptr);
  return !is_undef(s.answer) && !is_inf(s.answer);
}

// t=x^d maps [0,1] onto [0,1]. If m+1=d*q then the moment equals
// B(q,n+1)/d = 1/((m+1)*binomial(n+q,n)). Work with one integer
// coefficient instead of expanding (1-x^d)^n into a dense polynomial.
bool unit_moment(lesson & s, GIAC_CONTEXT) {
  if (s.teaching || !s.definite || !((s.lo() == 0 && s.hi() == 1) || (s.lo() == 1 && s.hi() == 0)))
    return false;
  exact_product p;
  if (!p.read(s.g) || p.factors.size() != 2)
    return false;
  for (unsigned i = 0; i < 2; ++i) {
    gen t, m, base, n;
    if (!split_power(p.factors[i], t, m) || t != s.x || m.type != _INT_ || m.subtype || m.val < 1 ||
        !split_power(p.factors[1 - i], base, n) || n.type != _INT_ || n.subtype || n.val < 2 ||
        !base.is_symb_of_sommet(at_plus) || base._SYMBptr->feuille.type != _VECT)
      continue;
    const vecteur & pair = *base._SYMBptr->feuille._VECTptr;
    if (pair.size() != 2)
      continue;
    unsigned j = pair[0] == 1 ? 1 : 0;
    if (pair[1 - j] != 1 || !pair[j].is_symb_of_sommet(at_neg))
      continue;
    gen d = 1;
    const gen & term = pair[j]._SYMBptr->feuille;
    if (term != s.x && (!split_power(term, t, d) || t != s.x || d.type != _INT_ || d.subtype))
      continue;
    int q = cas_geometric_count(m.val + 1, d.val);
    if (!q || q + n.val > 512)
      continue;
    gen denominator = (m.val + 1) * comb(q + n.val, q, contextptr);
    s.answer = (s.lo() == 0 ? p.k : -p.k) / denominator;
    return true;
  }
  return false;
}

// Integration by parts at a free real slope. Substitution of a=0 into
// the answer must select x^2/2 before evaluating the quotient.
bool linear_exponential(lesson & s, GIAC_CONTEXT) {
  if (s.definite || !s.g.is_symb_of_sommet(at_prod))
    return false;
  exact_product p;
  if (!p.read(s.g) || p.factors.size() != 2)
    return false;
  const gen & f = p.factors[p.factors[0] == s.x ? 1 : 0];
  gen a, b;
  if ((p.factors[0] != s.x && p.factors[1] != s.x) || !f.is_symb_of_sommet(at_exp) ||
      !is_linear_wrt(f._SYMBptr->feuille, s.x, a, b, contextptr) ||
      !parameter(a, s.x, contextptr) || !is_exactly_zero(b))
    return false;
  gen value = p.k * f * (a * s.x - 1) / pow(a, 2, contextptr);
  s.F = symb_when(symb_equal(a, 0), p.k * pow(s.x, 2, contextptr) / 2, value);
  return true;
}
