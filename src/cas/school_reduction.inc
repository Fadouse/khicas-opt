// Differentiating x/(A+B*x^2)^m relates two successive integrals.
// Prove that the denominator is positive on the whole interval before
// evaluating the recurrence. An unknown index is never divided out.
bool quadratic_reduction(lesson & s, GIAC_CONTEXT) {
  if (s.g.type != _SYMB || !has_op(s.g, *at_pow) ||
      (s.definite && (!school_number(s.lo()) || !school_number(s.hi()))))
    return false;
  exact_product p;
  if (!p.read(s.g) || p.factors.size() != 1)
    return false;
  const gen & f = p.factors[0];
  bool inverse = f.is_symb_of_sommet(at_inv);
  const gen & power = inverse ? f._SYMBptr->feuille : f;
  if (!power.is_symb_of_sommet(at_pow) || power._SYMBptr->feuille.type != _VECT ||
      power._SYMBptr->feuille._VECTptr->size() != 2)
    return false;
  const vecteur & args = *power._SYMBptr->feuille._VECTptr;
  const gen & D = args[0];
  gen n = inverse ? args[1] : -args[1];
  bool numeric = n.type == _INT_ && !n.subtype;
  if (numeric ? (n.val < 2 || n.val > 8) : (!s.teaching || !parameter(n, s.x, contextptr)))
    return false;
  polynomial q;
  if (!q.read(D, s.x) || q.degree != 2 || !is_exactly_zero(q.c[1]))
    return false;
  gen A = q.c[0], B = q.c[2];
  if (!is_strictly_positive(A, contextptr) || is_exactly_zero(B))
    return false;
  gen L, H;
  if (s.definite) {
    L = q.value(s.lo(), contextptr);
    H = q.value(s.hi(), contextptr);
    if (!is_strictly_positive(L, contextptr) || !is_strictly_positive(H, contextptr))
      return false;
  }
  gen d = sqrt(A / abs(B, contextptr), contextptr);
  if (!school_number(d))
    return false;
  const gen &x = s.x, &k = p.k;
  if (s.teaching) {
    gen m = numeric ? n - 1 : n;
    gen low = pow(D, m, contextptr), high = pow(D, m + 1, contextptr);
    gen derivative = symbolic(at_derive, makesequence(over(school_scale(k, x), low), x));
    gen identity = symb_equal(derivative, over(k * (1 - 2 * m), low) + over(2 * A * k * m, high));
    gen prev = s.held(over(k, low)), next = s.held(over(k, high));
    gen endpoint =
        s.definite
            ? school_scale(k, s.hi() / pow(H, m, contextptr) - s.lo() / pow(L, m, contextptr))
            : over(school_scale(k, x), low);
    gen relation =
        symb_equal(school_scale(2 * A * m, next), school_scale(2 * m - 1, prev) + endpoint);
    s.first = gen(makevecteur(identity, relation), _LIST__VECT);
    if (!numeric) {
      s.F = unevaluated_integral(over(k, low), x);
      s.answer = prev;
      return true;
    }
  }
  gen F, value;
  bool show = s.teaching || !s.definite;
  if (is_strictly_positive(B, contextptr)) {
    gen scale = k * d / A;
    if (show)
      F = school_scale(scale, symbolic(at_atan, x / d));
    if (s.definite)
      value = collect_terms(
          school_scale(scale, atan(s.hi() / d, contextptr) - atan(s.lo() / d, contextptr)));
  } else {
    gen scale = k * d / (2 * A);
    if (show)
      F = school_scale(scale, log_abs((d + x) / (d - x)));
    if (s.definite) {
      gen ratio = (d + s.hi()) * (d - s.lo()) / ((d - s.hi()) * (d + s.lo()));
      value = school_scale(scale, ln(ratio, contextptr));
    }
  }
  for (int m = 1; m < n.val; ++m) {
    if (show) {
      gen denom = pow(D, m, contextptr);
      if (s.teaching && m + 1 == n.val)
        s.first._VECTptr->push_back(symb_equal(s.held(over(k, denom)), s.definite ? value : F));
      F = (over(school_scale(k, x), denom) + (2 * m - 1) * F) / (2 * m * A);
    }
    if (s.definite) {
      gen endpoint = k * (s.hi() / pow(H, m, contextptr) - s.lo() / pow(L, m, contextptr));
      value = (endpoint + (2 * m - 1) * value) / (2 * m * A);
    }
  }
  s.F = F;
  if (s.definite)
    s.answer = common_fraction(collect_terms(value), 2, 96, true);
  return true;
}

// (a*x+b)^n times sin(c*pi*x) or cos(c*pi*x). Two applications of parts
// give an exact recurrence. Track rational coefficients and powers of pi
// separately to avoid repeated symbolic division by an expanded frequency.
gen linear_power(const gen & x, const gen & n, GIAC_CONTEXT) {
  if (is_exactly_zero(n) || x == 1)
    return 1;
  return pow(x, n, contextptr);
}

bool periodic_parts(lesson & s, GIAC_CONTEXT) {
  if (s.g.type != _SYMB || !contains(s.g, cst_pi))
    return false;
  exact_product p, w;
  if (!p.read(s.g) || p.factors.empty() || p.factors.size() > 2)
    return false;
  unsigned j = harmonic(p.factors[0]) ? 0 : 1;
  if (j >= p.factors.size() || !harmonic(p.factors[j]))
    return false;
  const gen &wave = p.factors[j], &angle = wave._SYMBptr->feuille;
  if (!w.read(angle) || w.factors.size() != 2 || is_exactly_zero(w.k) ||
      !((w.factors[0] == s.x && w.factors[1] == cst_pi) ||
        (w.factors[1] == s.x && w.factors[0] == cst_pi)))
    return false;
  gen base = s.x, n = 0, a = 1, b = 0;
  if (p.factors.size() == 2) {
    const gen & term = p.factors[1 - j];
    if (term.is_symb_of_sommet(at_pow) && term._SYMBptr->feuille.type == _VECT &&
        term._SYMBptr->feuille._VECTptr->size() == 2) {
      base = term._SYMBptr->feuille._VECTptr->front();
      n = term._SYMBptr->feuille._VECTptr->back();
    } else {
      base = term;
      n = 1;
    }
    if (!affine(base, s.x, a, b))
      return false;
  }
  bool numeric = n.type == _INT_ && !n.subtype;
  if (numeric ? (n.val < 0 || n.val > 8)
              : (!s.definite || !s.teaching || !parameter(n, s.x, contextptr)))
    return false;
  bool sine = wave.is_symb_of_sommet(at_sin);
  gen partner = symbolic(sine ? at_cos : at_sin, angle);
  gen l, h, sl, sh, cl, ch;
  if (s.definite) {
    if (!school_number(s.lo()) || !school_number(s.hi()))
      return false;
    l = a * s.lo() + b;
    h = a * s.hi() + b;
    if (!numeric && (!is_strictly_positive(l, contextptr) || !is_strictly_positive(h, contextptr)))
      return false;
    gen low = school_scale(w.k * s.lo(), cst_pi), high = school_scale(w.k * s.hi(), cst_pi);
    sl = sin(low, contextptr);
    sh = sin(high, contextptr);
    cl = cos(low, contextptr);
    ch = cos(high, contextptr);
  }
  if (s.teaching && !is_exactly_zero(n)) {
    gen freq = school_scale(w.k, cst_pi), sign = sine ? minus_one : plus_one;
    gen I = s.held(s.g),
        J = s.held(school_scale(p.k, linear_power(base, n - 1, contextptr) * partner));
    gen V = sign * p.k;
    gen B = s.definite ? school_scale(V, linear_power(h, n, contextptr) * (sine ? ch : sh) -
                                             linear_power(l, n, contextptr) * (sine ? cl : sl))
                       : school_scale(V, linear_power(base, n, contextptr) * partner);
    s.first = symb_equal(freq * I, B - school_scale(sign * n * a, J));
    if (n != 1) {
      gen K = s.held(school_scale(p.k, linear_power(base, n - 2, contextptr) * wave));
      gen D = s.definite
                  ? school_scale(-V, linear_power(h, n - 1, contextptr) * (sine ? sh : ch) -
                                         linear_power(l, n - 1, contextptr) * (sine ? sl : cl))
                  : school_scale(-V, linear_power(base, n - 1, contextptr) * wave);
      gen second = symb_equal(freq * J, D + school_scale(sign * (n - 1) * a, K));
      gen endpoint = school_number(B) ? school_scale(w.k * B, cst_pi) : freq * B;
      gen combined = symb_equal(school_scale(w.k * w.k, pow(cst_pi, 2, contextptr) * I),
                                endpoint - school_scale(sign * n * a, D) -
                                    school_scale(n * (n - 1) * a * a, K));
      s.first = gen(makevecteur(s.first, second, combined), _LIST__VECT);
    }
    if (!numeric) {
      s.F = unevaluated_integral(s.g, s.x);
      s.answer = I;
      return true;
    }
  }
  gen F = 0, value = 0, k = p.k;
  for (int i = 0; i <= n.val; ++i) {
    int m = n.val - i;
    gen coef = (sine ? -k : k) / w.k, den = pow(cst_pi, i + 1, contextptr);
    if (s.teaching || !s.definite) {
      gen trig = i % 2 ? wave : partner;
      gen term = linear_power(base, m, contextptr) * trig;
      if (coef.type == _FRAC)
        F += coef._FRACptr->num * term / (coef._FRACptr->den * den);
      else
        F += coef * term / den;
    }
    if (s.definite) {
      gen H = linear_power(h, m, contextptr) * (sine ? ch : sh);
      gen L = linear_power(l, m, contextptr) * (sine ? cl : sl);
      gen difference = collect_terms(H - L);
      if (!is_exactly_zero(difference))
        value += over(school_scale(coef, difference), den);
    }
    k = -m * a * coef;
    sine = !sine;
  }
  s.F = F;
  s.answer = value;
  return true;
}
