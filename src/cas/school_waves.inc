// Multiply real finite Fourier series by one sine/cosine at a time. All
// frequencies have the same parity, so a single signed coefficient array
// suffices. Divide the integer coefficients by 2^(m+n) at the end.
struct harmonics {
  enum { limit = 10 };
  int c[limit + 1], n;
  bool sine;
  harmonics() : c(), n(0), sine(false) {
    c[0] = 1;
  }

  void multiply(bool by_sine) {
    int next[limit + 1] = {};
    next[1] = 2 * c[0];
    for (int j = 1; j <= n; ++j) {
      next[j + 1] += (sine && by_sine ? -c[j] : c[j]);
      if (j > 1 || sine == by_sine)
        next[j - 1] += (!sine && by_sine ? -c[j] : c[j]);
    }
    ++n;
    sine = sine != by_sine;
    for (int j = 0; j <= n; ++j)
      c[j] = next[j];
  }
};

bool real_endpoint(const gen & g, GIAC_CONTEXT) {
  if (school_number(g) || g == cst_pi ||
      (g.is_symb_of_sommet(at_exp) && school_number(g._SYMBptr->feuille)))
    return true;
  if (g.type != _SYMB || taille(g, 16) >= 16)
    return false;
  int sign;
  if (exact_sign(g, sign, contextptr))
    return true;
  return contains(g, cst_pi) && school_number(ratnormal(g / cst_pi, contextptr));
}

// sin^m(ax+b) cos^n(ax+b) times a polynomial. Use the original angle for
// every term, including a rational multiple of pi in the phase.
bool harmonic_lesson(lesson & s, const factored & f, GIAC_CONTEXT) {
  int sine = 0, cosine = 0;
  gen angle = undef;
  polynomial poly;
  poly.c[0] = 1;
  for (unsigned j = 0; j < f.count; ++j) {
    if (f.p[j] <= 0 || f.p[j] % unit_power)
      return false;
    int n = f.p[j] / unit_power;
    const gen & term = f.base[j];
    if (harmonic(term)) {
      const gen & u = term._SYMBptr->feuille;
      if (!is_undef(angle) && u != angle)
        return false;
      angle = u;
      if (term.is_symb_of_sommet(at_sin))
        sine += n;
      else
        cosine += n;
    } else {
      polynomial q;
      if (n > 3 || !q.read(term, s.x))
        return false;
      for (int k = 0; k < n; ++k)
        if (!poly.multiply(q))
          return false;
    }
  }
  int N = sine + cosine;
  if (N < 2 || N > harmonics::limit || (N > 4 && poly.degree) || poly.degree > 3)
    return false;
  if (f.root && !positive_interval(s, false, contextptr))
    return false;
  if (s.definite && (!real_endpoint(s.lo(), contextptr) || !real_endpoint(s.hi(), contextptr)))
    return false;
  gen a, b;
  if (!affine(angle, s.x, a, b)) {
    if (poly.degree || !contains(angle, cst_pi) || !is_linear_wrt(angle, s.x, a, b, contextptr) ||
        !school_number(a) || is_exactly_zero(a) ||
        !school_number(ratnormal(b / cst_pi, contextptr)))
      return false;
  }
  if (s.definite && !poly.degree && N % 2 && N <= 7 && (!sine || !cosine)) {
    // For odd powers on a finite interval retain one differential factor.
    // cos^2=1-sin^2 or sin^2=1-cos^2 then leaves a polynomial integral.
    polynomial q, r;
    q.c[0] = (sine ? -f.k : f.k) * poly.c[0] / a;
    r.c[0] = 1;
    r.c[2] = -1;
    r.degree = 2;
    for (int j = 1; j < N; j += 2)
      if (!q.multiply(r))
        return false;
    gen change = symbolic(sine ? at_cos : at_sin, angle);
    gen lo = subst(change, s.x, s.lo(), false, contextptr),
        hi = subst(change, s.x, s.hi(), false, contextptr);
    if (s.teaching)
      s.F = q.integral(change, contextptr);
    gen H = integral_at(q, hi, contextptr);
    gen L = integral_at(q, lo, contextptr);
    s.answer = common_fraction(collect_terms(H - L), 2);
    if (s.teaching) {
      gen u = s.variable();
      gen D = school_scale(sine ? -a : a, symbolic(sine ? at_sin : at_cos, angle));
      s.substitution(u, change, D, q.value(u, contextptr), lo, hi);
    }
    return true;
  }
  harmonics series;
  for (int i = 0; i < N; ++i)
    series.multiply(i < sine);
  int common = 1 << N;
  for (int j = 0; j <= N; ++j)
    if (series.c[j])
      common = gcd(common, std::abs(series.c[j]));
  gen scale = f.k * common / (1 << N), F = 0, rewrite = 0;
  if (!poly.degree)
    scale = scale * poly.c[0];
  for (int j = poly.degree ? 1 : 0; j <= N; ++j) {
    if (!series.c[j])
      continue;
    int c = series.c[j] / common;
    gen k = scale * c;
    if (!j) {
      F += school_scale(k, s.x);
      if (s.teaching)
        rewrite += c;
      continue;
    }
    gen u = j == 1 ? angle : ratnormal(j * angle, contextptr);
    gen wave = symbolic(series.sine ? at_sin : at_cos, u);
    if (s.teaching)
      rewrite += school_scale(c, wave);
    if (!poly.degree)
      F += school_scale((series.sine ? -k : k) / (j * a),
                        symbolic(series.sine ? at_cos : at_sin, u));
    else {
      polynomial t = poly;
      for (int i = 0; i <= t.degree; ++i)
        t.c[i] = t.c[i] * k;
      gen result;
      if (!parts(wave, t, s.x, result, contextptr))
        return false;
      F += result;
    }
  }
  if (poly.degree && series.c[0]) {
    gen c = scale * (series.c[0] / common);
    polynomial t = poly;
    for (int i = 0; i <= t.degree; ++i)
      t.c[i] = t.c[i] * c;
    F += t.integral(s.x, contextptr);
    if (s.teaching)
      rewrite = gen(series.c[0] / common) + rewrite;
  }
  if (s.definite) {
    gen H = subst(F, s.x, s.hi(), false, contextptr), L = subst(F, s.x, s.lo(), false, contextptr);
    if (is_undef(H) || is_inf(H) || is_undef(L) || is_inf(L))
      return false;
    s.answer = exact_reduce(H - L, contextptr);
    if (!poly.degree && N == 2 && s.answer.type == _SYMB)
      s.answer = collect_terms(s.answer);
    else if (s.answer.type == _SYMB)
      s.answer = common_fraction(s.answer, 32);
  }
  if (s.teaching) {
    if (poly.degree)
      s.present(school_scale(scale, poly.value(s.x, contextptr) * rewrite));
    else if (N == 2)
      s.present(collect_terms(school_scale(scale, rewrite)));
    else
      s.present(school_scale(scale, rewrite));
  }
  s.F = F;
  return true;
}

bool inverse_angle_bound(const gen & g, GIAC_CONTEXT) {
  if (real_endpoint(g, contextptr))
    return true;
  if (g.type != _SYMB || taille(g, 18) >= 18)
    return false;
  const gen & f = g._SYMBptr->feuille;
  if (g.is_symb_of_sommet(at_acos) || g.is_symb_of_sommet(at_asin))
    return school_number(f) && !is_strictly_greater(f * f, 1, contextptr);
  if (g.is_symb_of_sommet(at_neg))
    return inverse_angle_bound(f, contextptr);
  if (!g.is_symb_of_sommet(at_plus) || f.type != _VECT)
    return false;
  const vecteur & v = *f._VECTptr;
  return v.size() == 2 && inverse_angle_bound(v[0], contextptr) &&
         inverse_angle_bound(v[1], contextptr);
}

// Square of a shifted sine, cosine, secant or cosecant. Evaluate sin(2t)
// through sin(t)cos(t) at the bounds to preserve exact inverse-angle values.
bool shifted_square(lesson & s, const factored & f, const gen & wave, GIAC_CONTEXT) {
  if (f.count != 1 || f.p[0] != 2 * unit_power || f.root)
    return false;
  const gen & u = wave._SYMBptr->feuille;
  gen m, c, a, b;
  if (!affine(u, s.x, m, c))
    return false;
  bool sine = wave.is_symb_of_sommet(at_sin);
  bool reciprocal = !affine(f.base[0], wave, a, b);
  if (reciprocal && !affine(f.base[0], symb_inv(wave), a, b))
    return false;
  gen k = f.k, L = 2 * k * a * b / m, R = k * a * a / m;
  if (!reciprocal) {
    if (!s.definite || !inverse_angle_bound(s.lo(), contextptr) ||
        !inverse_angle_bound(s.hi(), contextptr))
      return false;
    gen l = m * s.lo() + c, h = m * s.hi() + c;
    gen sl = sin(l, contextptr), cl = cos(l, contextptr), sh = sin(h, contextptr),
        ch = cos(h, contextptr);
    if (sine) {
      L = -L;
      R = -R;
    }
    gen linear = k * (b * b + a * a / 2), t = ratnormal(2 * u, contextptr);
    gen delta =
        linear * (s.hi() - s.lo()) + L * (sine ? ch - cl : sh - sl) + R * (sh * ch - sl * cl) / 2;
    s.answer = collect_terms(exact_reduce(delta, contextptr));
    s.F = school_scale(linear, s.x) + school_scale(L, symbolic(sine ? at_cos : at_sin, u)) +
          school_scale(R / 4, symb_sin(t));
    if (s.teaching)
      s.present(linear + school_scale(2 * k * a * b, wave) + school_scale(R * m / 2, symb_cos(t)));
    return true;
  }
  gen sec = symbolic(sine ? at_csc : at_sec, u), tan = symbolic(sine ? at_cot : at_tan, u);
  gen logarg = sine ? gen(symbolic(at_tan, ratnormal(u / 2, contextptr))) : sec + tan;
  if (sine)
    R = -R;
  gen constant = k * b * b;
  if (s.definite) {
    gen lo = m * s.lo() + c, hi = m * s.hi() + c;
    if (!school_number(lo) || !school_number(hi) || !pole_free_angle(lo, hi, !sine, contextptr))
      return false;
    gen index = _floor(lo * 113 / 355 - (sine ? zero : plus_one_half), contextptr);
    if (index.type != _INT_)
      return false;
    bool positive = (index.val % 2 == 0) == sine;
    gen sum = constant * (s.hi() - s.lo());
    for (unsigned j = 0; j < 2; ++j) {
      gen t = j ? hi : lo;
      if (!sine && is_exactly_zero(t))
        continue;
      gen ratio = symbolic(sine ? at_cot : at_tan, t);
      gen w = sine ? gen(symbolic(at_tan, t / 2)) : gen(symbolic(at_sec, t)) + ratio;
      gen term = school_scale(R, ratio) + school_scale(L, symb_ln(positive ? w : -w));
      sum += j ? term : -term;
    }
    s.answer = collect_terms(sum);
  }
  s.F = school_scale(constant, s.x) + school_scale(R, tan) + school_scale(L, log_abs(logarg));
  if (s.teaching)
    s.present(constant + school_scale(2 * k * a * b, sec) +
              school_scale(k * a * a, pow(sec, 2, contextptr)));
  return true;
}

bool quadratic_wave(lesson & s, const factored & f, unsigned j, const gen & wave, GIAC_CONTEXT) {
  if (f.count != 2 || f.p[j] != -unit_power || f.p[1 - j] != unit_power || f.root)
    return false;
  const gen &Q = f.base[j], &top = f.base[1 - j], &angle = wave._SYMBptr->feuille;
  polynomial q;
  gen a, b;
  if (!q.read(Q, wave) || q.degree != 2 || !is_exactly_zero(q.c[1]) || !affine(angle, s.x, a, b))
    return false;
  gen A = q.c[0] + q.c[2], B = -q.c[2];
  if (!is_strictly_positive(q.c[0], contextptr) || !is_strictly_positive(A, contextptr))
    return false;
  bool sine = wave.is_symb_of_sommet(at_sin);
  gen y = symbolic(sine ? at_cos : at_sin, angle);
  bool twice =
      top.is_symb_of_sommet(at_sin) && top._SYMBptr->feuille == ratnormal(2 * angle, contextptr);
  if (!twice && top != wave)
    return false;
  gen k = (sine ? -f.k : f.k) / a, l, h;
  if (s.definite) {
    if (!real_endpoint(s.lo(), contextptr) || !real_endpoint(s.hi(), contextptr))
      return false;
    l = subst(y, s.x, s.lo(), false, contextptr);
    h = subst(y, s.x, s.hi(), false, contextptr);
    if (!twice && (!school_number(l) || !school_number(h)))
      return false;
  }
  if (twice) {
    s.F = school_scale(k / B, symb_ln(Q));
    if (s.definite) {
      // At special angles the sine or cosine may be irrational even
      // though its square is rational. Only the squares enter this ratio.
      if (taille(l, 16) >= 16 || taille(h, 16) >= 16)
        return false;
      gen lo = school_number(l) ? l * l : exact_reduce(l * l, contextptr);
      gen hi = school_number(h) ? h * h : exact_reduce(h * h, contextptr);
      if (!school_number(lo) || !school_number(hi))
        return false;
      s.answer = log_multiple(k / B, (A + B * hi) / (A + B * lo), contextptr);
    }
    if (s.teaching && sine)
      s.present(school_scale(2 * f.k, symb_sin(angle) * symb_cos(angle) / Q));
  } else {
    if (!is_strictly_positive(-B, contextptr))
      return false;
    gen d = sqrt(-A / B, contextptr);
    if (!school_number(d))
      return false;
    gen m = k / (-2 * B * d);
    s.F = school_scale(m, symb_ln((d + y) / (d - y)));
    if (s.definite)
      s.answer = log_multiple(m, (d + h) * (d - l) / ((d - h) * (d + l)), contextptr);
  }
  if (s.teaching && (!twice || !sine)) {
    gen u = s.variable(), den = A + school_scale(B, pow(u, 2, contextptr));
    s.substitution(u, y, school_scale(sine ? -a : a, wave),
                   twice ? school_scale(2 * k, u) / den : over(k, den), l, h);
  }
  return true;
}

bool shifted_wave_lesson(lesson & s, const factored & f, GIAC_CONTEXT) {
  for (unsigned i = 0; i < f.count; ++i) {
    if (!f.base[i].is_symb_of_sommet(at_plus))
      continue;
    for (int j = 0; j < 2; ++j) {
      vecteur terms = lop(f.base[i], j ? at_sin : at_cos);
      if (terms.size() != 1)
        continue;
      if (shifted_square(s, f, terms[0], contextptr) ||
          quadratic_wave(s, f, i, terms[0], contextptr))
        return true;
    }
  }
  return false;
}
