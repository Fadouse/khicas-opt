// Inverse-function integrals, including the real logarithmic form Giac
// produces on evaluation. Check the whole quadratic under both roots.
bool inverse_change(lesson & s, const factored & f, unsigned j, const polynomial & q,
                    GIAC_CONTEXT) {
  if (f.p[j] != -unit_power / 2 || q.degree != 2 || !is_exactly_zero(q.c[1]) || f.count < 2 ||
      f.count > 3 || f.root)
    return false;
  bool circle = is_strictly_positive(-q.c[2], contextptr), minus = q.c[0] == -1;
  if ((!minus && q.c[0] != 1) || (circle && minus))
    return false;
  unsigned i = j ? 0 : 1;
  if (f.count == 3) {
    if (f.base[i] == s.x)
      i = 3 - j - i;
    if (f.base[3 - j - i] != s.x || f.p[3 - j - i] != unit_power)
      return false;
  }
  const gen & fn = f.base[i];
  if (f.p[i] != unit_power || fn.type != _SYMB)
    return false;
  const unary_function_ptr * op = circle ? at_asin : minus ? at_acosh : at_asinh;
  gen u = fn._SYMBptr->feuille;
  if (!circle && fn.is_symb_of_sommet(at_ln) && u.is_symb_of_sommet(at_plus) &&
      u._SYMBptr->feuille.type == _VECT && u._SYMBptr->feuille._VECTptr->size() == 2) {
    const vecteur & v = *u._SYMBptr->feuille._VECTptr;
    gen inner;
    unsigned r = square_base(v[0], inner) ? 0 : 1;
    polynomial other;
    if (!square_base(v[r], inner) || !other.read(inner, s.x) || other.degree != 2 ||
        other.c[0] != q.c[0] || other.c[1] != q.c[1] || other.c[2] != q.c[2])
      return false;
    u = v[1 - r];
  } else if (!fn.is_symb_of_sommet(op))
    return false;
  gen a, b;
  if (!affine(u, s.x, a, b) || !is_exactly_zero(b) || (circle ? -a * a : a * a) != q.c[2])
    return false;
  bool by_parts = f.count == 3;
  gen factor = by_parts ? (circle ? -f.k : f.k) / (a * a) : f.k / a;
  gen L, H;
  if (s.definite) {
    gen delta = 0;
    for (int t = 2; t <= 3; ++t) {
      gen y = a * s.args[t];
      if (!school_number(y) || (minus && is_strictly_greater(1, y, contextptr)) ||
          (circle && is_strictly_greater(y * y, 1, contextptr)))
        return false;
      gen r = sqrt(q.c[0] + (circle ? -y * y : y * y), contextptr);
      gen z = circle ? asin(y, contextptr) : ln(y + r, contextptr);
      if (is_undef(z) || is_inf(z))
        return false;
      if (t == 2)
        L = z;
      else
        H = z;
      gen value = by_parts ? r * z - y : pow(z, 2, contextptr) / 2;
      delta += t == 2 ? -value : value;
    }
    linear_sum terms;
    if (!terms.read(delta, factor))
      return false;
    s.answer = terms.value();
    if (terms.used == 1 && !is_exactly_zero(terms.constant) && terms.weight[0] == -terms.constant &&
        terms.weight[0] != 1)
      s.answer = school_scale(terms.weight[0], terms.key[0] - 1);
  }
  gen change = symbolic(op, u);
  if (by_parts) {
    gen product = school_scale(factor, gen(symb_pow(f.base[j], plus_one_half)) * change);
    s.F = product - school_scale(factor, u);
    if (s.teaching)
      s.first = s.by_parts(product, factor * a);
  } else {
    s.F = school_scale(factor / 2, pow(change, 2, contextptr));
    if (s.teaching && !s.definite) {
      // Put I on both sides to make the integration-by-parts step explicit.
      gen I = unevaluated_integral(s.g, s.x),
          square = school_scale(factor, pow(change, 2, contextptr));
      s.first = gen(makevecteur(symb_equal(I, square - I), symb_equal(2 * I, square)), _LIST__VECT);
    } else if (s.teaching) {
      gen z = s.variable();
      s.substitution(z, change, a / gen(symb_pow(f.base[j], plus_one_half)),
                     school_scale(factor, z), L, H);
    }
  }
  return true;
}

bool secant_change(lesson & s, const factored & f, unsigned j, const polynomial & q, GIAC_CONTEXT) {
  if (q.degree != 2 || !is_exactly_zero(q.c[1]) || f.count != 2 || f.p[j] != -unit_power / 2 ||
      f.base[1 - j] != s.x || f.p[1 - j] != -2 * unit_power ||
      !is_strictly_positive(q.c[2], contextptr) || !is_strictly_positive(-q.c[0], contextptr))
    return false;
  gen a = sqrt(q.c[2], contextptr), d = sqrt(-q.c[0], contextptr);
  if (!school_number(a) || !school_number(d))
    return false;
  gen k = f.k / (d * d), l, h;
  if (s.definite) {
    if (!positive_interval(s, true, contextptr))
      return false;
    gen sum = 0;
    for (int t = 2; t <= 3; ++t) {
      gen y = exact_reduce(d / (a * s.args[t]), contextptr);
      gen square = exact_reduce(1 - y * y, contextptr);
      if (!school_number(square) || is_strictly_positive(-square, contextptr))
        return false;
      gen value = sqrt(square, contextptr);
      sum += t == 2 ? -value : value;
      if (s.teaching) {
        if (t == 2)
          l = acos(y, contextptr);
        else
          h = acos(y, contextptr);
      }
    }
    s.answer = exact_reduce(school_scale(k * a, sum), contextptr);
  }
  gen root = symb_pow(f.base[j], plus_one_half);
  s.F = k.type == _FRAC ? k._FRACptr->num * root / (k._FRACptr->den * s.x) : k * root / s.x;
  if (s.teaching) {
    gen u = s.variable(), rel = school_scale(d / a, symbolic(at_sec, u));
    gen e = school_scale(k * a, symb_cos(u));
    gen I = s.definite ? held_definite(e, u, l, h) : unevaluated_integral(e, u);
    s.change(s.x, rel, u, rel * symbolic(at_tan, u), I);
  }
  return true;
}

// Map a polynomial in y times (A*y+B)^p to a short power sum in u=A*y+B.
bool change_coefficients(const polynomial & numerator, const gen & A, const gen & B, int power,
                         const gen & factor, power_sum & out) {
  if (numerator.degree > 4 || is_exactly_zero(A))
    return false;
  polynomial t, linear;
  linear.degree = 1;
  linear.c[0] = -B / A;
  linear.c[1] = 1 / A;
  t.c[0] = numerator.c[numerator.degree];
  for (int j = numerator.degree - 1; j >= 0; --j) {
    if (!t.multiply(linear))
      return false;
    t.c[0] += numerator.c[j];
  }
  out.fractional = power % unit_power != 0;
  for (int j = 0; j <= t.degree; ++j)
    if (!out.add(factor * t.c[j] / A, power + j * unit_power))
      return false;
  return out.count != 0;
}

bool mapped_change(lesson & s, const gen & Q, const power_sum & t, gen l, gen h, bool use_root,
                   GIAC_CONTEXT) {
  if (s.definite) {
    if (!school_number(l) || !school_number(h))
      return false;
    if (l == h)
      s.answer = 0;
    else {
      vecteur bounds = makevecteur(s.g, s.x, l, h);
      lesson mapped(bounds, false, contextptr);
      if (!power_bounds(t, mapped, contextptr) || is_undef(mapped.answer) || is_inf(mapped.answer))
        return false;
      s.answer = mapped.answer;
      if (s.answer.type == _SYMB && !has_op(s.answer, *at_ln)) {
        linear_sum terms;
        if (terms.read(s.answer, 1) && terms.used == 1 && terms.constant.type == _FRAC &&
            terms.weight[0].type == _FRAC &&
            terms.constant._FRACptr->den == terms.weight[0]._FRACptr->den) {
          gen a = terms.weight[0]._FRACptr->num, b = terms.constant._FRACptr->num;
          gen d = terms.constant._FRACptr->den;
          s.answer = (school_scale(a, terms.key[0]) + b) / d;
        }
      }
    }
  }
  s.F = t.expression(Q, true, contextptr);
  if (s.teaching) {
    gen u = s.variable(), derivative = collect_terms(derive(Q, s.x, contextptr));
    if (use_root) {
      power_sum root;
      for (int i = 0; i < t.count; ++i)
        if (!root.add(2 * t.c[i], 2 * t.p[i] + unit_power))
          return false;
      if (s.definite) {
        l = sqrt(l, contextptr);
        h = sqrt(h, contextptr);
      }
      gen z = symb_pow(Q, plus_one_half);
      s.substitution(u, z, over(ratnormal(derivative / 2, contextptr), z),
                     root.expression(u, false, contextptr), l, h);
    } else
      s.substitution(u, Q, derivative, t.expression(u, false, contextptr), l, h);
  }
  return true;
}

// x^m*(A*x^r+B)^p. Require m+1 to be a multiple of r. A quadratic
// on an interval containing zero must be checked also at its vertex.
bool binomial_change(lesson & s, const factored & f, unsigned j, const polynomial & q,
                     GIAC_CONTEXT) {
  if (f.count != 2 || f.base[1 - j] != s.x || (q.degree != 1 && q.degree != 2) ||
      (q.degree == 2 && !is_exactly_zero(q.c[1])))
    return false;
  int n = f.p[j], m = f.p[1 - j], r = q.degree;
  if (r == 1 && n == -unit_power && m >= 2 * unit_power)
    return false;
  if (m <= 0 || m > 9 * unit_power || (m + unit_power) % (r * unit_power) ||
      (n >= 0 && n % unit_power == 0 && r == 1) || (n == -unit_power && r == 2))
    return false;
  const gen &a = q.c[r], &b = q.c[0], &Q = f.base[j];
  polynomial p;
  p.degree = (m + unit_power) / (r * unit_power) - 1;
  if (p.degree > 4)
    return false;
  p.c[p.degree] = 1;
  power_sum t;
  if (!change_coefficients(p, a, b, n, f.k / r, t))
    return false;
  gen l, h;
  if (s.definite) {
    int sl, sh;
    if (!exact_sign(s.lo(), sl, contextptr) || !exact_sign(s.hi(), sh, contextptr))
      return false;
    l = exact_reduce(a * pow(s.lo(), r, contextptr) + b, contextptr);
    h = exact_reduce(a * pow(s.hi(), r, contextptr) + b, contextptr);
    int lq, hq;
    if (!exact_sign(l, lq, contextptr) || !exact_sign(h, hq, contextptr))
      return false;
    if (n < 0 || n % unit_power) {
      if (lq < 0 || hq < 0 || (n <= -unit_power && (!lq || !hq)))
        return false;
      if (r == 2 && sl * sh <= 0 && !is_strictly_positive(b, contextptr))
        return false;
    }
  }
  bool root = (n == unit_power / 2 && a == 1) ||
              (n == -unit_power / 2 && is_strictly_positive(-a, contextptr) && r == 2);
  if (!mapped_change(s, Q, t, l, h, root, contextptr))
    return false;
  if (r == 2 && m == unit_power && n == -3 * unit_power / 2 &&
      is_strictly_positive(-a, contextptr) && is_strictly_positive(b, contextptr)) {
    // x=(d/c)sin(u) removes the square root on -pi/2 < u < pi/2.
    gen c = sqrt(-a, contextptr), d = sqrt(b, contextptr);
    if (school_number(c) && school_number(d)) {
      gen L, H;
      if (s.definite) {
        gen values[2];
        for (int i = 0; i <= 1; ++i) {
          gen z = i ? h : l;
          if (z.type == _FRAC)
            values[i] = sqrt(z._FRACptr->den, contextptr) / sqrt(z._FRACptr->num, contextptr);
          else
            values[i] = 1 / sqrt(z, contextptr);
        }
        s.answer = school_scale(-f.k / a, values[1] - values[0]);
        if (s.teaching) {
          L = asin(school_scale(c / d, s.lo()), contextptr);
          H = asin(school_scale(c / d, s.hi()), contextptr);
        }
      }
      if (s.teaching) {
        gen u = s.variable(), rel = school_scale(d / c, symb_sin(u));
        gen expr = school_scale(-f.k / (a * d), gen(symbolic(at_sec, u)) * symbolic(at_tan, u));
        gen I = s.definite ? held_definite(expr, u, L, H) : unevaluated_integral(expr, u);
        s.change(s.x, rel, u, school_scale(d / c, symb_cos(u)), I);
      }
    }
  }
  if (n == -unit_power && r == 1) {
    gen scale = f.k / a;
    gen z = -b / a, value = 0;
    for (int i = 0; i < p.degree; ++i)
      value += school_scale(scale * (i ? pow(z, i, contextptr) : plus_one) / (p.degree - i),
                            pow(s.x, p.degree - i, contextptr));
    s.F = value + school_scale(scale * pow(z, p.degree, contextptr), log_abs(Q));
  }
  return true;
}

// sin(2t) or sin(t)cos(t) times (A+B*sin(t))^p, or its cosine analogue.
// With y=sin(t) the numerator is 2*y*dy, and with y=cos(t) it is
// -2*y*dy. The same two-term power sum handles both changes of variable.
bool double_wave_change(lesson & s, const factored & f, GIAC_CONTEXT) {
  if ((f.count != 2 && f.count != 3) || f.root)
    return false;
  unsigned pos = 0;
  while (pos < f.count && harmonic(f.base[pos]))
    ++pos;
  if (pos == f.count || !f.base[pos].is_symb_of_sommet(at_plus))
    return false;
  const gen & Q = f.base[pos];
  int n = f.p[pos];
  if (n <= -unit_power || n > 5 * unit_power)
    return false;
  gen angle;
  bool first = true, was_sin = false;
  for (unsigned i = 0; i < f.count; ++i) {
    if (i == pos)
      continue;
    const gen & wave = f.base[i];
    if (f.p[i] != unit_power || !harmonic(wave))
      return false;
    bool sine = wave.is_symb_of_sommet(at_sin);
    const gen & v = wave._SYMBptr->feuille;
    if (f.count == 2) {
      if (!sine)
        return false;
      angle = ratnormal(v / 2, contextptr);
    } else if (first) {
      angle = v;
      was_sin = sine;
      first = false;
    } else if (was_sin == sine || angle != v)
      return false;
  }
  gen slope, offset, a, b;
  if (!affine(angle, s.x, slope, offset))
    return false;
  bool sine = affine(Q, symb_sin(angle), a, b);
  if (!sine && !affine(Q, symb_cos(angle), a, b))
    return false;
  // At B=|A| (in the notation a*y+b) an isolated zero has order 2.
  // The numerator then vanishes to order 1, so powers p>-1 are integrable.
  if (n % unit_power && is_strictly_greater(abs(a, contextptr), b, contextptr))
    return false;
  gen k = f.count == 2 ? 2 * f.k : f.k;
  polynomial y;
  y.degree = 1;
  y.c[1] = 1;
  power_sum terms;
  if (!change_coefficients(y, a, b, n, (sine ? k : -k) / slope, terms))
    return false;
  gen l, h;
  if (s.definite) {
    if (!real_endpoint(s.lo(), contextptr) || !real_endpoint(s.hi(), contextptr))
      return false;
    l = subst(Q, s.x, s.lo(), false, contextptr);
    h = subst(Q, s.x, s.hi(), false, contextptr);
  }
  if (!mapped_change(s, Q, terms, l, h, false, contextptr))
    return false;
  if (s.definite)
    s.answer = collect_terms(s.answer);
  if (s.teaching && f.count == 2) {
    gen num = school_scale(k, symb_sin(angle) * symb_cos(angle));
    gen e = n < 0 ? num / present_power(Q, -n, false, contextptr)
                  : num * present_power(Q, n, false, contextptr);
    s.first._VECTptr->insert(s.first._VECTptr->begin(), s.held(e));
  }
  return true;
}

// Odd powers of sin or cos times a power of a shifted companion function.
// The shift test controls the entire range, even when y is not monotone.
bool odd_wave_change(lesson & s, const factored & f, unsigned j, GIAC_CONTEXT) {
  if (f.count != 2 || !harmonic(f.base[j]) || f.p[j] < unit_power || f.p[j] > 5 * unit_power ||
      (f.p[j] - unit_power) % (2 * unit_power))
    return false;
  bool sine = f.base[j].is_symb_of_sommet(at_sin);
  const gen &angle = f.base[j]._SYMBptr->feuille, &Q = f.base[1 - j];
  gen slope, shift, a, b;
  gen y = symbolic(sine ? at_cos : at_sin, angle);
  if (!affine(angle, s.x, slope, shift) || !affine(Q, y, a, b))
    return false;
  int n = f.p[1 - j];
  polynomial p, r;
  p.c[0] = 1;
  r.c[0] = 1;
  r.c[2] = -1;
  r.degree = 2;
  for (int i = unit_power; i < f.p[j]; i += 2 * unit_power)
    if (!p.multiply(r))
      return false;
  power_sum t;
  if (!change_coefficients(p, a, b, n, (sine ? -f.k : f.k) / slope, t))
    return false;
  gen l, h;
  if (s.definite) {
    gen low = slope * s.lo() + shift, high = slope * s.hi() + shift;
    if (n < 0 || n % unit_power) {
      if (b == a || b == -a) {
        if (!is_strictly_positive(b, contextptr))
          return false;
        // 1+/-sin(u)=2 sin^2((u+/-pi/2)/2).
        gen phase = sine ? zero : (a == b ? cst_pi / 2 : -cst_pi / 2);
        if (!pole_free_angle((low + phase) / 2, (high + phase) / 2, sine && a == b, contextptr))
          return false;
      } else if (!is_strictly_positive(b - abs(a, contextptr), contextptr))
        return false;
    }
    l = exact_reduce(a * (sine ? cos(low, contextptr) : sin(low, contextptr)) + b, contextptr);
    h = exact_reduce(a * (sine ? cos(high, contextptr) : sin(high, contextptr)) + b, contextptr);
  }
  return mapped_change(s, Q, t, l, h, false, contextptr);
}

// Rationalize sqrt(a*x+b)/(c*x+d) by u=sqrt(a*x+b).
bool radical_quotient(lesson & s, const factored & f, unsigned j, const polynomial & q,
                      GIAC_CONTEXT) {
  if (q.degree != 1 || f.count != 2 || f.p[j] != unit_power / 2 || f.p[1 - j] != -unit_power)
    return false;
  gen a = q.c[1], b = q.c[0], c, d;
  if (!affine(f.base[1 - j], s.x, c, d))
    return false;
  gen D = b - a * d / c;
  if (!is_strictly_positive(D, contextptr))
    return false;
  gen r = sqrt(D, contextptr);
  if (!school_number(r))
    return false;
  gen k = f.k / c, L, H;
  if (s.definite) {
    gen l = a * s.lo() + b, h = a * s.hi() + b;
    if (!school_number(l) || !school_number(h) || is_strictly_positive(-l, contextptr) ||
        is_strictly_positive(-h, contextptr) ||
        !is_strictly_positive((l - D) * (h - D), contextptr))
      return false;
    L = sqrt(l, contextptr);
    H = sqrt(h, contextptr);
    if (!school_number(L) || !school_number(H))
      return false;
    gen ratio = (H - r) * (L + r) / ((H + r) * (L - r));
    gen linear = 2 * (H - L), logterm = ln(ratio, contextptr);
    s.answer = linear == r ? school_scale(k * r, 1 + logterm)
                           : school_scale(k * linear, plus_one) + school_scale(k * r, logterm);
  }
  gen z = symb_pow(f.base[j], plus_one_half);
  s.F = school_scale(2 * k, z) + school_scale(k * r, log_abs((z - r) / (z + r)));
  if (s.teaching) {
    gen u = s.variable();
    s.substitution(u, z, over(a / 2, z),
                   school_scale(2 * k, pow(u, 2, contextptr)) / (pow(u, 2, contextptr) - D), L, H);
  }
  return true;
}

bool quadratic_root(lesson & s, const factored & f, unsigned j, const polynomial & q,
                    GIAC_CONTEXT) {
  if (q.degree != 2 || !is_exactly_zero(q.c[1]) || !is_strictly_positive(q.c[0], contextptr) ||
      f.count > 2 || (f.p[j] != unit_power / 2 && f.p[j] != -unit_power / 2))
    return false;
  bool circular = is_strictly_positive(-q.c[2], contextptr), reciprocal = f.p[j] < 0;
  gen a = sqrt(circular ? -q.c[2] : q.c[2], contextptr), d = sqrt(q.c[0], contextptr);
  if (!school_number(a) || (!school_number(d) && !reciprocal))
    return false;
  gen k = f.k, x = s.x, basic = q.value(x, contextptr), root = symb_pow(basic, plus_one_half);
  if (f.count == 2) {
    polynomial p;
    if (!reciprocal || f.p[1 - j] != unit_power || !p.read(f.base[1 - j], x) || p.degree != 1 ||
        is_exactly_zero(p.c[0]) || s.definite)
      return false;
    if (!quadratic(q, -plus_one_half, k * p.c[1], k * p.c[0], x, s.F, contextptr))
      return false;
    if (s.teaching)
      s.present(school_scale(k * p.c[1], x) / root + over(k * p.c[0], root));
    return true;
  }
  gen u = school_number(d) ? school_scale(a / d, x) : school_scale(a, x) / d;
  gen inverse = symbolic(circular ? at_asin : at_asinh, u), l, h;
  bool left = false, right = false;
  if (s.definite) {
    if (!school_number(d))
      return false;
    gen sum = 0;
    for (int j = 2; j <= 3; ++j) {
      const gen & t = s.args[j];
      if (!real_endpoint(t, contextptr))
        return false;
      gen z = school_scale(a / d, t), square = exact_reduce(z * z, contextptr);
      if (!school_number(square) || (circular && is_strictly_greater(square, 1, contextptr)))
        return false;
      if (circular && reciprocal && square == 1) {
        if (j == 2)
          left = true;
        else
          right = true;
      }
      gen angle = circular             ? asin(z, contextptr)
                  : is_exactly_zero(t) ? zero
                                       : gen(symbolic(at_asinh, z));
      if (j == 2)
        l = angle;
      else
        h = angle;
      gen term =
          reciprocal
              ? school_scale(k / a, angle)
              : school_scale(k * d / 2, t * sqrt(circular ? 1 - square : 1 + square, contextptr)) +
                    school_scale(k * d * d / (2 * a), angle);
      sum += j == 2 ? -term : term;
    }
    s.answer = collect_terms(sum);
    if (s.teaching && (left || right)) {
      bool reversed = is_strictly_greater(s.lo(), s.hi(), contextptr);
      if (left && right && s.lo() != s.hi()) {
        int side = reversed ? -1 : 1;
        s.first = s.limiting(s.lo(), zero, true, side) + s.limiting(zero, s.hi(), false, -side);
      } else
        s.improper(reversed, false, left, right);
    }
  }
  if (reciprocal)
    s.F = school_scale(k / a, inverse);
  else {
    gen first = school_scale(k / 2, x * root);
    if (a == d) {
      gen square = pow(x, 2, contextptr);
      first = school_scale(k * a / 2,
                           x * gen(symb_pow(circular ? 1 - square : square + 1, plus_one_half)));
    }
    s.F = first + school_scale(k * d * d / (2 * a), inverse);
  }
  if (s.teaching && is_exactly_zero(s.first) && school_number(d)) {
    gen y = s.variable();
    gen change = school_scale(d / a, symbolic(circular ? at_sin : at_sinh, y));
    gen wave = symbolic(circular ? at_cos : at_cosh, y);
    gen expr = reciprocal ? k / a : school_scale(k * d * d / a, pow(wave, 2, contextptr));
    gen I = s.definite ? held_definite(expr, y, l, h) : unevaluated_integral(expr, y);
    s.change(x, change, y, school_scale(d / a, wave), I);
  }
  return true;
}

// x sqrt(c/pi - b x^2) occurs in normalised circular densities. Scale
// the endpoint tests by pi, keeping every comparison rational. The
// radicand is concave, hence both endpoint tests suffice on the interval.
bool circular_density(lesson & s, const factored & f, GIAC_CONTEXT) {
  if (f.count != 2)
    return false;
  unsigned j = f.base[0] == s.x ? 0 : 1;
  const gen & q = f.base[1 - j];
  if (f.base[j] != s.x || f.p[j] != unit_power || f.p[1 - j] != unit_power / 2 ||
      !q.is_symb_of_sommet(at_plus) || !contains(q, cst_pi))
    return false;
  linear_sum terms;
  if (!terms.read(q, 1) || terms.used != 2 || !is_exactly_zero(terms.constant))
    return false;
  unsigned k = terms.key[0].is_symb_of_sommet(at_inv) ? 0 : 1;
  if (!terms.key[k].is_symb_of_sommet(at_inv) || terms.key[k]._SYMBptr->feuille != cst_pi ||
      terms.key[1 - k] != pow(s.x, 2, contextptr))
    return false;
  gen c = terms.weight[k], b = -terms.weight[1 - k], limits[2];
  if (!is_strictly_positive(c, contextptr) || !is_strictly_positive(b, contextptr))
    return false;
  gen scale = -f.k / (2 * b);
  if (s.definite) {
    gen delta = 0;
    for (int i = 0; i < 2; ++i) {
      const gen & endpoint = s.args[i + 2];
      gen mapped = c;
      if (!is_exactly_zero(endpoint)) {
        factored t;
        if (!t.read(endpoint) || t.root || t.count != 1 || t.base[0] != cst_pi ||
            t.p[0] != -unit_power / 2)
          return false;
        mapped -= b * t.k * t.k;
      }
      if (!rational_bound(mapped) || is_strictly_positive(-mapped, contextptr))
        return false;
      gen value = endpoint_power(mapped, 3 * unit_power / 2, contextptr);
      delta += i ? value : -value;
      limits[i] = mapped / cst_pi;
    }
    s.answer = over(school_scale(2 * scale / 3, delta), symb_pow(cst_pi, gen(3) / 2));
  }
  s.F = power_primitive(q, plus_one_half, scale, contextptr);
  if (s.teaching) {
    gen u = s.variable();
    s.substitution(u, q, school_scale(-2 * b, s.x), school_scale(scale, symb_pow(u, plus_one_half)),
                   limits[0], limits[1]);
  }
  return true;
}

// For x != 0, d ln|x| = dx/x on each real component. Keep the absolute
// value in the answer. A local substitution says nothing about convergence
// across x=0, so leave definite integrals to the interval-aware dispatcher.
bool logarithm_change(lesson & s, const factored & f, GIAC_CONTEXT) {
  if (s.definite || f.root || f.count < 2 || f.count > 3)
    return false;
  int degree = 0;
  gen logarithm, numerator;
  bool reciprocal = false;
  for (unsigned i = 0; i < f.count; ++i) {
    const gen & base = f.base[i];
    if (base == s.x && f.p[i] == -unit_power)
      reciprocal = true;
    else if (base.is_symb_of_sommet(at_plus) && f.p[i] == -unit_power &&
             base._SYMBptr->feuille.type == _VECT && base._SYMBptr->feuille._VECTptr->size() == 2) {
      const vecteur & v = *base._SYMBptr->feuille._VECTptr;
      unsigned j = v[0] == 1 ? 1 : 0;
      gen exponent;
      if (degree || v[1 - j] != 1 || !split_power(v[j], logarithm, exponent) ||
          exponent.type != _INT_ || exponent.subtype || exponent.val < 2 || exponent.val > 60 ||
          exponent.val % 2)
        return false;
      degree = exponent.val / 2;
    } else if (base.is_symb_of_sommet(at_ln) && f.p[i] > 0)
      numerator = base;
    else
      return false;
  }
  if (!reciprocal || !degree || !logarithm.is_symb_of_sommet(at_ln))
    return false;
  const gen & argument = logarithm._SYMBptr->feuille;
  if (!argument.is_symb_of_sommet(at_abs) || argument._SYMBptr->feuille != s.x)
    return false;
  if (degree == 1 ? f.count != 2 : numerator != logarithm)
    return false;
  for (unsigned i = 0; i < f.count; ++i)
    if (f.base[i] == logarithm && f.p[i] != (degree - 1) * unit_power)
      return false;
  gen t = pow(logarithm, degree, contextptr);
  s.F = school_scale(f.k / degree, atan(t, contextptr));
  if (s.teaching) {
    gen u = s.variable();
    gen derivative =
        degree == 1 ? inv(s.x, contextptr) : degree * pow(logarithm, degree - 1, contextptr) / s.x;
    s.substitution(u, t, derivative, (f.k / degree) / (1 + pow(u, 2, contextptr)), 0, 0);
  }
  return true;
}

bool changes(lesson & s, GIAC_CONTEXT) {
  if (s.g.type != _SYMB || s.g.is_symb_of_sommet(at_plus))
    return false;
  factored f;
  if (!f.read(s.g) || !f.count || f.count > 3)
    return false;
  if ((has_op(s.g, *at_sin) || has_op(s.g, *at_cos)) &&
      (harmonic_lesson(s, f, contextptr) || shifted_wave_lesson(s, f, contextptr) ||
       double_wave_change(s, f, contextptr)))
    return true;
  if (logarithm_change(s, f, contextptr) || parts_lesson(s, f, contextptr))
    return true;
  if (f.root)
    return false;
  if (circular_density(s, f, contextptr))
    return true;
  for (unsigned j = 0; j < f.count; ++j) {
    if (odd_wave_change(s, f, j, contextptr))
      return true;
    if (f.base[j] == s.x)
      continue;
    polynomial q;
    if (!q.read(f.base[j], s.x))
      continue;
    if (inverse_change(s, f, j, q, contextptr) || secant_change(s, f, j, q, contextptr) ||
        binomial_change(s, f, j, q, contextptr) || radical_quotient(s, f, j, q, contextptr) ||
        quadratic_root(s, f, j, q, contextptr))
      return true;
  }
  return rational_change(s, f, contextptr) || parameter_fractions(s, f, contextptr);
}
