// Arc length and surface area. Prove non-negativity on the interval before
// removing an absolute value or combining two square roots.
bool positive_interval(const lesson & s, bool strict, GIAC_CONTEXT) {
  int l, h;
  return s.definite && exact_sign(s.lo(), l, contextptr) && exact_sign(s.hi(), h, contextptr) &&
         (strict ? (l > 0 && h > 0) : (l >= 0 && h >= 0));
}

bool square_base(const gen & g, gen & base) {
  gen n;
  return split_power(g, base, n) && n == plus_one_half;
}

bool conjugate_rule(lesson & s, const gen & den, const gen & k, GIAC_CONTEXT) {
  if (!den.is_symb_of_sommet(at_plus) || den._SYMBptr->feuille.type != _VECT)
    return false;
  const vecteur & v = *den._SYMBptr->feuille._VECTptr;
  gen u, w, a, b, c, d;
  if (v.size() != 2 || !square_base(v[0], u) || !square_base(v[1], w) || !affine(u, s.x, a, b) ||
      !affine(w, s.x, c, d) || a != c || b == d)
    return false;
  gen coef = k / (b - d);
  if (s.definite) {
    gen diff = 0;
    for (unsigned j = 2; j < 4; ++j) {
      gen x = a * s.args[j];
      int l, h;
      if (!exact_sign(x + b, l, contextptr) || !exact_sign(x + d, h, contextptr) || l < 0 || h < 0)
        return false;
      gen f = (x + b) * sqrt(x + b, contextptr) - (x + d) * sqrt(x + d, contextptr);
      diff += j == 2 ? -f : f;
    }
    // These are already linear combinations of exact roots. Constructing
    // their joint algebraic extension costs exponentially more space.
    s.answer = school_scale(2 * coef / (3 * a), collect_terms(diff));
  }
  if (s.teaching)
    s.present(school_scale(coef, v[0] - v[1]));
  gen n = gen(3) / 2;
  s.F = school_scale(2 * coef / (3 * a), gen(symb_pow(u, n)) - symb_pow(w, n));
  return true;
}

bool inverse_length(lesson & s, const power_sum & q, const gen & k, GIAC_CONTEXT) {
  // sqrt(A+B/x^2) = A*x/sqrt(A*x^2+B) + B/(x*sqrt(A*x^2+B)) on x>0.
  if (q.p[0] != 0 || q.p[1] != -2 * unit_power || !positive_interval(s, true, contextptr) ||
      !school_number(s.lo()) || !school_number(s.hi()))
    return false;
  const gen &a = q.c[0], &b = q.c[1], &x = s.x;
  gen d = sqrt(b, contextptr);
  if (!school_number(d))
    return false;
  gen lo = sqrt(a * s.lo() * s.lo() + b, contextptr),
      hi = sqrt(a * s.hi() * s.hi() + b, contextptr);
  gen root = symb_pow(school_scale(a, pow(x, 2, contextptr)) + b, plus_one_half);
  gen ratio = exact_reduce(s.hi() * (lo + d) / (s.lo() * (hi + d)), contextptr);
  if (s.teaching)
    s.present(school_scale(k * a, x / root) + school_scale(k * b, 1 / (x * root)));
  s.F = school_scale(k, root) + school_scale(k * d, symb_ln(x / (root + d)));
  s.answer = school_scale(k, hi - lo) + school_scale(k * d, ln(ratio, contextptr));
  return true;
}

bool length_rule(lesson & s, const gen & base, const gen & k, GIAC_CONTEXT) {
  power_sum q;
  if (!q.read(base, s.x) || (q.count != 2 && q.count != 3) || q.odd)
    return false;
  for (int i = 0; i < q.count; ++i)
    if (!is_strictly_positive(q.c[i], contextptr))
      return false;
  if (q.count == 2 && q.p[1] < 0)
    return inverse_length(s, q, k, contextptr);
  int low = q.p[q.count - 1];
  if (low < 0 || low % 2 || q.p[0] % 2)
    return false;
  const gen & x = s.x;
  // For indefinite real powers, require either an explicit sqrt(x) in
  // the domain or a globally nonnegative polynomial square root.
  if (s.definite) {
    if (!positive_interval(s, false, contextptr))
      return false;
  } else if (!contains(base, symb_pow(x, plus_one_half)) &&
             (low % (4 * unit_power) || q.p[0] % (4 * unit_power)))
    return false;
  gen c = sqrt(q.c[q.count - 1], contextptr);
  if (!school_number(c))
    return false;
  if (q.count == 3) {
    if (q.p[0] + low != 2 * q.p[1] || q.c[1] * q.c[1] != 4 * q.c[0] * q.c[2])
      return false;
    gen a = q.c[1] / (2 * c);
    power_sum root;
    if (!root.add(k * a, q.p[0] / 2) || !root.add(k * c, low / 2))
      return false;
    s.F = root.expression(x, true, contextptr);
    if (s.definite) {
      gen r = subst(s.F, x, s.hi(), false, contextptr) - subst(s.F, x, s.lo(), false, contextptr);
      s.answer = collect_terms(exact_reduce(r, contextptr));
    }
    if (s.teaching)
      s.present(root.expression(x, false, contextptr));
    return true;
  }
  // sqrt(C*x^(2m)*(1+D*x^(m+1))) with m>=0.
  int r = q.p[0] - low;
  if (r != low / 2 + unit_power || !low || (!s.definite && !q.fractional))
    return false;
  gen d = q.c[0] / q.c[1], change = 1 + school_scale(d, present_power(x, r, false, contextptr));
  gen weight = 2 * k * c / (3 * d * rate(r));
  if (s.definite) {
    if (!school_number(s.lo()) || !school_number(s.hi()))
      return false;
    gen l = 1 + d * endpoint_power(s.lo(), r, contextptr),
        h = 1 + d * endpoint_power(s.hi(), r, contextptr);
    s.answer = collect_terms(exact_reduce(
        school_scale(weight, h * sqrt(h, contextptr) - l * sqrt(l, contextptr)), contextptr));
  }
  s.F = school_scale(weight, symb_pow(change, gen(3) / 2));
  if (s.teaching)
    s.present(school_scale(k * c, present_power(x, low / 2, false, contextptr) *
                                      symb_pow(change, plus_one_half)));
  return true;
}

// In surface area integrals the speed may be sqrt((P+Q/x)^2).
// On x>0, P*x+Q is linear. Check both ends before choosing either sign.
bool square_speed(lesson & s, const power_sum & q, const gen & k, GIAC_CONTEXT) {
  if (q.count != 3 || q.p[0] || q.p[1] != -unit_power || q.p[2] != -2 * unit_power ||
      !is_strictly_positive(q.c[0], contextptr) || q.c[1] * q.c[1] != 4 * q.c[0] * q.c[2])
    return false;
  gen P = sqrt(q.c[0], contextptr);
  if (!school_number(P))
    return false;
  gen Q = q.c[1] / (2 * P);
  int l = 1, h = 1;
  if (s.definite &&
      (!school_number(s.lo()) || !school_number(s.hi()) ||
       !exact_sign(P * s.lo() + Q, l, contextptr) || !exact_sign(P * s.hi() + Q, h, contextptr)))
    return false;
  if (l * h < 0 || (!s.definite && is_strictly_positive(-Q, contextptr))) {
    // The absolute value changes sign at c. Matching both primitives at
    // c is essential; sign(P*x+Q)*F(x) on its own would have a jump.
    gen c = -Q / P, linear = school_scale(P, s.x) + Q;
    power_sum terms;
    if (!terms.add(P, unit_power / 2) || !terms.add(Q, -unit_power / 2))
      return false;
    // Since P*c=-Q the value at the joint is 4*Q*sqrt(c)/3.
    gen offset = school_scale(4 * Q / 3, sqrt(c, contextptr));
    s.F = school_scale(k, gen(symbolic(at_sign, linear)) *
                              (terms.expression(s.x, true, contextptr) - offset));
    if (!s.definite) {
      if (s.teaching)
        s.present(school_scale(k, gen(symb_abs(linear)) / symb_pow(s.x, plus_one_half)));
      return true;
    }
    vecteur left = makevecteur(s.g, s.x, s.lo(), c), right = makevecteur(s.g, s.x, c, s.hi());
    lesson L(left, false, contextptr), H(right, false, contextptr);
    if (!power_bounds(terms, L, contextptr) || !power_bounds(terms, H, contextptr))
      return false;
    s.answer = collect_terms(school_scale(l * k, L.answer) + school_scale(h * k, H.answer));
    if (s.teaching) {
      gen part = terms.expression(s.x, false, contextptr);
      s.first = held_definite(school_scale(l * k, part), s.x, s.lo(), c) +
                held_definite(school_scale(h * k, part), s.x, c, s.hi());
    }
    return true;
  }
  if (l < 0 || h < 0) {
    P = -P;
    Q = -Q;
  }
  power_sum t;
  if (!t.add(P, unit_power / 2) || !t.add(Q, -unit_power / 2) ||
      (s.definite && !power_bounds(t, s, contextptr)))
    return false;
  s.F = school_scale(k, t.expression(s.x, true, contextptr));
  if (s.definite)
    s.answer = school_number(s.answer) ? school_scale(s.answer, k) : school_scale(k, s.answer);
  if (s.teaching) {
    gen change = school_scale(k, gen(symb_pow(s.x, plus_one_half)) * (P + over(Q, s.x)));
    s.first = gen(makevecteur(unevaluated_integral(change, s.x),
                              unevaluated_integral(
                                  school_scale(k, t.expression(s.x, false, contextptr)), s.x)),
                  _LIST__VECT);
  }
  return true;
}

bool surface_rule(lesson & s, const gen & a, const gen & b, const gen & k, GIAC_CONTEXT) {
  // sqrt(x)*sqrt(A+B/x) on a strictly positive closed interval.
  gen u, v;
  if (s.definite && !positive_interval(s, true, contextptr))
    return false;
  const gen & first = a.is_symb_of_sommet(at_abs) ? b : a;
  const gen & second = a.is_symb_of_sommet(at_abs) ? a : b;
  if (!square_base(first, u))
    return false;
  power_sum q;
  if (second.is_symb_of_sommet(at_abs)) {
    if (u != s.x || !q.read(second._SYMBptr->feuille, s.x) || !q.combine(q, true) || q.count != 3)
      return false;
  } else {
    if (!square_base(second, v))
      return false;
    if (v == s.x)
      swapgen(u, v);
    if (u != s.x || !q.read(v, s.x))
      return false;
  }
  if (q.count == 3)
    return square_speed(s, q, k, contextptr);
  if (!s.definite || q.count != 2 || q.p[0] || q.p[1] != -unit_power ||
      !is_strictly_positive(q.c[0], contextptr) || !is_strictly_positive(q.c[1], contextptr))
    return false;
  gen change = school_scale(q.c[0], s.x) + q.c[1];
  gen l = q.c[0] * s.lo() + q.c[1], h = q.c[0] * s.hi() + q.c[1], weight = 2 * k / (3 * q.c[0]);
  s.F = school_scale(weight, symb_pow(change, gen(3) / 2));
  if (s.teaching)
    s.present(school_scale(k, symb_pow(change, plus_one_half)));
  gen diff = collect_terms(h * sqrt(h, contextptr) - l * sqrt(l, contextptr));
  s.answer = school_scale(weight, diff);
  return true;
}

bool radical_lesson(lesson & s, GIAC_CONTEXT) {
  if (s.g.type != _SYMB || !has_op(s.g, *at_pow))
    return false;
  exact_product p;
  if (!p.read(s.g))
    return false;
  const vecteur & v = p.factors;
  if (v.size() == 3) {
    for (unsigned i = 0; i < 3; ++i)
      if (v[i] == cst_pi) {
        if (!surface_rule(s, v[(i + 1) % 3], v[(i + 2) % 3], p.k, contextptr))
          return false;
        s.F = s.F * cst_pi;
        if (s.definite)
          s.answer = s.answer * cst_pi;
        if (s.teaching)
          s.first = gen(makevecteur(symb_equal(s.held(s.g),
                                               cst_pi * s.held(school_scale(
                                                            p.k, v[(i + 1) % 3] * v[(i + 2) % 3]))),
                                    s.first),
                        _LIST__VECT);
        return true;
      }
  }
  if (v.size() == 2)
    return surface_rule(s, v[0], v[1], p.k, contextptr);
  if (v.size() != 1)
    return false;
  if (v[0].is_symb_of_sommet(at_inv))
    return conjugate_rule(s, v[0]._SYMBptr->feuille, p.k, contextptr);
  gen base;
  return square_base(v[0], base) && length_rule(s, base, p.k, contextptr);
}
