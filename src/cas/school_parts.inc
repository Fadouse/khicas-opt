// Endpoint helpers for integration by parts. Preserve negative exponential
// arguments instead of introducing denominators with several exponentials.
gen displayed_exp(const gen & z) {
  return is_exactly_zero(z) ? plus_one : gen(symb_exp(z));
}

bool exponential_parts(lesson & s, const polynomial & p, const gen & a, const gen & b,
                       const gen & wave, GIAC_CONTEXT) {
  polynomial q;
  q.degree = p.degree;
  for (int i = p.degree; i >= 0; --i) {
    gen next = i == p.degree ? zero : (i + 1) * q.c[i + 1];
    q.c[i] = (p.c[i] - next) / a;
  }
  if (s.definite) {
    gen sum = 0;
    bool positive = is_strictly_positive(a, contextptr);
    for (int j = 2; j <= 3; ++j) {
      const gen & t = s.args[j];
      if (t == (positive ? minus_inf : plus_inf))
        continue;
      if (!real_endpoint(t, contextptr))
        return false;
      gen coefficient = q.value(t, contextptr), arg = a * t + b;
      if (!school_number(arg))
        arg = ratnormal(arg, contextptr);
      gen value = school_scale(coefficient, displayed_exp(arg));
      sum += j == 2 ? -value : value;
    }
    s.answer = collect_terms(sum);
    if (!p.degree && s.answer.type == _SYMB)
      s.answer = common_fraction(s.answer, 2);
  }
  if (!s.teaching && s.definite)
    return true;
  if (!p.degree)
    s.F = school_scale(q.c[0], wave);
  else
    s.F = ratnormal(q.value(s.x, contextptr), contextptr) * wave;
  if (!s.teaching)
    return true;
  if (s.definite && (is_inf(s.lo()) || is_inf(s.hi())))
    s.improper(false, false, is_inf(s.lo()), is_inf(s.hi()));
  else if (p.degree) {
    polynomial derivative;
    derivative.degree = p.degree - 1;
    for (int i = 1; i <= p.degree; ++i)
      derivative.c[i - 1] = i * p.c[i] / a;
    gen U = p.value(s.x, contextptr), du = derivative.value(s.x, contextptr);
    gen product = school_scale(1 / a, U * wave);
    if (school_number(du) && is_strictly_positive(-du, contextptr))
      s.first = product + unevaluated_integral(school_scale(-du, wave), s.x);
    else
      s.first = product - unevaluated_integral(school_scale(du, wave), s.x);
  } else
    s.present(school_scale(p.c[0], wave));
  return true;
}

// Evaluate the parts recurrence at a point. A zero of the logarithm's
// argument is approached from the real side, using u*ln(u)^n -> 0.
bool log_endpoint(const gen & t, const gen & a, const gen & b, const polynomial & p, int n,
                  gen & value, bool & improper, GIAC_CONTEXT) {
  gen z = a * t + b, L;
  bool exp = t.is_symb_of_sommet(at_exp) && school_number(t._SYMBptr->feuille);
  if (exp && a == 1 && is_exactly_zero(b))
    L = t._SYMBptr->feuille;
  else {
    if (!school_number(z) || is_strictly_positive(-z, contextptr))
      return false;
    if (is_exactly_zero(z)) {
      improper = true;
      value = n == 1 && !p.degree ? -p.c[0] * t : zero;
      return true;
    }
    L = ln(z, contextptr);
  }
  if (n > 1) {
    gen r = 0, k = p.c[0] / a;
    for (int j = n; j >= 0; --j) {
      r += school_scale(k * z, j ? pow(L, j, contextptr) : plus_one);
      k = -j * k;
    }
    value = collect_terms(r);
  } else if (!p.degree)
    value = school_scale(p.c[0] / a, z * L) - school_scale(p.c[0], t);
  else {
    value = 0;
    for (int j = p.degree; j >= 0; --j) {
      if (is_exactly_zero(p.c[j]))
        continue;
      gen power = exp ? displayed_exp((j + 1) * L) : pow(t, j + 1, contextptr);
      value += school_scale(p.c[j] / (j + 1), power * (L - gen(1) / (j + 1)));
    }
  }
  return true;
}

bool logarithmic_parts(lesson & s, const polynomial & p, const gen & a, const gen & b,
                       const gen & f, int n, GIAC_CONTEXT) {
  if (n < 1 || n > 6 || (p.degree && (n > 1 || !is_exactly_zero(b))))
    return false;
  bool left = false, right = false;
  if (s.definite) {
    gen l, h;
    if (!log_endpoint(s.lo(), a, b, p, n, l, left, contextptr) ||
        !log_endpoint(s.hi(), a, b, p, n, h, right, contextptr))
      return false;
    s.answer = collect_terms(h - l);
  }
  if (!s.teaching && s.definite)
    return true;
  if (n == 1) {
    if (!parts(f, p, s.x, s.F, contextptr))
      return false;
  } else if (!log_power_rule(f, n, s.x, p.c[0], s.F, contextptr))
    return false;
  if (!s.teaching)
    return true;
  if (left || right) {
    s.improper(is_strictly_positive(-a, contextptr) != right, false, left, right);
  } else if (n > 1) {
    gen term = pow(f, n - 1, contextptr);
    gen V = is_exactly_zero(b) ? school_scale(p.c[0], s.x)
                               : school_scale(p.c[0] / a, f._SYMBptr->feuille);
    s.first = V * pow(f, n, contextptr) - unevaluated_integral(school_scale(n * p.c[0], term), s.x);
  } else {
    gen V = p.integral(s.x, contextptr);
    gen rem = is_exactly_zero(b) ? ratnormal(V / s.x, contextptr)
                                 : school_scale(a, V) / f._SYMBptr->feuille;
    s.first = V * f - unevaluated_integral(rem, s.x);
  }
  return true;
}

// The evaluator writes asinh(z) and acosh(z) as log(z+sqrt(z^2+/-1)).
// Recognize the whole radicand, including the linear and constant terms,
// before showing the inverse function and the integration by parts.
bool inverse_hyper_parts(lesson & s, const gen & fn, const gen & k, GIAC_CONTEXT) {
  const gen & arg = fn._SYMBptr->feuille;
  gen z = 0, a, b, sign;
  if (fn.is_symb_of_sommet(at_ln)) {
    if (!arg.is_symb_of_sommet(at_plus) || arg._SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & v = *arg._SYMBptr->feuille._VECTptr;
    if (v.size() < 2 || v.size() > 5)
      return false;
    gen Q;
    bool found = false;
    for (unsigned i = 0; i < v.size(); ++i) {
      gen inner;
      if (!square_base(v[i], inner))
        z += v[i];
      else {
        if (found)
          return false;
        found = true;
        Q = inner;
      }
    }
    polynomial q;
    if (!found || !affine(z, s.x, a, b) || !q.read(Q, s.x) || q.degree != 2 || q.c[2] != a * a ||
        q.c[1] != 2 * a * b)
      return false;
    sign = q.c[0] - b * b;
    if (sign != 1 && sign != -1)
      return false;
  } else {
    z = arg;
    if (!affine(z, s.x, a, b))
      return false;
    sign = fn.is_symb_of_sommet(at_asinh) ? plus_one : minus_one;
  }
  gen m = k / a;
  if (s.definite) {
    gen delta = 0;
    for (int i = 2; i <= 3; ++i) {
      gen t = a * s.args[i] + b;
      if (sign == 1 && parameter(s.args[i], s.x, contextptr)) {
        // asinh and its primitive are real and continuous on the entire
        // real axis. acosh, in contrast, requires a proved lower bound.
        gen endpoint =
            t * symbolic(at_asinh, t) - symb_pow(1 + pow(t, 2, contextptr), plus_one_half);
        delta += i == 2 ? -endpoint : endpoint;
        continue;
      }
      if (!school_number(t) || (sign == -1 && is_strictly_greater(1, t, contextptr)))
        return false;
      // t*asinh(t) is even. Using |t| avoids logs of nearly cancelling
      // radicals and makes a symmetric definite integral exactly zero.
      if (sign == 1 && is_strictly_positive(-t, contextptr))
        t = -t;
      gen r = sqrt(t * t + sign, contextptr);
      gen endpoint = is_exactly_zero(t) ? -r : t * ln(t + r, contextptr) - r;
      delta += i == 2 ? -endpoint : endpoint;
    }
    s.answer = collect_terms(school_scale(m, delta));
  }
  gen wave = symbolic(sign == 1 ? at_asinh : at_acosh, z);
  gen square =
      is_exactly_zero(b) ? school_scale(a * a, pow(s.x, 2, contextptr)) : gen(symb_pow(z, gen(2)));
  gen root = symb_pow(sign == 1 ? 1 + square : square - 1, plus_one_half);
  gen product = is_exactly_zero(b) ? school_scale(k, s.x * wave) : school_scale(m, z * wave);
  s.F = product - school_scale(m, root);
  if (s.teaching)
    s.first = product - unevaluated_integral(over(school_scale(k, z), root), s.x);
  return true;
}

// x*atan(a*x). Evaluate a*t once per bound before atan so an unsimplified
// product such as 2*(sqrt(3)/2) never enters the generic angle search.
bool atan_linear_parts(lesson & s, const gen & wave, const gen & a, const gen & k, GIAC_CONTEXT) {
  gen square = pow(s.x, 2, contextptr), den = 1 + school_scale(a * a, square), m = k / 2;
  if (s.definite) {
    gen delta = 0;
    for (int i = 2; i <= 3; ++i) {
      if (!real_endpoint(s.args[i], contextptr))
        return false;
      gen z = exact_reduce(a * s.args[i], contextptr), d = pow(z, 2, contextptr);
      if (!school_number(d))
        return false;
      gen value =
          school_scale(m * (1 + d) / (a * a), atan(z, contextptr)) - school_scale(m / (a * a), z);
      delta += i == 2 ? -value : value;
    }
    s.answer = collect_terms(delta);
  }
  gen product = school_scale(m, square * wave);
  s.F = product - school_scale(m / a, s.x) + school_scale(m / (a * a), wave);
  if (s.teaching) {
    gen first = product - unevaluated_integral(over(school_scale(m * a, square), den), s.x);
    gen second = product - unevaluated_integral(m / a - over(m / a, den), s.x);
    s.first = gen(makevecteur(first, second), _LIST__VECT);
  }
  return true;
}

bool parts_lesson(lesson & s, const factored & f, GIAC_CONTEXT) {
  for (unsigned i = 0; i < f.count; ++i) {
    const gen & fn = f.base[i];
    if (fn.type != _SYMB || f.p[i] % unit_power)
      continue;
    const unary_function_ptr & op = fn._SYMBptr->sommet;
    bool exp = op == at_exp, log = op == at_ln, arc = op == at_asin || op == at_atan;
    int n = f.p[i] / unit_power;
    if ((log || op == at_asinh || op == at_acosh) && f.count == 1 && n == 1 && !f.root &&
        inverse_hyper_parts(s, fn, f.k, contextptr))
      return true;
    if (!exp && !log && !arc && !harmonic(fn))
      continue;
    if (!exp && !log && n != 1)
      continue;
    gen a, b;
    if (!affine(fn._SYMBptr->feuille, s.x, a, b))
      continue;
    polynomial p;
    p.c[0] = f.k;
    for (unsigned j = 0; j < f.count; ++j) {
      if (i == j)
        continue;
      polynomial part;
      if (f.p[j] % unit_power || f.p[j] < unit_power || f.p[j] > 6 * unit_power ||
          !part.read(f.base[j], s.x))
        return false;
      for (int k = 0; k < f.p[j] / unit_power; ++k)
        if (!p.multiply(part))
          return false;
    }
    if (f.root && !positive_interval(s, false, contextptr))
      return false;
    if (exp) {
      gen wave = n == 1 ? fn : gen(symb_exp(school_scale(n * a, s.x) + n * b));
      return exponential_parts(s, p, n * a, n * b, wave, contextptr);
    }
    if (log)
      return logarithmic_parts(s, p, a, b, fn, n, contextptr);
    if (op == at_atan && p.degree == 1 && is_exactly_zero(p.c[0]) && is_exactly_zero(b) &&
        atan_linear_parts(s, fn, a, p.c[1], contextptr))
      return true;
    if (!arc && !p.degree)
      return false;
    if (!parts(fn, p, s.x, s.F, contextptr))
      return false;
    if (s.definite) {
      if (!real_endpoint(s.lo(), contextptr) || !real_endpoint(s.hi(), contextptr))
        return false;
      if (op == at_asin) {
        for (int t = 2; t <= 3; ++t) {
          gen z = a * s.args[t] + b;
          if (!school_number(z) || is_strictly_greater(z * z, 1, contextptr))
            return false;
        }
      }
      gen value =
          subst(s.F, s.x, s.hi(), false, contextptr) - subst(s.F, s.x, s.lo(), false, contextptr);
      if (is_undef(value) || is_inf(value))
        return false;
      s.answer = collect_terms(exact_reduce(value, contextptr));
    }
    if (s.teaching) {
      if (arc) {
        gen V = p.integral(s.x, contextptr);
        gen square = ratnormal(pow(fn._SYMBptr->feuille, 2, contextptr), contextptr);
        gen denom = op == at_asin ? gen(symb_pow(1 - square, plus_one_half)) : 1 + square;
        s.first = V * fn - unevaluated_integral(school_scale(a, V) / denom, s.x);
      } else {
        gen V = school_scale(op == at_sin ? -1 / a : 1 / a,
                             symbolic(op == at_sin ? at_cos : at_sin, fn._SYMBptr->feuille));
        gen U = p.value(s.x, contextptr);
        s.first = U * V - unevaluated_integral(derive(U, s.x, contextptr) * V, s.x);
      }
    }
    return true;
  }
  return false;
}
