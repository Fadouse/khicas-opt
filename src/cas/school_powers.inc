// Included in zschool.cc. A bounded sparse sum of c*x^(p/60), with exact
// rational c. This covers halves, thirds, quarters, fifths, sixths and their
// products. A fractional power is read only on the variable itself. In
// particular neither sqrt(x^2) nor (x^2)^(1/3) is rewritten to a power of x.
enum { unit_power = 60, term_limit = 12, max_power = 60 * unit_power };

gen rate(int p) {
  return gen(p) / unit_power;
}

bool power_index(const gen & e, int & p) {
  if (e.type == _INT_ && !e.subtype && e.val >= -60 && e.val <= 60) {
    p = e.val * unit_power;
    return true;
  }
  if (e.type != _FRAC)
    return false;
  const gen &n = e._FRACptr->num, &d = e._FRACptr->den;
  if (n.type != _INT_ || d.type != _INT_ || d.val <= 0 || unit_power % d.val ||
      n.val < -max_power || n.val > max_power)
    return false;
  p = n.val * (unit_power / d.val);
  return p >= -max_power && p <= max_power;
}

// Retain real odd roots, including on the negative half-line. Ordinary
// fractional powers in real-mode questions are evaluated only for x >= 0.
gen present_power(const gen & x, int p, bool odd, GIAC_CONTEXT) {
  if (p % unit_power == 0)
    return pow(x, p / unit_power, contextptr);
  gen e = rate(p);
  if (!odd)
    return symb_pow(x, e);
  gen root = symbolic(at_NTHROOT, makesequence(e._FRACptr->den, x));
  return pow(root, e._FRACptr->num, contextptr);
}

struct power_sum {
  gen c[term_limit];
  int p[term_limit], count;
  bool odd, fractional;
  power_sum() : p(), count(0), odd(false), fractional(false) {}

  bool add(const gen & k, int power) {
    if (is_exactly_zero(k))
      return true;
    if (power < -max_power || power > max_power || !school_number(k))
      return false;
    int i = 0;
    while (i < count && p[i] > power)
      ++i;
    if (i < count && p[i] == power) {
      c[i] += k;
      if (!school_number(c[i]))
        return false;
      if (is_exactly_zero(c[i])) {
        --count;
        for (; i < count; ++i) {
          c[i] = c[i + 1];
          p[i] = p[i + 1];
        }
      }
      return true;
    }
    if (count == term_limit)
      return false;
    for (int j = count; j > i; --j) {
      p[j] = p[j - 1];
      c[j] = c[j - 1];
    }
    p[i] = power;
    c[i] = k;
    ++count;
    return true;
  }

  bool combine(const power_sum & q, bool multiply) {
    bool real = odd || q.odd, frac = fractional || q.fractional;
    if (real && frac)
      return false;
    if (multiply) {
      power_sum t;
      for (int i = 0; i < count; ++i)
        for (int j = 0; j < q.count; ++j)
          if (!t.add(c[i] * q.c[j], p[i] + q.p[j]))
            return false;
      *this = t;
    } else {
      for (int i = 0; i < q.count; ++i)
        if (!add(q.c[i], q.p[i]))
          return false;
    }
    odd = real;
    fractional = frac;
    return true;
  }

  bool invert() {
    if (count != 1 || is_exactly_zero(c[0]))
      return false;
    c[0] = 1 / c[0];
    p[0] = -p[0];
    return school_number(c[0]);
  }

  bool read(const gen & g, const gen & x, unsigned depth = 0) {
    if (depth > 10 || ctrl_c || interrupted)
      return false;
    if (school_number(g))
      return add(g, 0);
    if (g == x)
      return add(1, unit_power);
    if (g.type != _SYMB)
      return false;
    const unary_function_ptr & op = g._SYMBptr->sommet;
    const gen & f = g._SYMBptr->feuille;
    if (op == at_neg || op == at_inv) {
      if (!read(f, x, depth + 1))
        return false;
      if (op == at_inv)
        return invert();
      for (int i = 0; i < count; ++i)
        c[i] = -c[i];
      return true;
    }
    if (f.type != _VECT || f._VECTptr->empty())
      return false;
    const vecteur & v = *f._VECTptr;
    if (op == at_NTHROOT && v.size() == 2 && v.back() == x && v.front().type == _INT_) {
      int n = v.front().val;
      if (!(n % 2) || n > 15 || n < -15 || unit_power % n)
        return false;
      odd = true;
      return add(1, unit_power / n);
    }
    if (op == at_pow && v.size() == 2) {
      int power;
      if (!power_index(v.back(), power) || !power)
        return false;
      if (v.front() == x) {
        fractional = power % unit_power != 0;
        return add(1, power);
      }
      // A squared product may include a numeric surd such as sqrt(8).
      // Square that coefficient before requiring rational polynomial data.
      if (power == 2 * unit_power && v.front().is_symb_of_sommet(at_prod) &&
          v.front()._SYMBptr->feuille.type == _VECT) {
        const vecteur & factors = *v.front()._SYMBptr->feuille._VECTptr;
        if (factors.empty() || factors.size() > 12 || !add(1, 0))
          return false;
        for (unsigned j = 0; j < factors.size(); ++j) {
          power_sum t;
          gen a, n;
          if (split_power(factors[j], a, n) && n == plus_one_half && school_number(a) &&
              is_strictly_positive(a, context0)) {
            if (!t.add(a, 0))
              return false;
          } else if (!t.read(factors[j], x, depth + 1) || !t.combine(t, true))
            return false;
          if (!combine(t, true))
            return false;
        }
        return true;
      }
      if (power % unit_power || power > 8 * unit_power || power < -8 * unit_power ||
          !read(v.front(), x, depth + 1))
        return false;
      int n = power / unit_power;
      if (n < 0) {
        if (!invert())
          return false;
        n = -n;
      }
      if (n == 2)
        return combine(*this, true);
      power_sum base = *this;
      for (int j = 1; j < n; ++j)
        if (!combine(base, true))
          return false;
      return true;
    }
    if ((op != at_prod && op != at_plus) || v.size() > 24 || !read(v.front(), x, depth + 1))
      return false;
    for (unsigned j = 1; j < v.size(); ++j) {
      power_sum t;
      if (!t.read(v[j], x, depth + 1) || !combine(t, op == at_prod))
        return false;
    }
    return true;
  }

  // Cancel a polynomial denominator only when division has zero remainder.
  // A removable hole does not affect an integral on either component.
  bool quotient(const gen & g, const gen & x) {
    if (!g.is_symb_of_sommet(at_prod) || g._SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & v = *g._SYMBptr->feuille._VECTptr;
    if (v.size() > 6)
      return false;
    power_sum num, den;
    num.add(1, 0);
    den.add(1, 0);
    for (unsigned j = 0; j < v.size(); ++j) {
      bool inv = v[j].is_symb_of_sommet(at_inv);
      power_sum factor;
      if (!factor.read(inv ? v[j]._SYMBptr->feuille : v[j], x) ||
          !(inv ? den : num).combine(factor, true))
        return false;
    }
    if (den.count < 2)
      return false;
    count = 0;
    fractional = num.fractional || den.fractional;
    odd = num.odd || den.odd;
    if (fractional && odd)
      return false;
    while (num.count && count < term_limit && !ctrl_c && !interrupted) {
      if (num.p[0] - num.p[num.count - 1] < den.p[0] - den.p[den.count - 1])
        return false;
      int e = num.p[0] - den.p[0];
      gen a = num.c[0] / den.c[0];
      if (!add(a, e))
        return false;
      for (int j = 0; j < den.count; ++j)
        if (!num.add(-a * den.c[j], e + den.p[j]))
          return false;
    }
    return num.count == 0;
  }

  gen expression(const gen & x, bool integrate, GIAC_CONTEXT, bool explicit_halves = false) const {
    gen sum = 0;
    for (int i = 0; i < count; ++i) {
      int e = p[i] + (integrate ? unit_power : 0);
      if (integrate && !e) {
        sum += school_scale(c[i], log_abs(x));
        continue;
      }
      gen k = integrate ? c[i] / rate(e) : c[i];
      if (!integrate && explicit_halves && count > 1 && !odd &&
          (e == unit_power / 2 || e == -unit_power / 2)) {
        // Use the power-rule notation in the working, even when Giac would
        // normally print x^(-1/2) as a reciprocal square root.
        gen exponent = e < 0 ? gen(symbolic(at_neg, plus_one_half))
                             : gen(symbolic(at_division, makesequence(plus_one, gen(2))));
        sum += school_scale(k, symb_pow(x, exponent));
      } else if (e < 0 && (integrate || e == -unit_power / 2 || e % unit_power == 0 || odd)) {
        gen d = present_power(x, -e, odd, contextptr);
        sum += k.type == _FRAC ? k._FRACptr->num / (k._FRACptr->den * d) : k / d;
      } else
        sum += school_scale(k, present_power(x, e, odd, contextptr));
    }
    return sum;
  }
};

// Exact evaluation at small integer and rational endpoints. Extract complete
// powers first (e.g. 4^(1/4) = sqrt(2)), without factoring large user numbers.
gen integer_root_power(int a, int p, GIAC_CONTEXT) {
  if (a == 1 || !p)
    return 1;
  int n = p / unit_power;
  int rest = p % unit_power;
  if (rest < 0) {
    rest += unit_power;
    --n;
  }
  gen result = pow(gen(a), n, contextptr);
  if (!rest)
    return result;
  if (a > 1000000)
    return result * pow(gen(a), rate(rest), contextptr);
  int base = a;
  for (int d = 2; base > 1; ++d) {
    if (d * d > base)
      d = base;
    if (base % d)
      continue;
    int e = 0;
    do {
      base /= d;
      e += rest;
    } while (base % d == 0);
    if (e >= unit_power)
      result = result * pow(gen(d), e / unit_power, contextptr);
    e %= unit_power;
    if (!e)
      continue;
    gen r = rate(e);
    int m = r._FRACptr->num.val, den = r._FRACptr->den.val;
    if (m > 1 && m <= 4)
      result = result * symb_pow(pow(gen(d), m, contextptr), gen(1) / den);
    else
      result = result * symb_pow(gen(d), r);
  }
  return result;
}

gen endpoint_power(const gen & a, int e, GIAC_CONTEXT) {
  if (!e)
    return 1;
  if (is_exactly_zero(a))
    return 0; // singular endpoints already handled
  if (e % unit_power == 0)
    return pow(a, e / unit_power, contextptr);
  if (a.type == _FRAC)
    return endpoint_power(a._FRACptr->num, e, contextptr) /
           endpoint_power(a._FRACptr->den, e, contextptr);
  if (a.type == _INT_ && a.val > 0)
    return integer_root_power(a.val, e, contextptr);
  if (is_strictly_positive(a, contextptr))
    return pow(a, rate(e), contextptr);
  gen r = rate(e);
  gen positive = endpoint_power(-a, e, contextptr);
  return r._FRACptr->num.val % 2 ? -positive : positive;
}

bool rational_bound(const gen & a) {
  return school_number(a) && (a.type != _INT_ || a.val != INT32_MIN);
}

bool power_bounds(const power_sum & q, lesson & s, GIAC_CONTEXT) {
  const gen &a = s.lo(), &b = s.hi();
  if ((!rational_bound(a) && a != plus_inf) || (!rational_bound(b) && b != plus_inf))
    return false;
  if (a == b || !q.count)
    return false;
  bool reverse = a == plus_inf || (b != plus_inf && is_strictly_greater(a, b, contextptr));
  const gen &left = reverse ? b : a, &right = reverse ? a : b;
  bool negative = is_strictly_positive(-left, contextptr), infinite = right == plus_inf;
  if (q.fractional && negative)
    return false;
  int last = q.count - 1;
  bool singular = q.p[last] < 0;
  bool across = negative && (infinite || is_strictly_positive(right, contextptr));
  bool at_zero = is_exactly_zero(left) || is_exactly_zero(right);
  if (infinite && (across || (at_zero && singular)))
    return false;
  s.improper(reverse, singular && across, is_inf(a) || (singular && is_exactly_zero(a)),
             is_inf(b) || (singular && is_exactly_zero(b)));
  if ((across || at_zero) && q.p[last] <= -unit_power) {
    gen e = rate(q.p[last]);
    bool odd = (e.type == _INT_ ? e.val : e._FRACptr->num.val) % 2 != 0;
    if (across && odd) {
      s.answer = undef;
      return true;
    }
    bool plus = is_strictly_positive(q.c[last], contextptr);
    if (negative && odd)
      plus = !plus;
    s.answer = plus != reverse ? plus_inf : minus_inf;
    return true;
  }
  if (infinite && q.p[0] >= -unit_power) {
    s.answer = is_strictly_positive(q.c[0], contextptr) != reverse ? plus_inf : minus_inf;
    return true;
  }
  gen sum = 0;
  for (int i = 0; i < q.count; ++i) {
    int e = q.p[i] + unit_power;
    if (!e) {
      gen ratio = right / left;
      gen k = q.c[i];
      if (is_strictly_positive(-k, contextptr)) {
        ratio = 1 / ratio;
        k = -k;
      }
      sum += school_scale(k, ln(ratio, contextptr));
    } else {
      gen hi = infinite ? zero : endpoint_power(right, e, contextptr);
      gen lo = endpoint_power(left, e, contextptr);
      sum += school_scale(q.c[i] / rate(e), hi - lo);
    }
  }
  if (is_undef(sum) || is_inf(sum))
    return false;
  if (q.count > 1 || sum.is_symb_of_sommet(at_prod)) {
    if (q.count != 1 || !sum.is_symb_of_sommet(at_prod) || !has_op(sum, *at_plus))
      sum = collect_terms(sum);
  }
  s.answer = reverse ? -sum : sum;
  return true;
}

bool parameter_bounds(const power_sum & q, lesson & s, GIAC_CONTEXT);

bool power_lesson(lesson & s, GIAC_CONTEXT) {
  power_sum q;
  if (!q.read(s.g, s.x) && !q.quotient(s.g, s.x))
    return false;
  // Preserve an affine factor such as (3*x+5)^4 for the chain rule.
  if (!s.definite && !q.fractional && !q.odd && q.count > 1 && s.g.is_symb_of_sommet(at_pow))
    return false;
  if (s.teaching)
    s.present(q.expression(s.x, false, contextptr, true));
  if (s.definite && !power_bounds(q, s, contextptr) && !parameter_bounds(q, s, contextptr)) {
    s.first = 0;
    return false;
  }
  if (!s.definite || s.teaching) {
    s.F = q.expression(s.x, true, contextptr);
    // Pull out a common fractional power and integer coefficient only
    // when the remaining constant is 1. Avoid a large rational factor.
    if (q.count == 2 && q.fractional && !q.odd && q.p[0] > 0 && q.p[1] < 0 &&
        q.p[1] > -unit_power && q.p[0] % unit_power) {
      gen low = q.c[1] / rate(q.p[1] + unit_power);
      gen ratio = q.c[0] / rate(q.p[0] + unit_power) / low;
      if (low.type == _INT_ && low.val > 1 && ratio.type == _INT_) {
        gen factor = present_power(s.x, q.p[1] + unit_power, false, contextptr);
        gen inner = present_power(s.x, q.p[0] - q.p[1], false, contextptr);
        s.F = low * factor * (1 + ratio * inner);
      }
    }
  }
  return true;
}

// Factor integer powers and reciprocals without expanding binomials. A
// fractional power remains attached to its entire base. Do not cancel
// opposite powers, which might hide a zero of a denominator.
struct factored {
  gen base[6], k;
  int p[6];
  unsigned count;
  bool root;
  factored() : k(1), p(), count(0), root(false) {}

  bool read(const gen & g, int e = unit_power, unsigned depth = 0) {
    if (!e || e > max_power || e < -max_power || depth > 10 || ctrl_c || interrupted)
      return false;
    if (school_number(g)) {
      if (e % unit_power || is_exactly_zero(g))
        return false;
      k = k * pow(g, e / unit_power, context0);
      return school_number(k);
    }
    if (g.type == _SYMB && !(e % unit_power)) {
      const gen & f = g._SYMBptr->feuille;
      if (g.is_symb_of_sommet(at_inv))
        return read(f, -e, depth + 1);
      if (g.is_symb_of_sommet(at_neg)) {
        if ((e / unit_power) % 2)
          k = -k;
        return read(f, e, depth + 1);
      }
      if (f.type == _VECT && g.is_symb_of_sommet(at_prod)) {
        const vecteur & v = *f._VECTptr;
        for (unsigned i = 0; i < v.size(); ++i)
          if (!read(v[i], e, depth + 1))
            return false;
        return true;
      }
      if (g.is_symb_of_sommet(at_pow) && f.type == _VECT && f._VECTptr->size() == 2) {
        int m;
        if (!power_index(f._VECTptr->back(), m))
          return false;
        if (m % unit_power && e != unit_power && e != -unit_power) {
          if (f._VECTptr->front().type != _IDNT || m != unit_power / 2 || e != 2 * unit_power)
            return false;
          root = true;
        }
        return read(f._VECTptr->front(), m * (e / unit_power), depth + 1);
      }
    }
    for (unsigned i = 0; i < count; ++i) {
      if (g != base[i])
        continue;
      if ((p[i] > 0) != (e > 0))
        return false;
      p[i] += e;
      return p[i] <= max_power && p[i] >= -max_power;
    }
    if (count == 6)
      return false;
    base[count] = g;
    p[count++] = e;
    return true;
  }
};
