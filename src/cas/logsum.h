// Keep linear combinations of real logarithms and square roots compact.
// Only merge log arguments whose positivity follows from their structure.
// A finite, per-call accumulator avoids expanding conjugates such as
// (a+sqrt(d))/(b+sqrt(e)) into a much larger algebraic expression.
struct radical_log_sum {
  vecteur arguments, weights, roots, factors;
  gen constant;

  static bool number(const gen & g) {
    return g.type == _INT_ || g.type == _ZINT ||
           (g.type == _FRAC && g._FRACptr->num.is_integer() && g._FRACptr->den.is_integer());
  }

  static bool add(vecteur & keys, vecteur & values, const gen & g, const gen & weight) {
    for (unsigned i = 0; i < keys.size(); ++i) {
      if (keys[i] == g) {
        values[i] += weight;
        return true;
      }
    }
    if (keys.size() >= 12)
      return false;
    keys.push_back(g);
    values.push_back(weight);
    return true;
  }

  bool add_log(const gen & q, const gen & weight, GIAC_CONTEXT) {
    if (!q.is_symb_of_sommet(at_plus) || q._SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & v = *q._SYMBptr->feuille._VECTptr;
    if (v.size() != 2)
      return false;
    unsigned i = number(v[0]) ? 0 : 1;
    if (!number(v[i]) || !is_strictly_positive(v[i], contextptr) || !numeric_root(v[1 - i]))
      return false;
    return add(arguments, weights, i ? v[1] + v[0] : q, weight);
  }

  bool read(const gen & g, gen weight, unsigned depth, GIAC_CONTEXT) {
    if (depth > 16 || ctrl_c || interrupted)
      return false;
    if (number(g)) {
      constant += weight * g;
      return true;
    }
    if (g.type != _SYMB)
      return false;
    const gen & f = g._SYMBptr->feuille;
    if (g.is_symb_of_sommet(at_neg))
      return read(f, -weight, depth + 1, contextptr);
    if (numeric_root(g))
      return add(roots, factors, g, weight);
    if (g.is_symb_of_sommet(at_inv)) {
      const gen * d = numeric_root(f);
      return d && add(roots, factors, f, weight / (*d));
    }
    if (g.is_symb_of_sommet(at_ln)) {
      if (!f.is_symb_of_sommet(at_prod) || f._SYMBptr->feuille.type != _VECT)
        return add_log(f, weight, contextptr);
      const vecteur & v = *f._SYMBptr->feuille._VECTptr;
      if (v.size() != 2)
        return false;
      unsigned d = v[0].is_symb_of_sommet(at_inv) ? 0 : 1;
      return v[d].is_symb_of_sommet(at_inv) && add_log(v[1 - d], weight, contextptr) &&
             add_log(v[d]._SYMBptr->feuille, -weight, contextptr);
    }
    if (f.type != _VECT)
      return false;
    const vecteur & v = *f._VECTptr;
    if (g.is_symb_of_sommet(at_plus)) {
      for (const_iterateur it = v.begin(); it != v.end(); ++it)
        if (!read(*it, weight, depth + 1, contextptr))
          return false;
      return true;
    }
    if (!g.is_symb_of_sommet(at_prod))
      return false;
    const gen * term = 0;
    for (const_iterateur it = v.begin(); it != v.end(); ++it) {
      if (number(*it))
        weight = weight * (*it);
      else if (it->is_symb_of_sommet(at_inv) && number(it->_SYMBptr->feuille) &&
               !is_exactly_zero(it->_SYMBptr->feuille))
        weight = weight / it->_SYMBptr->feuille;
      else if (!term)
        term = &*it;
      else
        return false;
    }
    return term && read(*term, weight, depth + 1, contextptr);
  }

  bool collect(const gen & g, gen & out, GIAC_CONTEXT) {
    if (!read(g, 1, 0, contextptr) || arguments.empty())
      return false;
    gen r = 0;
    for (unsigned i = 0; i < arguments.size(); ++i) {
      gen k = weights[i], a = arguments[i];
      if (is_exactly_zero(k))
        continue;
      for (unsigned j = i + 1; j < arguments.size(); ++j) {
        if (weights[j] != -k)
          continue;
        if (is_strictly_positive(k, contextptr))
          a = a / arguments[j];
        else {
          k = -k;
          a = arguments[j] / a;
        }
        weights[j] = 0;
        break;
      }
      r += k * ln(a, contextptr);
    }
    for (unsigned i = 0; i < roots.size(); ++i) {
      const gen & k = factors[i];
      if (k.type == _FRAC)
        r += k._FRACptr->num * roots[i] / k._FRACptr->den;
      else
        r += k * roots[i];
    }
    out = r + constant;
    return true;
  }
};

// A short rational linear combination of logs of positive rationals.
// Only form small powers. Larger inputs still use the full simplifier.
static bool small_log_number(const gen & q) {
  return (q.type == _INT_ && !q.subtype) ||
         (q.type == _FRAC && q._FRACptr->num.type == _INT_ && q._FRACptr->den.type == _INT_);
}

static bool log_term(const gen & g, gen & coefficient, gen & arg, unsigned depth = 0) {
  if (depth > 6)
    return false;
  if (g.is_symb_of_sommet(at_ln)) {
    if (!is_exactly_zero(arg))
      return false;
    arg = g._SYMBptr->feuille;
    return !is_exactly_zero(arg);
  }
  if (small_log_number(g)) {
    coefficient = coefficient * g;
    return true;
  }
  if (g.type != _SYMB)
    return false;
  const gen & f = g._SYMBptr->feuille;
  if (g.is_symb_of_sommet(at_neg)) {
    coefficient = -coefficient;
    return log_term(f, coefficient, arg, depth + 1);
  }
  if (g.is_symb_of_sommet(at_inv) && small_log_number(f) && !is_exactly_zero(f)) {
    coefficient = coefficient / f;
    return true;
  }
  if (!g.is_symb_of_sommet(at_prod) || f.type != _VECT || f._VECTptr->size() > 5)
    return false;
  for (const_iterateur it = f._VECTptr->begin(); it != f._VECTptr->end(); ++it)
    if (!log_term(*it, coefficient, arg, depth + 1))
      return false;
  return true;
}

static bool combine_real_logs(const gen & g, gen & out, GIAC_CONTEXT) {
  if (!g.is_symb_of_sommet(at_plus) || g._SYMBptr->feuille.type != _VECT ||
      complex_mode(contextptr) || complex_variables(contextptr))
    return false;
  const vecteur & terms = *g._SYMBptr->feuille._VECTptr;
  unsigned n = terms.size();
  if (n < 2 || n > 8)
    return false;
  gen k[8], arg[8];
  int scale = 1;
  bool absolute = false;
  for (unsigned i = 0; i < n; ++i) {
    k[i] = 1;
    if (!log_term(terms[i], k[i], arg[i]) || !small_log_number(k[i]) || is_exactly_zero(k[i]))
      return false;
    if (arg[i].is_symb_of_sommet(at_abs)) {
      if (n != 2 || scalar_kind(arg[i]._SYMBptr->feuille) != scalar_exact)
        return false;
      absolute = true;
    } else if (!small_log_number(arg[i]) || !is_strictly_positive(arg[i], contextptr))
      return false;
    if (k[i].type == _FRAC) {
      int d = k[i]._FRACptr->den.val;
      if (d < 1 || d > 12)
        return false;
      scale = (scale / gcd(scale, d)) * d;
      if (scale > 24)
        return false;
    }
  }
  if (absolute) {
    if (k[0] != -k[1] && k[0] != k[1])
      return false;
    for (unsigned i = 0; i < 2; ++i)
      if (arg[i].is_symb_of_sommet(at_abs))
        arg[i] = arg[i]._SYMBptr->feuille;
    gen base;
    if (k[0] == k[1])
      base = symb_prod(arg[0], arg[1]);
    else {
      if (is_strictly_positive(-k[0], contextptr)) {
        swapgen(arg[0], arg[1]);
        k[0] = -k[0];
      }
      base = symb_prod(arg[0], symb_inv(arg[1]));
    }
    // Cancelling a common factor inside |u/v| would reintroduce points
    // excluded by the original logarithms. Preserve the factored quotient.
    if (lidnt(base).empty())
      base = ratnormal(base, contextptr);
    if (is_undef(base) || is_inf(base) || is_exactly_zero(base))
      return false;
    out = k[0] * (base.is_integer() || base.type == _FRAC ? ln(abs(base, contextptr), contextptr)
                                                          : gen(symb_ln(symb_abs(base))));
    return true;
  }
  gen product = 1;
  int budget = 24;
  for (unsigned i = 0; i < n; ++i) {
    gen exponent = scale * k[i];
    if (exponent.type != _INT_ || exponent.val < -12 || exponent.val > 12)
      return false;
    budget -= exponent.val < 0 ? -exponent.val : exponent.val;
    if (budget < 0 || ctrl_c || interrupted)
      return false;
    product = product * pow(arg[i], exponent, contextptr);
  }
  if (is_undef(product) || is_inf(product))
    return false;
  if (is_one(product)) {
    out = 0;
    return true;
  }
  if (product.type == _FRAC && is_one(product._FRACptr->num)) {
    product = product._FRACptr->den;
    scale = -scale;
  }
  gen base;
  int power = log_base(product, base, contextptr);
  if (power > 1) {
    gen weight = gen(power) / scale;
    out = weight.type == _FRAC ? weight._FRACptr->num * ln(base, contextptr) / weight._FRACptr->den
                               : weight * ln(base, contextptr);
  } else
    out = ln(product, contextptr) / scale;
  return true;
}
