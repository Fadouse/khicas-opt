// Collect a short sum of rational multiples of opaque terms. Distribute
// numerical coefficients only. In particular do not expand a logarithm,
// change its branch or flatten a product of two sums.
struct linear_sum {
  enum { capacity = 10 };
  gen key[capacity], weight[capacity], constant;
  unsigned used;
  linear_sum() : used(0) {}

  bool add(const gen & g, const gen & k) {
    if (is_exactly_zero(k))
      return true;
    if (!school_number(k))
      return false;
    if (school_number(g)) {
      constant += k * g;
      return true;
    }
    for (unsigned i = 0; i < used; ++i)
      if (key[i] == g) {
        weight[i] += k;
        return true;
      }
    if (used >= capacity)
      return false;
    key[used] = g;
    weight[used++] = k;
    return true;
  }

  bool read(const gen & g, gen k, unsigned depth = 0) {
    if (depth > 10 || ctrl_c || interrupted)
      return false;
    if (g.type != _SYMB)
      return add(g, k);
    const gen & f = g._SYMBptr->feuille;
    const unary_function_ptr & op = g._SYMBptr->sommet;
    if (op == at_neg)
      return read(f, -k, depth + 1);
    if (op == at_inv) {
      if (school_number(f) && !is_exactly_zero(f))
        return add(1, k / f);
      gen base, exp;
      if (split_power(f, base, exp) && exp == plus_one_half && school_number(base) &&
          is_strictly_positive(base, context0))
        return add(f, k / base);
    }
    if (f.type != _VECT || (op != at_prod && op != at_plus))
      return add(g, k);
    const vecteur & v = *f._VECTptr;
    if (v.size() > 16 || v.empty())
      return false;
    if (op == at_plus) {
      for (unsigned i = 0; i < v.size(); ++i)
        if (!read(v[i], k, depth + 1))
          return false;
      return true;
    }
    gen atom = 1;
    unsigned n = 0;
    for (unsigned i = 0; i < v.size(); ++i) {
      const gen & term = v[i];
      if (school_number(term))
        k = k * term;
      else if (term.is_symb_of_sommet(at_inv) && school_number(term._SYMBptr->feuille) &&
               !is_exactly_zero(term._SYMBptr->feuille))
        k = k / term._SYMBptr->feuille;
      else {
        atom = n ? atom * term : term;
        ++n;
      }
    }
    return n == 1 ? read(atom, k, depth + 1) : add(atom, k);
  }

  gen value() const {
    gen r = 0;
    for (unsigned i = 0; i < used; ++i)
      if (!is_exactly_zero(weight[i]))
        r += school_scale(weight[i], key[i]);
    return r + constant;
  }
};

gen collect_terms(const gen & g) {
  linear_sum terms;
  return terms.read(g, 1) ? terms.value() : g;
}

// Display a shared denominator for small exact sums when each term can
// use it without a large increase in its numerator.
gen common_fraction(const gen & g, int threshold, int max_scale = 4, bool use_lcm = false) {
  linear_sum t;
  if (!t.read(g, 1) || !t.used || t.used > 4)
    return g;
  int d = 1;
  for (unsigned i = 0; i <= t.used; ++i) {
    const gen & v = i == t.used ? t.constant : t.weight[i];
    if (is_exactly_zero(v))
      continue;
    if (v.type == _INT_)
      continue;
    if (v.type != _FRAC || v._FRACptr->den.type != _INT_ || v._FRACptr->num.type != _INT_)
      return g;
    int den = v._FRACptr->den.val;
    if (den <= 0 || den > 8192)
      return g;
    if (use_lcm) {
      d = d / gcd(d, den) * den;
      if (d > 8192)
        return g;
    } else if (den > d)
      d = den;
  }
  if (d < threshold || d > 8192)
    return g;
  gen numerator = 0;
  for (unsigned i = 0; i <= t.used; ++i) {
    const gen & v = i == t.used ? t.constant : t.weight[i];
    if (is_exactly_zero(v))
      continue;
    int den = v.type == _INT_ ? 1 : v._FRACptr->den.val;
    if (den <= 0 || d % den || d / den > max_scale)
      return g;
    gen k = (v.type == _INT_ ? v : v._FRACptr->num) * (d / den);
    numerator += i == t.used ? k : school_scale(k, t.key[i]);
  }
  return numerator / d;
}

gen over(const gen & num, const gen & den) {
  if (num.type == _FRAC)
    return num._FRACptr->num / (num._FRACptr->den * den);
  return num / den;
}
