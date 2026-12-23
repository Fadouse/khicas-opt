// Helpers for ksubst.cc, inside namespace giac.
#include "scalar.h"

// All possible roots of a positive 64-bit perfect power fit in 32 bits.
// Check the multiplication bound before computing a trial power. The common
// 32-bit case below never needs 64-bit division on the calculator.
static unsigned exact_root(ulonglong n, unsigned k) {
  if (n <= 1)
    return unsigned(n);
  unsigned bits = 64 - __builtin_clzll(n), width = (bits + k - 1) / k;
  unsigned lo = 2, hi = width >= 32 ? 0xffffffffu : (1u << width) - 1;
  while (lo <= hi) {
    unsigned m = lo + (hi - lo) / 2;
    ulonglong p = m;
    bool large = false;
    if (k == 2)
      p *= m;
    else if (n <= 0xffffffffu) {
      for (unsigned j = 1; j < k && p <= n; ++j)
        p *= m;
    } else {
      ulonglong limit = n / m;
      for (unsigned j = 1; j < k; ++j) {
        if (p > limit) {
          large = true;
          break;
        }
        p *= m;
      }
    }
    if (!large && p == n)
      return m;
    if (large || p > n)
      hi = m - 1;
    else if (m == hi)
      break; // Includes UINT32_MAX, where m+1 would wrap.
    else
      lo = m + 1;
  }
  return 0;
}

static bool positive_word(const gen & g, ulonglong & n) {
  if (g.type == _INT_ && g.val > 0) {
    n = g.val;
    return true;
  }
#ifdef BF2GMP
  if (g.type == _ZINT && !bf_get_uint64(&n, g._ZINTptr))
    return n != 0;
#endif
  return false;
}

// Match exact integer and rational powers with the same overflow checks used
// for logarithms. Keep zero, negative bases and symbolic expressions in Giac.
bool school_perfect_root(const gen & base, unsigned degree, gen & out) {
  const gen & p = base.type == _FRAC ? base._FRACptr->num : base;
  const gen & q = base.type == _FRAC ? base._FRACptr->den : plus_one;
  if (p.type != _INT_ || p.subtype || p.val <= 0 || q.type != _INT_ || q.subtype || q.val <= 0 ||
      degree < 3 || degree > 30)
    return false;
  unsigned a = exact_root(p.val, degree), b = exact_root(q.val, degree);
  if (!a || !b)
    return false;
  out = gen(int(a)) / int(b);
  return true;
}

// Factor the exponent, not the integer. Return zero outside the domain,
// one for a primitive base or the exact power for a reducible argument.
static int log_base(const gen & a, gen & base, GIAC_CONTEXT) {
#ifdef BF2GMP
  if (a.type == _ZINT) {
    const mpz_t & n = *a._ZINTptr;
    if (!n.sign && n.len == 1 && n.tab[0] == (limb_t(1) << (LIMB_BITS - 1)) && n.expn > 1) {
      base = 2;
      return n.expn - 1;
    }
  }
#endif
  ulonglong num, den = 1;
  if (a.type == _FRAC) {
    if (!positive_word(a._FRACptr->num, num) || !positive_word(a._FRACptr->den, den))
      return 0;
  } else if (!positive_word(a, num))
    return 0;
  if (num == den)
    return 0;
  unsigned power = 1;
  static const unsigned char primes[] = {2,  3,  5,  7,  11, 13, 17, 19, 23,
                                         29, 31, 37, 41, 43, 47, 53, 59, 61};
  for (unsigned i = 0; i < sizeof(primes); ++i) {
    unsigned k = primes[i];
    if (num < (1ULL << k) && den < (1ULL << k))
      break;
    while (num > 1 || den > 1) {
      unsigned n = exact_root(num, k);
      if (!n)
        break;
      unsigned d = exact_root(den, k);
      if (!d)
        break;
      num = n;
      den = d;
      power *= k;
    }
  }
  if (power == 1)
    base = a;
  else if (den == 1)
    base = gen(longlong(num));
  else
    base = rdiv(gen(longlong(num)), gen(longlong(den)), contextptr);
  return power;
}

static bool log_power(const gen & a, gen & out, GIAC_CONTEXT) {
  gen base;
  int n = log_base(a, base, contextptr);
  if (n < 2)
    return false;
  out = gen(n) * ln(base, contextptr);
  return true;
}

static bool log_ratio(const gen & g, gen & out, GIAC_CONTEXT) {
  if (!g.is_symb_of_sommet(at_prod))
    return false;
  const gen & f = g._SYMBptr->feuille;
  if (f.type != _VECT || f._VECTptr->size() != 2)
    return false;
  const vecteur & v = *f._VECTptr;
  if (!v[0].is_symb_of_sommet(at_ln) || !v[1].is_symb_of_sommet(at_inv))
    return false;
  const gen & b = v[1]._SYMBptr->feuille;
  if (!b.is_symb_of_sommet(at_ln))
    return false;
  gen x, y;
  int m = log_base(v[0]._SYMBptr->feuille, x, contextptr);
  int n = log_base(b._SYMBptr->feuille, y, contextptr);
  if (!m || !n || x != y)
    return false;
  out = rdiv(gen(m), gen(n), contextptr);
  return true;
}

// Identify exact positive square roots already extracted by the evaluator.
// Collect like terms directly only for sums linear in such roots. Products
// of two radicals still need the general algebraic extension machinery.
static const gen * numeric_root(const gen & g) {
  if (!g.is_symb_of_sommet(at_pow))
    return 0;
  const gen & f = g._SYMBptr->feuille;
  if (f.type != _VECT || f._VECTptr->size() != 2)
    return 0;
  const gen &base = f._VECTptr->front(), &power = f._VECTptr->back();
  if (base.type == _INT_ && base.val > 0 && power.type == _FRAC && power._FRACptr->num == 1 &&
      power._FRACptr->den == 2)
    return &base;
  return 0;
}

#include "logsum.h"

static bool linear_radicals(const gen & g) {
  if (g.is_integer() || g.type == _FRAC || numeric_root(g))
    return true;
  if (g.is_symb_of_sommet(at_neg))
    return linear_radicals(g._SYMBptr->feuille);
  if (!g.is_symb_of_sommet(at_prod) && !g.is_symb_of_sommet(at_plus))
    return false;
  const gen & f = g._SYMBptr->feuille;
  if (f.type != _VECT)
    return false;
  const vecteur & terms = *f._VECTptr;
  bool root = false;
  for (const_iterateur it = terms.begin(); it != terms.end(); ++it) {
    if (g.is_symb_of_sommet(at_plus)) {
      if (!linear_radicals(*it))
        return false;
    } else if (!it->is_integer() && it->type != _FRAC) {
      if (root || !numeric_root(*it))
        return false;
      root = true;
    }
  }
  return true;
}

// Get the signed exponent of exp(u) or its reciprocal. Do not apply this
// rule to matrix exponentials, which need not commute.
static bool add_exponent(const gen & term, gen & sum, bool real_only, GIAC_CONTEXT) {
  bool inverse = term.is_symb_of_sommet(at_inv);
  const gen & f = inverse ? term._SYMBptr->feuille : term;
  if (!f.is_symb_of_sommet(at_exp))
    return false;
  const gen & arg = f._SYMBptr->feuille;
  if (scalar_kind(arg) != scalar_exact || (real_only && !is_real(arg, contextptr)))
    return false;
  sum += inverse ? -arg : arg;
  return true;
}

static bool combine_exp(const gen & g, gen & out, GIAC_CONTEXT) {
  if (!g.is_symb_of_sommet(at_prod))
    return false;
  const gen & f = g._SYMBptr->feuille;
  if (f.type != _VECT || f._VECTptr->size() < 2)
    return false;
  const vecteur & v = *f._VECTptr;
  gen sum = 0;
  for (const_iterateur it = v.begin(); it != v.end(); ++it)
    if (!add_exponent(*it, sum, false, contextptr))
      return false;
  out = exp(ratnormal(sum, contextptr), contextptr);
  return true;
}

static bool reduce_log(const gen & a, gen & out, GIAC_CONTEXT) {
  if (log_power(a, out, contextptr))
    return true;
  if (a.type != _SYMB)
    return false;
  if (const gen * root = numeric_root(a)) {
    if (!log_power(*root, out, contextptr))
      out = symb_ln(*root);
    out = out / 2;
    return true;
  }
  if (complex_mode(contextptr) || complex_variables(contextptr))
    return false;
  const gen & f = a._SYMBptr->feuille;
  // Positive quadratic units below one have a positive reciprocal with
  // an addition. Keep the sign outside the log. Test the norm exactly.
  if (a.is_symb_of_sommet(at_plus) && f.type == _VECT && f._VECTptr->size() == 2) {
    const vecteur & v = *f._VECTptr;
    unsigned i = v[0].type == _INT_ ? 0 : 1;
    const gen &k = v[i], &term = v[1 - i];
    bool neg = term.is_symb_of_sommet(at_neg);
    const gen & root = neg ? term._SYMBptr->feuille : term;
    const gen * d = numeric_root(root);
    if (d && k.type == _INT_ &&
        ((neg && k.val > 0 && k * k - *d == 1) || (!neg && k.val < 0 && *d - k * k == 1))) {
      out = -symb_ln((neg ? k : -k) + root);
      return true;
    }
  }
  if (a.is_symb_of_sommet(at_pow) && f.type == _VECT && f._VECTptr->size() == 2) {
    const gen &base = f._VECTptr->front(), &n = f._VECTptr->back();
    if (n.type == _INT_ && n.val && !(n.val & 1) &&
        !(scalar_kind(base) & (scalar_decimal | scalar_other)) && is_real(base, contextptr)) {
      out = n * ln(abs(base, contextptr), contextptr);
      return true;
    }
  }
  // All factors must be positive real numbers or exponentials of reals.
  if (a.is_symb_of_sommet(at_prod) && f.type == _VECT) {
    const vecteur & v = *f._VECTptr;
    gen exponent = 0, coefficient = 1, radicand = 1;
    bool found = false;
    for (const_iterateur it = v.begin(); it != v.end(); ++it) {
      if (add_exponent(*it, exponent, true, contextptr))
        found = true;
      else if (const gen * root = numeric_root(*it))
        radicand = radicand * (*root);
      else if (it->is_symb_of_sommet(at_inv)) {
        const gen & t = it->_SYMBptr->feuille;
        if (!t.is_integer() || !is_strictly_positive(t, contextptr))
          return false;
        coefficient = coefficient / t;
      } else if ((it->is_integer() || it->type == _FRAC) && is_strictly_positive(*it, contextptr))
        coefficient = coefficient * (*it);
      else
        return false;
    }
    if (!is_one(radicand)) {
      gen square = coefficient * coefficient * radicand;
      if (!log_power(square, out, contextptr))
        out = ln(square, contextptr);
      out = out / 2;
    } else if (found) {
      if (!log_power(coefficient, out, contextptr))
        out = ln(coefficient, contextptr);
    } else
      return false;
    if (found)
      out += ratnormal(exponent, contextptr);
    return true;
  }
  return false;
}

static const gen * trig_square(const gen & g) {
  if (!g.is_symb_of_sommet(at_pow))
    return 0;
  const gen & f = g._SYMBptr->feuille;
  if (f.type != _VECT || f._VECTptr->size() != 2 || f._VECTptr->back() != 2)
    return 0;
  const gen & base = f._VECTptr->front();
  return base.is_symb_of_sommet(at_sin) || base.is_symb_of_sommet(at_cos) ? &base : 0;
}

static bool trig_identity(const gen & g, gen & out, GIAC_CONTEXT) {
  if (!g.is_symb_of_sommet(at_plus) && !g.is_symb_of_sommet(at_prod))
    return false;
  const gen & arg = g._SYMBptr->feuille;
  if (arg.type != _VECT)
    return false;
  const vecteur & v = *arg._VECTptr;
  if (g.is_symb_of_sommet(at_prod)) {
    if (v.size() == 2) {
      const gen & num = v[0].is_symb_of_sommet(at_inv) ? v[1] : v[0];
      const gen & invden = (&num == &v[1]) ? v[0] : v[1];
      if (!num.is_symb_of_sommet(at_sin) || !invden.is_symb_of_sommet(at_inv))
        return false;
      const gen & den = invden._SYMBptr->feuille;
      if (!den.is_symb_of_sommet(at_cos) || den._SYMBptr->feuille != num._SYMBptr->feuille)
        return false;
      out = tan(num._SYMBptr->feuille, contextptr);
      return true;
    }
    if (v.size() != 3 || v[0] != 2)
      return false;
    if (!((v[1].is_symb_of_sommet(at_sin) && v[2].is_symb_of_sommet(at_cos)) ||
          (v[1].is_symb_of_sommet(at_cos) && v[2].is_symb_of_sommet(at_sin))))
      return false;
    if (v[1]._SYMBptr->feuille != v[2]._SYMBptr->feuille)
      return false;
    out = sin(2 * v[1]._SYMBptr->feuille, contextptr);
    return true;
  }
  if (v.size() == 2) {
    for (unsigned i = 0; i < 2; ++i) {
      if (!v[i].is_symb_of_sommet(at_neg))
        continue;
      const gen * minus = trig_square(v[i]._SYMBptr->feuille);
      if (!minus)
        continue;
      const gen & arg = minus->_SYMBptr->feuille;
      bool sine = minus->is_symb_of_sommet(at_sin);
      if (is_one(v[1 - i])) {
        out = pow(sine ? cos(arg, contextptr) : sin(arg, contextptr), 2, contextptr);
        return true;
      }
      const gen * plus = trig_square(v[1 - i]);
      if (plus && plus->_SYMBptr->sommet != minus->_SYMBptr->sommet &&
          plus->_SYMBptr->feuille == arg) {
        out = cos(2 * arg, contextptr);
        if (!sine)
          out = -out;
        return true;
      }
    }
  }
  if (v.size() != 2 && v.size() != 3)
    return false;
  for (unsigned i = 0; i + 1 < v.size(); ++i) {
    const gen * a = trig_square(v[i]);
    if (!a)
      continue;
    for (unsigned j = i + 1; j < v.size(); ++j) {
      const gen * b = trig_square(v[j]);
      if (b && a->_SYMBptr->sommet != b->_SYMBptr->sommet &&
          a->_SYMBptr->feuille == b->_SYMBptr->feuille) {
        out = v.size() == 2 ? plus_one : simplify(1 + v[3 - i - j], contextptr);
        return true;
      }
    }
  }
  return false;
}

// Reuse only exact, pure scalar entries within one matrix. References to the
// immutable input stay valid for the call. Keep the result types of each row.
static gen simplify_matrix(const gen & args, GIAC_CONTEXT) {
  const gen * keys[8];
  gen values[8];
  unsigned count = 0;
  const vecteur & rows = *args._VECTptr;
  gen result(new_ref_vecteur(0), args.subtype);
  result._VECTptr->reserve(rows.size());
  for (const_iterateur row = rows.begin(); row != rows.end(); ++row) {
    const vecteur & cells = *row->_VECTptr;
    gen reduced(new_ref_vecteur(0), row->subtype);
    reduced._VECTptr->reserve(cells.size());
    for (const_iterateur cell = cells.begin(); cell != cells.end(); ++cell) {
      if (ctrl_c || interrupted)
        return gensizeerr(contextptr);
      gen value;
      bool cacheable =
          cell->type == _SYMB && !(scalar_kind(*cell) & (scalar_other | scalar_decimal));
      unsigned i = 0;
      if (cacheable) {
        for (; i < count && i < 8; ++i)
          if (*keys[i] == *cell)
            break;
      }
      if (cacheable && i < count && i < 8)
        value = values[i];
      else {
        value = _simplify(*cell, contextptr);
        if (is_undef(value) && !is_undef(*cell))
          return gen2vecteur(value);
        if (cacheable && !is_undef(value)) {
          keys[count % 8] = &*cell;
          values[count % 8] = value;
          ++count;
        }
      }
      reduced._VECTptr->push_back(value);
    }
    result._VECTptr->push_back(reduced);
  }
  return result;
}

// (a+n)!/a! on the common domain of the two factorials. Keep the amount
// of work bounded, and let the general gamma simplifier handle other cases.
static bool consecutive_factorials(const gen & g, gen & out, GIAC_CONTEXT) {
  if (!g.is_symb_of_sommet(at_prod) || g._SYMBptr->feuille.type != _VECT)
    return false;
  const vecteur & v = *g._SYMBptr->feuille._VECTptr;
  if (v.size() != 2)
    return false;
  unsigned i = v.front().is_symb_of_sommet(at_inv) ? 0 : 1;
  if (!v[i].is_symb_of_sommet(at_inv) || !v[1 - i].is_symb_of_sommet(at_factorial))
    return false;
  const gen & den = v[i]._SYMBptr->feuille;
  if (!den.is_symb_of_sommet(at_factorial))
    return false;
  const gen &a = v[1 - i]._SYMBptr->feuille, &b = den._SYMBptr->feuille;
  if (scalar_kind(a, true) != scalar_exact || scalar_kind(b, true) != scalar_exact ||
      taille(a, 20) >= 20 || taille(b, 20) >= 20)
    return false;
  gen d = ratnormal(a - b, contextptr);
  if (d.type != _INT_ || d.val < -6 || d.val > 6)
    return false;
  if (d.val == 0) {
    out = 1;
    return true;
  }
  const gen & top = d.val > 0 ? a : b;
  gen value = top;
  int n = d.val > 0 ? d.val : -d.val;
  for (int j = 1; j < n; ++j)
    value = value * (top - j);
  out = ratnormal(d.val > 0 ? value : inv(value, contextptr), contextptr);
  return !is_undef(out) && !is_inf(out);
}
