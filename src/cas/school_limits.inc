// Some improper integrals converge only after two logarithms cancel.
// Never subtract two infinite values. Prove equality of the leading terms
// and take a single limit of the ratio over the original interval.
struct log_derivative {
  polynomial q;
  gen k, D;
  bool read(const gen & g, const gen & x) {
    factored f;
    if (!f.read(g) || f.root || !f.count || f.count > 2)
      return false;
    unsigned d = f.p[0] == -unit_power ? 0 : 1;
    if (d >= f.count || f.p[d] != -unit_power || !q.read(f.base[d], x) || !q.degree || q.degree > 2)
      return false;
    polynomial num;
    if (f.count == 1)
      num.c[0] = 1;
    else if (f.p[1 - d] != unit_power || !num.read(f.base[1 - d], x))
      return false;
    if (num.degree + 1 != q.degree)
      return false;
    k = f.k * num.c[num.degree] / (q.degree * q.c[q.degree]);
    if (!school_number(k) || is_exactly_zero(k) || f.k * num.c[0] != k * q.c[1])
      return false;
    D = f.base[d];
    return true;
  }

  bool positive_from(int i, GIAC_CONTEXT) const {
    if (i > q.degree || !is_strictly_positive(q.c[i], contextptr))
      return false;
    for (++i; i <= q.degree; ++i)
      if (is_strictly_positive(-q.c[i], contextptr))
        return false;
    return true;
  }
};

bool coupled_infinity(lesson & s, const log_derivative & p, const log_derivative & q,
                      GIAC_CONTEXT) {
  int m = p.q.degree / q.q.degree;
  if (!m || p.q.degree != m * q.q.degree || p.k * m != -q.k || !p.positive_from(0, contextptr) ||
      !q.positive_from(0, contextptr))
    return false;
  gen ratio = p.D / pow(q.D, m, contextptr);
  if (s.definite) {
    bool reverse = s.lo() == plus_inf;
    const gen & t = reverse ? s.hi() : s.lo();
    if ((!reverse && s.hi() != plus_inf) || !school_number(t) ||
        is_strictly_positive(-t, contextptr))
      return false;
    gen bottom = p.q.value(t, contextptr) / pow(q.q.value(t, contextptr), m, contextptr);
    gen top = p.q.c[p.q.degree] / pow(q.q.c[q.q.degree], m, contextptr);
    s.answer = log_multiple(reverse ? -p.k : p.k, top / bottom, contextptr);
    if (s.teaching) {
      gen h = s.variable(true), r = subst(ratio, s.x, h, false, contextptr);
      gen value = school_scale(reverse ? -p.k : p.k, gen(symb_ln(r)) - ln(bottom, contextptr));
      s.first = symbolic(at_limit, makesequence(value, h, plus_inf));
    }
  }
  s.F = school_scale(p.k, log_abs(ratio));
  return true;
}

bool coupled_origin(lesson & s, const log_derivative & p, const gen & g, GIAC_CONTEXT) {
  if (!is_exactly_zero(p.q.c[0]) || !p.positive_from(1, contextptr))
    return false;
  factored f;
  if (!f.read(g) || f.count != 2 || f.root)
    return false;
  unsigned d = f.p[0] == -unit_power ? 0 : 1;
  if (f.p[d] != -unit_power || f.p[1 - d] != unit_power || !f.base[1 - d].is_symb_of_sommet(at_sin))
    return false;
  const gen & angle = f.base[1 - d]._SYMBptr->feuille;
  gen a, b, c, e;
  if (!affine(angle, s.x, a, b) || !is_exactly_zero(b) || !is_strictly_positive(a, contextptr) ||
      !affine(f.base[d], symb_cos(angle), c, e) || c != -e || is_exactly_zero(e))
    return false;
  gen m = a / 2;
  if (f.k != -p.k * m * e)
    return false;
  gen ratio = p.D / symb_sin(school_scale(m, s.x));
  if (s.definite) {
    bool reverse = is_exactly_zero(s.hi());
    const gen & t = reverse ? s.lo() : s.hi();
    if ((!reverse && !is_exactly_zero(s.lo())) || !real_endpoint(t, contextptr))
      return false;
    gen z = ratnormal(t / cst_pi, contextptr);
    if (!school_number(z) || !is_strictly_positive(z, contextptr) ||
        !is_strictly_greater(1, z * m, contextptr))
      return false;
    // P(x)=x(C+D*x), sin(m*x)/x -> m. Retain the factor pi in the numerator.
    gen n = z.type == _FRAC ? z._FRACptr->num : z,
        den = z.type == _FRAC ? z._FRACptr->den : plus_one;
    gen C = p.q.c[1], D = p.q.c[2];
    gen sec = exact_reduce(1 / sin(school_scale(m * z, cst_pi), contextptr), contextptr);
    gen top = school_scale(n / (den * den), sec * cst_pi * (C * den + school_scale(D * n, cst_pi)));
    gen k = reverse ? -p.k : p.k;
    s.answer = school_scale(k, symb_ln(school_scale(m / C, top)));
    if (s.teaching) {
      gen h = s.variable(true), r = subst(ratio, s.x, h, false, contextptr);
      gen value = school_scale(k, gen(symb_ln(top)) - symb_ln(r));
      s.first = symbolic(at_limit, makesequence(value, h, zero, plus_one));
    }
  }
  s.F = school_scale(p.k, log_abs(ratio));
  return true;
}

bool coupled_limits(lesson & s, GIAC_CONTEXT) {
  if (!s.g.is_symb_of_sommet(at_plus) || s.g._SYMBptr->feuille.type != _VECT)
    return false;
  const vecteur & v = *s.g._SYMBptr->feuille._VECTptr;
  if (v.size() != 2)
    return false;
  log_derivative p, q;
  bool a = p.read(v[0], s.x), b = q.read(v[1], s.x);
  if (a && b)
    return p.q.degree >= q.q.degree ? coupled_infinity(s, p, q, contextptr)
                                    : coupled_infinity(s, q, p, contextptr);
  return (a && coupled_origin(s, p, v[1], contextptr)) ||
         (b && coupled_origin(s, q, v[0], contextptr));
}
