// Combine only proven finite definite integrals. A divergent summand (or
// an undecided endpoint) disqualifies the whole split. Coupled logarithms
// have their own rule, before this pass.
bool exponential_wave(lesson & s, GIAC_CONTEXT) {
  if (!has_op(s.g, *at_exp))
    return false;
  exact_product p;
  if (!p.read(s.g) || p.factors.size() != 2)
    return false;
  const vecteur & v = p.factors;
  unsigned i = v[0].is_symb_of_sommet(at_exp) ? 0 : 1;
  if (!v[i].is_symb_of_sommet(at_exp) || v[1 - i].type != _SYMB)
    return false;
  const gen &E = v[i], &f = v[1 - i];
  if (harmonic(f)) {
    if (!mixed_waves(f, E, s.x, p.k, s.F, contextptr))
      return false;
    if (s.definite) {
      if (!real_endpoint(s.lo(), contextptr) || !real_endpoint(s.hi(), contextptr))
        return false;
      s.answer = exact_reduce(subst(s.F, s.x, s.hi(), false, contextptr) -
                                  subst(s.F, s.x, s.lo(), false, contextptr),
                              contextptr);
      if (s.answer.type == _SYMB) {
        if (contains(s.answer, cst_pi)) {
          vecteur original = lop(s.answer, at_exp), simpler;
          for (unsigned j = 0; j < original.size(); ++j)
            simpler.push_back(displayed_exp(ratnormal(original[j]._SYMBptr->feuille, contextptr)));
          if (!original.empty())
            s.answer = subst(s.answer, original, simpler, true, contextptr);
        }
        s.answer = common_fraction(s.answer, 2);
      }
    }
    if (s.teaching)
      s.first = first_step(s.g, s.x, contextptr);
    return true;
  }
  if (!f.is_symb_of_sommet(at_cosh) && !f.is_symb_of_sommet(at_sinh))
    return false;
  gen a, b, c, d;
  if (!affine(E._SYMBptr->feuille, s.x, a, b) || !affine(f._SYMBptr->feuille, s.x, c, d))
    return false;
  gen F = 0, rewrite = 0;
  for (unsigned j = 0; j < 2; ++j) {
    gen slope = j ? a - c : a + c, constant = j ? b - d : b + d;
    gen k = (j && f.is_symb_of_sommet(at_sinh) ? -p.k : p.k) / 2;
    gen wave = displayed_exp(school_scale(slope, s.x) + constant);
    F += is_exactly_zero(slope) ? school_scale(k, s.x * wave) : school_scale(k / slope, wave);
    if (s.teaching)
      rewrite += school_scale(k, wave);
  }
  if (s.definite) {
    if (!real_endpoint(s.lo(), contextptr) || !real_endpoint(s.hi(), contextptr))
      return false;
    s.answer = collect_terms(subst(F, s.x, s.hi(), false, contextptr) -
                             subst(F, s.x, s.lo(), false, contextptr));
  }
  s.F = F;
  if (s.teaching)
    s.present(rewrite);
  return true;
}

bool hyper_cube(lesson & s, GIAC_CONTEXT) {
  gen base, n;
  if (s.definite || !split_power(s.g, base, n) || n != 3 ||
      (!base.is_symb_of_sommet(at_cosh) && !base.is_symb_of_sommet(at_sinh)) ||
      !trig_power(base, n, s.x, 1, s.F, contextptr))
    return false;
  if (s.teaching) {
    bool sinh = base.is_symb_of_sommet(at_sinh);
    gen other = symbolic(sinh ? at_cosh : at_sinh, base._SYMBptr->feuille);
    s.present((pow(other, 2, contextptr) + (sinh ? -1 : 1)) * base);
  }
  return true;
}

bool sum_lesson(lesson & s, GIAC_CONTEXT) {
  if (!s.g.is_symb_of_sommet(at_plus) || s.g._SYMBptr->feuille.type != _VECT)
    return false;
  const vecteur & v = *s.g._SYMBptr->feuille._VECTptr;
  if (v.size() < 2 || v.size() > 6)
    return false;
  gen F = 0, value = 0, rewrite = 0;
  vecteur displays, part = s.args;
  bool separate = false;
  for (unsigned i = 0; i < v.size(); ++i) {
    if (ctrl_c || interrupted)
      return false;
    part[0] = v[i];
    lesson t(part, s.teaching, contextptr);
    if (!changes(t, contextptr) && !exponential_wave(t, contextptr) && !hyper_cube(t, contextptr) &&
        !hyper_lesson(t, contextptr) && !power_lesson(t, contextptr) &&
        !parameter_term(t, contextptr))
      return false;
    if (s.definite) {
      if (is_undef(t.answer) || is_inf(t.answer))
        return false;
      value += t.answer;
    }
    if (s.teaching || !s.definite)
      F += t.F;
    if (s.teaching) {
      if (is_exactly_zero(t.first))
        t.present(t.g);
      if (t.first.is_symb_of_sommet(at_integrate)) {
        const gen & expr = t.first._SYMBptr->feuille._VECTptr->front();
        displays.push_back(s.definite ? held_definite(expr, s.x, s.lo(), s.hi()) : t.first);
        rewrite += expr;
      } else {
        displays.push_back(t.first);
        separate = true;
      }
    }
  }
  if (s.definite)
    s.answer = collect_terms(value);
  s.F = F;
  if (s.teaching) {
    if (separate)
      s.first = gen(displays, _LIST__VECT);
    else
      s.present(rewrite);
  }
  return true;
}
