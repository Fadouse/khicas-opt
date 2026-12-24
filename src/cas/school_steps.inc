// The same rule computes int and intsteps. Construct the teaching expression
// only on request. A definite rule must establish its own interval of validity.
gen unevaluated_integral(const gen & e, const gen & x) {
  return symbolic(at_integrate, makesequence(e, x));
}

gen held_definite(const gen & e, const gen & x, const gen & a, const gen & b) {
  return symbolic(at_integrate, makesequence(e, x, a, b));
}

struct lesson {
  const vecteur & args;
  const context * ctx;
  const gen &g, &x;
  bool teaching, definite;
  gen first, F, answer;

  lesson(const vecteur & v, bool steps, GIAC_CONTEXT)
      : args(v), ctx(contextptr), g(v[0]), x(v[1]), teaching(steps), definite(v.size() == 4) {}

  const gen & lo() const {
    return args[2];
  }
  const gen & hi() const {
    return args[3];
  }

  gen variable(bool limit = false) const {
    const char * choices[] = {"u", "t", "v", "h", "b", "w"};
    for (unsigned i = limit ? 3 : 0;; ++i) {
      gen y = i < 6 ? gen(identificateur(choices[i]))
                    : gen(identificateur((limit ? "h" : "u") + print_INT_(i - 5)));
      if (y == x || contains(g, y) || (definite && (contains(lo(), y) || contains(hi(), y))))
        continue;
      bool bound = false;
      for (const context * c = ctx; c; c = c->previous) {
        if (c->tabptr && c->tabptr->find(y._IDNTptr->id_name) != c->tabptr->end()) {
          bound = true;
          break;
        }
      }
      if (!bound || ctrl_c || interrupted)
        return y;
    }
  }

  gen held(const gen & e) const {
    return definite ? held_definite(e, x, lo(), hi()) : unevaluated_integral(e, x);
  }

  void present(const gen & e) {
    if (teaching)
      first = held(e);
  }

  // On a finite interval both terms of integration by parts have bounds.
  // Hold the two substitutions so the product is still visible at uv.
  gen by_parts(const gen & uv, const gen & rem, bool add = false) const {
    gen product = uv;
    if (definite) {
      if (is_inf(lo()) || is_inf(hi()) || is_undef(answer) || is_inf(answer))
        return held(g);
      gen high = symbolic(at_subst, makesequence(uv, x, hi()));
      gen low = symbolic(at_subst, makesequence(uv, x, lo()));
      product = symbolic(at_binary_minus, makesequence(high, low));
    }
    return add ? product + held(rem) : product - held(rem);
  }

  gen first_step() const;

  // Hold the derivative of the actual change of variable. Printing diff(u,x)
  // for an independent, unassigned u would incorrectly suggest a zero derivative.
  void change(const gen & lhs, const gen & rhs, const gen & var, const gen & derivative,
              const gen & I) {
    gen D = symbolic(at_derive, makesequence(rhs, var));
    first = gen(makevecteur(symb_equal(lhs, rhs), symb_equal(D, derivative), I), _LIST__VECT);
  }

  void substitution(const gen & u, const gen & rhs, const gen & derivative, const gen & e,
                    const gen & a, const gen & b) {
    if (!teaching)
      return;
    gen I = definite ? held_definite(e, u, a, b) : unevaluated_integral(e, u);
    change(u, rhs, x, derivative, I);
  }

  gen limiting(const gen & a, const gen & b, bool lower, int side) const {
    gen h = variable(true);
    const gen & integrand =
        first.is_symb_of_sommet(at_integrate) ? first._SYMBptr->feuille._VECTptr->front() : g;
    gen I = lower ? held_definite(integrand, x, h, b) : held_definite(integrand, x, a, h);
    const gen & point = lower ? a : b;
    return symbolic(at_limit,
                    side ? makesequence(I, h, point, gen(side)) : makesequence(I, h, point));
  }

  void improper(bool reversed, bool crosses, bool left, bool right) {
    if (!teaching || !(crosses || left || right))
      return;
    int direction = reversed ? -1 : 1;
    if (crosses)
      first = limiting(lo(), zero, false, -direction) + limiting(zero, hi(), true, direction);
    else if (left && !right)
      first = limiting(lo(), hi(), true, is_inf(lo()) ? 0 : direction);
    else if (right && !left)
      first = limiting(lo(), hi(), false, is_inf(hi()) ? 0 : -direction);
  }

  gen finish() const {
    if (!teaching)
      return definite ? answer : F;
    vecteur steps = makevecteur(is_exactly_zero(first) ? held(g) : first, F);
    if (definite)
      steps.push_back(answer);
    return gen(take_vector(steps), _LIST__VECT);
  }
};
