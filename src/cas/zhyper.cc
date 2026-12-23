// Exact circular and hyperbolic arithmetic shared by simplify, int and integrate.
#include "giacPCH.h"
#include "hyper.h"

namespace giac {
  namespace {
    // A(c)+s B(c) with exponents -2..2. Choose c as the function in the
    // denominator, s as its partner. Never assume that two angles are equal.
    enum basis { Cosh, Sinh, Cos, Sin };
    struct trig_poly {
      basis mode;
      explicit trig_poly(basis m = Cosh) : mode(m) {}
      gen a[5], b[5];

      bool multiply(const trig_poly & p) {
        trig_poly r(mode);
        for (int i = 0; i < 5; ++i) {
          if (is_exactly_zero(a[i]) && is_exactly_zero(b[i]))
            continue;
          for (int j = 0; j < 5; ++j) {
            if (is_exactly_zero(p.a[j]) && is_exactly_zero(p.b[j]))
              continue;
            int k = i + j - 2;
            if (k < 0 || k > 4)
              return false;
            r.a[k] += a[i] * p.a[j];
            r.b[k] += a[i] * p.b[j] + b[i] * p.a[j];
            if (!is_exactly_zero(b[i]) && !is_exactly_zero(p.b[j])) {
              // s^2 is c^2-1, c^2+1 or 1-c^2, depending on the basis.
              if (k > 2)
                return false;
              gen coeff = b[i] * p.b[j];
              r.a[k] += mode == Cosh ? -coeff : coeff;
              r.a[k + 2] += mode == Cos || mode == Sin ? -coeff : coeff;
            }
          }
        }
        *this = r;
        return true;
      }

      bool invert(GIAC_CONTEXT) {
        int pos = -1;
        for (int i = 0; i < 5; ++i) {
          if (!is_exactly_zero(b[i]))
            return false;
          if (is_exactly_zero(a[i]))
            continue;
          if (pos >= 0 || !school_number(a[i]))
            return false;
          pos = i;
        }
        if (pos < 0)
          return false;
        gen v = inv(a[pos], contextptr);
        a[pos] = 0;
        a[4 - pos] = v;
        return true;
      }

      bool read(const gen & g, gen & u, bool integrate, unsigned depth, GIAC_CONTEXT) {
        if (depth > 20 || ctrl_c || interrupted)
          return false;
        if (school_number(g) || (!integrate && g.type == _IDNT && !is_inf(g) && !is_undef(g))) {
          a[2] = g;
          return true;
        }
        if (g.type != _SYMB)
          return false;
        const unary_function_ptr & op = g._SYMBptr->sommet;
        const gen & f = g._SYMBptr->feuille;
        bool circle = mode == Cos || mode == Sin;
        if ((circle && (op == at_sin || op == at_cos || op == at_tan)) ||
            (!circle && (op == at_sinh || op == at_cosh || op == at_tanh || op == at_sech))) {
          if (f.type == _VECT || (!is_undef(u) && u != f))
            return false;
          u = f;
          if (op == at_tan || op == at_tanh) {
            if (mode == Sin || mode == Sinh)
              return false;
            b[1] = 1;
          } else if (op == at_sech) {
            if (mode != Cosh)
              return false;
            a[1] = 1;
          } else if ((op == at_cos || op == at_cosh) == (mode == Cos || mode == Cosh))
            a[3] = 1;
          else
            b[2] = 1;
          return true;
        }
        if (op == at_neg || op == at_inv) {
          if (!read(f, u, integrate, depth + 1, contextptr))
            return false;
          if (op == at_inv)
            return invert(contextptr);
          for (int i = 0; i < 5; ++i) {
            a[i] = -a[i];
            b[i] = -b[i];
          }
          return true;
        }
        if (f.type != _VECT)
          return false;
        const vecteur & v = *f._VECTptr;
        if (op == at_pow && v.size() == 2 && v[1].type == _INT_) {
          int n = v[1].val;
          if (n < -2 || n > 2 || !n || !read(v[0], u, integrate, depth + 1, contextptr))
            return false;
          if (n < 0 && !invert(contextptr))
            return false;
          return (n == 1 || n == -1) || multiply(*this);
        }
        if ((op != at_plus && op != at_prod) || v.empty())
          return false;
        if (!read(v.front(), u, integrate, depth + 1, contextptr))
          return false;
        for (unsigned j = 1; j < v.size(); ++j) {
          trig_poly p(mode);
          if (!p.read(v[j], u, integrate, depth + 1, contextptr))
            return false;
          if (op == at_prod) {
            if (!multiply(p))
              return false;
          } else {
            for (int i = 0; i < 5; ++i) {
              a[i] += p.a[i];
              b[i] += p.b[i];
            }
          }
        }
        return true;
      }

      // On the real cosh branch at u=asinh(s), c is positive and c^2=1+s^2.
      // Collect the coefficient of c once instead of rationalizing several
      // independent fractions. For acosh endpoints retain the general formula.
      gen endpoint(const gen & u, const gen & s, const gen & c, GIAC_CONTEXT) const {
        if (!school_number(s))
          return normal(primitive(u, s, c, 0, 1, contextptr), contextptr);
        gen d = 1 + s * s;
        gen coefficient = (a[0] * s - b[0]) / d + a[4] * s / 2 + b[2] + b[4] * d / 3;
        gen result = school_scale(coefficient, c) + a[3] * s + b[3] * d / 2;
        if (!is_exactly_zero(b[1]))
          result += school_scale(b[1], ln(c, contextptr));
        if (!is_exactly_zero(a[1]))
          result += school_scale(a[1], atan(s, contextptr));
        return result;
      }

      // A real primitive, plus an independently evaluated linear term r. For a
      // definite integral the latter can then be written as one log of a ratio.
      gen primitive(const gen & u, const gen & s, const gen & c, gen r, const gen & slope,
                    GIAC_CONTEXT) const {
        bool circle = mode == Cos || mode == Sin;
        bool swap = mode == Sin || mode == Sinh;
        if (!is_exactly_zero(a[0])) {
          gen t = swap ? gen(symbolic(circle ? at_cot : at_coth, u))
                       : (circle ? gen(symbolic(at_tan, u)) : tanh(u, contextptr));
          r += school_scale((swap ? -a[0] : a[0]) / slope, t);
        }
        if (!is_exactly_zero(b[0])) {
          gen reciprocal = inv(c, contextptr);
          if (mode == Cosh && c.is_symb_of_sommet(at_cosh))
            reciprocal = symbolic(at_sech, u);
          if (mode == Sinh)
            reciprocal = symbolic(at_csch, u);
          if (mode == Cos)
            reciprocal = symbolic(at_sec, u);
          if (mode == Sin)
            reciprocal = symbolic(at_csc, u);
          r += school_scale((mode == Cos ? b[0] : -b[0]) / slope, reciprocal);
        }
        if (!is_exactly_zero(a[4])) {
          if (circle)
            r += school_scale((swap ? -a[4] : a[4]) / (4 * slope),
                              sin(ratnormal(2 * u, contextptr), contextptr));
          else if (is_exactly_zero(a[0]) && is_exactly_zero(b[0]) && mode == Cosh &&
                   c.is_symb_of_sommet(at_cosh))
            r += school_scale(a[4] / (4 * slope), sinh(ratnormal(2 * u, contextptr), contextptr));
          else
            r += school_scale(a[4] / (2 * slope), s * c);
        }
        if (!is_exactly_zero(b[1]))
          r += school_scale((mode == Cos ? -b[1] : b[1]) / slope,
                            mode == Cosh ? ln(c, contextptr) : symb_ln(symb_abs(c)));
        if (!is_exactly_zero(a[1])) {
          gen logarg;
          if (mode == Cosh)
            r += school_scale(a[1] / slope, atan(s, contextptr));
          else {
            if (mode == Cos)
              logarg = gen(symbolic(at_sec, u)) + symbolic(at_tan, u);
            if (mode == Sin)
              logarg = symbolic(at_tan, u / 2);
            if (mode == Sinh)
              logarg = tanh(u / 2, contextptr);
            r += school_scale(a[1] / slope, symb_ln(symb_abs(logarg)));
          }
        }
        if (!is_exactly_zero(a[3]))
          r += school_scale((mode == Sin ? -a[3] : a[3]) / slope, s);
        if (mode == Cos) {
          if (!is_exactly_zero(b[2]))
            r -= school_scale(b[2] / slope, c);
          if (!is_exactly_zero(b[3]))
            r += school_scale(b[3] / (2 * slope), pow(s, 2, contextptr));
          if (!is_exactly_zero(b[4]))
            r -= school_scale(b[4] / (3 * slope), pow(c, 3, contextptr));
          return r;
        }
        if (!is_exactly_zero(b[2]))
          r += school_scale(b[2] / slope, c);
        if (!is_exactly_zero(b[3]))
          r += school_scale(b[3] / (2 * slope), pow(c, 2, contextptr));
        if (!is_exactly_zero(b[4]))
          r += school_scale(b[4] / (3 * slope), pow(c, 3, contextptr));
        return r;
      }
    };

    // Number the open intervals between successive zeros of sin or cos. For
    // rational angles use 333/106 < pi < 355/113. If the two exact bounds give
    // different answers, leave the integral to the one-sided limit machinery.
    bool circle_interval(const gen & angle, bool cosine, gen & index, GIAC_CONTEXT) {
      gen shift = cosine ? plus_one_half : zero;
      if (school_number(angle) && !is_exactly_zero(angle)) {
        index = _floor(angle * 113 / 355 - shift, contextptr);
        return index.is_integer() && index == _floor(angle * 106 / 333 - shift, contextptr);
      }
      gen q = ratnormal(angle / cst_pi, contextptr);
      if (!school_number(q))
        return false;
      q -= shift;
      if (q.is_integer())
        return false; // an endpoint is a zero
      index = _floor(q, contextptr);
      return index.is_integer();
    }

    bool circular_bounds(const trig_poly & p, const vecteur & v, const gen & slope,
                         const gen & shift, const gen & primitive, gen & out, GIAC_CONTEXT) {
      const gen &a = v[2], &b = v[3];
      if (a == b) {
        out = 0;
        return true;
      }
      if ((!school_number(a) && !school_number(ratnormal(a / cst_pi, contextptr))) ||
          (!school_number(b) && !school_number(ratnormal(b / cst_pi, contextptr))))
        return false;
      bool simple = !is_exactly_zero(p.a[1]) || !is_exactly_zero(p.b[1]);
      bool twice = !is_exactly_zero(p.a[0]) || !is_exactly_zero(p.b[0]);
      if (simple || twice) {
        gen i, j;
        if (!circle_interval(slope * a + shift, p.mode == Cos, i, contextptr) ||
            !circle_interval(slope * b + shift, p.mode == Cos, j, contextptr))
          return false;
        if (i != j) {
          // At a zero of the denominator, the companion sine or cosine is
          // +/-1. A nonzero simple-pole residue rules out ordinary convergence.
          if (!twice && p.a[1] != p.b[1] && p.a[1] != -p.b[1]) {
            out = undef;
            return true;
          }
          return false;
        }
      }
      gen upper = subst(primitive, v[1], b, false, contextptr);
      gen lower = subst(primitive, v[1], a, false, contextptr);
      if (is_undef(upper) || is_undef(lower) || is_inf(upper) || is_inf(lower))
        return false;
      gen delta = upper - lower;
      if (!compact_circle(delta, out, contextptr))
        out = _simplify(delta, contextptr);
      // On a single component between poles the logarithm here is real.
      // A doubled log of a positive quadratic surd is often requested as
      // ln(a+b*sqrt(d)). Expand the square with rational arithmetic only.
      if (out.is_symb_of_sommet(at_prod) && out._SYMBptr->feuille.type == _VECT) {
        const vecteur & v = *out._SYMBptr->feuille._VECTptr;
        if (v.size() == 2 && v.front() == 2 && v.back().is_symb_of_sommet(at_ln)) {
          const gen & arg = v.back()._SYMBptr->feuille;
          if (arg.is_symb_of_sommet(at_plus) && arg._SYMBptr->feuille.type == _VECT) {
            const vecteur & parts = *arg._SYMBptr->feuille._VECTptr;
            if (parts.size() == 2) {
              unsigned j = school_number(parts[0]) ? 0 : 1;
              const gen &k = parts[j], &root = parts[1 - j];
              if (k.type == _INT_ && k.val > 0 && root.is_symb_of_sommet(at_pow)) {
                const gen & f = root._SYMBptr->feuille;
                if (f.type == _VECT && f._VECTptr->size() == 2 &&
                    f._VECTptr->back() == plus_one_half && f._VECTptr->front().type == _INT_ &&
                    f._VECTptr->front().val > 0)
                  out = symb_ln(k * k + f._VECTptr->front() + 2 * k * root);
              }
            }
          }
        }
      }
      return !is_undef(out);
    }

    bool has_hyper(const gen & g) {
      return has_op(g, *at_cosh) || has_op(g, *at_sinh) || has_op(g, *at_tanh) ||
             has_op(g, *at_sech);
    }
  } // namespace

  bool pole_free_angle(const gen & a, const gen & b, bool cosine, GIAC_CONTEXT) {
    gen i, j;
    return circle_interval(a, cosine, i, contextptr) && circle_interval(b, cosine, j, contextptr) &&
           i == j;
  }

  // Fold integer powers only. A non-integral power of a complex exponential
  // can depend on the principal branch. Restrict the pass to short arithmetic
  // expressions and avoid expanding polynomial powers inside the exponent.
  bool fold_exp_powers(const gen & g, gen & out, GIAC_CONTEXT) {
    if (!g.is_symb_of_sommet(at_pow) && !g.is_symb_of_sommet(at_prod) &&
        !g.is_symb_of_sommet(at_plus) && !g.is_symb_of_sommet(at_neg))
      return false;
    if (!has_op(g, *at_exp) || !has_op(g, *at_pow) || taille(g, 96) >= 96 ||
        has_op(g, *at_integrate) || has_op(g, *at_program))
      return false;
    vecteur powers = lop(g, at_pow), before, after;
    for (unsigned i = 0; i < powers.size(); ++i) {
      const gen & f = powers[i]._SYMBptr->feuille;
      if (f.type != _VECT || f._VECTptr->size() != 2)
        continue;
      const gen &base = f._VECTptr->front(), &n = f._VECTptr->back();
      if (!base.is_symb_of_sommet(at_exp) || n.type != _INT_ || n.subtype || !n.val || n == 1 ||
          n.val > 1000 || n.val < -1000)
        continue;
      const gen & u = base._SYMBptr->feuille;
      if (u.type == _VECT || has_num_coeff(u) || !is_real(u, contextptr))
        continue;
      gen arg = has_op(u, *at_pow) ? n * u : ratnormal(n * u, contextptr);
      if (is_undef(arg) || taille(arg, 96) > taille(u, 96) + 3)
        continue;
      before.push_back(powers[i]);
      after.push_back(exp(arg, contextptr));
    }
    if (before.empty())
      return false;
    out = subst(g, before, after, true, contextptr);
    return !is_undef(out) && out != g;
  }

  // For q=a+b with b a positive radical and a^2-b^2=+/-1, the inverse
  // is +/- (a-b). Evaluate sinh(log q) and cosh(log q) without exponentials.
  bool hyper_log_values(const gen & arg, gen & s, gen & c, GIAC_CONTEXT) {
    if (is_exactly_zero(arg)) {
      s = 0;
      c = 1;
      return true;
    }
    if (!arg.is_symb_of_sommet(at_ln))
      return false;
    const gen & q = arg._SYMBptr->feuille;
    if (school_number(q) && is_strictly_positive(q, contextptr)) {
      gen r = inv(q, contextptr);
      s = (q - r) / 2;
      c = (q + r) / 2;
      return true;
    }
    if (!q.is_symb_of_sommet(at_plus) || q._SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & v = *q._SYMBptr->feuille._VECTptr;
    if (v.size() != 2)
      return false;
    unsigned i = school_number(v[0]) ? 0 : 1;
    const gen &a = v[i], &b = v[1 - i];
    if (!school_number(a) || !b.is_symb_of_sommet(at_pow))
      return false;
    const gen & p = b._SYMBptr->feuille;
    if (p.type != _VECT || p._VECTptr->size() != 2 || p._VECTptr->back() != plus_one_half)
      return false;
    const gen & d = p._VECTptr->front();
    if (!school_number(d) || !is_strictly_positive(d, contextptr))
      return false;
    gen norm = a * a - d;
    if (norm == -1) {
      s = a;
      c = b;
      return true;
    }
    if (norm == 1 && is_strictly_positive(a, contextptr)) {
      s = b;
      c = a;
      return true;
    }
    return false;
  }

  bool compact_hyper(const gen & g, gen & out, GIAC_CONTEXT) {
    if (!has_hyper(g))
      return false;
    trig_poly p;
    gen u = undef;
    if (!p.read(g, u, false, 0, contextptr) || is_undef(u) || !is_real(u, contextptr))
      return false;
    gen s = sinh(u, contextptr), c = cosh(u, contextptr), r = p.a[2];
    for (int i = 0; i < 5; ++i) {
      if (i != 2 && !is_exactly_zero(p.a[i])) {
        if (i < 2)
          r += school_scale(p.a[i], pow(symbolic(at_sech, u), 2 - i, contextptr));
        else
          r += school_scale(p.a[i], pow(c, i - 2, contextptr));
      }
      if (!is_exactly_zero(p.b[i])) {
        if (i == 1)
          r += p.b[i] * tanh(u, contextptr);
        else if (i < 2)
          r += p.b[i] * s / pow(c, 2 - i, contextptr);
        else
          r += school_scale(p.b[i], s * pow(c, i - 2, contextptr));
      }
    }
    if (is_undef(r))
      return false;
    out = taille(r, 512) < taille(g, 512) ? r : g;
    return true;
  }

  bool integrate_hyper(const vecteur & v, gen & out, GIAC_CONTEXT, gen * endpoints) {
    if ((v.size() != 2 && v.size() != 4) || !angle_radian(contextptr) || complex_mode(contextptr) ||
        complex_variables(contextptr) || step_infolevel(contextptr) || approx_mode(contextptr) ||
        calc_mode(contextptr) == 1)
      return false;
    const gen & x = v[1];
    if (x.type != _IDNT || !is_assumed_real(x, contextptr))
      return false;
    bool circle = !has_hyper(v[0]);
    if (circle && !(has_op(v[0], *at_cos) || has_op(v[0], *at_sin) || has_op(v[0], *at_tan)))
      return false;
    trig_poly p(circle ? Cos : Cosh);
    gen u = undef, slope = 1, shift = 0;
    if (!p.read(v[0], u, true, 0, contextptr)) {
      if (v.size() == 4 && !circle)
        return false;
      p = trig_poly(circle ? Sin : Sinh);
      u = undef;
      if (!p.read(v[0], u, true, 0, contextptr))
        return false;
    }
    if (is_undef(u))
      return false;
    if (u != x && (!is_linear_wrt(u, x, slope, shift, contextptr) || !school_number(slope) ||
                   !school_number(shift) || is_exactly_zero(slope)))
      return false;
    gen linear = p.a[2] + (p.mode == Sinh ? -p.a[4] : p.a[4]) / 2;
    bool finite_hyper = !circle && v.size() == 4 && school_number(v[2]) && school_number(v[3]);
    if (v.size() == 2 || circle || finite_hyper) {
      gen s = circle ? sin(u, contextptr) : sinh(u, contextptr);
      gen c = circle ? cos(u, contextptr) : cosh(u, contextptr);
      if (p.mode == Sin || p.mode == Sinh)
        swapgen(s, c);
      gen F = p.primitive(u, s, c, school_scale(linear, x), slope, contextptr);
      if (finite_hyper) {
        // The parser accepted only rational coefficients, real affine angles
        // and powers of cosh in denominators. No zero of cosh is real.
        gen upper = subst(F, x, v[3], false, contextptr),
            lower = subst(F, x, v[2], false, contextptr);
        if (is_undef(upper) || is_inf(upper) || is_undef(lower) || is_inf(lower))
          return false;
        if (endpoints)
          *endpoints = symbolic(at_binary_minus, makesequence(upper, lower));
        out = upper - lower;
        return true;
      }
      if (v.size() == 4)
        return circular_bounds(p, v, slope, shift, F, out, contextptr);
      out = F;
      return true;
    }

    // Only use direct endpoint substitution on a verified finite real interval.
    // cosh never vanishes on this domain. Leave improper integrals to Giac.
    gen sa, ca, sb, cb;
    if (u != x || !hyper_log_values(v[2], sa, ca, contextptr) ||
        !hyper_log_values(v[3], sb, cb, contextptr))
      return false;
    if (v[2] == v[3]) {
      out = 0;
      return true;
    }
    gen delta = v[3] - v[2];
    if (v[2].is_symb_of_sommet(at_ln) && v[3].is_symb_of_sommet(at_ln))
      delta = ln(v[3]._SYMBptr->feuille / v[2]._SYMBptr->feuille, contextptr);
    gen upper = p.endpoint(v[3], sb, cb, contextptr);
    gen lower = p.endpoint(v[2], sa, ca, contextptr);
    // Keep the two values of the same primitive, before combining logs.
    // They also certify the original ordering if the bounds are reversed.
    if (endpoints)
      *endpoints = symbolic(at_binary_minus, makesequence(school_scale(linear, v[3]) + upper,
                                                          school_scale(linear, v[2]) + lower));
    out = linear * delta + upper - lower;
    return !is_undef(out);
  }

  // The reduced fx-CG50 build omits these spellings from Giac's full catalog.
  static gen school_sech(const gen & g, GIAC_CONTEXT) {
    if (g.type == _STRNG && g.subtype == -1)
      return g;
    return inv(cosh(g, contextptr), contextptr);
  }
  static gen school_csch(const gen & g, GIAC_CONTEXT) {
    if (g.type == _STRNG && g.subtype == -1)
      return g;
    return inv(sinh(g, contextptr), contextptr);
  }
  static gen school_coth(const gen & g, GIAC_CONTEXT) {
    if (g.type == _STRNG && g.subtype == -1)
      return g;
    return rdiv(cosh(g, contextptr), sinh(g, contextptr), contextptr);
  }
  static const char sech_name[] = "sech", csch_name[] = "csch", coth_name[] = "coth";
  static gen d_school_sech(const gen & g, GIAC_CONTEXT) {
    return -sinh(g, contextptr) / pow(cosh(g, contextptr), 2);
  }
  define_partial_derivative_onearg_genop(D_school_sech, "D_sech", d_school_sech);
  static define_unary_function_eval3(sech_fn, &school_sech, D_school_sech, sech_name);
  static gen d_school_csch(const gen & g, GIAC_CONTEXT) {
    return -cosh(g, contextptr) / pow(sinh(g, contextptr), 2);
  }
  define_partial_derivative_onearg_genop(D_school_csch, "D_csch", d_school_csch);
  static define_unary_function_eval3(csch_fn, &school_csch, D_school_csch, csch_name);
  static gen d_school_coth(const gen & g, GIAC_CONTEXT) {
    return -inv(pow(sinh(g, contextptr), 2), contextptr);
  }
  define_partial_derivative_onearg_genop(D_school_coth, "D_coth", d_school_coth);
  static define_unary_function_eval3(coth_fn, &school_coth, D_school_coth, coth_name);
  define_unary_function_ptr5(at_sech, alias_at_sech, &sech_fn, 0, true);
  define_unary_function_ptr5(at_csch, alias_at_csch, &csch_fn, 0, true);
  define_unary_function_ptr5(at_coth, alias_at_coth, &coth_fn, 0, true);

  // Visible first step for the student command. Use the same coefficients as
  // the integration rule so that the displayed identity matches the primitive.
  bool trig_rewrite(const gen & g, gen & out, GIAC_CONTEXT) {
    bool circle = !has_hyper(g);
    if (circle && !has_op(g, *at_sin) && !has_op(g, *at_cos) && !has_op(g, *at_tan))
      return false;
    trig_poly p(circle ? Cos : Cosh);
    gen u = undef;
    if (!p.read(g, u, true, 0, contextptr) || is_undef(u))
      return false;
    gen s = symbolic(circle ? at_sin : at_sinh, u);
    gen c = symbolic(circle ? at_cos : at_cosh, u);
    gen sec = symbolic(circle ? at_sec : at_sech, u);
    gen t = symbolic(circle ? at_tan : at_tanh, u);
    gen r = p.a[2] + p.a[4] / 2;
    if (!is_exactly_zero(p.a[0]))
      r += school_scale(p.a[0], pow(sec, 2, contextptr));
    if (!is_exactly_zero(p.b[0]))
      r += school_scale(p.b[0], t * sec);
    if (!is_exactly_zero(p.a[1]))
      r += school_scale(p.a[1], sec);
    if (!is_exactly_zero(p.b[1]))
      r += school_scale(p.b[1], t);
    if (!is_exactly_zero(p.a[3]))
      r += school_scale(p.a[3], c);
    if (!is_exactly_zero(p.a[4]))
      r += school_scale(p.a[4] / 2,
                        symbolic(circle ? at_cos : at_cosh, ratnormal(2 * u, contextptr)));
    for (int i = 2; i < 5; ++i)
      if (!is_exactly_zero(p.b[i]))
        r += school_scale(p.b[i], s * pow(c, i - 2, contextptr));
    out = r;
    return true;
  }
} // namespace giac
