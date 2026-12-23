// Short exact trigonometric calculations for the real, radian-mode CAS.
#include "giacPCH.h"
#include "hyper.h"

namespace giac {
  // Match exactly one pi multiplied by rational constants. In particular
  // the coefficient is never reduced modulo a turn when forming a ratio.
  bool school_pi_factor(const gen & angle, gen & count) {
    bool negative = angle.is_symb_of_sommet(at_neg);
    const gen & e = negative ? angle._SYMBptr->feuille : angle;
    if (negative)
      count = -count;
    if (e == cst_pi)
      return true;
    if (!e.is_symb_of_sommet(at_prod) || e._SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & v = *e._SYMBptr->feuille._VECTptr;
    if (v.size() > 6)
      return false;
    bool pi = false;
    for (unsigned i = 0; i < v.size(); ++i) {
      const gen & t = v[i];
      if (t == cst_pi && !pi)
        pi = true;
      else if ((t.type == _INT_ && !t.subtype) ||
               (t.type == _FRAC && t._FRACptr->num.type == _INT_ && t._FRACptr->den.type == _INT_))
        count = count * t;
      else if (t.is_symb_of_sommet(at_inv) && t._SYMBptr->feuille.type == _INT_ &&
               t._SYMBptr->feuille.val)
        count = count / t._SYMBptr->feuille;
      else
        return false;
    }
    return pi;
  }

  // The sine/cosine table starts at -pi.
  bool school_turn(const gen & angle, int & index) {
    gen count = 12;
    if (!school_pi_factor(angle, count) || count.type != _INT_)
      return false;
    index = (count.val % 24 + 36) % 24;
    return true;
  }

  // Keep a trigonometric radicand visible to the substitution rules.
  // Normally sqrt(1-sin(x)) is evaluated as a half-angle absolute value
  // before the integrator sees it. Use its exact 1/2 power only in products
  // and quotients; leave ordinary sqrt evaluation outside integration alone.
  gen integral_radicands(const gen & g, GIAC_CONTEXT) {
    if ((!g.is_symb_of_sommet(at_prod) && !g.is_symb_of_sommet(at_division)) ||
        !has_op(g, *at_sqrt) || (!has_op(g, *at_sin) && !has_op(g, *at_cos)) ||
        !angle_radian(contextptr) || complex_mode(contextptr) || complex_variables(contextptr) ||
        approx_mode(contextptr) || step_infolevel(contextptr) || taille(g, 80) >= 80 ||
        has_op(g, *at_program) || has_op(g, *at_sto) || has_op(g, *at_quote))
      return g;
    vecteur roots = lop(g, at_sqrt);
    gen result = g;
    for (unsigned i = 0; i < roots.size(); ++i) {
      const gen & arg = roots[i]._SYMBptr->feuille;
      if (arg.type == _SYMB && (has_op(arg, *at_sin) || has_op(arg, *at_cos)))
        result = quotesubst(result, roots[i], symb_pow(arg, plus_one_half), contextptr);
    }
    return result;
  }

  // Integrate k*tan(u)^n, k*cot(u)^n, k*sec(u)^n or k*csc(u)^n for
  // u=a*x+b. The recurrence lowers n by two each time. In teaching mode
  // retain the first reduction, with its remaining integral unevaluated.
  gen circular_power(const gen & x, const gen & den, const gen & a, const gen & k, int n,
                     bool ratio, gen * working, GIAC_CONTEXT) {
    const gen & u = den._SYMBptr->feuille;
    bool cosine = den.is_symb_of_sommet(at_cos);
    gen t = symbolic(cosine ? at_tan : at_cot, u);
    gen sec = symbolic(cosine ? at_sec : at_csc, u);
    gen weight = k, F = 0;
    int degree = n;
    for (; degree >= 2; degree -= 2) {
      gen term = ratio ? pow(t, degree - 1, contextptr) : pow(sec, degree - 2, contextptr) * t;
      F += school_scale((cosine ? weight : -weight) / (a * (degree - 1)), term);
      weight = ratio ? -weight : weight * (degree - 2) / (degree - 1);
      if (working && degree == n && degree > 2) {
        gen rest =
            school_scale(ratio ? -weight : weight, pow(ratio ? t : sec, degree - 2, contextptr));
        gen integral = symbolic(at_integrate, makesequence(rest, x));
        *working = ratio ? F - integral : F + integral;
      }
    }
    if (degree == 1) {
      gen arg = ratio ? den
                : cosine
                    ? sec + t
                    : gen(symbolic(at_tan, u.type == _IDNT ? u / 2 : ratnormal(u / 2, contextptr)));
      F += school_scale((cosine && ratio ? -weight : weight) / a, symb_ln(symb_abs(arg)));
    } else if (ratio)
      F += school_scale(weight, x);
    return F;
  }
} // namespace giac
