/* -*- mode:C++ ; compile-command: "g++-3.4 -DHAVE_CONFIG_H -I. -I..  -DIN_GIAC -g -c derive.cc" -*- */
#include "giacPCH.h"
#include "cas_bounds.h"
#include "hyper.h"
/*
 *  Copyright (C) 2000,14 B. Parisse, Institut Fourier, 38402 St Martin d'Heres
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program. If not, see <http://www.gnu.org/licenses/>.
 */
using namespace std;
#include <stdexcept>
#include <cmath>
#include "derive.h"
#include "usual.h"
#include "symbolic.h"
#include "unary.h"
#include "poly.h"
#include "sym2poly.h" // for equalposcomp
#include "tex.h"
#include "prog.h"
#include "intg.h"
#include "subst.h"
#include "plot.h"
#include "modpoly.h"
#include "moyal.h"
#include "alg_ext.h"
#include "giacintl.h"
#include "equation_normalize.h"
#include "conditional_eval.h"
#include "logarithmic_span.h"

#ifndef NO_NAMESPACE_GIAC
namespace giac {
#endif // ndef NO_NAMESPACE_GIAC

  gen eval_before_diff(const gen & expr, const gen & variable, GIAC_CONTEXT) {
    identificateur tmp_x_id(" eval_before_diff_x");
    gen tmp_x(tmp_x_id);
    gen res = subst(expr, variable, tmp_x, false,
                    contextptr); // replace variable by a non affected identifier
    gen save_vx_var = vx_var;
    if (variable == vx_var)
      vx_var = tmp_x;
    int m = calc_mode(contextptr);
    calc_mode(0, contextptr);
    res = eval(res, 1,
               contextptr); // eval res (all identifiers except X will be replaced by their values)
    res = eval(res, 1,
               contextptr); // eval res (all identifiers except X will be replaced by their values)
    calc_mode(m, contextptr);
    vx_var = save_vx_var;
    res = subst(res, tmp_x, variable, false, contextptr);
    return res;
  }

  bool depend(const gen & g, const identificateur & i) {
    if (g.type == _IDNT)
      return *g._IDNTptr == i;
    if (g.type == _SYMB)
      return depend(g._SYMBptr->feuille, i);
    if (g.type != _VECT)
      return false;
    const_iterateur it = g._VECTptr->begin(), itend = g._VECTptr->end();
    for (; it != itend; ++it) {
      if (depend(*it, i))
        return true;
    }
    return false;
  }

  static int count_noncst(const gen & g, const identificateur & i) {
    if (g.type != _VECT)
      return depend(g, i) ? 1 : 0;
    int res = 0;
    for (unsigned j = 0; j < g._VECTptr->size(); ++j) {
      if (depend((*g._VECTptr)[j], i))
        ++res;
    }
    return res;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool
  derive_periodic(const gen & g, const identificateur & i, gen & result, GIAC_CONTEXT) {
    const gen *base = &g, *other = 0;
    int power = 1;
    if (g.is_symb_of_sommet(at_pow) || g.is_symb_of_sommet(at_plus)) {
      const gen & f = g._SYMBptr->feuille;
      if (f.type != _VECT || f._VECTptr->size() != 2)
        return false;
      base = &f._VECTptr->front();
      const gen & b = f._VECTptr->back();
      if (g.is_symb_of_sommet(at_plus))
        other = &b;
      else if (b.type == _INT_ && !b.subtype && b.val > 0 && b.val <= 16)
        power = b.val;
      else
        return false;
    }
    bool negative = other && base->is_symb_of_sommet(at_neg);
    if (negative)
      base = &base->_SYMBptr->feuille;
    bool asin_base = base->is_symb_of_sommet(at_asin);
    if (!asin_base && !base->is_symb_of_sommet(at_acos))
      return false;
    const gen & wave = base->_SYMBptr->feuille;
    bool sine = wave.is_symb_of_sommet(at_sin);
    // The angle scale cancels between the inverse and the direct function.
    // Keep the trig nodes in the current unit, including the zero test.
    if ((!sine && !wave.is_symb_of_sommet(at_cos)) || complex_mode(contextptr) ||
        complex_variables(contextptr))
      return false;
    const gen & phase = wave._SYMBptr->feuille;
    unsigned budget = 64;
    equation_polynomial_budget bound;
    if (taille(phase, 33) > 32 || !equation_polynomial_bound(phase, budget, 0, bound) ||
        !is_zero(im(phase, contextptr)))
      return false;
    // On each open chart the principal root is the absolute value
    // of the complementary wave. Its zeros are the only possible folds.
    gen axis = symbolic(sine ? at_cos : at_sin, phase);
    bool positive = (sine == asin_base) != negative;
    gen regular = symbolic(at_sign, axis);
    if (!positive)
      regular = -regular;
    gen zero_test = axis;
    if (other) {
      bool subtract = other->is_symb_of_sommet(at_neg);
      if (subtract)
        other = &other->_SYMBptr->feuille;
      bool asin_other = other->is_symb_of_sommet(at_asin);
      if (!asin_other && !other->is_symb_of_sommet(at_acos))
        return false;
      const gen & second = other->_SYMBptr->feuille;
      bool second_positive = (second.is_symb_of_sommet(at_sin) == asin_other) != subtract;
      if (second == wave) {
        // asin(w)+acos(w)=pi/2 even where the summands have a corner.
        if (positive != second_positive) {
          result = 0;
          return true;
        }
        regular = 2 * regular;
      } else {
        if (second != axis)
          return false;
        // sin(u) and cos(u) never vanish together. Exactly one summand
        // has a corner at a zero of sin(2*u), so cancellation is impossible.
        gen term = symbolic(at_sign, wave);
        regular += second_positive ? term : -term;
        zero_test = symbolic(at_sin, 2 * phase);
      }
    } else if (power > 1) {
      // acos(1)^m has a zero-height fold of order m. At that fold
      // the regular expression already evaluates to zero.
      regular = power * pow(*base, power - 1, contextptr) * regular;
    }
    gen slope = derive(phase, i, contextptr);
    if (is_zero(slope)) {
      result = 0;
      return true;
    }
    gen contact = !asin_base && power > 1 ? symb_equal(wave, -1) : symb_equal(zero_test, 0);
    result = symb_when(contact, undef, slope * regular);
    // A stationary polynomial phase varies by o(h). Both folded
    // functions are Lipschitz, so the composition then has slope zero.
    if (!equation_rational(slope))
      result = symb_when(symb_equal(slope, 0), 0, result);
    return true;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool
  derive_real_composition(const symbolic & s, const identificateur & i, gen & result,
                          GIAC_CONTEXT) {
    // The principal asin chart equals 2*atan(t) on |t|<=1.
    // For t=c*sin/cos(real polynomial), cancel the endpoint 0/0
    // analytically before applying the ordinary chain rule.
    if (s.sommet == at_asin && angle_radian(contextptr) && !complex_mode(contextptr) &&
        !complex_variables(contextptr) && taille(s.feuille, 65) <= 64) {
      vecteur waves = mergevecteur(lop(s.feuille, at_sin), lop(s.feuille, at_cos));
      if (waves.size() == 1) {
        gen wave = waves[0], phase = wave._SYMBptr->feuille;
        unsigned budget = 64;
        equation_polynomial_budget bound;
        if (equation_polynomial_bound(phase, budget, 0, bound) && is_zero(im(phase, contextptr))) {
          gen nd = fxnd(s.feuille), n1, n0, d2, d1, d0;
          if (nd.type == _VECT && nd._VECTptr->size() == 2 &&
              is_linear_wrt(nd[0], wave, n1, n0, contextptr) && is_zero(n0) &&
              is_quadratic_wrt(nd[1], wave, d2, d1, d0, contextptr) && is_zero(d1) &&
              equation_rational(n1) && equation_rational(d0) && !is_zero(d0)) {
            gen c = ratnormal(n1 / (2 * d0), contextptr), c2 = c * c;
            if (is_zero(ratnormal(d2 - d0 * c2, contextptr)) &&
                (is_zero(1 - c2) || is_strictly_positive(1 - c2, contextptr))) {
              result = 2 * c * derive(wave, i, contextptr) / (1 + c2 * wave * wave);
              return true;
            }
          }
        }
      }
    }
    // Split a bounded real odd root into real root powers. Keep a
    // nonmultiple exponent together: root(v)^4 differentiates regularly at
    // v=0, whereas v*root(v) first creates a spurious zero denominator.
    if ((s.sommet == at_surd || s.sommet == at_NTHROOT) && s.feuille.type == _VECT &&
        s.feuille._VECTptr->size() == 2) {
      bool nth = s.sommet == at_NTHROOT;
      gen u = s.feuille[nth ? 1 : 0], n = s.feuille[nth ? 0 : 1];
      if (n.type == _INT_ && n.val >= 3 && n.val <= 9 && n.val % 2 && taille(u, 65) <= 64 &&
          !has_i(u) && !complex_mode(contextptr) && !complex_variables(contextptr) &&
          (u.is_symb_of_sommet(at_prod) || u.is_symb_of_sommet(at_pow))) {
        vecteur variables = lvar(u);
        if (variables.size() == 1 && variables[0] == gen(i)) {
          vecteur factors =
              u.is_symb_of_sommet(at_prod) ? *u._SYMBptr->feuille._VECTptr : makevecteur(u);
          gen product = 1;
          bool changed = false;
          for (unsigned j = 0; j < factors.size(); ++j) {
            gen base = factors[j];
            int m = 1;
            if (base.is_symb_of_sommet(at_pow) && base._SYMBptr->feuille.type == _VECT &&
                base._SYMBptr->feuille._VECTptr->size() == 2 &&
                base._SYMBptr->feuille[1].type == _INT_ && base._SYMBptr->feuille[1].val > 0 &&
                base._SYMBptr->feuille[1].val <= 32) {
              m = base._SYMBptr->feuille[1].val;
              base = gen(base._SYMBptr->feuille[0]);
            }
            changed = changed || m >= n.val;
            product = product * (m % n.val ? pow(symbolic(at_NTHROOT, makesequence(n, base)), m)
                                           : pow(base, m / n.val));
          }
          if (changed) {
            result = derive(product, i, contextptr);
            return true;
          }
        }
      }
    }
    if (s.sommet == at_prod && taille(s.feuille, 97) <= 96 &&
        (has_op(s.feuille, *at_surd) || has_op(s.feuille, *at_NTHROOT))) {
      gen f(s), coefficient = equation_numeric_factor(f);
      if (f.is_symb_of_sommet(at_prod) && f._SYMBptr->feuille.type == _VECT &&
          f._SYMBptr->feuille._VECTptr->size() == 2) {
        const vecteur & v = *f._SYMBptr->feuille._VECTptr;
        gen numerator = v[0], den = v[1], p = 1;
        if (numerator.is_symb_of_sommet(at_inv))
          std::swap(numerator, den);
        if (den.is_symb_of_sommet(at_inv)) {
          den = gen(den._SYMBptr->feuille);
          if (den.is_symb_of_sommet(at_pow) && den._SYMBptr->feuille.type == _VECT &&
              den._SYMBptr->feuille._VECTptr->size() == 2 &&
              den._SYMBptr->feuille[1].type == _INT_ && den._SYMBptr->feuille[1].val > 0) {
            p = den._SYMBptr->feuille[1];
            den = gen(den._SYMBptr->feuille[0]);
          }
        } else if (den.is_symb_of_sommet(at_pow) && den._SYMBptr->feuille.type == _VECT &&
                   den._SYMBptr->feuille._VECTptr->size() == 2 &&
                   den._SYMBptr->feuille[1].type == _INT_ && den._SYMBptr->feuille[1].val < 0) {
          p = -den._SYMBptr->feuille[1];
          den = gen(den._SYMBptr->feuille[0]);
        } else
          return false;
        if (numerator.is_symb_of_sommet(at_pow) && numerator._SYMBptr->feuille.type == _VECT &&
            numerator._SYMBptr->feuille._VECTptr->size() == 2 && p.type == _INT_ && p.val <= 8) {
          gen root = numerator._SYMBptr->feuille[0], m = numerator._SYMBptr->feuille[1];
          if ((root.is_symb_of_sommet(at_surd) || root.is_symb_of_sommet(at_NTHROOT)) &&
              root._SYMBptr->feuille.type == _VECT &&
              root._SYMBptr->feuille._VECTptr->size() == 2 && m.type == _INT_ && m.val <= 32) {
            const gen & rf = root._SYMBptr->feuille;
            bool nth = root.is_symb_of_sommet(at_NTHROOT);
            gen u = rf[nth ? 1 : 0], n = rf[nth ? 0 : 1], a, b;
            if (n.type == _INT_ && n.val >= 3 && n.val <= 9 && n.val % 2 && m.val >= n.val &&
                taille(u, 33) <= 32 && !has_i(u)) {
              vecteur variables = lvar(u);
              if (variables.size() != 1 || variables[0] != gen(i))
                return false;
              vecteur powers = lop(u, at_pow);
              for (unsigned j = 0; j < powers.size(); ++j) {
                const gen & v = powers[j]._SYMBptr->feuille;
                if (v.type != _VECT || v._VECTptr->size() != 2 || v[1].type != _INT_ ||
                    v[1].val < -8 || v[1].val > 8)
                  return false;
              }
              gen nd = fxnd(u);
              unsigned budget = 64;
              equation_polynomial_budget nb, db;
              if (nd.type != _VECT || nd._VECTptr->size() != 2 ||
                  !equation_polynomial_bound(nd[0], budget, 0, nb) ||
                  !equation_polynomial_bound(nd[1], budget, 0, db))
                return false;
              a = ratnormal(derive(u, i, contextptr), contextptr);
              for (int k = 1; k <= 8; ++k) {
                gen power = pow(root, k), A, B;
                if (!is_linear_wrt(den, power, B, A, contextptr) || !equation_rational(A) ||
                    !equation_rational(B) || is_zero(A))
                  continue;
                // u_root^m/(A+B*u_root^k)^p: cancel u_root^(n-1)
                // analytically before the quotient rule creates 0/0.
                result = coefficient * a * pow(root, m - n, contextptr) *
                         (m * A + (m - gen(k) * p) * B * power) / (n * pow(den, p + 1, contextptr));
                return true;
              }
            }
          }
        }
      }
    }
    if ((s.sommet == at_acos || s.sommet == at_asin) && angle_radian(contextptr) &&
        taille(s.feuille, 65) <= 64 && is_zero(im(s.feuille, contextptr))) {
      vecteur powers = lop(s.feuille, at_pow);
      for (unsigned j = 0; j < powers.size(); ++j) {
        const gen & p = powers[j]._SYMBptr->feuille;
        if (p.type != _VECT || p._VECTptr->size() != 2 || p[1].type != _INT_ || p[1].val < 4 ||
            p[1].val > 16 || p[1].val % 2)
          continue;
        gen a, b;
        if (!is_linear_wrt(s.feuille, powers[j], a, b, contextptr) || !equation_rational(a) ||
            (b != 1 && b != -1) || !is_strictly_positive(-a * b, contextptr))
          continue;
        unsigned budget = 64;
        equation_polynomial_budget bound;
        if (!equation_polynomial_bound(p[0], budget, 0, bound))
          continue;
        gen c = -a * b, v = p[0];
        int m = p[1].val / 2;
        // acos(1-c*v^(2m)): x*|x|^(m-2) keeps the sign and
        // the finite derivative at a zero of v, without a 0/0 quotient.
        gen answer = b * p[1] * sqrt(c, contextptr) * v * pow(symbolic(at_abs, v), m - 2) *
                     derive(v, i, contextptr) / sqrt(2 - c * powers[j], contextptr);
        result = s.sommet == at_acos ? answer : -answer;
        return true;
      }
    }
    if (s.sommet == at_pow && s.feuille.type == _VECT && s.feuille._VECTptr->size() == 2) {
      gen base = s.feuille[0], exponent = s.feuille[1];
      if ((base.is_symb_of_sommet(at_surd) || base.is_symb_of_sommet(at_NTHROOT)) &&
          base._SYMBptr->feuille.type == _VECT && exponent.type == _INT_ && exponent.val <= 64) {
        vecteur root = *base._SYMBptr->feuille._VECTptr;
        if (base.is_symb_of_sommet(at_NTHROOT) && root.size() == 2)
          std::swap(root[0], root[1]);
        if (root.size() == 2 && root[1].type == _INT_ && root[1].val >= 3 && root[1].val <= 31 &&
            root[1].val % 2 && exponent.val >= root[1].val && taille(root[0], 65) <= 64 &&
            is_zero(im(root[0], contextptr))) {
          // The composite real root power is differentiable at zero when
          // m>=n. Cancel the root powers before computing root' = root/(n*u).
          result = exponent / root[1] * pow(base, exponent - root[1], contextptr) *
                   derive(root[0], i, contextptr);
          return true;
        }
      }
    }
    return false;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_piecewise_regular(const gen & g, const gen & x, const gen & point, gen & value,
                                       unsigned & budget, unsigned depth, GIAC_CONTEXT) {
    if (!budget || depth > 8)
      return false;
    --budget;
    if (g == x) {
      value = point;
      return true;
    }
    if (g.type == _IDNT && !is_inf(g) && !is_undef(g) && is_assumed_real(g, contextptr)) {
      value = g;
      return true;
    }
    equation_polynomial_budget bound;
    if (equation_rational_budget(g, bound)) {
      value = g;
      return true;
    }
    if (g.type != _SYMB)
      return false;
    const unary_function_ptr & op = g._SYMBptr->sommet;
    const gen & f = g._SYMBptr->feuille;
    gen a, b;
    if (f.type != _VECT) {
      if (!derive_piecewise_regular(f, x, point, a, budget, depth + 1, contextptr))
        return false;
      if (op == at_neg) {
        value = -a;
        return true;
      }
      if (op == at_inv && equation_rational(a) && !is_zero(a)) {
        value = gen(1) / a;
        return true;
      }
      if (equation_rational(a) &&
          (op == at_exp ||
           (angle_radian(contextptr) && (op == at_sin || op == at_cos || op == at_atan)) ||
           ((op == at_sqrt || op == at_ln) && is_strictly_positive(a, contextptr)))) {
        value = op == at_sqrt
                    ? sqrt(a, contextptr)
                    : (op == at_ln ? ln(a, contextptr)
                                   : (op == at_exp ? exp(a, contextptr) : op(a, contextptr)));
        return true;
      }
      return false;
    }
    const vecteur & v = *f._VECTptr;
    if (v.empty() || v.size() > 8)
      return false;
    if (op == at_plus || op == at_prod) {
      value = op == at_prod ? 1 : 0;
      for (unsigned j = 0; j < v.size(); ++j) {
        if (!derive_piecewise_regular(v[j], x, point, a, budget, depth + 1, contextptr))
          return false;
        value = op == at_prod ? value * a : value + a;
      }
      return true;
    }
    if (v.size() != 2 ||
        !derive_piecewise_regular(v[0], x, point, a, budget, depth + 1, contextptr))
      return false;
    if (op == at_pow) {
      if (v[1].type != _INT_ || v[1].val < -8 || v[1].val > 8)
        return false;
      if (v[1].val < 0 && (!equation_rational(a) || is_zero(a)))
        return false;
      value = pow(a, v[1], contextptr);
      return true;
    }
    if (op == at_division &&
        derive_piecewise_regular(v[1], x, point, b, budget, depth + 1, contextptr) &&
        equation_rational(b) && !is_zero(b)) {
      value = a / b;
      return true;
    }
    return false;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_root_product(const gen & g, const identificateur & i, gen & result,
                                  GIAC_CONTEXT) {
    if (!g.is_symb_of_sommet(at_prod) || g._SYMBptr->feuille.type != _VECT || taille(g, 97) > 96 ||
        complex_mode(contextptr) || complex_variables(contextptr))
      return false;
    // Only a direct factor can match C*root(Q); nested root enumeration
    // repeatedly scanned the same tree and deepened heuristic derivatives.
    const vecteur & roots = *g._SYMBptr->feuille._VECTptr;
    gen x(i);
    for (unsigned j = 0; j < roots.size(); ++j) {
      const gen & root = roots[j];
      if (root.type != _SYMB ||
          !(root.is_symb_of_sommet(at_abs) || root.is_symb_of_sommet(at_sqrt) ||
            root.is_symb_of_sommet(at_pow) || root.is_symb_of_sommet(at_surd) ||
            root.is_symb_of_sommet(at_NTHROOT)))
        continue;
      const gen & f = root._SYMBptr->feuille;
      gen Q, n = 2;
      bool absolute = root.is_symb_of_sommet(at_abs);
      if (absolute) {
        Q = f;
        n = 1;
      } else if (root.is_symb_of_sommet(at_sqrt))
        Q = f;
      else if (f.type == _VECT && f._VECTptr->size() == 2) {
        if (root.is_symb_of_sommet(at_pow)) {
          if (f[1] != gen(1) / 2)
            continue;
          Q = f[0];
        } else {
          bool nth = root.is_symb_of_sommet(at_NTHROOT);
          Q = f[nth ? 1 : 0];
          n = f[nth ? 0 : 1];
        }
      } else
        continue;
      if (n.type != _INT_ || n.val < 1 || n.val > 9 || (n.val != 2 && n.val % 2 == 0))
        continue;
      unsigned budget = 128;
      equation_polynomial_budget bound;
      // This helper is entered only for a product. Extract its exact root
      // factor structurally: asking is_linear_wrt(g,root) differentiates
      // again and can recursively re-enter root analysis on other radicals.
      if (!g.is_symb_of_sommet(at_prod) || g._SYMBptr->feuille.type != _VECT)
        continue;
      const vecteur & factors = *g._SYMBptr->feuille._VECTptr;
      gen C = 1;
      unsigned copies = 0;
      bool independent = true;
      for (unsigned k = 0; k < factors.size(); ++k) {
        if (factors[k] == root)
          ++copies;
        else {
          if (contains(factors[k], root)) {
            independent = false;
            break;
          }
          C = C * factors[k];
        }
      }
      if (copies != 1 || !independent || has_i(C) || taille(C, 49) > 48)
        continue;
      if (absolute && angle_radian(contextptr) &&
          (Q.is_symb_of_sommet(at_sin) || Q.is_symb_of_sommet(at_cos))) {
        gen a, b;
        if (!is_linear_wrt(Q._SYMBptr->feuille, x, a, b, contextptr) || !equation_rational(a) ||
            is_zero(a) || !equation_rational(b))
          continue;
        // Polynomial amplitudes and log of a strictly positive quadratic
        // are analytic globally. At every simple trig zero, C*|Q| has
        // derivative zero exactly when C vanishes; otherwise it is a cusp.
        gen amplitude = C;
        equation_numeric_factor(amplitude);
        if (amplitude.is_symb_of_sommet(at_sin) || amplitude.is_symb_of_sommet(at_cos) ||
            amplitude.is_symb_of_sommet(at_exp))
          amplitude = gen(amplitude._SYMBptr->feuille);
        bool analytic = equation_polynomial_bound(amplitude, budget, 0, bound);
        if (!analytic && C.is_symb_of_sommet(at_ln)) {
          const gen & P = C._SYMBptr->feuille;
          budget = 128;
          gen A, B, D;
          if (equation_polynomial_bound(P, budget, 0, bound) && bound.degree == 2 &&
              is_linear_wrt(derive(P, i, contextptr), x, A, B, contextptr) &&
              equation_rational(A) && equation_rational(B)) {
            D = ratnormal(subst(P, x, 0, false, contextptr), contextptr);
            analytic = equation_rational(D) && is_strictly_positive(A, contextptr) &&
                       is_strictly_positive(2 * A * D - B * B, contextptr);
          }
        }
        vecteur variables = lvar(C.is_symb_of_sommet(at_ln) ? C._SYMBptr->feuille : amplitude);
        if (!analytic || (variables.size() && (variables.size() != 1 || variables[0] != x)))
          continue;
        result = symbolic(at_when,
                          makesequence(symb_equal(Q, 0),
                                       symbolic(at_when, makesequence(symb_equal(C, 0), 0, undef)),
                                       derive(C, i, contextptr) * root +
                                           C * symbolic(at_sign, Q) * derive(Q, i, contextptr)));
        return true;
      }
      if (!equation_polynomial_bound(Q, budget, 0, bound) || bound.degree > 2 || !bound.degree)
        continue;
      vecteur variables = lvar(Q);
      if (variables.size() != 1 || variables[0] != x)
        continue;
      gen dQ = derive(Q, i, contextptr), a, b, c;
      vecteur points;
      if (is_linear_wrt(Q, x, a, b, contextptr) && equation_rational(a) && equation_rational(b) &&
          !is_zero(a))
        points.push_back(-b / a);
      else {
        if (!is_linear_wrt(dQ, x, a, b, contextptr) || !equation_rational(a) ||
            !equation_rational(b) || is_zero(a))
          continue;
        a = a / 2;
        c = ratnormal(subst(Q, x, 0, false, contextptr), contextptr);
        if (!equation_rational(c))
          continue;
        gen discriminant = b * b - 4 * a * c;
        if (!is_zero(discriminant) && !is_strictly_positive(discriminant, contextptr))
          continue;
        if (is_zero(discriminant) && n == 2 && !is_strictly_positive(a, contextptr))
          continue;
        gen d = sqrt(discriminant, contextptr);
        if (!equation_rational(d))
          continue;
        points.push_back((-b + d) / (2 * a));
        if (!is_zero(d))
          points.push_back((-b - d) / (2 * a));
      }
      gen dC = derive(C, i, contextptr),
          answer = dC * root + (absolute ? C * symbolic(at_sign, Q) * dQ
                                         : C * dQ / (n * pow(root, n - 1, contextptr)));
      bool changed = false;
      for (unsigned k = 0; k < points.size(); ++k) {
        gen value, slope;
        budget = 192;
        if (!derive_piecewise_regular(C, x, points[k], value, budget, 0, contextptr) ||
            !derive_piecewise_regular(dC, x, points[k], slope, budget, 0, contextptr))
          continue;
        bool zero =
            is_zero(value) || (absolute && is_zero(subst(dQ, x, points[k], false, contextptr)));
        if (!zero && !is_strictly_positive(value, contextptr) &&
            !is_strictly_positive(-value, contextptr))
          continue;
        // Analytic C with C(p)=0 gives C*root(Q)=o(x-p). Otherwise a
        // simple/quadratic real root zero remains a cusp (or a sqrt endpoint).
        answer = symbolic(at_when,
                          makesequence(symb_equal(x, points[k]), zero ? gen(0) : undef, answer));
        changed = true;
      }
      if (changed) {
        result = answer;
        return true;
      }
    }
    return false;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static int derive_piecewise_oscillation(const gen & g, const gen & x, const gen & point,
                                          gen & value, gen & slope, GIAC_CONTEXT) {
    if (taille(g, 65) > 64 || (!has_op(g, *at_sin) && !has_op(g, *at_cos)) ||
        !angle_radian(contextptr))
      return 0;
    vecteur waves = mergevecteur(lop(g, at_sin), lop(g, at_cos));
    if (waves.size() != 1)
      return 0;
    gen phase = eval_before_diff(waves[0]._SYMBptr->feuille, x, contextptr);
    if (taille(phase, 33) > 32)
      return 0;
    vecteur variables = lvar(phase), powers = lop(phase, at_pow);
    if (variables.size() != 1 || variables[0] != x)
      return 0;
    for (unsigned j = 0; j < powers.size(); ++j) {
      const gen & f = powers[j]._SYMBptr->feuille;
      if (f.type != _VECT || f._VECTptr->size() != 2 || f[1].type != _INT_ || f[1].val < -8 ||
          f[1].val > 8)
        return 0;
    }
    gen nd = fxnd(phase), a, b, C, L, cv, cd;
    unsigned budget = 192;
    equation_polynomial_budget nb, db;
    if (nd.type != _VECT || nd._VECTptr->size() != 2 ||
        !equation_polynomial_bound(nd[0], budget, 0, nb) ||
        !equation_polynomial_bound(nd[1], budget, 0, db) ||
        !derive_piecewise_regular(nd[0], x, point, a, budget, 0, contextptr) ||
        !derive_piecewise_regular(nd[1], x, point, b, budget, 0, contextptr) ||
        !equation_rational(a) || is_zero(a) || !is_zero(b) ||
        !is_linear_wrt(g, waves[0], C, L, contextptr) ||
        !derive_piecewise_regular(C, x, point, cv, budget, 0, contextptr) ||
        !derive_piecewise_regular(derive(C, x, contextptr), x, point, cd, budget, 0, contextptr) ||
        !derive_piecewise_regular(L, x, point, value, budget, 0, contextptr) ||
        !derive_piecewise_regular(derive(L, x, contextptr), x, point, slope, budget, 0,
                                  contextptr) ||
        !equation_rational(cv) || !equation_rational(cd))
      return 0;
    // Nonzero amplitude is discontinuous; a simple amplitude zero gives
    // an oscillating original difference quotient. A double zero is O(h²)
    // and contributes derivative zero despite its branch derivative limit.
    return is_zero(cv) && is_zero(cd) ? 1 : -1;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static gen derive_piecewise_joints(const vecteur & original, const vecteur & derivatives,
                                     const gen & x, gen result, GIAC_CONTEXT) {
    if (original.size() < 3 || original.size() > 9 || original.size() % 2 == 0)
      return result;
    vecteur points;
    for (unsigned j = 0; j < original.size() / 2; ++j) {
      const gen & condition = original[2 * j];
      if (condition.type != _SYMB || condition._SYMBptr->feuille.type != _VECT ||
          condition._SYMBptr->feuille._VECTptr->size() != 2)
        return result;
      const gen & f = condition._SYMBptr->feuille;
      const unary_function_ptr & op = condition._SYMBptr->sommet;
      gen point;
      if ((op == at_inferieur_strict || op == at_inferieur_egal || op == at_equal ||
           op == at_same) &&
          f[0] == x)
        point = f[1];
      else if ((op == at_superieur_strict || op == at_superieur_egal || op == at_equal ||
                op == at_same) &&
               f[1] == x)
        point = f[0];
      else
        return result;
      if (!equation_rational(point) || (!points.empty() && !is_zero(point - points.back()) &&
                                        !is_strictly_positive(point - points.back(), contextptr)))
        return result;
      if (points.empty() || point != points.back())
        points.push_back(point);
    }
    for (unsigned j = 0; j < points.size(); ++j) {
      unsigned selected[3] = {unsigned(original.size() - 1), unsigned(original.size() - 1),
                              unsigned(original.size() - 1)};
      for (unsigned side = 0; side < 3; ++side) {
        for (unsigned k = 0; k < original.size() / 2; ++k) {
          const gen &condition = original[2 * k], &f = condition._SYMBptr->feuille;
          const unary_function_ptr & op = condition._SYMBptr->sommet;
          gen delta = points[j] - (f[0] == x ? f[1] : f[0]);
          bool equality = op == at_equal || op == at_same;
          bool accepts = is_zero(delta)
                             ? (equality ? side == 2
                                         : (side == 0 || (side == 2 && (op == at_inferieur_egal ||
                                                                        op == at_superieur_egal))))
                             : (!equality && is_strictly_positive(-delta, contextptr));
          if (accepts) {
            selected[side] = 2 * k + 1;
            break;
          }
        }
      }
      gen actual, left_value, right_value;
      unsigned point_budget = 192;
      if (derive_piecewise_regular(original[selected[2]], x, points[j], actual, point_budget, 0,
                                   contextptr) &&
          derive_piecewise_regular(original[selected[0]], x, points[j], left_value, point_budget, 0,
                                   contextptr) &&
          derive_piecewise_regular(original[selected[1]], x, points[j], right_value, point_budget,
                                   0, contextptr)) {
        gen dl = ratnormal(actual - left_value, contextptr),
            dr = ratnormal(actual - right_value, contextptr);
        if ((equation_rational(dl) && !is_zero(dl)) || (equation_rational(dr) && !is_zero(dr))) {
          result = symbolic(at_when, makesequence(symb_equal(x, points[j]), undef, result));
          continue;
        }
      }
      gen boundary_value[2], boundary_slope[2];
      int oscillation[2];
      for (unsigned side = 0; side < 2; ++side)
        oscillation[side] =
            derive_piecewise_oscillation(original[selected[side]], x, points[j],
                                         boundary_value[side], boundary_slope[side], contextptr);
      if (oscillation[0] < 0 || oscillation[1] < 0) {
        result = symbolic(at_when, makesequence(symb_equal(x, points[j]), undef, result));
        continue;
      }
      if (oscillation[0] > 0 || oscillation[1] > 0) {
        unsigned owner = selected[2] == selected[0] ? 0 : 1;
        // A vanishing amplitude has a continuous extension, but the raw
        // reciprocal phase is still undefined if this branch owns equality.
        if (selected[2] == selected[owner] && oscillation[owner] > 0) {
          result = symbolic(at_when, makesequence(symb_equal(x, points[j]), undef, result));
          continue;
        }
        bool known = true;
        unsigned budget = 192;
        for (unsigned side = 0; side < 2; ++side)
          if (!oscillation[side]) {
            unsigned index = selected[side];
            if (!derive_piecewise_regular(original[index], x, points[j], boundary_value[side],
                                          budget, 0, contextptr) ||
                !derive_piecewise_regular(derivatives[index], x, points[j], boundary_slope[side],
                                          budget, 0, contextptr))
              known = false;
          }
        gen actual;
        unsigned actual_budget = 64;
        if (known &&
            derive_piecewise_regular(original[selected[2]], x, points[j], actual, actual_budget, 0,
                                     contextptr) &&
            equation_rational(actual) && equation_rational(boundary_value[0]) &&
            equation_rational(boundary_value[1]) && equation_rational(boundary_slope[0]) &&
            equation_rational(boundary_slope[1])) {
          gen answer = actual == boundary_value[0] && actual == boundary_value[1] &&
                               boundary_slope[0] == boundary_slope[1]
                           ? boundary_slope[0]
                           : undef;
          if (answer != derivatives[selected[2]])
            result = symbolic(at_when, makesequence(symb_equal(x, points[j]), answer, result));
        }
        continue;
      }
      // A nonzero constant times sqrt(Q) at a simple zero of a real
      // polynomial Q has no finite one-sided derivative. Inspect only this
      // proved case; a vanishing multiplier must use the general fallback.
      bool singular = false;
      for (unsigned side = 0; side < 2 && !singular; ++side) {
        const gen & branch = original[selected[side]];
        if (taille(branch, 65) > 64)
          continue;
        vecteur roots = lop(branch, at_sqrt);
        for (unsigned k = 0; k < roots.size(); ++k) {
          gen Q = roots[k]._SYMBptr->feuille, C, L, value, slope;
          unsigned budget = 128;
          equation_polynomial_budget bound;
          if (!equation_polynomial_bound(Q, budget, 0, bound) ||
              !is_linear_wrt(branch, roots[k], C, L, contextptr) || !equation_rational(C) ||
              is_zero(C) ||
              !derive_piecewise_regular(L, x, points[j], value, budget, 0, contextptr) ||
              !derive_piecewise_regular(Q, x, points[j], value, budget, 0, contextptr) ||
              !is_zero(value) ||
              !derive_piecewise_regular(derive(Q, x, contextptr), x, points[j], slope, budget, 0,
                                        contextptr) ||
              !equation_rational(slope) || is_zero(slope))
            continue;
          singular = true;
          break;
        }
      }
      if (singular) {
        result = symbolic(at_when, makesequence(symb_equal(x, points[j]), undef, result));
        continue;
      }
      gen left, right, dl, dr;
      unsigned budget = 192;
      if (!derive_piecewise_regular(original[selected[0]], x, points[j], left, budget, 0,
                                    contextptr) ||
          !derive_piecewise_regular(original[selected[1]], x, points[j], right, budget, 0,
                                    contextptr) ||
          !derive_piecewise_regular(derivatives[selected[0]], x, points[j], dl, budget, 0,
                                    contextptr) ||
          !derive_piecewise_regular(derivatives[selected[1]], x, points[j], dr, budget, 0,
                                    contextptr))
        continue;
      gen value_difference = ratnormal(left - right, contextptr),
          slope_difference = ratnormal(dl - dr, contextptr);
      if (is_exactly_zero(value_difference) && !equation_rational(slope_difference) &&
          (selected[2] == selected[0] || selected[2] == selected[1])) {
        // Both branches are regular here and meet continuously. A free
        // parameter can still make their one-sided slopes disagree.
        gen contact = symb_when(symb_equal(dl, dr), dr, undef);
        result = symb_when(symb_equal(x, points[j]), contact, result);
      } else if (equation_rational(value_difference) && equation_rational(slope_difference)) {
        if (!is_zero(value_difference) || !is_zero(slope_difference))
          result = symbolic(at_when, makesequence(symb_equal(x, points[j]), undef, result));
        else if (selected[2] != selected[0] && selected[2] != selected[1]) {
          unsigned budget = 64;
          gen value;
          if (derive_piecewise_regular(original[selected[2]], x, points[j], value, budget, 0,
                                       contextptr) &&
              is_zero(ratnormal(value - left, contextptr)))
            result = symbolic(at_when, makesequence(symb_equal(x, points[j]), dl, result));
        }
      }
    }
    return result;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static gen derive_guarded_sum(gen a, gen b) {
    vecteur guards;
    for (unsigned side = 0; side < 2; ++side) {
      gen & v = side ? b : a;
      while (v.is_symb_of_sommet(at_when) && guards.size() < 8) {
        const gen & f = v._SYMBptr->feuille;
        if (f.type != _VECT || f._VECTptr->size() != 3 || !is_undef(f[1]))
          break;
        guards.push_back(f[0]);
        v = gen(f[2]);
      }
    }
    // Keep undefined derivative domains lazy around the entire sum: an
    // eager other summand may otherwise turn undef + a pole into infinity.
    gen result = a + b;
    for (unsigned j = guards.size(); j; --j)
      result = symbolic(at_when, makesequence(guards[j - 1], undef, result));
    return result;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_nonnegative_polynomial(const gen & g, const gen & t, unsigned & budget,
                                            unsigned depth) {
    if (!budget || depth > 12)
      return false;
    --budget;
    if (g == t)
      return true;
    if (equation_rational(g))
      return is_zero(g) || is_strictly_positive(g, context0);
    if (g.type != _SYMB || g._SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & v = *g._SYMBptr->feuille._VECTptr;
    if (g.is_symb_of_sommet(at_pow))
      return v.size() == 2 && v[1].type == _INT_ && v[1].val >= 0 && v[1].val <= 16 &&
             derive_nonnegative_polynomial(v[0], t, budget, depth + 1);
    if (!g.is_symb_of_sommet(at_plus) && !g.is_symb_of_sommet(at_prod))
      return false;
    for (unsigned j = 0; j < v.size(); ++j)
      if (!derive_nonnegative_polynomial(v[j], t, budget, depth + 1))
        return false;
    return true;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_abs_analytic(const gen & g, const gen & t, unsigned & budget, unsigned depth,
                                  GIAC_CONTEXT) {
    if (!budget || depth > 12)
      return false;
    --budget;
    if (g == t || equation_rational(g))
      return true;
    if (g.type != _SYMB)
      return false;
    const gen & f = g._SYMBptr->feuille;
    gen positive;
    if (g.is_symb_of_sommet(at_inv) || g.is_symb_of_sommet(at_ln))
      positive = f;
    else if (g.is_symb_of_sommet(at_pow) && f.type == _VECT && f._VECTptr->size() == 2 &&
             f[1].type == _INT_ && f[1].val >= -16 && f[1].val <= 16) {
      if (f[1].val < 0)
        positive = f[0];
      else
        return derive_abs_analytic(f[0], t, budget, depth + 1, contextptr);
    } else if (g.is_symb_of_sommet(at_division) && f.type == _VECT && f._VECTptr->size() == 2) {
      if (!derive_abs_analytic(f[0], t, budget, depth + 1, contextptr))
        return false;
      positive = f[1];
    } else if (g.is_symb_of_sommet(at_neg) || g.is_symb_of_sommet(at_exp))
      return derive_abs_analytic(f, t, budget, depth + 1, contextptr);
    else if ((g.is_symb_of_sommet(at_plus) || g.is_symb_of_sommet(at_prod)) && f.type == _VECT) {
      for (unsigned j = 0; j < f._VECTptr->size(); ++j)
        if (!derive_abs_analytic(f[j], t, budget, depth + 1, contextptr))
          return false;
      return true;
    } else
      return false;
    // Nonnegative polynomial coefficients and a strictly positive constant
    // prove every denominator/log argument positive for all t>=0.
    if (!derive_nonnegative_polynomial(positive, t, budget, depth + 1))
      return false;
    gen value = eval(subst(positive, t, 0, false, contextptr), 1, contextptr);
    return equation_rational(value) && is_strictly_positive(value, contextptr);
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_abs_composition(const gen & g, const identificateur & i, gen & result,
                                     GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr) || taille(g, 97) > 96 ||
        !has_op(g, *at_abs))
      return false;
    vecteur roots = lop(g, at_abs);
    if (roots.size() != 1)
      return false;
    const gen &root = roots[0], &Q = root._SYMBptr->feuille;
    gen x(i);
    unsigned budget = 96;
    equation_polynomial_budget bound;
    if (!equation_polynomial_bound(Q, budget, 0, bound) || !bound.degree || bound.degree > 8)
      return false;
    vecteur variables = lvar(Q);
    if (variables.size() != 1 || variables[0] != x)
      return false;
    gen t(identificateur(" abs_contact_t"));
    if (contains(g, t) || eval(t, 1, contextptr) != t)
      return false;
    gen H = quotesubst(g, root, t, contextptr);
    // Evaluation may already have changed |Q|^(2m) into Q^(2m).
    // Recover only this proved even-power identity before checking whether
    // all variable dependence really passes through the one absolute value.
    vecteur powers = lop(H, at_pow);
    for (unsigned j = 0; j < powers.size(); ++j) {
      const gen & p = powers[j]._SYMBptr->feuille;
      if (p.type == _VECT && p._VECTptr->size() == 2 && p[0] == Q && p[1].type == _INT_ &&
          p[1].val > 0 && p[1].val <= 16 && p[1].val % 2 == 0)
        H = quotesubst(H, powers[j], pow(t, p[1], contextptr), contextptr);
    }
    if (contains(H, x))
      return false;
    budget = 128;
    if (!derive_abs_analytic(H, t, budget, 0, contextptr))
      return false;
    // Analyticity already proves every denominator is nonzero at zero.
    // Evaluate the slope directly; common-denominator normalization here
    // expands sums of independent rational terms without aiding the proof.
    gen dH = derive(H, *t._IDNTptr, contextptr);
    gen slope = eval(subst(dH, t, 0, false, contextptr), 1, contextptr);
    bool flat = is_zero(slope);
    if (!flat && !is_strictly_positive(slope, contextptr) &&
        !is_strictly_positive(-slope, contextptr))
      return false;
    gen dQ = derive(Q, i, contextptr);
    result = quotesubst(dH, t, root, contextptr) * symbolic(at_sign, Q) * dQ;
    // H is analytic on [0,infinity). H'(0)=0 implies H(|Q|)-H(0)
    // =O(Q²), hence every polynomial zero is differentiable. Otherwise a
    // stationary Q zero still has derivative zero; simple zeros are cusps.
    if (!flat) {
      gen contact = equation_rational(dQ)
                        ? (is_zero(dQ) ? gen(0) : undef)
                        : gen(symbolic(at_when, makesequence(symb_equal(dQ, 0), 0, undef)));
      result = symbolic(at_when, makesequence(symb_equal(Q, 0), contact, result));
    }
    return true;
  }

  // Recover |Q| after ordinary evaluation distributes abs over products
  // or powers. Every accepted constructor is an exact real identity.
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_magnitude_polynomial(const gen & g, gen & Q, unsigned & budget, unsigned depth,
                                          GIAC_CONTEXT) {
    if (!budget || depth > 8)
      return false;
    --budget;
    if (equation_rational(g)) {
      if (is_strictly_positive(-g, contextptr))
        return false;
      Q = g;
      return true;
    }
    if (g.is_symb_of_sommet(at_abs)) {
      Q = g._SYMBptr->feuille;
      return true;
    }
    if (g.type != _SYMB || g._SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & v = *g._SYMBptr->feuille._VECTptr;
    if (g.is_symb_of_sommet(at_pow) && v.size() == 2 && v[1].type == _INT_ && v[1].val > 0 &&
        v[1].val <= 8) {
      gen base;
      if (derive_magnitude_polynomial(v[0], base, budget, depth + 1, contextptr)) {
        Q = pow(base, v[1], contextptr);
        return true;
      }
      if (v[1].val % 2 == 0) {
        equation_polynomial_budget bound;
        if (!equation_polynomial_bound(v[0], budget, 0, bound))
          return false;
        Q = g;
        return true;
      }
      return false;
    }
    if (!g.is_symb_of_sommet(at_prod) || v.size() > 8)
      return false;
    Q = 1;
    for (unsigned j = 0; j < v.size(); ++j) {
      gen factor;
      if (!derive_magnitude_polynomial(v[j], factor, budget, depth + 1, contextptr))
        return false;
      Q = Q * factor;
    }
    return true;
  }

  // At a polynomial zero of order m, |Q|^H has derivative zero if
  // m*H>1 and H is continuous. For positive H with m*H<=1 the
  // nonnegative function has a cusp or an infinite difference quotient.
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_abs_power(const gen & g, const identificateur & i, gen & result,
                               GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr) || !angle_radian(contextptr) ||
        !g.is_symb_of_sommet(at_pow) || taille(g, 97) > 96)
      return false;
    const gen & f = g._SYMBptr->feuille;
    if (f.type != _VECT || f._VECTptr->size() != 2)
      return false;
    const gen &base = f[0], &H = f[1];
    gen x(i);
    if (base.is_symb_of_sommet(at_abs) && base._SYMBptr->feuille == x && H.type == _IDNT &&
        H != x && H != cst_pi && !is_inf(H) && !is_undef(H) && is_assumed_real(H, contextptr)) {
      // For |x|^a at zero, the one-sided quotients are +/- |x|^(a-1).
      gen contact = symb_when(symb_superieur_strict(H, 1), 0, undef);
      gen regular = H * symbolic(at_sign, x) * pow(base, H - 1, contextptr);
      result = symb_when(symb_equal(x, 0), contact, regular);
      return true;
    }
    if (!contains(H, x))
      return false;
    gen Q;
    unsigned budget = 128;
    equation_polynomial_budget bound;
    if (!derive_magnitude_polynomial(base, Q, budget, 0, contextptr))
      return false;
    if (!equation_polynomial_bound(Q, budget, 0, bound) || !bound.degree || bound.degree > 8)
      return false;
    vecteur vars = lvar(Q), atoms;
    if (vars.size() != 1 || vars[0] != x)
      return false;
    budget = 128;
    if (!logarithmic_span_entire(H, x, atoms, budget, 0))
      return false;
    gen dQ = derive(Q, i, contextptr),
        regular = derive(H, i, contextptr) * symbolic(at_ln, base) * g +
                  H * symbolic(at_sign, Q) * dQ * pow(base, H - 1, contextptr);
    vecteur derivatives;
    gen d = Q;
    for (unsigned m = 1; m <= bound.degree; ++m) {
      d = derive(d, i, contextptr);
      derivatives.push_back(d);
    }
    gen contact = undef;
    for (unsigned m = bound.degree; m; --m) {
      gen value = symbolic(
          at_when,
          makesequence(symbolic(at_superieur_strict, makesequence(gen(int(m)) * H, 1)), 0, undef));
      contact = equation_rational(derivatives[m - 1])
                    ? (is_zero(derivatives[m - 1]) ? contact : value)
                    : gen(symbolic(at_when, makesequence(symb_equal(derivatives[m - 1], 0), contact,
                                                         value)));
    }
    // H<=0 is outside this contact theorem (including 0^0); keep the
    // ordinary power rule there instead of assigning a new extension.
    contact = symbolic(
        at_when, makesequence(symbolic(at_superieur_strict, makesequence(H, 0)), contact, regular));
    gen A, B;
    if (is_linear_wrt(Q, x, A, B, contextptr) && equation_rational(A) && !is_zero(A) &&
        equation_rational(B)) {
      gen h0 = eval(subst(H, x, -B / A, false, contextptr), 1, contextptr);
      if (equation_rational(h0) && is_strictly_positive(h0, contextptr))
        contact = is_strictly_positive(h0 - 1, contextptr) ? gen(0) : undef;
    }
    result = symbolic(at_when, makesequence(symb_equal(Q, 0), contact, regular));
    return true;
  }

  // A*Q+|A|*|Q| is zero on an entire open sign region. Its positive
  // powers must differentiate that region as a constant, before applying
  // a chain rule which would divide by the zero radicand.
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_positive_part_power(const gen & g, const identificateur & i, gen & result,
                                         GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr) || taille(g, 97) > 96)
      return false;
    gen power = g, coefficient = 1;
    if (g.is_symb_of_sommet(at_prod) && g._SYMBptr->feuille.type == _VECT) {
      // Evaluation expands B^(3/2) to B*sqrt(B); recover the same power
      // before the product rule differentiates the singular root alone.
      const vecteur & v = *g._SYMBptr->feuille._VECTptr;
      if (v.size() != 2)
        return false;
      gen root = v[0], factor = v[1];
      if (!root.is_symb_of_sommet(at_sqrt) && !root.is_symb_of_sommet(at_pow)) {
        root = v[1];
        factor = v[0];
      }
      gen radicand;
      if (root.is_symb_of_sommet(at_sqrt))
        radicand = root._SYMBptr->feuille;
      else if (root.is_symb_of_sommet(at_pow) && root._SYMBptr->feuille.type == _VECT &&
               root._SYMBptr->feuille._VECTptr->size() == 2 &&
               root._SYMBptr->feuille[1] == plus_one_half)
        radicand = root._SYMBptr->feuille[0];
      else
        return false;
      if (factor != radicand)
        return false;
      power = symbolic(at_pow, makesequence(radicand, gen(3) / 2));
    }
    gen base, p;
    if (power.is_symb_of_sommet(at_sqrt)) {
      base = power._SYMBptr->feuille;
      p = plus_one_half;
    } else if (power.is_symb_of_sommet(at_pow) && power._SYMBptr->feuille.type == _VECT &&
               power._SYMBptr->feuille._VECTptr->size() == 2) {
      base = power._SYMBptr->feuille[0];
      p = power._SYMBptr->feuille[1];
    } else
      return false;
    if (!equation_rational(p) || !is_strictly_positive(p, contextptr) ||
        is_strictly_positive(p - 8, contextptr) || !base.is_symb_of_sommet(at_plus) ||
        base._SYMBptr->feuille.type != _VECT)
      return false;
    const vecteur & terms = *base._SYMBptr->feuille._VECTptr;
    gen Q, x(i), A;
    equation_polynomial_budget bound;
    bool found = false;
    for (unsigned j = 0; j < terms.size(); ++j) {
      unsigned budget = 128;
      if (!derive_magnitude_polynomial(terms[j], Q, budget, 0, contextptr) ||
          !equation_polynomial_bound(Q, budget, 0, bound) || !bound.degree || bound.degree > 8)
        continue;
      vecteur vars = lvar(Q);
      if (vars.size() != 1 || vars[0] != x)
        continue;
      gen L = base - terms[j];
      A = 1;
      if (!is_zero(ratnormal(L - Q, contextptr))) {
        A = -1;
        if (!is_zero(ratnormal(L + Q, contextptr)))
          continue;
      }
      found = true;
      break;
    }
    if (!found)
      return false;
    gen dQ = derive(Q, i, contextptr),
        regular = p * gen(2) * A * dQ * pow(2 * A * Q, p - 1, contextptr);
    vecteur derivatives;
    gen d = Q;
    for (unsigned m = 1; m <= bound.degree; ++m) {
      d = derive(d, i, contextptr);
      derivatives.push_back(d);
    }
    gen contact = 0;
    for (unsigned m = bound.degree; m; --m) {
      gen value = 0;
      if (!is_strictly_positive(gen(int(m)) * p - 1, contextptr)) {
        value = undef;
        if (m % 2 == 0)
          value = symbolic(at_when, makesequence(symbolic(at_superieur_strict,
                                                          makesequence(-A * derivatives[m - 1], 0)),
                                                 0, undef));
      }
      contact = equation_rational(derivatives[m - 1])
                    ? (is_zero(derivatives[m - 1]) ? contact : value)
                    : gen(symbolic(at_when, makesequence(symb_equal(derivatives[m - 1], 0), contact,
                                                         value)));
    }
    result = symbolic(at_when,
                      makesequence(symb_equal(Q, 0), contact,
                                   symbolic(at_when, makesequence(symbolic(at_superieur_strict,
                                                                           makesequence(A * Q, 0)),
                                                                  regular, 0))));
    return true;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_norm_cusp(const gen & g, const identificateur & i, gen & result,
                               GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr) || taille(g, 97) > 96)
      return false;
    vecteur magnitudes = lop(g, at_abs);
    if (magnitudes.size() != 1)
      return false;
    gen Q = magnitudes[0]._SYMBptr->feuille, x(i), a, b;
    if (!is_linear_wrt(Q, x, a, b, contextptr) || !equation_rational(a) || is_zero(a) ||
        !equation_rational(b))
      return false;
    vecteur roots = mergevecteur(lop(g, at_sqrt), lop(g, at_pow));
    for (unsigned j = 0; j < roots.size(); ++j) {
      gen N;
      if (roots[j].is_symb_of_sommet(at_sqrt))
        N = roots[j]._SYMBptr->feuille;
      else {
        const gen & v = roots[j]._SYMBptr->feuille;
        if (v.type != _VECT || v._VECTptr->size() != 2 || v[1] != plus_one_half)
          continue;
        N = v[0];
      }
      unsigned budget = 192;
      equation_polynomial_budget bound;
      if (!equation_polynomial_bound(N, budget, 0, bound) || bound.degree > 4 || bound.terms > 16 ||
          !is_zero(im(N, contextptr)))
        continue;
      gen R = ratnormal(N - Q * Q, contextptr), C, L;
      if (contains(R, x) || !equation_polynomial_bound(R, budget, 0, bound) ||
          !is_linear_wrt(g, roots[j], C, L, contextptr) || !equation_rational(C) || is_zero(C))
        continue;
      L = ratnormal(L + C * magnitudes[0], contextptr);
      if (!equation_polynomial_bound(L, budget, 0, bound) || bound.degree > 4 || bound.terms > 16)
        continue;
      vecteur terms = R.is_symb_of_sommet(at_plus) && R._SYMBptr->feuille.type == _VECT
                          ? *R._SYMBptr->feuille._VECTptr
                          : makevecteur(R);
      bool nonnegative = true;
      for (unsigned k = 0; k < terms.size(); ++k) {
        gen ignored;
        if (!derive_magnitude_polynomial(terms[k], ignored, budget, 0, contextptr)) {
          nonnegative = false;
          break;
        }
      }
      if (!nonnegative)
        continue;
      // R=0 cancels the two entire cusp functions, including Q=0.
      // For fixed R>0 the norm is smooth and the remaining |Q| cusp is real.
      gen dL = derive(L, i, contextptr),
          regular = dL + C * a * (Q / roots[j] - symbolic(at_sign, Q));
      result = symbolic(
          at_when, makesequence(symb_equal(R, 0), dL,
                                symbolic(at_when, makesequence(symb_equal(Q, 0), undef, regular))));
      return true;
    }
    return false;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_squared_affine_radical(const gen & g, const identificateur & i, gen & result,
                                            GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr))
      return false;
    gen Q;
    if (g.is_symb_of_sommet(at_sqrt))
      Q = g._SYMBptr->feuille;
    else if (g.is_symb_of_sommet(at_pow) && g._SYMBptr->feuille.type == _VECT &&
             g._SYMBptr->feuille._VECTptr->size() == 2 && g._SYMBptr->feuille[1] == plus_one_half)
      Q = g._SYMBptr->feuille[0];
    else
      return false;
    unsigned budget = 96;
    equation_polynomial_budget bound;
    gen x(i);
    if (taille(Q, 65) > 64 || !equation_polynomial_bound(Q, budget, 0, bound) || bound.degree > 3 ||
        bound.terms > 16)
      return false;
    vecteur powers = lop(Q, at_pow);
    for (unsigned j = 0; j < powers.size(); ++j) {
      const gen & f = powers[j]._SYMBptr->feuille;
      if (f.type != _VECT || f._VECTptr->size() != 2 || (f[1] != 2 && f[1] != 3))
        continue;
      gen H = f[0], a, b, k, c;
      if (!is_linear_wrt(H, x, a, b, contextptr) || !equation_rational(a) ||
          !equation_rational(b) || is_zero(a))
        continue;
      gen L = ratnormal(Q / (f[1] == 2 ? powers[j] : H * H), contextptr);
      if (!is_linear_wrt(L, x, k, c, contextptr) || !equation_rational(k) ||
          !equation_rational(c) || is_zero(k))
        continue;
      // sqrt(H² L)=|H| sqrt(L) only on L>=0. H=0,L<0 is an
      // isolated real-domain point, not a differentiable removable zero.
      gen root = symbolic(at_sqrt, L),
          regular = a * symbolic(at_sign, H) * root + symbolic(at_abs, H) * k / (2 * root);
      gen contact = symbolic(at_when, makesequence(symb_equal(H, 0), 0, undef));
      result = symbolic(
          at_when,
          makesequence(
              symbolic(at_inferieur_strict, makesequence(L, 0)), undef,
              symbolic(at_when, makesequence(symb_equal(L, 0), contact,
                                             symbolic(at_when, makesequence(symb_equal(H, 0), undef,
                                                                            regular))))));
      return true;
    }
    return false;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_minmax_contact(const gen & g, const identificateur & i, gen & result,
                                    GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr) ||
        (!g.is_symb_of_sommet(at_max) && !g.is_symb_of_sommet(at_min)) || taille(g, 65) > 64)
      return false;
    const gen & v = g._SYMBptr->feuille;
    if (v.type != _VECT || v._VECTptr->size() != 2)
      return false;
    unsigned budget = 96;
    equation_polynomial_budget a, b;
    if (!equation_polynomial_bound(v[0], budget, 0, a) ||
        !equation_polynomial_bound(v[1], budget, 0, b) || a.degree > 8 || b.degree > 8 ||
        a.terms > 32 || b.terms > 32) {
      // The same contact rule applies to bounded compositions of real
      // entire functions. Exclude roots, poles and degree-mode derivatives.
      vecteur atoms;
      budget = 96;
      if (!angle_radian(contextptr) || !logarithmic_span_entire(v[0], gen(i), atoms, budget, 0) ||
          !logarithmic_span_entire(v[1], gen(i), atoms, budget, 0))
        return false;
    }
    if (!is_zero(im(v[0], contextptr)) || !is_zero(im(v[1], contextptr)))
      return false;
    gen da = derive(v[0], i, contextptr), db = derive(v[1], i, contextptr);
    // At equality, max/min of two C1 functions is differentiable exactly
    // when their slopes agree. This includes coalescing parameter roots.
    gen contact = symbolic(at_when, makesequence(symb_equal(da, db), da, undef));
    gen active = symbolic(g.is_symb_of_sommet(at_max) ? at_superieur_strict : at_inferieur_strict,
                          makesequence(v[0], v[1]));
    result = symbolic(at_when, makesequence(symb_equal(v[0], v[1]), contact,
                                            symbolic(at_when, makesequence(active, da, db))));
    return true;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_floor_phase(const gen & g, const gen & x, gen & phase, gen & den,
                                 GIAC_CONTEXT) {
    if (taille(g, 97) > 96 || !has_op(g, *at_floor))
      return false;
    vecteur floors = lop(g, at_floor);
    if (floors.size() != 1)
      return false;
    phase = floors[0]._SYMBptr->feuille;
    if (taille(phase, 33) > 32)
      return false;
    vecteur vars = lvar(phase);
    if (vars.size() != 1 || vars[0] != x)
      return false;
    // Inspect original inverse nodes before normalizing a Mobius phase.
    // This keeps any original denominator exclusions after cancellation.
    den = 1;
    vecteur inverses = mergevecteur(lop(phase, at_inv), lop(phase, at_division));
    vecteur powers = lop(phase, at_pow);
    for (unsigned j = 0; j < powers.size(); ++j) {
      const gen & f = powers[j]._SYMBptr->feuille;
      if (f.type != _VECT || f._VECTptr->size() != 2 || f[1].type != _INT_ || f[1].val < -1 ||
          f[1].val > 2)
        return false;
      if (f[1].val == -1)
        inverses.push_back(powers[j]);
    }
    if (inverses.size() > 3)
      return false;
    for (unsigned j = 0; j < inverses.size(); ++j) {
      const gen & f = inverses[j]._SYMBptr->feuille;
      gen d = inverses[j].is_symb_of_sommet(at_inv)
                  ? f
                  : (inverses[j].is_symb_of_sommet(at_division) ? f[1] : f[0]);
      gen a, b;
      if (!is_linear_wrt(d, x, a, b, contextptr) || !equation_rational(a) ||
          !equation_rational(b) || (is_zero(a) && is_zero(b)))
        return false;
      den = den * d;
    }
    gen nd = fxnd(phase), a, b, c, d;
    if (nd.type != _VECT || nd._VECTptr->size() != 2 ||
        !is_linear_wrt(nd[0], x, a, b, contextptr) || !is_linear_wrt(nd[1], x, c, d, contextptr) ||
        !equation_rational(a) || !equation_rational(b) || !equation_rational(c) ||
        !equation_rational(d) || is_zero(a * d - b * c))
      return false;
    return true;
  }
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_floor_parts(const gen & g, const gen & x, gen & phase, gen & A, gen & B,
                                 gen & den, GIAC_CONTEXT) {
    if (!derive_floor_phase(g, x, phase, den, contextptr))
      return false;
    vecteur floors = lop(g, at_floor);
    if (!is_linear_wrt(g, floors[0], A, B, contextptr))
      return false;
    unsigned budget = 128;
    equation_polynomial_budget ab, bb;
    if (!equation_polynomial_bound(A, budget, 0, ab) ||
        !equation_polynomial_bound(B, budget, 0, bb) || ab.degree > 8 || bb.degree > 8 ||
        ab.terms > 16 || bb.terms > 16)
      return false;
    vecteur vars = lidnt(makevecteur(A, B));
    return vars.empty() || (vars.size() == 1 && vars[0] == x);
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static gen derive_floor_periodic(const gen & g, const gen & wave, const gen & x, GIAC_CONTEXT) {
    if (!angle_radian(contextptr))
      return g;
    vecteur trigs = mergevecteur(lop(g, at_sin), lop(g, at_cos));
    gen result = g;
    for (unsigned j = 0; j < trigs.size(); ++j) {
      gen C, R;
      if (!is_linear_wrt(trigs[j]._SYMBptr->feuille, wave, C, R, contextptr))
        continue;
      gen n = ratnormal(C / cst_pi, contextptr);
      if (n.type != _INT_ || !n.val || n.val < -64 || n.val > 64)
        continue;
      if (n.val % 2 && !(trigs[j].is_symb_of_sommet(at_sin) && is_zero(R)))
        continue;
      unsigned budget = 96;
      equation_polynomial_budget bound;
      bool regular =
          equation_polynomial_bound(R, budget, 0, bound) && bound.degree <= 8 && bound.terms <= 16;
      if (regular) {
        vecteur ids = lidnt(R);
        for (unsigned k = 0; k < ids.size(); ++k)
          if (ids[k] != x && ids[k] != cst_pi)
            regular = false;
      }
      if (!regular) {
        vecteur atoms;
        budget = 96;
        if (!logarithmic_span_entire(R, x, atoms, budget, 0))
          continue;
      }
      gen value = n.val % 2 ? gen(0) : gen(symbolic(trigs[j]._SYMBptr->sommet, R));
      result = quotesubst(result, trigs[j], value, contextptr);
    }
    return result;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_floor_weight(const gen & g, const identificateur & i, gen & result,
                                  GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr))
      return false;
    gen phase, den, x(i);
    if (!derive_floor_phase(g, x, phase, den, contextptr))
      return false;
    gen n(identificateur(" floor_contact_n"));
    if (contains(g, n) || eval(n, 1, contextptr) != n)
      return false;
    gen wave = symbolic(at_floor, phase), reduced = g;
    if (has_op(g, *at_sin) || has_op(g, *at_cos))
      reduced = derive_floor_periodic(g, wave, x, contextptr);
    if (reduced != g && !has_op(reduced, *at_floor)) {
      result = derive(reduced, i, contextptr);
      if (!equation_rational(den))
        result = symbolic(at_when, makesequence(symb_equal(den, 0), undef, result));
      return true;
    }
    gen H = quotesubst(reduced, wave, n, contextptr);
    unsigned budget = 192;
    equation_polynomial_budget bound;
    if (!equation_polynomial_bound(H, budget, 0, bound) || bound.degree > 8 || bound.terms > 64)
      return false;
    vecteur vars = lidnt(H);
    for (unsigned j = 0; j < vars.size(); ++j)
      if (vars[j] != x && vars[j] != n)
        return false;
    gen dH = derive(H, i, contextptr), upper = quotesubst(H, n, phase, contextptr),
        lower = quotesubst(H, n, phase - 1, contextptr);
    gen dup = quotesubst(dH, n, phase, contextptr), dlo = quotesubst(dH, n, phase - 1, contextptr);
    gen jump = ratnormal(upper - lower, contextptr), slope_jump = ratnormal(dup - dlo, contextptr);
    gen regular = quotesubst(dH, n, wave, contextptr);
    // At every integer crossing compare the WHOLE polynomial branch,
    // including its original value, before any chain rule splits it up.
    // This also preserves smooth periodic polynomial functions of frac(x).
    if (is_zero(jump) && is_zero(slope_jump))
      result = regular;
    else {
      gen contact = symbolic(
          at_when,
          makesequence(symb_equal(jump, 0),
                       symbolic(at_when, makesequence(symb_equal(slope_jump, 0), regular, undef)),
                       undef));
      result = symbolic(at_when, makesequence(symb_equal(phase, wave), contact, regular));
    }
    if (!equation_rational(den))
      result = symbolic(at_when, makesequence(symb_equal(den, 0), undef, result));
    return true;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_floor_accumulation(const gen & g, const identificateur & i, gen & result,
                                        GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr) ||
        !g.is_symb_of_sommet(at_piecewise) || taille(g, 129) > 128)
      return false;
    const gen & v = g._SYMBptr->feuille;
    if (v.type != _VECT || v._VECTptr->size() != 3 ||
        (!v[0].is_symb_of_sommet(at_equal) && !v[0].is_symb_of_sommet(at_same)))
      return false;
    const gen & cond = v[0]._SYMBptr->feuille;
    gen x(i), point;
    if (cond.type != _VECT || cond._VECTptr->size() != 2)
      return false;
    if (cond[0] == x)
      point = cond[1];
    else if (cond[1] == x)
      point = cond[0];
    else
      return false;
    if (!equation_rational(point))
      return false;
    gen phase, A, B, den, branch = eval_before_diff(v[2], x, contextptr);
    if (!derive_floor_parts(branch, x, phase, A, B, den, contextptr))
      return false;
    gen nd = fxnd(phase), nv, dv;
    unsigned budget = 128;
    if (!derive_piecewise_regular(nd[0], x, point, nv, budget, 0, contextptr) ||
        !equation_rational(nv) || is_zero(nv) ||
        !derive_piecewise_regular(nd[1], x, point, dv, budget, 0, contextptr) || !is_zero(dv))
      return false;
    gen assigned, av, ad;
    budget = 128;
    if (!derive_piecewise_regular(v[1], x, point, assigned, budget, 0, contextptr) ||
        !equation_rational(assigned) ||
        !derive_piecewise_regular(A, x, point, av, budget, 0, contextptr) ||
        !equation_rational(av) ||
        !derive_piecewise_regular(derive(A, i, contextptr), x, point, ad, budget, 0, contextptr) ||
        !equation_rational(ad))
      return false;
    gen contact = undef;
    if (is_zero(av) && is_zero(ad)) {
      // floor(phase)=phase-q, 0<=q<1 on BOTH sides of the pole.
      // A=O(h²) makes A*q/h ->0; only the regular rational part S
      // contributes to the original quotient at the assigned point.
      gen S = ratnormal(A * phase + B, contextptr), value, slope;
      budget = 128;
      if (!derive_piecewise_regular(S, x, point, value, budget, 0, contextptr) ||
          !equation_rational(value) ||
          !derive_piecewise_regular(derive(S, i, contextptr), x, point, slope, budget, 0,
                                    contextptr) ||
          !equation_rational(slope))
        return false;
      if (value == assigned)
        contact = slope;
    }
    gen regular;
    if (!derive_floor_weight(branch, i, regular, contextptr))
      return false;
    result = symbolic(at_when, makesequence(symb_equal(x, point), contact, regular));
    return true;
  }

  // Keep recursive arithmetic/chain rules out of the large frame holding
  // special-function, implicit-function and higher-derivative temporaries.
  static gen derive_SYMB(const gen &, const identificateur &, GIAC_CONTEXT);
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static gen derive_symbolic_plus(const gen & g_orig, const identificateur & i, GIAC_CONTEXT) {
    gen norm_cusp;
    if (derive_norm_cusp(g_orig, i, norm_cusp, contextptr))
      return norm_cusp;
    const symbolic & s = *g_orig._SYMBptr;
    bool do_step = step_infolevel(contextptr) > 1 && count_noncst(s.feuille, i) > 1;
    if (do_step)
      gprintf(gettext("Derivative of %gen apply linearity: (u+v+...)'=u'+v'+..."), makevecteur(s),
              contextptr);
    if (s.feuille.type != _VECT)
      return derive(s.feuille, i, contextptr);
    vecteur::const_iterator iti = s.feuille._VECTptr->begin(), itend = s.feuille._VECTptr->end();
    int taille = int(itend - iti);
    if (taille == 2 &&
        (iti->is_symb_of_sommet(at_asin) || iti->is_symb_of_sommet(at_acos) ||
         iti->is_symb_of_sommet(at_neg)) &&
        derive_periodic(g_orig, i, norm_cusp, contextptr))
      return norm_cusp;
    if (taille == 2)
      return derive_guarded_sum(derive(*iti, i, contextptr), derive(*(iti + 1), i, contextptr));
    gen terms(new_ref_vecteur(0), _SEQ__VECT);
    vecteur & v = *terms._VECTptr;
    v.reserve(taille);
    gen e;
    for (; iti != itend; ++iti) {
      e = derive(*iti, i, contextptr);
      if (is_undef(e))
        return e;
      if (!is_zero(e))
        v.push_back(e);
    }
    if (v.size() == 1)
      return v.front();
    if (v.empty())
      return zero;
    gen res = _plus(terms, contextptr);
    if (do_step)
      gprintf(gettext("Hence derivative of %gen by linearity is %gen"), makevecteur(g_orig, res),
              contextptr);
    return res;
  }
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static gen derive_symbolic_prod(const gen & g_orig, const identificateur & i, GIAC_CONTEXT) {
    const symbolic & s = *g_orig._SYMBptr;
    gen composed;
    if (derive_positive_part_power(g_orig, i, composed, contextptr) ||
        derive_real_composition(s, i, composed, contextptr) ||
        derive_root_product(g_orig, i, composed, contextptr))
      return composed;
    bool do_step = step_infolevel(contextptr) > 1 && count_noncst(s.feuille, i) > 1;
    if (s.feuille.type == _VECT && s.feuille._VECTptr->size() == 2 &&
        s.feuille._VECTptr->back().is_symb_of_sommet(at_inv) &&
        !is_constant_wrt(s.feuille._VECTptr->back()._SYMBptr->feuille, i, contextptr)) {
      gen u = s.feuille._VECTptr->front(), v = s.feuille._VECTptr->back()._SYMBptr->feuille;
      if (do_step)
        gprintf(gettext("Derivative of %gen/%gen, a quotient: (u/v)'=(u'*v-u*v')/v^2"),
                makevecteur(u, v), contextptr);
      return (derive(u, i, contextptr) * v - u * derive(v, i, contextptr)) / pow(v, 2, contextptr);
    }
    if (do_step)
      gprintf(gettext("Derivative of %gen, apply product rule: (u*v*...)'=u'*v*...+u*v'*...+..."),
              makevecteur(s), contextptr);
    if (s.feuille.type != _VECT)
      return derive(s.feuille, i, contextptr);
    vecteur::const_iterator itbegin = s.feuille._VECTptr->begin(), iti,
                            itend = s.feuille._VECTptr->end();
    int taille = int(itend - itbegin);
    // does not work because of is_linear_wrt e.g. for cos(3*pi/4)
    // if (taille==2) return derive(*itbegin,i,contextptr)*(*(itbegin+1))+(*itbegin)*derive(*(itbegin+1),i,contextptr);
    gen terms(new_ref_vecteur(0), _SEQ__VECT), factors;
    vecteur & v = *terms._VECTptr;
    v.reserve(taille);
    gen e;
    for (iti = itbegin; iti != itend; ++iti) {
      e = derive(*iti, i, contextptr);
      if (is_undef(e))
        return e;
      if (!is_zero(e)) {
        // _prod folds the elements in order. Change only one element in a
        // private copy, leaving the caller's vector and earlier terms intact.
        if (factors.type != _VECT)
          factors = gen(*s.feuille._VECTptr);
        gen & slot = (*factors._VECTptr)[iti - itbegin];
        slot = e;
        v.push_back(_prod(factors, contextptr));
        slot = *iti;
      }
    }
    if (v.size() == 1)
      return v.front();
    if (v.empty())
      return zero;
    gen res = symbolic(at_plus, terms);
    if (do_step)
      gprintf(gettext("Hence derivative of %gen by product rule is %gen"), makevecteur(g_orig, res),
              contextptr);
    return res;
  }
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static gen derive_symbolic_pow(const gen & g_orig, const identificateur & i, GIAC_CONTEXT) {
    const symbolic & s = *g_orig._SYMBptr;
    if (s.feuille.type != _VECT || s.feuille._VECTptr->size() != 2)
      return gensizeerr(contextptr);
    const gen &base = s.feuille._VECTptr->front(), &exponent = s.feuille._VECTptr->back();
    if (step_infolevel(contextptr) > 1) {
      if (is_constant_wrt(exponent, i, contextptr))
        gprintf(gettext("Derivative of a power: (%gen)'=(%gen)*(%gen)'*%gen"),
                makevecteur(symb_pow(base, exponent), exponent, base, symb_pow(base, exponent - 1)),
                contextptr);
      else
        gprintf(gettext("Derivative of a power: (%gen)'=%gen*(%gen)'*ln(%gen)+(%gen)*(%gen)'*%gen"),
                makevecteur(symb_pow(base, exponent), symb_pow(base, exponent), exponent, base,
                            exponent, base, symb_pow(base, exponent - 1)),
                contextptr);
    }
    gen dbase = derive(base, i, contextptr), dexponent = derive(exponent, i, contextptr);
    // diff(base^exponent)=diff(exp(exponent*ln(base)))
    // =base^exponent*diff(exponent)*ln(base)+base^(exponent-1)*exponent*diff(base)
    if (is_undef(dbase) || is_undef(dexponent))
      return undef;
    if (is_exactly_zero(dexponent))
      return exponent * dbase * pow(base, exponent - 1, contextptr);
    gen slope = dexponent * ln(base, contextptr);
    if (is_exactly_zero(dbase))
      return slope * g_orig;
    // On the log branch already required by the variable exponent, factor
    // out u^(v-1) without introducing division by u.
    if ((base.type == _IDNT || base.type == _SYMB) &&
        (exponent.type == _IDNT || exponent.type == _SYMB) && dbase.type != _VECT &&
        dexponent.type != _VECT && !step_infolevel(contextptr)) {
      if (base == exponent && !has_num_coeff(base) && !has_num_coeff(exponent))
        return g_orig * (slope + dbase);
      gen reduced = exponent - 1;
      if (exponent.is_symb_of_sommet(at_plus) && exponent._SYMBptr->feuille.type == _VECT) {
        const vecteur & terms = *exponent._SYMBptr->feuille._VECTptr;
        if (terms.size() == 2) {
          if (terms[0].type == _INT_ && terms[0].val == 1)
            reduced = terms[1];
          else if (terms[1].type == _INT_ && terms[1].val == 1)
            reduced = terms[0];
        }
      }
      return pow(base, reduced, contextptr) * (base * slope + exponent * dbase);
    }
    gen power = pow(base, exponent - 1, contextptr);
    return slope * g_orig + exponent * dbase * power;
  }
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static gen derive_symbolic_inv(const gen & g_orig, const identificateur & i, GIAC_CONTEXT) {
    const symbolic & s = *g_orig._SYMBptr;
    if (step_infolevel(contextptr) > 1)
      gprintf(gettext("Derivative of inv(u)=-u'/u^2 with u=%gen"), makevecteur(s.feuille),
              contextptr);
    if (s.feuille.is_symb_of_sommet(at_pow)) {
      gen & f = s.feuille._SYMBptr->feuille;
      if (f.type == _VECT && f._VECTptr->size() == 2)
        return derive(symb_pow(f._VECTptr->front(), -f._VECTptr->back()), i, contextptr);
    }
    return rdiv(-derive(s.feuille, i, contextptr), pow(s.feuille, 2), contextptr);
  }
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static gen derive_symbolic_other(const gen & g_orig, const identificateur & i, GIAC_CONTEXT) {
    const symbolic & s = *g_orig._SYMBptr;
    if (equalposcomp(inequality_tab, s.sommet))
      return 0;
    if (s.sommet == at_fsolve && s.feuille.type == _VECT && s.feuille._VECTptr->size() >= 2) {
      vecteur v = *s.feuille._VECTptr;
      if (v[1].is_symb_of_sommet(at_equal) && v[1]._SYMBptr->feuille.type == _VECT &&
          !v[1]._SYMBptr->feuille._VECTptr->empty())
        v[1] = v[1]._SYMBptr->feuille._VECTptr->front();
      gen eq = remove_equal(v[0]), y = v[1],
          x = i; // fsolve(eq(x,y),y) -> y(x), dy/dx=-(deq/dx)/(deq/dy)
      gen res = -derive(eq, x, contextptr) / derive(eq, y, contextptr);
      res = subst(res, y, s, false, contextptr);
      return res;
    }
    if (s.sommet == at_rootof) {
      gen f = s.feuille;
      if (f.type == _VECT && f._VECTptr->size() == 2 && f._VECTptr->front().type == _VECT &&
          f._VECTptr->back().type == _VECT) {
        vecteur P = *f._VECTptr->front()._VECTptr;
        vecteur Q = *f._VECTptr->back()._VECTptr;
        // d/dx(P(y))=(dP/dx)(y) + (dP/dy) (dy/dx)
        //           =(dP/dx)(y) - (dP/dy) (dQ/dx)/(dQ/dy)
        // where y dependency is in the list polynomial P/Q
        gen Px = trim(*derive(P, i, contextptr)._VECTptr, 0);
        Px = symb_rootof(Px, Q, contextptr);
        gen Qx = trim(*derive(Q, i, contextptr)._VECTptr, 0);
        Qx = symb_rootof(Qx, Q, contextptr);
        gen Py = derivative(P);
        Py = symb_rootof(Py, Q, contextptr);
        gen Qy = derivative(Q);
        Qy = symb_rootof(Qy, Q, contextptr);
        gen res = Px - (Py * Qx) / Qy;
        res = normal(res, contextptr);
        return res;
      }
      return gensizeerr(gettext("Derivative of rootof currently not handled"));
    }
    if (step_infolevel(contextptr) > 1 && s.feuille.type != _VECT) {
      if (s.feuille == i) {
        int save_step = step_infolevel(contextptr);
        step_infolevel(contextptr) = 0;
        gen der = derive_SYMB(g_orig, i, contextptr);
        step_infolevel(contextptr) = save_step;
        gprintf(gettext("Derivative of elementary function %gen is %gen"), makevecteur(g_orig, der),
                contextptr);
      } else
        gprintf(gettext("Derivative of a composition: (%gen)'=(%gen)'*f'(%gen) where f=%gen"),
                makevecteur(g_orig, s.feuille, s.feuille, s.sommet), contextptr);
    }
    if (s.sommet == at_UTPT) {
      if (s.feuille.type != _VECT || s.feuille._VECTptr->size() != 2)
        return gensizeerr(contextptr);
      gen & arg = s.feuille._VECTptr->back();
      return -derive(arg, i, contextptr) * _student(s.feuille, contextptr);
    }
    if (s.sommet == at_UTPC) {
      if (s.feuille.type != _VECT || s.feuille._VECTptr->size() != 2)
        return gensizeerr(contextptr);
      gen & arg = s.feuille._VECTptr->back();
      return -derive(arg, i, contextptr) * _chisquare(s.feuille, contextptr);
    }
    if (s.sommet == at_UTPF) {
      if (s.feuille.type != _VECT || s.feuille._VECTptr->size() != 3)
        return gensizeerr(contextptr);
      gen & arg = s.feuille._VECTptr->back();
      return -derive(arg, i, contextptr) * _snedecor(s.feuille, contextptr);
    }
    if (s.sommet == at_program) {
      return gensizeerr(gettext("Expecting an expression, not a function"));
    }
    if (s.sommet == at_ln) {
      if (s.feuille.is_symb_of_sommet(at_abs))
        return rdiv(derive(s.feuille._SYMBptr->feuille, i, contextptr), s.feuille._SYMBptr->feuille,
                    contextptr);
      if (s.feuille.is_symb_of_sommet(at_inv))
        return -derive(symbolic(at_ln, s.feuille._SYMBptr->feuille), i, contextptr);
      if (s.feuille.is_symb_of_sommet(at_prod)) {
        gen res;
        const gen & f = s.feuille._SYMBptr->feuille;
        if (f.type == _VECT) {
          const_iterateur it = f._VECTptr->begin(), itend = f._VECTptr->end();
          for (; it != itend; ++it)
            res = res + derive(symbolic(at_ln, *it), i, contextptr);
          return res;
        }
      }
    }
    if (s.feuille.type == _VECT) {
      vecteur v = *s.feuille._VECTptr;
      int vs = int(v.size());
      if (vs >= 3 && (s.sommet == at_ifte || s.sommet == at_when)) {
        for (int j = 1; j < vs; ++j) {
          gen & tmp = v[j];
          tmp = derive(eval_before_diff(tmp, gen(i), contextptr), i, contextptr);
          // if (is_undef(tmp)) return tmp;
          // commented otherwise diff(when(x<0,x^2+3,undef)) returns undef
        }
        return symbolic(s.sommet, gen(v, s.feuille.subtype));
      }
      if (s.sommet == at_piecewise) {
        for (int j = 0; j < vs / 2; ++j) {
          gen & tmp = v[2 * j + 1];
          tmp = derive(eval_before_diff(tmp, gen(i), contextptr), i, contextptr);
        }
        if (vs % 2) {
          gen & tmp = v[vs - 1];
          tmp = derive(eval_before_diff(tmp, gen(i), contextptr), i, contextptr);
        }
        return derive_piecewise_joints(*s.feuille._VECTptr, v, gen(i),
                                       symbolic(s.sommet, gen(v, s.feuille.subtype)), contextptr);
      }
      if (vs == 2 && s.sommet == at_NTHROOT) {
        gen base = v[1], exponent = inv(v[0], contextptr);
        gen dbase = derive(base, i, contextptr), dexponent = derive(exponent, i, contextptr);
        // diff(base^exponent)=diff(exp(exponent*ln(base)))
        // =base^exponent*diff(exponent)*ln(base)+base^(exponent-1)*exponent*diff(base)
        if (is_zero(dexponent))
          return exponent * dbase * s / v[1];
        return dexponent * ln(base, contextptr) * s + exponent * dbase * s / v[1];
      }
      if (vs >= 3 && s.sommet == at_Beta) {
        gen v0 = v[0], v1 = v[1], v2 = v[2];
        if (!is_zero(derive(v0, i, contextptr)) || !is_zero(derive(v1, i, contextptr)))
          return gensizeerr("diff of incomplete beta with respect to non constant 1st or 2nd arg "
                            "not implemented");
        // diff/v2 of int_0^v2 t^(v0-1)*(1-t)^(v1-1) dt
        gen tmp = pow(v2, v0 - 1, contextptr) * pow(1 - v2, v1 - 1, contextptr) *
                  derive(v2, i, contextptr);
        if (vs == 4) {
          gen v3 = v[3];
          if (is_one(v3))
            return tmp / Beta(v0, v1, contextptr);
          return gensizeerr(contextptr);
          gen v3p = derive(v3, i, contextptr);
          if (!is_zero(v3p))
            return tmp - pow(v3, v0 - 1, contextptr) * pow(1 - v3, v1 - 1, contextptr) * v3p;
        }
        return tmp;
      }
      if (vs == 4 && s.sommet == at_sum) {
        gen v0 = v[0], v1 = v[1], v2 = v[2], v3 = v[3];
        if (!is_zero(derive(v1, i, contextptr)) || !is_zero(derive(v2, i, contextptr)) ||
            !is_zero(derive(v3, i, contextptr)))
          return gensizeerr(gettext("diff of sum with boundaries or mute variable depending on "
                                    "differentiation variable"));
        if (is_inf(v2) || is_inf(v3))
          *logptr(contextptr) << gettext("Warning, assuming derivative commutes with infinite sum")
                              << '\n';
        return _sum(makesequence(derive(v0, i, contextptr), v1, v2, v3), contextptr);
      }
      if ((vs == 2 || (vs == 3 && is_zero(v[2]))) &&
          (s.sommet == at_upper_incomplete_gamma || s.sommet == at_lower_incomplete_gamma ||
           s.sommet == at_Gamma)) {
        gen v0 = v[0], v1 = v[1];
        if (!is_zero(derive(v0, i, contextptr)))
          return gensizeerr(gettext(
              "diff of incomplete gamma with respect to non constant 1st arg not implemented"));
        // diff(int_v1^inf exp(-t)*t^(v0-1) dt)
        gen tmp1 = exp(-v1, contextptr) * pow(v1, v0 - 1, contextptr) * derive(v1, i, contextptr);
        return (s.sommet == at_lower_incomplete_gamma) ? tmp1 : -tmp1;
      }
      if (vs == 3 && (s.sommet == at_upper_incomplete_gamma ||
                      s.sommet == at_lower_incomplete_gamma || s.sommet == at_Gamma)) {
        return derive(symbolic(s.sommet, makesequence(v[0], v[1])) / symbolic(at_Gamma, v[0]), i,
                      contextptr);
      }
    }
    // now look at other operators, first onearg operator
    if (s.sommet.ptr()->D) {
      if (s.feuille.type != _VECT)
        return derive(s.feuille, i, contextptr) * (*s.sommet.ptr()->D)(1)(s.feuille, contextptr);
      // multiargs operators
      int taille = int(s.feuille._VECTptr->size());
      vecteur v;
      v.reserve(taille);
      vecteur::const_iterator iti = s.feuille._VECTptr->begin(), itend = s.feuille._VECTptr->end();
      gen e;
      for (int j = 1; iti != itend; ++iti, ++j) {
        e = derive(*iti, i, contextptr);
        if (is_undef(e))
          return e;
        if (!is_zero(e))
          v.push_back(e * (*s.sommet.ptr()->D)(j)(s.feuille, contextptr));
      }
      if (v.size() == 1)
        return v.front();
      if (v.empty())
        return zero;
      return symbolic(at_plus, gen(v, _SEQ__VECT));
    }
    // integrate
    if (s.sommet == at_integrate) {
      if (s.feuille.type != _VECT)
        return s.feuille;
      vecteur v = *s.feuille._VECTptr;
      int nargs = int(v.size());
      if (nargs <= 1)
        return s.feuille;
      if (nargs == 2 && is_equal(v[1])) {
        gen v1f = v[1]._SYMBptr->feuille;
        if (v1f.type == _VECT && v1f._VECTptr->size() == 2) {
          gen v1f1 = v1f._VECTptr->front();
          gen v1f2 = v1f._VECTptr->back();
          v[1] = v1f1;
          if (v1f2.is_symb_of_sommet(at_interval)) {
            v.push_back(v1f2._SYMBptr->feuille._VECTptr->front());
            v.push_back(v1f2._SYMBptr->feuille._VECTptr->back());
            nargs = 4;
          }
        }
      }
      gen res, newint;
      if (v[1] == i)
        res = v[0];
      else {
        res = subst(v[0], v[1], i, false, contextptr);
        newint = derive(v[0], i, contextptr);
        if (nargs < 4)
          newint = integrate_gen(newint, v[1], contextptr);
      }
      if (nargs == 2)
        return res + newint;
      if (nargs == 3)
        return derive(v[2], i, contextptr) * subst(res, i, v[2], false, contextptr);
      if (nargs == 4) {
        gen a3 = derive(v[3], i, contextptr);
        gen b3 = is_zero(a3) ? zero : limit(res, i, v[3], -1, contextptr);
        gen a2 = derive(v[2], i, contextptr);
        gen b2 = is_zero(a2) ? zero : limit(res, i, v[2], 1, contextptr);
        return a3 * b3 - a2 * b2 +
               _integrate(gen(makevecteur(newint, v[1], v[2], v[3]), _SEQ__VECT), contextptr);
      }
      return gensizeerr(contextptr);
    }
    if (s.sommet == at_of && s.feuille.type == _VECT && s.feuille._VECTptr->size() == 2) {
      // assuming we do not have an index in a list or matrix!
      gen f = s.feuille._VECTptr->front();
      gen arg = s.feuille._VECTptr->back();
      gen darg = derive(arg, i, contextptr);
      if (!is_one(darg)) {
        if (darg.type == _VECT) {
          gen res = 0;
          for (int i = 0; i < int(darg._VECTptr->size()); ++i) {
            gen fprime = symbolic(at_derive, makesequence(f, i));
            res += darg[i] * symbolic(at_of, makesequence(fprime, arg));
          }
          return res;
        }
        // f(arg)'=arg'*f'(arg)
        gen fprime = symbolic(at_derive, f);
        return darg * symbolic(at_of, makesequence(fprime, arg));
      }
    }
    // multi derivative and multi-indice derivatives
    if (s.sommet == at_derive) {
      if (s.feuille.type != _VECT)
        return symbolic(at_derive, gen(makevecteur(s.feuille, vx_var, 2), _SEQ__VECT));
      if (s.feuille._VECTptr->size() == 2) { // derive(f,x)
        gen othervar = (*s.feuille._VECTptr)[1];
        if (othervar.type != _IDNT)
          return gensizeerr(gettext("derive.cc/derive_SYMB"));
        if (*othervar._IDNTptr == i) { // _FUNCnd derivative
          vecteur res(*s.feuille._VECTptr);
          symbolic sprime(s);
          res.push_back(2);
          return symbolic(at_derive, gen(res, _SEQ__VECT));
        } else {
          vecteur var;
          var.push_back(othervar);
          var.push_back(i);
          vecteur nderiv;
          nderiv.push_back(1);
          nderiv.push_back(1);
          return symbolic(at_derive,
                          gen(makevecteur((*s.feuille._VECTptr)[0], var, nderiv), _SEQ__VECT));
        }
      } else { // derive(f,x,n)
        if (s.feuille._VECTptr->size() != 3)
          return gensizeerr(gettext("derive.cc/derive_SYMB"));
        gen othervar = (*s.feuille._VECTptr)[1];
        if (othervar.type == _IDNT) {
          if (*othervar._IDNTptr == i) { // n+1 derivative
            vecteur vprime = (*s.feuille._VECTptr);
            vprime[2] += 1;
            return symbolic(s.sommet, gen(vprime, _SEQ__VECT));
          } else {
            vecteur var;
            var.push_back(othervar);
            var.push_back(i);
            vecteur nderiv;
            nderiv.push_back((*s.feuille._VECTptr)[2]);
            nderiv.push_back(1);
            return symbolic(at_derive,
                            gen(makevecteur((*s.feuille._VECTptr)[0], var, nderiv), _SEQ__VECT));
          }
        } // end if othervar.type==_IDNT
        else { // othervar.type must be _VECT
          if (othervar.type != _VECT)
            return gensizeerr(gettext("derive.cc/derive_SYMB"));
          gen nder((*s.feuille._VECTptr)[2]);
          if (nder.type != _VECT || nder._VECTptr->size() != othervar._VECTptr->size())
            return gensizeerr(gettext("derive.cc/derive_SYMB"));
          vecteur nderiv(*nder._VECTptr);
          int pos = equalposcomp(*othervar._VECTptr, i);
          if (pos) {
            nderiv[pos - 1] = nderiv[pos - 1] + 1;
          } else {
            othervar._VECTptr->push_back(i);
            nderiv.push_back(1);
          }
          return symbolic(at_derive,
                          gen(makevecteur((*s.feuille._VECTptr)[0], othervar, nderiv), _SEQ__VECT));
        }
      }
    }
    if (s.sommet == at_re || s.sommet == at_im || s.sommet == at_conj) {
      return s.sommet(derive(s.feuille, i, contextptr), contextptr);
    }
    // no info about derivative
    return symbolic(at_derive, gen(makevecteur(s, i), _SEQ__VECT));
    //i.dbgprint();
    //s.dbgprint();
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static gen derive_symbolic_point(const gen & g_orig, const identificateur & i, GIAC_CONTEXT) {
    gen f = g_orig._SYMBptr->feuille;
    vecteur v = *f._VECTptr;
    v[0] = derive(v[0], i, contextptr);
    return symbolic(at_pnt, gen(v, f.subtype));
  }
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool derive_symbolic_dilog(const symbolic & s, const identificateur & i, gen & result,
                                    GIAC_CONTEXT) {
    if ((s.sommet == at_im || s.sommet == at_re) && s.feuille.is_symb_of_sommet(at_Li2)) {
      const gen & z = s.feuille._SYMBptr->feuille;
      if (z.is_symb_of_sommet(at_exp) && angle_radian(contextptr) && taille(z, 65) <= 64) {
        gen u = ratnormal(-cst_i * z._SYMBptr->feuille, contextptr);
        if (is_zero(im(u, contextptr))) {
          gen du = derive(u, i, contextptr);
          if (s.sommet == at_re) {
            result = du * (u - 2 * cst_pi * symbolic(at_floor, u / (2 * cst_pi)) - cst_pi) / 2;
            return true;
          }
          // The identity already needs the absolute value on every sign
          // interval. Keep it instead of running a global Sturm sign test
          // merely to rediscover the same symbolic abs(sin(...)).
          gen answer = -du * symbolic(at_ln, 2 * symbolic(at_abs, sin(u / 2, contextptr)));
          unsigned budget = 128;
          equation_polynomial_budget bound;
          // At a stationary point of a polynomial phase, delta*log(delta)
          // has derivative zero even when exp(i*u)=1. Keep the branch lazy.
          if (depend(du, i) && equation_polynomial_bound(u, budget, 0, bound)) {
            result = symbolic(at_when, makesequence(symb_equal(du, 0), 0, answer));
            return true;
          }
          result = answer;
          return true;
        }
      }
    }
    return false;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static gen derive_SYMB(const gen & g_orig, const identificateur & i, GIAC_CONTEXT) {
    gen abs_composed;
    if (derive_squared_affine_radical(g_orig, i, abs_composed, contextptr) ||
        derive_minmax_contact(g_orig, i, abs_composed, contextptr) ||
        derive_floor_accumulation(g_orig, i, abs_composed, contextptr) ||
        derive_floor_weight(g_orig, i, abs_composed, contextptr) ||
        derive_abs_composition(g_orig, i, abs_composed, contextptr))
      return abs_composed;
    const symbolic & s = *g_orig._SYMBptr;
    if (s.sommet == at_pnt && s.feuille.type == _VECT && !s.feuille._VECTptr->empty())
      return derive_symbolic_point(g_orig, i, contextptr);
    // if s does not depend on i return 0
    if (!depend(g_orig, i))
      return zero;
    if (s.sommet == at_EllipticF && s.feuille.type == _VECT && s.feuille._VECTptr->size() == 2 &&
        !contains(s.feuille[1], gen(i))) {
      gen phase = s.feuille[0], si = symbolic(at_sin, phase);
      return derive(phase, i, contextptr) / symbolic(at_sqrt, 1 - s.feuille[1] * si * si);
    }
    // On the unit circle, differentiate the imaginary dilogarithm before
    // re/im expand the complex quotient into repeated trigonometric trees.
    // d Im Li2(exp(i*u)) = -u' log(2*abs(sin(u/2))) for real u off 2*pi*Z.
    if ((s.sommet == at_im || s.sommet == at_re) && s.feuille.is_symb_of_sommet(at_Li2) &&
        derive_symbolic_dilog(s, i, abs_composed, contextptr))
      return abs_composed;
    // rational operators are treated first for efficiency
    if (s.sommet == at_plus)
      return derive_symbolic_plus(g_orig, i, contextptr);
    if (s.sommet == at_prod)
      return derive_symbolic_prod(g_orig, i, contextptr);
    if (s.sommet == at_neg)
      return -derive(s.feuille, i, contextptr);
    if ((s.sommet == at_acos || s.sommet == at_asin) && s.feuille.type == _IDNT &&
        s.feuille == gen(i) && angle_radian(contextptr) && !complex_mode(contextptr) &&
        !complex_variables(contextptr) && !step_infolevel(contextptr)) {
      gen root = symb_pow(1 - pow(s.feuille, 2, contextptr), plus_one_half);
      return (s.sommet == at_acos ? minus_one : plus_one) / root;
    }
    if ((s.sommet == at_pow || s.sommet == at_sqrt) &&
        (derive_positive_part_power(g_orig, i, abs_composed, contextptr) ||
         derive_abs_power(g_orig, i, abs_composed, contextptr)))
      return abs_composed;
    if (s.sommet == at_pow || s.sommet == at_acos || s.sommet == at_asin || s.sommet == at_surd ||
        s.sommet == at_NTHROOT) {
      gen result;
      if (derive_periodic(g_orig, i, result, contextptr) ||
          derive_real_composition(s, i, result, contextptr))
        return result;
    }
    if (s.sommet == at_pow)
      return derive_symbolic_pow(g_orig, i, contextptr);
    if (s.sommet == at_inv)
      return derive_symbolic_inv(g_orig, i, contextptr);
    if (!step_infolevel(contextptr) && s.feuille.type != _VECT && s.sommet.ptr()->D &&
        (s.sommet == at_sin || s.sommet == at_cos || s.sommet == at_tan || s.sommet == at_exp ||
         s.sommet == at_sinh || s.sommet == at_cosh || s.sommet == at_tanh))
      return derive(s.feuille, i, contextptr) * (*s.sommet.ptr()->D)(1)(s.feuille, contextptr);
    return derive_symbolic_other(g_orig, i, contextptr);
  }

  static gen derive_VECT(const vecteur & v, const identificateur & i, GIAC_CONTEXT) {
    vecteur w;
    w.reserve(v.size());
    vecteur::const_iterator it = v.begin(), itend = v.end();
    for (; it != itend; ++it) {
      gen tmp = derive(*it, i, contextptr);
      if (is_undef(tmp))
        return tmp;
      w.push_back(tmp);
    }
    return gen(take_vector(w));
  }

  gen derive(const gen & e, const identificateur & i, GIAC_CONTEXT) {
#ifdef TIMEOUT
    control_c();
    if (ctrl_c || interrupted)
      return undef;
#endif
    if (abs_calc_mode(contextptr) == 38 && i.id_name[0] >= 'A' && i.id_name[0] <= 'Z') {
      identificateur tmp("xdiff");
      gen ee = subst(e, i, tmp, true, contextptr);
      ee = eval(ee, 1, contextptr);
      ee = subst(ee, i, tmp, true, contextptr);
      ee = derive(ee, tmp, contextptr);
      ee = subst(ee, tmp, i, true, contextptr);
      return ee;
    }
    switch (e.type) {
    case _INT_:
    case _DOUBLE_:
    case _ZINT:
    case _CPLX:
    case _MOD:
    case _REAL:
    case _USER:
    case _FLOAT_:
      return 0;
    case _IDNT:
      if (is_undef(e))
        return e;
      if (*e._IDNTptr == i)
        return 1;
      else
        return 0;
    case _SYMB:
      return derive_SYMB(e, i, contextptr);
    case _VECT: {
      gen res = derive_VECT(*e._VECTptr, i, contextptr);
      if (res.type == _VECT)
        res.subtype = e.subtype;
      return res;
    }
    case _FRAC: {
      const fraction & f = *e._FRACptr;
      if (is_exactly_zero(f.den))
        return undef;
      if (f.num.is_integer() && f.den.is_integer())
        return zero;
      gen du = derive(f.num, i, contextptr), dv = derive(f.den, i, contextptr);
      if (is_exactly_zero(dv))
        return rdiv(du, f.den, contextptr);
      return rdiv(du * f.den - f.num * dv, f.den * f.den, contextptr);
    }
    case _EXT:
      if (is_zero(derive(*(e._EXTptr + 1), i, contextptr)))
        return algebraic_EXTension(derive(*e._EXTptr, i, contextptr), *(e._EXTptr + 1));
    default:
      return gentypeerr(contextptr);
    }
    return 0;
  }

  static gen _VECTderive(const gen & e, const vecteur & v, GIAC_CONTEXT) {
    vecteur w;
    w.reserve(v.size());
    vecteur::const_iterator it = v.begin(), itend = v.end();
    for (; it != itend; ++it) {
      gen tmp = derive(e, *it, contextptr);
      if (is_undef(tmp))
        return tmp;
      w.push_back(tmp);
    }
    return w;
  }

  static gen derivesymb(const gen & e, const gen & var, GIAC_CONTEXT) {
    identificateur x(" x");
    gen xx(x);
    gen f = subst(e, var, xx, false, contextptr);
    f = derive(f, x, contextptr);
    f = subst(f, xx, var, false, contextptr);
    return f;
  }
  gen derive(const gen & e, const gen & vars, GIAC_CONTEXT) {
    //  cout << e << " " << vars << '\n';
    if (is_equal(e))
      return symb_equal(derive(e._SYMBptr->feuille[0], vars, contextptr),
                        derive(e._SYMBptr->feuille[1], vars, contextptr));
    switch (vars.type) {
    case _INT_:
      return symbolic(at_derive, makesequence(e, vars));
    case _IDNT:
      return derive(e, *vars._IDNTptr, contextptr);
    case _VECT:
      return _VECTderive(e, *vars._VECTptr, contextptr);
    case _SYMB:
      return derivesymb(e, vars, contextptr);
    default:
      return gensizeerr(contextptr);
    }
    return 0;
  }

  static bool zero_derivative(const gen & g) {
    if (g.type != _VECT)
      return is_exactly_zero(g);
    for (const_iterateur it = g._VECTptr->begin(); it != g._VECTptr->end(); ++it)
      if (!zero_derivative(*it))
        return false;
    return true;
  }

  gen derive(const gen & e, const gen & vars, const gen & nderiv, GIAC_CONTEXT) {
    if (is_equal(e))
      return symb_equal(derive(e._SYMBptr->feuille[0], vars, nderiv, contextptr),
                        derive(e._SYMBptr->feuille[1], vars, nderiv, contextptr));
    if (nderiv.type == _INT_) {
      int n = nderiv.val;
      if (n > 0 && vars.type == _IDNT && e.type == _SYMB && e._SYMBptr->feuille == vars) {
        if (e.is_symb_of_sommet(at_exp))
          return e;
        if (angle_radian(contextptr) &&
            (e.is_symb_of_sommet(at_sin) || e.is_symb_of_sommet(at_cos)))
          n %= 4;
      }
      // On a literal monomial there are no poles or variable coefficients.
      // Differentiate its coefficient and degree without normalizing a new
      // expression tree for every intermediate order.
      if (n > 1 && vars.type == _IDNT && e.is_symb_of_sommet(at_pow) &&
          e._SYMBptr->feuille.type == _VECT && !step_infolevel(contextptr)) {
        const vecteur & p = *e._SYMBptr->feuille._VECTptr;
        if (p.size() == 2 && p[0] == vars && p[1].type == _INT_ && !p[1].subtype && p[1].val > 0) {
          const int degree = p[1].val;
          if (n > degree)
            return zero;
          if (n <= 256) {
            gen coefficient = degree;
            for (int j = 1; j < n; ++j) {
              if (ctrl_c || interrupted)
                return undef;
              coefficient = coefficient * gen(degree - j);
            }
            return degree == n ? coefficient : coefficient * pow(vars, degree - n, contextptr);
          }
        }
      }
      gen ecopie(e);
      int remaining = n;
      while (cas_derivative_step(n, remaining)) {
        if (ctrl_c || interrupted)
          return undef;
        if (remaining != n && taille(ecopie, 2049) > 2048)
          break;
        gen eprime = derive(ecopie, vars, contextptr);
        if (vars.type == _IDNT && zero_derivative(eprime))
          return eprime;
        eprime = ratnormal(eprime, contextptr);
        if (is_undef(eprime))
          return eprime;
        if ((eprime.type == _SYMB) && (eprime._SYMBptr->sommet == at_derive))
          break;
        ecopie = eprime;
        --remaining;
      }
      if (!remaining)
        return ecopie;
      return symbolic(at_derive, makesequence(ecopie, vars, remaining));
    }
    // multi-index derivation
    if (nderiv.type != _VECT || vars.type != _VECT)
      return gensizeerr(gettext("derive.cc/derive"));
    int s = int(nderiv._VECTptr->size());
    if (s != signed(vars._VECTptr->size()))
      return gensizeerr(gettext("derive.cc/derive"));
    int j = 0;
    gen ecopie(e);
    for (; j < s; ++j) {
      ecopie = derive(ecopie, (*vars._VECTptr)[j], (*nderiv._VECTptr)[j], contextptr);
    }
    return ecopie;
  }

  gen symb_derive(const gen & a) {
    return symbolic(at_derive, a);
  }

  gen symb_derive(const gen & a, const gen & b) {
    return symbolic(at_derive, gen(makevecteur(a, b), _SEQ__VECT));
  }

  gen symb_derive(const gen & a, const gen & b, const gen & c) {
    if (is_zero(c))
      return a;
    if (is_one(c))
      return symb_derive(a, b);
    return symbolic(at_derive, gen(makevecteur(a, b, c), _SEQ__VECT));
  }

  static gen derive_prepared(const vecteur & v, bool implicit, GIAC_CONTEXT);

  // A decimal factor can turn pi/2.0 into a rounded double before the
  // fold test. Only use a literal with an identical floating round trip.
  // Never evaluate a user call or variable binding twice.
  static gen derivative_point(const gen & binding, const gen & point, GIAC_CONTEXT) {
    if (!binding.is_symb_of_sommet(at_equal) || binding._SYMBptr->feuille.type != _VECT ||
        binding._SYMBptr->feuille._VECTptr->size() != 2)
      return point;
    const gen & raw = binding._SYMBptr->feuille._VECTptr->back();
    if (raw.type != _DOUBLE_ && (taille(raw, 17) > 16 || !contains(raw, cst_pi)))
      return point;
    gen candidate = exact(raw, contextptr);
    unsigned budget = 16;
    if (!conditional_pure_constant(candidate, budget, 0))
      return point;
    gen back = evalf_double(candidate, 1, contextptr);
    if (back.type != _DOUBLE_ || back._DOUBLE_val != point._DOUBLE_val)
      return point;
    return eval(candidate, 1, contextptr);
  }

  gen _derive(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    if (is_equal(args))
      return apply_to_equal(args, _derive, contextptr);
#ifndef NSPIRE
    if (calc_mode(contextptr) == 1 && args.type != _VECT)
      return _derive(makesequence(args, ggb_var(args)), contextptr);
#endif
    vecteur v;
    if (args.type == _VECT && args.subtype == _POLY1__VECT)
      return gen(derivative(*args._VECTptr), _POLY1__VECT);
    if (args.type == _VECT)
      v = plotpreprocess(gen(*args._VECTptr, _SEQ__VECT), contextptr);
    else {
      if (args.type == _IDNT) { // special handling for x(t):=t^2; x'
        gen tmp = eval(args, 1, contextptr);
        if (tmp != args)
          return _derive(tmp, contextptr);
      }
      v = plotpreprocess(makesequence(args, vx_var), contextptr);
    }
    if (v.size() > 1 && v[1].is_symb_of_sommet(at_unquote))
      v[1] = eval(v[1], 1, contextptr);
    if (is_undef(v))
      return v;
    // Both diff(f,x=a) and diff(f,x,x=a) quote x during preprocessing.
    // Differentiate before substituting, without evaluating f a second time.
    bool short_point = v.size() >= 2 && v[1].is_symb_of_sommet(at_equal);
    if (short_point || (v.size() >= 3 && v.back().is_symb_of_sommet(at_equal))) {
      gen eq = (short_point ? v[1] : v.back())._SYMBptr->feuille;
      if (eq.type != _VECT || eq._VECTptr->size() != 2)
        return gensizeerr(contextptr);
      const gen & x = eq._VECTptr->front();
      gen point = eq._VECTptr->back();
      if (short_point) {
        if (x.type != _IDNT || v.size() > 3 || (v.size() == 3 && v[2].type != _INT_))
          return gensizeerr(contextptr);
        v[1] = x;
      } else
        v.pop_back();
      if (v.size() == 3 && v[2].type == _INT_ && v[2].val < 0)
        return gensizeerr(contextptr);
      if (is_inf(point) || is_undef(point))
        return undef;
      if (x.type == _IDNT && point.type == _VECT)
        return gendimerr(contextptr);
      gen d = derive_prepared(v, false, contextptr);
      // A sign rule for a real variable cannot be continued to a complex point.
      if (has_i(point) && !complex_mode(contextptr) && !complex_variables(contextptr) &&
          x.type == _IDNT) {
        vecteur signs = lop(d, at_sign);
        for (unsigned j = 0; j < signs.size(); ++j)
          if (depend(signs[j], *x._IDNTptr))
            return undef;
      }
      if (point.type == _DOUBLE_ && args.type == _VECT && args._VECTptr->size() >= 2 &&
          has_op(d, *at_when) && (has_op(d, *at_sin) || has_op(d, *at_cos)))
        point = derivative_point(short_point ? (*args._VECTptr)[1] : args._VECTptr->back(), point,
                                 contextptr);
      // Keep the inactive branch unevaluated, even if it has a pole at a.
      gen value = has_op(d, *at_when) || has_op(d, *at_piecewise)
                      ? eval(quotesubst(d, x, point, contextptr), 1, contextptr)
                      : subst(d, x, point, false, contextptr);
      return is_inf(value) ? undef : value;
    }
    return derive_prepared(v, args.type != _VECT, contextptr);
  }

  static gen derive_prepared(const vecteur & v, bool implicit, GIAC_CONTEXT) {
    if (step_infolevel(contextptr) && v.size() == 2 && v[0].type == _SYMB)
      gprintf(step_derive_header, gettext("===== Derive %gen with respect to %gen ====="),
              makevecteur(v[0], v[1]), contextptr);
    gen var, res;
    if (implicit && is_algebraic_program(v[0], var, res)) {
      if (var.type == _VECT && var.subtype == _SEQ__VECT && var._VECTptr->size() == 1)
        var = var._VECTptr->front();
      res = derive(res, var, contextptr);
      return symbolic(at_program, makesequence(var, 0, res));
    }
    int s = int(v.size());
    if ((s == 2 || (s == 3 && v[2].type == _INT_ && !v[2].subtype)) &&
        school_differentiate(v[0], v[1], s == 2 ? 1 : v[2].val, res, contextptr))
      return res;
    if (s == 2) {
      if (v[1].type == _VECT && v[1].subtype == _SEQ__VECT) {
        vecteur & w = *v[1]._VECTptr;
        int ss = int(w.size());
        gen res = v[0];
        for (int i = 0; i < ss; ++i)
          res = ratnormal(derive(res, w[i], contextptr), contextptr);
        return res;
      }
      if (v[0].type == _SPOL1) {
        sparse_poly1 res = *v[0]._SPOL1ptr;
        sparse_poly1::iterator it = res.begin(), itend = res.end();
        for (; it != itend; ++it) {
          gen e = it->exponent;
          it->coeff = it->coeff * e;
          it->exponent = e - 1;
        }
        return res;
      }
      if (implicit && v[0].type == _VECT && v[0].subtype == _POLY1__VECT)
        return gen(derivative(*v[0]._VECTptr), _POLY1__VECT);
      return derive(v[0], v[1], contextptr);
    }
    if (s == 3 && (v[2].type == _INT_ || (v[2].type == _VECT && v[2].subtype != _SEQ__VECT)))
      return derive(v[0], v[1], v[2], contextptr);
    if (s < 3)
      return gensizeerr(contextptr);
    const_iterateur it = v.begin() + 1, itend = v.end();
    res = v[0];
    for (; it != itend; ++it)
      res = ratnormal(_derive(gen(makevecteur(res, *it), _SEQ__VECT), contextptr), contextptr);
    return res;
  }
  // "unary" version
  gen step_derive(const gen & args, GIAC_CONTEXT) {
    if (step_infolevel(contextptr))
      ++step_infolevel(contextptr);
    gen res;
#ifndef NO_STDEXCEPT
    try {
      res = _derive(args, contextptr);
    } catch (std::runtime_error & e) {
      last_evaled_argptr(contextptr) = NULL;
      res = string2gen(e.what(), false);
      res.subtype = -1;
    }
#else
  res = _derive(args, contextptr);
#endif
    if (step_infolevel(contextptr))
      --step_infolevel(contextptr);
    return res;
  }
  gen _diff(const gen & g, GIAC_CONTEXT) {
    return _derive(g, contextptr);
  }
  static const char _derive_s[] = "diff";
  static string printasderive(const gen & feuille, const char * sommetstr, GIAC_CONTEXT) {
    if (feuille.type != _VECT) {
      if (feuille.type >= _POLY && feuille.type != _IDNT)
        return "(" + feuille.print() + ")'";
      return feuille.print() + "'";
    }
    return sommetstr + ("(" + feuille.print(contextptr) + ")");
  }
  static string texprintasderive(const gen & feuille, const char * sommetstr, GIAC_CONTEXT) {
    if (feuille.type != _VECT)
      return gen2tex(feuille, contextptr) + "'";
    return "\\frac{\\partial \\left(" + gen2tex(feuille._VECTptr->front(), contextptr) +
           "\\right)}{\\partial " + gen2tex(feuille._VECTptr->back(), contextptr) + "}";
  }
  static define_unary_function_eval4_quoted(__derive, &step_derive, _derive_s, printasderive,
                                            texprintasderive);
  define_unary_function_ptr5(at_derive, alias_at_derive, &__derive, _QUOTE_ARGUMENTS, true);

  gen _grad(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    if (args.type != _VECT)
      return gensizeerr(contextptr);
    if (args._VECTptr->size() == 3) {
      gen opt = args._VECTptr->back();
      if (opt.is_symb_of_sommet(at_equal) &&
          (opt._SYMBptr->feuille[0] == at_coordonnees ||
           (opt._SYMBptr->feuille[0].type == _INT_ && opt._SYMBptr->feuille[0].val == _COORDS))) {
        gen coord = (*args._VECTptr)[1];
        gen res = _derive(makesequence(args._VECTptr->front(), coord), contextptr);
        if (res.type == _VECT) {
          vecteur resv = *res._VECTptr;
          if (opt._SYMBptr->feuille[1] == at_sphere && resv.size() == 3) {
            resv[1] = resv[1] / coord[0];
            resv[2] = resv[2] / (coord[0] * sin(coord[1], contextptr));
            return resv;
          }
          if (opt._SYMBptr->feuille[1] == at_cylindre && resv.size() >= 2) {
            resv[1] = resv[1] / coord[0];
            return resv;
          }
        }
      }
    }
    if (args._VECTptr->size() != 2)
      return gensizeerr(contextptr);
    return _derive(args, contextptr);
  }
  static const char _grad_s[] = "grad";
  static define_unary_function_eval_quoted(__grad, &_grad, _grad_s);
  define_unary_function_ptr5(at_grad, alias_at_grad, &__grad, _QUOTE_ARGUMENTS, true);

  gen critical(const gen & g, bool extrema_only, GIAC_CONTEXT) {
    gen arg, var;
    if (g.type != _VECT) {
      arg = g;
      var = ggb_var(arg);
    } else {
      if (g.subtype != _SEQ__VECT || g._VECTptr->size() < 2)
        return gensizeerr(contextptr);
      arg = g._VECTptr->front();
      var = (*g._VECTptr)[1];
    }
    int savestep = step_infolevel(contextptr);
    gprintf(gettext("===== Critical points for %gen ====="), makevecteur(arg), contextptr);
    step_infolevel(contextptr) = 0;
    gen d = _derive(makesequence(arg, var), contextptr);
    gen deq = _equal(makesequence(d, 0 * var), contextptr);
    // *logptr(contextptr) << "Critical points for "<< arg <<": solving " << deq << " with respect to " << var << '\n';
    int c = calc_mode(contextptr);
    calc_mode(0, contextptr);
    gen s = _solve(makesequence(deq, var), contextptr);
    step_infolevel(contextptr) = savestep;
    gprintf(step_extrema1,
            gettext("Derivative of %gen with respect to %gen is %gen\nSolving %gen with respect to "
                    "%gen answer %gen"),
            makevecteur(arg, var, d, deq, var, s.type == _VECT ? change_subtype(s, _SEQ__VECT) : s),
            contextptr);
    calc_mode(c, contextptr);
    vecteur ls = lidnt(s);
    for (int i = 0; i < int(ls.size()); ++i) {
      if (ls[i] == var || (var.type == _VECT && equalposcomp(*var._VECTptr, ls[i])))
        return gensizeerr(gettext("solve error while finding critical points"));
    }
    if (s.type == _VECT) {
      vecteur res;
      step_infolevel(contextptr) = 0;
      gen d2 = _derive(makesequence(d, var), contextptr);
      step_infolevel(contextptr) = savestep;
      gprintf(step_extrema2, gettext("Hessian at %gen : %gen"), makevecteur(var, d2), contextptr);
      // *logptr(contextptr) << "Hessian " << d2 << '\n';
      vecteur v = *s._VECTptr;
      int vs = int(v.size());
      for (int i = 0; i < vs; ++i) {
        gen g = simplify(subst(d2, var, v[i], false, contextptr), contextptr);
        gprintf(step_extrema3, gettext("Hessian at %gen : %gen"), makevecteur(v[i], g), contextptr);
        // *logptr(contextptr) << "Hessian at " << v[i] << ": " << g << '\n';
        if (ckmatrix(g)) {
          g = evalf(g, 1, contextptr);
          if (g.type != _VECT || !is_numericm(*g._VECTptr, true)) {
            gprintf(step_extrema4, gettext("%gen critical point (unknown type)"), makevecteur(v[i]),
                    contextptr);
            // *logptr(contextptr) << v[i] << " critical point (unknown type)" << '\n';
            continue;
          }
          vecteur w = megvl(*g._VECTptr, contextptr);
          if (!ckmatrix(w)) {
            gprintf(step_extrema4, gettext("%gen critical point (unknown type)"), makevecteur(v[i]),
                    contextptr);
            // *logptr(contextptr) << v[i] << " critical point (unknown type)" << '\n';
            continue;
          }
          int j = 0, ws = int(w.size());
          for (; j < ws; ++j) {
            if (is_zero(w[0][0])) {
              gprintf(step_extrema5, gettext("%gen critical point (0 as eigenvalue) %gen"),
                      makevecteur(v[i], _diag(w, contextptr)), contextptr);
              // *logptr(contextptr) << v[i] << " critical point (0 as eigenvalue) " << _diag(w,contextptr) << '\n';
              break;
            }
            if (is_positive(-w[0][0] * w[j][j], contextptr)) {
              gprintf(step_extrema5,
                      gettext("%gen is a saddle point (2 eigenvalues with opposite sign) %gen"),
                      makevecteur(v[i], _diag(w, contextptr)), contextptr);
              // *logptr(contextptr) << v[i] << " saddle point (2 eigenvalues with opposite sign) " << _diag(w,contextptr) << '\n';
              break;
            }
          }
          if (j == ws) {
            res.push_back(v[i]);
            if (is_positive(w[0][0], contextptr)) {
              gprintf(step_extrema6, gettext("%gen is a local minimum %gen"),
                      makevecteur(v[i], _diag(w, contextptr)), contextptr);
              // *logptr(contextptr) << v[i] << " local minimum " << _diag(w,contextptr) << '\n';
            } else {
              gprintf(step_extrema6, gettext("%gen is a local maximum %gen"),
                      makevecteur(v[i], _diag(w, contextptr)), contextptr);
              // *logptr(contextptr) << v[i] << " local maximum " << _diag(w,contextptr) << '\n';
            }
          }
          continue;
        } // end multi-dimension
        int d = 2;
        gen curd = d2;
        if (is_zero(g)) {
          for (++d; d < NEWTON_DEFAULT_ITERATION; ++d) {
            curd = ratnormal(_derive(makesequence(curd, var), contextptr), contextptr);
            g = simplify(subst(curd, var, v[i], false, contextptr), contextptr);
            if (!is_zero(g))
              break;
          }
        }
        if (d % 2 == 0 && is_strictly_positive(g, contextptr)) {
          gprintf(step_extrema7, gettext("%gen is a local minimum"), makevecteur(v[i]), contextptr);
          // *logptr(contextptr) << v[i] << " local minimum" << '\n';
          res.push_back(v[i]);
          continue;
        }
        if (d % 2 == 0 && is_strictly_positive(-g, contextptr)) {
          gprintf(step_extrema7, gettext("%gen is a local maximum"), makevecteur(v[i]), contextptr);
          // *logptr(contextptr) << v[i] << " local maximum" << '\n';
          res.push_back(v[i]);
          continue;
        }
        if (d == NEWTON_DEFAULT_ITERATION) {
          gprintf(step_extrema4, gettext("%gen is a critical point (unknown type)"),
                  makevecteur(v[i]), contextptr);
          //*logptr(contextptr) << v[i] << " critical point (unknown type)" << '\n';
        } else {
          gprintf(step_extrema8, gettext("%gen is an inflection point"), makevecteur(v[i]),
                  contextptr);
          // *logptr(contextptr) << v[i] << " inflection point" << '\n';
        }
      }
      if (extrema_only)
        return res;
      else
        return s;
    } else
      return s;
  }

#if defined USE_GMP_REPLACEMENTS || defined GIAC_GGB
  gen _extrema(const gen & g, GIAC_CONTEXT) {
    return critical(g, true, contextptr);
  }
  static const char _extrema_s[] = "extrema";
  static define_unary_function_eval_quoted(__extrema, &_extrema, _extrema_s);
  define_unary_function_ptr5(at_extrema, alias_at_extrema, &__extrema, _QUOTE_ARGUMENTS, true);
#endif

  gen _critical(const gen & g, GIAC_CONTEXT) {
    return critical(g, false, contextptr);
  }
  static const char _critical_s[] = "critical";
  static define_unary_function_eval_quoted(__critical, &_critical, _critical_s);
  define_unary_function_ptr5(at_critical, alias_at_critical, &__critical, _QUOTE_ARGUMENTS, true);

  // FIXME: This should not use any temporary identifier
  // Should define the identity operator and write again all rules here
  // NB: It requires all D operators for functions to be functions!
  gen _function_diff(const gen & g, GIAC_CONTEXT) {
    if (g.type == _STRNG && g.subtype == -1)
      return g;
    if (g.is_symb_of_sommet(at_function_diff)) {
      gen & f = g._SYMBptr->feuille;
      return symbolic(
          at_of, makesequence(gen(symbolic(at_composepow, makesequence(at_function_diff, 2))), f));
    }
    if (g.is_symb_of_sommet(at_of)) {
      gen & f = g._SYMBptr->feuille;
      if (f.type == _VECT && f._VECTptr->size() == 2) {
        gen & f1 = f._VECTptr->front();
        gen & f2 = f._VECTptr->back();
        if (f1.is_symb_of_sommet(at_composepow)) {
          gen & f1f = f1._SYMBptr->feuille;
          if (f1f.type == _VECT && f1f._VECTptr->size() == 2 &&
              f1f._VECTptr->front() == at_function_diff) {
            return symbolic(
                at_of,
                makesequence(gen(symbolic(at_composepow, makesequence(at_function_diff,
                                                                      f1f._VECTptr->back() + 1))),
                             f2));
          }
        }
      }
    }
    identificateur _tmpi(" _x");
    gen _tmp(_tmpi);
    gen dg(derive(g(_tmp, contextptr), _tmp, contextptr));
    if (lop(dg, at_derive).empty()) {
      identificateur tmpi(" x");
      gen tmp(tmpi);
      _tmp = quotesubst(dg, _tmp, tmp, contextptr);
      if (dg.type == _VECT)
        _tmp = makevecteur(_tmp);
      gen res = symb_program(tmp, zero, _tmp, contextptr);
      return res;
    }
    return symbolic(at_function_diff, g);
  }
  static const char _function_diff_s[] = "function_diff";
  static define_unary_function_eval(__function_diff, &_function_diff, _function_diff_s);
  define_unary_function_ptr5(at_function_diff, alias_at_function_diff, &__function_diff, 0, true);

  static const char _fonction_derivee_s[] = "fonction_derivee";
  static define_unary_function_eval(__fonction_derivee, &_function_diff, _fonction_derivee_s);
  define_unary_function_ptr5(at_fonction_derivee, alias_at_fonction_derivee, &__fonction_derivee, 0,
                             true);

  gen _implicit_diff(const gen & args, GIAC_CONTEXT) {
    if (is_undef(args))
      return args;
    if (args.type != _VECT || (args._VECTptr->size() != 3 && args._VECTptr->size() != 4))
      return gensizeerr(contextptr);
    int ndiff = 1;
    if (args._VECTptr->size() == 4) {
      gen g = args._VECTptr->back();
      if (!is_integral(g) || g.type != _INT_ || g.val < 1 || g.val > 6)
        return gensizeerr(contextptr);
      ndiff = g.val;
    }
    gen eq(remove_equal(args._VECTptr->front())), x((*args._VECTptr)[1]), y((*args._VECTptr)[2]);
    if (eq.type == _VECT || x.type != _IDNT || y.type != _IDNT || x == y || taille(eq, 384) >= 384)
      return gensizeerr(contextptr);
    // The implicit function rule is local, on the branch F_y != 0.
    gen fy = derive(eq, y, contextptr);
    if (is_zero(fy, contextptr) || is_undef(fy))
      return undef;
    gen yprime = -derive(eq, x, contextptr) / fy;
    if (ndiff == 1)
      return yprime;
    gen yn = yprime;
    for (int n = 2; n <= ndiff; ++n) {
      if (ctrl_c || interrupted || taille(yn, 384) >= 384 || is_undef(yn))
        return gensizeerr(contextptr);
      yn = ratnormal(derive(yn, x, contextptr) + derive(yn, y, contextptr) * yprime, contextptr);
    }
    return yn;
  }
  static const char _implicit_diff_s[] = "implicit_diff";
  static define_unary_function_eval(__implicit_diff, &_implicit_diff, _implicit_diff_s);
  define_unary_function_ptr5(at_implicit_diff, alias_at_implicit_diff, &__implicit_diff, 0, true);

  // The two Giac spellings use different argument orders. The compact
  // calculator supports one constraint and one dependent variable.
  gen _implicitdiff(const gen & args, GIAC_CONTEXT) {
    if (args.type != _VECT || (args._VECTptr->size() != 3 && args._VECTptr->size() != 4))
      return gensizeerr(contextptr);
    vecteur v(*args._VECTptr);
    if (v.size() == 4 && v[3].type == _IDNT && v[3] == v[2])
      v[3] = 2;
    gen x = v[2];
    v[2] = v[1];
    v[1] = x;
    return _implicit_diff(gen(v, _SEQ__VECT), contextptr);
  }
  static const char implicitdiff_name[] = "implicitdiff";
  static define_unary_function_eval(implicitdiff_fn, &_implicitdiff, implicitdiff_name);
  define_unary_function_ptr5(at_implicitdiff, alias_at_implicitdiff, &implicitdiff_fn, 0, true);

  // mode==0 for domain, ==1 for singular values
  void domain(const gen & f, const gen & x, vecteur & eqs, vecteur & excluded, int mode,
              GIAC_CONTEXT) {
    vecteur v = lvarxwithinv(f, x, contextptr);
    lvar(f, v);
    for (int i = 0; i < int(v.size()); ++i) {
      gen g = v[i];
      if (g.is_symb_of_sommet(at_nop))
        g = g._SYMBptr->feuille;
      if (is_constant_wrt(g, x, contextptr))
        continue;
      if (g.type != _SYMB)
        continue;
      gen gf = g._SYMBptr->feuille;
      domain(gf, x, eqs, excluded, mode, contextptr);
      unary_function_ptr & u = g._SYMBptr->sommet;
      if (u == at_inv || u == at_Ei || (mode == 1 && (u == at_ln || u == at_log10 || u == at_Ci))) {
        excluded = mergevecteur(
            excluded, gen2vecteur(_solve(makesequence(symb_equal(gf, 0), x), contextptr)));
        continue;
      }
      if (u == at_pow) {
        if (mode == 1) {
          excluded = mergevecteur(
              excluded, gen2vecteur(_solve(makesequence(symb_equal(gf[0], 0), x), contextptr)));
          continue;
        }
        if (is_constant_wrt(gf[1], x, contextptr) && is_greater(gf[1], 0, contextptr))
          eqs.push_back(symb_superieur_egal(gf[0], 0));
        else
          eqs.push_back(symb_superieur_strict(gf[0], 0));
        continue;
      }
      if (u == at_ln || u == at_log10 || u == at_Ci) {
        eqs.push_back(symb_superieur_strict(gf, 0));
        continue;
      }
      if (u == at_acosh) {
        if (mode == 1)
          excluded = mergevecteur(
              excluded, gen2vecteur(_solve(makesequence(symb_equal(gf, 0), x), contextptr)));
        else
          eqs.push_back(symb_superieur_egal(gf, 1));
        continue;
      }
      if (u == at_asin || u == at_acos || u == at_atanh) {
        if (mode == 1)
          excluded = mergevecteur(
              excluded, gen2vecteur(_solve(makesequence(symb_equal(pow(gf, 2, contextptr), 1), x),
                                           contextptr)));
        else
          eqs.push_back(symb_inferieur_egal(pow(gf, 2, contextptr), 1));
        continue;
      }
      if (u == at_tan) {
        excluded = mergevecteur(
            excluded,
            gen2vecteur(_solve(makesequence(symb_equal(symb_cos(gf), 0), x), contextptr)));
        continue;
      }
      if (u == at_sin || u == at_cos || u == at_exp || u == at_atan)
        continue;
      if (u == at_sinh || u == at_cosh || u == at_tanh)
        continue;
      if (u == at_floor || u == at_ceil || u == at_round || u == at_abs || u == at_sign ||
          u == at_max || u == at_min)
        continue;
      *logptr(contextptr) << g << gettext(" function not supported, doing like if it was defined")
                          << '\n';
    }
  }
  gen domain(const gen & f, const gen & x, int mode, GIAC_CONTEXT) {
    // domain of expression f with respect to variable x
    if (x.type != _IDNT) {
      gen domainx(identificateur("domainx"));
      return domain(subst(f, x, domainx, false, contextptr), domainx, mode, contextptr);
    }
    vecteur eqs, excluded, res;
    bool b = complex_mode(contextptr);
    complex_mode(false, contextptr);
#ifndef NO_STDEXCEPT
    try {
#endif
      domain(f, x, eqs, excluded, mode, contextptr);
      res = gen2vecteur(_solve(makesequence(eqs, x), contextptr));
#ifndef NO_STDEXCEPT
    } catch (std::runtime_error & e) {
      last_evaled_argptr(contextptr) = NULL;
      *logptr(contextptr) << e.what() << '\n';
    }
#endif
    complex_mode(b, contextptr);
    comprim(excluded);
    if (mode == 1)
      return excluded;
    if (excluded.empty())
      return res.size() == 1 ? res.front() : res;
    vecteur tmp;
    for (int i = 0; i < int(excluded.size()); ++i) {
      tmp.push_back(symbolic(at_different, makesequence(x, excluded[i])));
    }
    if (res.size() == 1 && res.front() == x)
      return tmp.size() == 1 ? tmp.front() : symbolic(at_and, gen(tmp, _SEQ__VECT));
    else {
      // check if excluded values are solutions inside res
      for (int i = 0; i < int(res.size()); ++i) {
        for (int j = 0; j < int(excluded.size()); ++j) {
          gen resi = subst(res[i], x, excluded[j], false, contextptr);
          resi = eval(resi, 1, contextptr);
          if (is_zero(resi))
            continue;
          if (!res[i].is_symb_of_sommet(at_and)) {
            res[i] = symbolic(at_and, makesequence(res[i], tmp[j]));
            continue;
          }
          vecteur v = gen2vecteur(res[i]._SYMBptr->feuille);
          v.push_back(tmp[j]);
          res[i] = symbolic(at_and, gen(v, _SEQ__VECT));
        }
      }
      return res;
    }
    // not reached
    if (res.size() == 1) {
      tmp.insert(tmp.begin(), res.front());
      return symbolic(at_and, gen(tmp, _SEQ__VECT));
    }
    tmp.insert(tmp.begin(), symbolic(at_ou, gen(res, _SEQ__VECT)));
    return symbolic(at_and, gen(tmp, _SEQ__VECT));
  }
  gen _domain(const gen & args, GIAC_CONTEXT) {
    if (is_undef(args))
      return args;
    if (args.type != _VECT || args.subtype != _SEQ__VECT)
      return domain(args, vx_var, 0, contextptr);
    vecteur v = *args._VECTptr;
    if (v.size() < 2)
      return gensizeerr(contextptr);
    if (is_integral(v[1]))
      v.insert(v.begin() + 1, vx_var);
    if (v.size() == 2)
      v.push_back(0);
    if (v[2].type != _INT_)
      return gensizeerr(contextptr);
    return domain(v[0], v[1], v[2].val, contextptr);
  }
  static const char _domain_s[] = "domain";
  static define_unary_function_eval(__domain, &_domain, _domain_s);
  define_unary_function_ptr5(at_domain, alias_at_domain, &__domain, 0, true);

#ifndef NO_NAMESPACE_GIAC
} // namespace giac
#endif // ndef NO_NAMESPACE_GIAC
