// -*- mode:C++ ; compile-command: "g++-3.4 -I.. -DHAVE_CONFIG_H -DIN_GIAC -g -c subst.cc" -*-
int confirm(const char * msg1, const char * msg2, bool acexit = false);
#include "giacPCH.h"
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
#include "subst.h"
#include "symbolic.h"
#include "sym2poly.h"
#include "unary.h"
#include "usual.h"
#include "derive.h"
#include "intg.h"
#include "prog.h"
#include "lin.h"
#include "solve.h"
#include "plot.h"
#include "modpoly.h"
#include "maple.h"
#include "ti89.h"
#include "alg_ext.h"
#include "giacintl.h"
#include "equation_normalize.h"
#include "conditional_eval.h"

#ifndef NO_NAMESPACE_GIAC
namespace giac {
#endif // ndef NO_NAMESPACE_GIAC

  gen checkanglemode(GIAC_CONTEXT) {
    if (!angle_radian(contextptr))
      //grad
      return gensizeerr(gettext("This function works only in radian mode"));
    return 0;
  }

  // bool quote_subst=false;
  /*
  static vector <const unary_function_ptr *> merge(const vector <const unary_function_ptr *>& v,const vector <const unary_function_ptr *> & w){
    vector <const unary_function_ptr *> res(v);
    vector <const unary_function_ptr *>::const_iterator it=w.begin(),itend=w.end();
    for (;it!=itend;++it){
      res.push_back(*it);
    }
    return res;
  }

  static vector <gen_op> merge(const vector <gen_op>& v,const vector <gen_op> & w){
    vector <gen_op> res(v);
    vector <gen_op>::const_iterator it=w.begin(),itend=w.end();
    for (;it!=itend;++it){
      res.push_back(*it);
    }
    return res;
  }
  */

  // sin, cos, tan in terms of tan(x/2)
  gen sin2tan2(const gen & e, GIAC_CONTEXT) {
    gen a = symb_tan(rdiv(e, plus_two, contextptr));
    return rdiv(plus_two * a, pow(a, 2) + 1, contextptr);
  }

  gen cos2tan2(const gen & e, GIAC_CONTEXT) {
    gen a = symb_tan(rdiv(e, plus_two, contextptr));
    return rdiv(1 - pow(a, 2), pow(a, 2) + 1, contextptr);
  }

  gen tan2tan2(const gen & e, GIAC_CONTEXT) {
    gen a = symb_tan(rdiv(e, plus_two, contextptr));
    return rdiv(plus_two * a, 1 - pow(a, 2), contextptr);
  }

  // hyperbolic trig to exp
  gen sinh2exp(const gen & e, GIAC_CONTEXT) {
    gen a = exp(e, contextptr);
    return rdiv(a - inv(a, contextptr), plus_two, contextptr);
  }

  gen cosh2exp(const gen & e, GIAC_CONTEXT) {
    gen a = exp(e, contextptr);
    return rdiv(a + inv(a, contextptr), plus_two, contextptr);
  }

  gen tanh2exp(const gen & e, GIAC_CONTEXT) {
    gen a = exp(2 * e, contextptr); // pow(exp(e,contextptr),2);
    return rdiv(a - plus_one, a + plus_one, contextptr);
  }

  // trig to exp
  gen degtorad(const gen & g, GIAC_CONTEXT) {
    if (angle_radian(contextptr))
      return g;
    return g * deg2rad_e;
  }
  gen radtodeg(const gen & g, GIAC_CONTEXT) {
    if (angle_radian(contextptr))
      return g;
    return g * gen(180) / cst_pi;
  }
  //grad (next few commands
  gen angletorad(const gen & g, GIAC_CONTEXT) {
    if (angle_radian(contextptr))
      return g;
    else if (angle_degree(contextptr))
      return g * deg2rad_e;
    else
      return g * grad2rad_e;
  }
  gen radtoangle(const gen & g, GIAC_CONTEXT) {
    if (angle_radian(contextptr))
      return g;
    else if (angle_degree(contextptr))
      return g * gen(180) / cst_pi;
    else
      return g * gen(200) / cst_pi;
  }
  gen sin2exp(const gen & e, GIAC_CONTEXT) {
    gen a = expi(angletorad(e, contextptr), contextptr);
    return rdiv(a - inv(a, contextptr), plus_two * cst_i, contextptr);
  }
  gen cos2exp(const gen & e, GIAC_CONTEXT) {
    gen a = expi(angletorad(e, contextptr), contextptr);
    return rdiv(a + inv(a, contextptr), plus_two, contextptr);
  }
  gen tan2exp(const gen & e, GIAC_CONTEXT) {
    gen a = pow(expi(angletorad(e, contextptr), contextptr), 2);
    return rdiv(a - plus_one, cst_i * (a + plus_one), contextptr);
  }

  gen exp2sincos(const gen & e, GIAC_CONTEXT) {
    gen a = re(e, contextptr), b = im(e, contextptr);
    return exp(a, contextptr) * gen(cos(radtoangle(b, contextptr), contextptr),
                                    sin(radtoangle(b, contextptr), contextptr));
  }

  gen tantosincos(const gen & e, GIAC_CONTEXT) {
    return rdiv(symb_sin(e), symb_cos(e), contextptr);
  }

  gen tantosincos2(const gen & e, GIAC_CONTEXT) {
    gen e2 = ratnormal(2 * e, contextptr);
    return rdiv(symb_sin(e2), (1 + symb_cos(e2)), contextptr);
  }

  gen tantocossin2(const gen & e, GIAC_CONTEXT) {
    gen e2 = ratnormal(2 * e, contextptr);
    return rdiv((1 - symb_cos(e2)), symb_sin(e2), contextptr);
  }

  gen asintoacos(const gen & e, GIAC_CONTEXT) {
    if (angle_radian(contextptr))
      return cst_pi_over_2 - acos(e, contextptr);
    else if (angle_degree(contextptr))
      return 90 - acos(e, contextptr);
    //grad
    else
      return 100 - acos(e, contextptr);
  }

  gen acostoasin(const gen & e, GIAC_CONTEXT) {
    if (angle_radian(contextptr))
      return cst_pi_over_2 - asin(e, contextptr);
    else if (angle_degree(contextptr))
      return 90 - asin(e, 0);
    //grad
    else
      return 90 - asin(e, 0);
  }

  gen asintoatan(const gen & e, GIAC_CONTEXT) {
    return symb_atan(rdiv(e, sqrt(1 - pow(e, plus_two, contextptr), contextptr), contextptr));
  }

  gen atantoasin(const gen & e, GIAC_CONTEXT) {
    return symb_asin(rdiv(e, sqrt(1 + pow(e, plus_two, contextptr), contextptr), contextptr));
  }

  gen acostoatan(const gen & e, GIAC_CONTEXT) {
    return cst_pi_over_2 - asintoatan(e, contextptr);
  }

  gen atantoacos(const gen & e, GIAC_CONTEXT) {
    return _asin2acos(atantoasin(e, contextptr), contextptr);
  }

  gen asin2ln(const gen & g_orig, GIAC_CONTEXT) {
    //grad
    gen g = angletorad(g_orig, contextptr);
    return cst_i * ln(g + sqrt(pow(g, 2) - 1, contextptr), contextptr) + cst_pi_over_2;
  }

  gen acos2ln(const gen & g_orig, GIAC_CONTEXT) {
    //grad
    gen g = angletorad(g_orig, contextptr);
    return -cst_i * ln(g + sqrt(pow(g, 2) - 1, contextptr), contextptr);
  }

  gen atan2ln(const gen & g_orig, GIAC_CONTEXT) {
    //grad
    gen g = angletorad(g_orig, contextptr);
    return rdiv(cst_i * ln(rdiv(cst_i + g, cst_i - g), contextptr), plus_two, contextptr);
  }

  // g=[base, exponant]
  gen trigcospow(const gen & g0, GIAC_CONTEXT) {
    gen g(g0);
    if (g.type != _VECT)
      return gensizeerr(contextptr);
    g.subtype = _SEQ__VECT;
    vecteur & v = *g._VECTptr;
    gen & base = v.front();
    gen & expo = v.back();
    if ((base.type != _SYMB) || (expo.type != _INT_))
      return symb_pow(g);
    gen tmpcos = symb_cos(base._SYMBptr->feuille);
    int ediv = expo.val / 2, emod = expo.val % 2;
    if (base._SYMBptr->sommet == at_sin)
      return pow(1 - pow(tmpcos, 2), ediv) * pow(base, emod);
    if (base._SYMBptr->sommet == at_tan) {
      gen tmp = pow(tmpcos, 2);
      tmp = rdiv(plus_one, tmp, contextptr) - plus_one; // 1/ cos^2 -1
      return pow(tmp, ediv) * pow(rdiv(symb_sin(base._SYMBptr->feuille), tmpcos, contextptr), emod);
    }
    return symb_pow(g);
  }

  gen trigsinpow(const gen & g0, GIAC_CONTEXT) {
    gen g(g0);
    if (g.type != _VECT)
      return gensizeerr(contextptr);
    g.subtype = _SEQ__VECT;
    vecteur & v = *g._VECTptr;
    gen & base = v.front();
    gen & expo = v.back();
    if ((base.type != _SYMB) || (expo.type != _INT_))
      return symb_pow(g);
    gen tmpsin = symb_sin(base._SYMBptr->feuille);
    int ediv = expo.val / 2, emod = expo.val % 2;
    if (base._SYMBptr->sommet == at_cos)
      return pow(1 - pow(tmpsin, 2), ediv) * pow(base, emod);
    if (base._SYMBptr->sommet == at_tan) {
      gen tmp = pow(tmpsin, 2);
      tmp = rdiv(tmp, plus_one - tmp, contextptr); // sin^2/ (1-sin^2)
      return pow(tmp, ediv) * pow(rdiv(tmpsin, symb_cos(base._SYMBptr->feuille), contextptr), emod);
    }
    return symb_pow(g);
  }

  gen trigtanpow(const gen & g0, GIAC_CONTEXT) {
    gen g(g0);
    if (g.type != _VECT)
      return gensizeerr(contextptr);
    g.subtype = _SEQ__VECT;
    vecteur & v = *g._VECTptr;
    gen & base = v.front();
    gen & expo = v.back();
    if ((base.type != _SYMB) || (expo.type != _INT_))
      return symb_pow(g);
    gen tmptan = symb_tan(base._SYMBptr->feuille);
    int ediv = expo.val / 2, emod = expo.val % 2;
    if (base._SYMBptr->sommet == at_cos)
      return pow(1 + pow(tmptan, 2), -ediv) * pow(base, emod);
    if (base._SYMBptr->sommet == at_sin) {
      gen tmp = pow(tmptan, 2);
      tmp = rdiv(tmp, plus_one + tmp, contextptr); // tan^2/ (1+tan^2)
      return pow(tmp, ediv) * pow(tmptan * symb_cos(base._SYMBptr->feuille), emod);
    }
    return symb_pow(g);
  }

  gen pownegtoinvpow(const gen & g0, GIAC_CONTEXT) {
    gen g(g0);
    if (g.type != _VECT)
      return gensizeerr(contextptr);
    g.subtype = _SEQ__VECT;
    vecteur & v(*g._VECTptr);
    if (v.size() != 2)
      return gensizeerr(contextptr);
    if (v[1].type != _SYMB)
      return symb_pow(g);
    unary_function_ptr & u = v[1]._SYMBptr->sommet;
    if (u == at_neg)
      return inv(powtopowexpand(makevecteur(v[0], v[1]._SYMBptr->feuille), contextptr), contextptr);
    return symb_pow(g);
  }

  gen powtopowexpand(const gen & g0, GIAC_CONTEXT) {
    gen g(g0);
    if (g.type != _VECT)
      return gensizeerr(contextptr);
    g.subtype = _SEQ__VECT;
    vecteur & v(*g._VECTptr);
    if (v.size() != 2)
      return gensizeerr(contextptr);
    if (v[1].type != _SYMB)
      return symb_pow(g);
    unary_function_ptr & u = v[1]._SYMBptr->sommet;
    if (u == at_neg)
      return inv(powtopowexpand(makevecteur(v[0], v[1]._SYMBptr->feuille), contextptr), contextptr);
    if ((v[1]._SYMBptr->feuille.type != _VECT) || ((u != at_plus) && (u != at_prod)))
      return symb_pow(g);
    vecteur & w = *v[1]._SYMBptr->feuille._VECTptr;
    const_iterateur it = w.begin(), itend = w.end();
    if (u == at_plus) {
      gen res(plus_one);
      for (; it != itend; ++it)
        res = res * powtopowexpand(makevecteur(v[0], *it), contextptr);
      return res;
    }
    if (u == at_prod) {
      if (w.size() != 2)
        return symb_pow(g);
      if (w[0].type == _INT_)
        return pow(powtopowexpand(makevecteur(v[0], w[1]), contextptr), w[0], contextptr);
      if (w[1].type == _INT_)
        return pow(powtopowexpand(makevecteur(v[0], w[0]), contextptr), w[1], contextptr);
    }
    return symb_pow(g);
  }

  gen exptopower(const gen & g, GIAC_CONTEXT) {
    if (is_zero(g))
      return 1;
    gen a, ar, ai, b;
    if (has_i(g) && !complex_mode(contextptr) && contains(g, cst_pi) &&
        is_linear_wrt(g, cst_pi, a, b, contextptr) && !is_zero(a)) {
      // exp(pi*a+b)
      reim(a, ar, ai, contextptr);
      // checked added for ai otherwise expre:=2*pi*sin(a*pi)/(1-cos(2*a*pi));simplify(expre); is wrong
      if (is_zero(ar) && is_assumed_integer(ai, contextptr))
        return exptopower(b, contextptr) * pow(-1, ai, contextptr);
    }
    vecteur l(lop(g, at_ln));
    if (l.size() != 1)
      return symb_exp(g);
    identificateur tmp(" x");
    gen gg = subst(g, l, vecteur(1, tmp), false, contextptr);
    if (!is_linear_wrt(gg, tmp, a, b, contextptr) || has_i(a))
      return symb_exp(g);
    return exp(b, contextptr) * pow(l[0]._SYMBptr->feuille, a, contextptr);
  }

  // One substitution of an identifier
  static void subst_vecteur(const vecteur & v, const gen & i, const gen & newi, vecteur & w,
                            bool quotesubst, GIAC_CONTEXT) {
    if (&v == &w) {
      vecteur::iterator it = w.begin(), itend = w.end();
      for (; it != itend; ++it)
        *it = subst(*it, i, newi, quotesubst, contextptr);
    } else {
      w.reserve(v.size());
      vecteur::const_iterator it = v.begin(), itend = v.end();
      for (; it != itend; ++it)
        w.push_back(subst(*it, i, newi, quotesubst, contextptr));
    }
  }

  vecteur subst(const vecteur & v, const gen & i, const gen & newi, bool quotesubst, GIAC_CONTEXT) {
    vecteur w;
    subst_vecteur(v, i, newi, w, quotesubst, contextptr);
    return w;
  }

  static bool has_subst(const gen & e, const gen & i, const gen & newi, gen & newe, bool quotesubst,
                        GIAC_CONTEXT);

  static bool has_subst_vect(const gen & e, const gen & i, const gen & newi, gen & newe,
                             bool quotesubst, GIAC_CONTEXT) {
    const vecteur & v = *e._VECTptr;
    const_iterateur it = v.begin(), itend = v.end();
    for (; it != itend; ++it) {
      if (has_subst(*it, i, newi, newe, quotesubst, contextptr))
        break;
    }
    if (it == itend)
      return false;
    gen res(new_ref_vecteur(*e._VECTptr), e.subtype);
    vecteur & w = *res._VECTptr;
    iterateur jt = w.begin() + (it - v.begin());
    *jt = newe;
    newe = res;
    for (++jt, ++it; it != itend; ++it, ++jt) {
      if (!has_subst(*it, i, newi, *jt, quotesubst, contextptr))
        *jt = *it;
    }
    return true;
  }

  static gen subst_integrate(const gen & e, const gen & i, const gen & newi, bool quotesubst,
                             int intg, GIAC_CONTEXT) {
    vecteur v = *e._SYMBptr->feuille._VECTptr;
    int s = int(v.size());
    if ((s > 1) && (v[1] == i)) {
      vecteur l(*_lname(newi, contextptr)._VECTptr);
      if (!l.empty() && l.front() == cst_pi)
        l.erase(l.begin());
      if (l.empty())
        return gensizeerr(contextptr);
      v[1] = l.front();
      v = subst(v, i, newi, quotesubst, contextptr);
      gen der = derive(newi, l.front(), contextptr);
      if (intg == 0 && der != 1)
        return gensizeerr("Unable to handle sum change of variables");
      else
        v[0] = v[0] * der;
      if (is_undef(v[0]))
        return v[0];
      if (s > 2) {
        identificateur t(" tsubst");
        vecteur w = solve(newi - t, *l.front()._IDNTptr, 1, contextptr);
        if (w.empty())
          return gensizeerr(gettext("Unable to solve"));
        if (s > 3) {
          bool ordonne = is_greater(v[3], v[2], contextptr);
          v[2] = limit(w.front(), t, v[2], ordonne ? 1 : -1, contextptr);
          v[3] = limit(w.front(), t, v[3], ordonne ? -1 : 1, contextptr);
        } else
          v[2] = limit(w.front(), t, v[2], 0, contextptr);
      }
      return symbolic((intg == 0 ? at_sum : at_integrate), gen(v, _SEQ__VECT));
    }
    v = subst(v, i, newi, quotesubst, contextptr);
    if (intg && s >= 4 && v[2] == v[3]) {
      // *logptr(contextptr) << "Warning, assuming that " << v[0] << " is regular at " << v[2] << endl;
      return 0;
    }
    return symbolic((intg == 0 ? at_sum : at_integrate), gen(v, _SEQ__VECT));
  }

  static gen subst_derive(const gen & e, const gen & i, const gen & newi, bool quotesubst,
                          GIAC_CONTEXT) {
    if (series_flags(contextptr) & (1 << 7))
      return symb_of(e, symb_equal(i, newi)); //symbolic(at_of,makesequence(e,symb_equal(i,newi)));
    vecteur v = *e._SYMBptr->feuille._VECTptr;
    int s = int(v.size());
    if ((s == 2) && (v[1] == i)) {
      vecteur l(*_lname(newi, contextptr)._VECTptr);
      if (l.empty())
        return gensizeerr(contextptr);
      v[1] = l.front();
      v = subst(v, i, newi, quotesubst, contextptr);
      return rdiv(symbolic(at_derive, gen(v, _SEQ__VECT)), derive(newi, l.front(), contextptr),
                  contextptr);
    }
    // Warning: ? return e for desolve (is_linear_diffeq)
    return symbolic(at_derive, subst(gen(v, _SEQ__VECT), i, newi, quotesubst, contextptr));
    // return e;
  }

  static bool has_subst(const gen & e, const gen & i, const gen & newi, gen & newe, bool quotesubst,
                        GIAC_CONTEXT) {
    switch (e.type) {
    case _INT_:
    case _ZINT:
    case _CPLX:
    case _DOUBLE_:
    case _REAL:
    case _STRNG:
    case _MOD:
    case _SPOL1:
    case _USER:
      return false;
    case _IDNT:
    case _FUNC:
      if (e == i) {
        newe = newi;
        return true;
      } else
        return false;
    case _SYMB:
      if (e == i) {
        newe = newi;
        return true;
      }
      if (i.type == _FUNC && e._SYMBptr->sommet == i) {
        if (!has_subst(e._SYMBptr->feuille, i, newi, newe, quotesubst, contextptr))
          newe = e._SYMBptr->feuille;
        newe = newi(newe, contextptr);
        return true;
      }
      if (e._SYMBptr->sommet == at_pow && i.type == _SYMB && i._SYMBptr->sommet == at_exp &&
          (*(e._SYMBptr->feuille._VECTptr))[1] *
                  ln((*(e._SYMBptr->feuille._VECTptr))[0], contextptr) ==
              i._SYMBptr->feuille) {
        CERR << e << "=" << i << endl;
        newe = newi;
        return true;
      }
      if ((e._SYMBptr->sommet == at_integrate ||
           !strcmp(e._SYMBptr->sommet.ptr()->s, "integration") ||
           !strcmp(e._SYMBptr->sommet.ptr()->s, "int")) &&
          (e._SYMBptr->feuille.type == _VECT) && (i.type == _IDNT)) {
        newe = subst_integrate(e, i, newi, quotesubst, 1, contextptr);
        return true;
      }
      if (e._SYMBptr->sommet == at_sum && e._SYMBptr->feuille.type == _VECT && (i.type == _IDNT)) {
        newe = subst_integrate(e, i, newi, quotesubst, 0, contextptr);
        return true;
      }
      if ((e._SYMBptr->sommet == at_derive) && (e._SYMBptr->feuille.type == _VECT) &&
          (i.type == _IDNT)) {
        newe = subst_derive(e, i, newi, quotesubst, contextptr);
        return true;
      }
      if (has_subst(e._SYMBptr->feuille, i, newi, newe, quotesubst, contextptr)) {
        if (quotesubst || e._SYMBptr->sommet.quoted())
          newe = symbolic(e._SYMBptr->sommet, newe);
        else
          newe = e._SYMBptr->sommet(newe, contextptr);
        return true;
      } else
        return false;
    case _VECT:
      return has_subst_vect(e, i, newi, newe, quotesubst, contextptr);
    case _FRAC:
      if (e == i) {
        newe = newi;
        return true;
      }
      newe = fraction(subst(e._FRACptr->num, i, newi, quotesubst, contextptr),
                      subst(e._FRACptr->den, i, newi, quotesubst, contextptr));
      return true;
    default:
#ifndef NO_STDEXCEPT
      settypeerr(contextptr);
#endif
      return false;
    }
  }

  gen subst(const gen & e, const gen & i, const gen & newi, bool quotesubst, GIAC_CONTEXT) {
    if (is_inequation(newi) || newi.is_symb_of_sommet(at_and) || newi.is_symb_of_sommet(at_ou))
      return gensizeerr(contextptr);
    if (i.type == _VECT) {
      if (newi.type != _VECT || i._VECTptr->size() != newi._VECTptr->size()) {
#ifndef NO_STDEXCEPT
        setdimerr(contextptr);
#endif
        return e;
      }
      return subst(e, *i._VECTptr, *newi._VECTptr, quotesubst, contextptr);
    }
    if (i.type != _IDNT && i.type != _SYMB && i.type != _FUNC)
      *logptr(contextptr) << gettext("Warning, replacing ") << i << gettext(" by ") << newi
                          << gettext(", a substitution variable should perhaps be purged.") << endl;
    gen res;
    if (has_subst(e, i, newi, res, quotesubst, contextptr))
      return res;
    else
      return e;
  }

  gen quotesubst(const gen & e, const gen & i, const gen & newi, GIAC_CONTEXT) {
    return subst(e, i, newi, true, contextptr);
  }

#ifdef GIAC_MULTISUBST
  static int multisubst(const gen & e, vecteur & res, const gen & x, const vecteur & xval,
                        GIAC_CONTEXT);

  static int multisubst_frac(const gen & e, vecteur & res, const gen & x, const vecteur & xval,
                             GIAC_CONTEXT) {
    vecteur resn, resd;
    const gen & N = e._FRACptr->num;
    const gen & D = e._FRACptr->den;
    int mn = multisubst_frac(N, resn, x, xval, contextptr);
    int md = multisubst_frac(D, resd, x, xval, contextptr);
    if (!mn && !md)
      return 0;
    int n = xval.size();
    res = xval;
    if (mn) {
      if (md) {
        for (int i = 0; i < n; ++i)
          res[i] = resn[i] / resd[i];
      } else {
        for (int i = 0; i < n; ++i)
          res[i] = resn[i] / D;
      }
    } else {
      for (int i = 0; i < n; ++i)
        res[i] = N / resd[i];
    }
    return 1;
  }

  static int multisubst_vect(const gen & e, vecteur & res, const gen & x, const vecteur & xval,
                             GIAC_CONTEXT) {
    const vecteur & v = *e._VECTptr;
    int s = int(v.size());
    std::vector<vecteur> vi(s);
    std::vector<int> mi(s);
    int m = 0;
    for (int i = 0; i < s; ++i) {
      if (mi[i] = multisubst(v[i], vi[i], x, xval, contextptr))
        m = 1;
    }
    if (!m)
      return 0;
    // build res
    int n = xval.size();
    res = vecteur(n);
    iterateur it = res.begin(), itend = res.end();
    for (; it != itend; ++it) {
#ifdef SMARTPTR64
      *it = vecteur(s);
#else
      it->type = _VECT;
      it->__VECTptr = new_ref_vecteur(s);
#endif
    }
    for (int i = 0; i < s; ++i) {
      // compute the i-th col of res
      if (mi[i]) {
        vecteur & vii = vi[i];
        for (int j = 0; j < n; j++) {
          vecteur & resv = *res[j]._VECTptr;
          resv[i] = vii[j];
        }
      } else {
        for (int j = 0; j < n; j++) {
          vecteur & resv = *res[j]._VECTptr;
          resv[i] = v[i];
        }
      }
    }
    return 1;
  }

  static int multisubst_symb(const gen & e, vecteur & res, const gen & x, const vecteur & xval,
                             GIAC_CONTEXT) {
    int m = multisubst(e._SYMBptr->feuille, res, x, xval, contextptr);
    // FIXME integrate and derive
    if (!m)
      return 0;
    iterateur it = res.begin(), itend = res.end();
    for (; it != itend; ++it) {
      *it = e._SYMBptr->sommet.quoted() ? symbolic(e._SYMBptr->sommet, *it)
                                        : e._SYMBptr->sommet(*it, contextptr);
    }
    return 1;
  }

  // returns 1 if e evals to several values
  // or 0 if they are all same = x
  static int multisubst(const gen & e, vecteur & res, const gen & x, const vecteur & xval,
                        GIAC_CONTEXT) {
    switch (e.type) {
    case _INT_:
    case _ZINT:
    case _CPLX:
    case _DOUBLE_:
    case _REAL:
    case _STRNG:
    case _MOD:
    case _SPOL1:
    case _USER:
      return 0;
    case _IDNT:
    case _FUNC:
      if (e == x) {
        res = xval;
        return 1;
      } else
        return 0;
    case _SYMB:
      if (e == x) {
        res = xval;
        return 1;
      }
      return multisubst_symb(e, res, x, xval, contextptr);
    case _VECT:
      return multisubst_vect(e, res, x, xval, contextptr);
    case _FRAC:
      if (e == x) {
        res = xval;
        return 1;
      }
      return multisubst_frac(e, res, x, xval, contextptr);
    default:
      return gentypeerr(contextptr);
    }
    return 0;
  }

  static vecteur multisubst(const gen & g, const gen & x, const vecteur & xval, GIAC_CONTEXT) {
    int s = xval.size();
    vecteur res;
    if (multisubst(g, res, x, xval, contextptr))
      return res;
    else
      return vecteur(s, g);
  }

  static gen _multisubst(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    if (args.type != _VECT || args._VECTptr->size() != 3)
      return gendimerr(contextptr);
    const vecteur & v = *args._VECTptr;
    if (v[2].type != _VECT)
      return gensizeerr(contextptr);
    if (v[2]._VECTptr->empty())
      return v[2];
    return multisubst(v[0], v[1], *v[2]._VECTptr, contextptr);
  }
  static const char _multisubst_s[] = "multisubst";
  static define_unary_function_eval(__multisubst, &_multisubst, _multisubst_s);
  define_unary_function_ptr5(at_multisubst, alias_at_multisubst, &__multisubst, 0, true);
#endif // GIAC_MULTISUBST

  sparse_poly1 subst(const sparse_poly1 & v, const gen & i, const gen & newi, bool quotesubst,
                     GIAC_CONTEXT) {
    sparse_poly1 p;
    sparse_poly1::const_iterator it = v.begin(), itend = v.end();
    p.reserve(itend - it);
    gen e;
    for (; it != itend; ++it) {
      e = recursive_normal(subst(it->coeff, i, newi, quotesubst, contextptr), contextptr);
      if (!is_zero(e))
        p.push_back(monome(e, it->exponent));
    }
    return p;
  }

  vecteur sortsubst(const vecteur & v, const vecteur & i, const vecteur & newi, bool quotesubst,
                    GIAC_CONTEXT) {
    if (i.empty())
      return v;
    if (v == i)
      return newi;
    vecteur w;
    w.reserve(v.size());
    vecteur::const_iterator it = v.begin(), itend = v.end();
    for (; it != itend; ++it)
      w.push_back(sortsubst(*it, i, newi, quotesubst, contextptr));
    return w;
  }

  // used for sorting
  static bool first_sort(const gen & a, const gen & b) {
    return islesscomplexthanf(a[0], b[0]); // FIXME GIAC_CONTEXT
  }

  // g known to be in interval
  static int findpos(const_iterateur it, const_iterateur itend, const gen & g) {
    const gen & itg = *it;
    if (g == itg)
      return 1;
    int n = int(itend - it);
    if (n < 2)
      return 0;
    n /= 2;
    const_iterateur itmid = it + n;
    const gen & itgmid = *itmid;
    if (islesscomplexthanf(g, itgmid))
      return findpos(it, itmid, g);
    else {
      int f = findpos(itmid, itend, g);
      return f ? n + f : 0;
    }
  }

  int findpos(const vecteur & v, const gen & g) {
    const_iterateur it = v.begin(), itend = v.end();
    if (it == itend)
      return 0;
    if (g == *it)
      return 1;
    if (g == *(itend - 1))
      return int(itend - it);
    if (itend - it <= 2)
      return 0;
    if (islesscomplexthanf(g, *it) || islesscomplexthanf(*(itend - 1), g))
      return 0;
    return findpos(it, itend, g);
  }

  // Multiple substitutions
  static void sort2(vecteur & i, vecteur & newi, GIAC_CONTEXT) {
    for (unsigned k = 0; k < i.size(); ++k) {
      if (i[k].type != _IDNT && i[k].type != _SYMB && i[k].type != _FUNC &&
          !is_zero(i[k] - newi[k]))
        *logptr(contextptr) << gettext("Warning, replacing ") << i[k] << gettext(" by ") << newi[k]
                            << gettext(", a substitution variable should perhaps be purged.")
                            << endl;
    }
    int is = int(i.size());
    if (is < 2)
      return;
    if (is == 2 && is == int(newi.size())) {
      if (islesscomplexthanf(i[0], i[1]))
        return;
      swapgen(i[0], i[1]);
      swapgen(newi[0], newi[1]);
      return;
    }
    // set same size, required for mrv substition in series.cc
    for (int j = int(newi.size()); j < is; ++j)
      newi.push_back(i[j]);
    matrice atrier = mtran(makevecteur(i, newi));
    gen_sort_f(atrier.begin(), atrier.end(), first_sort);
    atrier = mtran(atrier);
    i = *atrier[0]._VECTptr;
    newi = *atrier[1]._VECTptr;
  }

  vecteur subst(const vecteur & v, const vecteur & i, const vecteur & newi, bool quotesubst,
                GIAC_CONTEXT) {
    vecteur sorti(i), sortnewi(newi);
    sort2(sorti, sortnewi, contextptr);
    return sortsubst(v, sorti, sortnewi, quotesubst, contextptr);
  }

  gen sortsubst(const gen & e, const vecteur & i, const vecteur & newi, bool quotesubst,
                GIAC_CONTEXT) {
    if (i.empty())
      return e;
    int pos;
    switch (e.type) {
    case _INT_:
    case _ZINT:
    case _DOUBLE_:
    case _CPLX:
    case _REAL:
      return e;
    case _IDNT:
      pos = findpos(i, e);
      if (pos)
        return newi[pos - 1];
      else
        return e;
    case _SYMB:
      pos = findpos(i, e);
      if (pos)
        return newi[pos - 1];
      if (!quotesubst && abs_calc_mode(contextptr) != 38 && e._SYMBptr->sommet == at_pow) {
        pos = findpos(i, exp((*(e._SYMBptr->feuille._VECTptr))[1] *
                                 ln((*(e._SYMBptr->feuille._VECTptr))[0], contextptr),
                             contextptr));
        if (pos)
          return newi[pos - 1];
      }
      if (e._SYMBptr->feuille.type == _VECT) {
        gen ef(sortsubst(*e._SYMBptr->feuille._VECTptr, i, newi, quotesubst, contextptr));
        ef.subtype = e._SYMBptr->feuille.subtype;
        if (quotesubst ||
            e._SYMBptr->sommet.quoted()
            // || e._SYMBptr->sommet==at_pow
            || (e._SYMBptr->sommet == at_pow && ef.type == _VECT && ef._VECTptr->size() == 2 &&
                ef._VECTptr->front().type > _POLY && !is_zero(ef._VECTptr->front())))
          return symbolic(e._SYMBptr->sommet, ef);
        else
          return e._SYMBptr->sommet(ef, contextptr);
      } else {
        gen ef = sortsubst(e._SYMBptr->feuille, i, newi, quotesubst, contextptr);
        if (quotesubst || e._SYMBptr->sommet.quoted())
          return symbolic(e._SYMBptr->sommet, ef);
        else
          return e._SYMBptr->sommet(ef, contextptr);
      }
    case _VECT:
      return gen(sortsubst(*e._VECTptr, i, newi, quotesubst, contextptr), e.subtype);
    case _FRAC:
      pos = findpos(i, e);
      if (pos)
        return newi[pos - 1];
      return fraction(sortsubst(e._FRACptr->num, i, newi, quotesubst, contextptr),
                      sortsubst(e._FRACptr->den, i, newi, quotesubst, contextptr));
    default:
      pos = findpos(i, e);
      if (pos)
        return newi[pos - 1];
      return e;
    }
  }

  gen subst(const gen & e, const vecteur & i, const vecteur & newi, bool quotesubst, GIAC_CONTEXT) {
    if (i.empty())
      return e;
    vecteur sorti(i), sortnewi(newi);
    sort2(sorti, sortnewi, contextptr);
    return sortsubst(e, sorti, sortnewi, quotesubst, contextptr);
  }

  gen subst(const gen & e, const vector<const unary_function_ptr *> & v,
            const vector<gen_op_context> & w, bool quotesubst, GIAC_CONTEXT) {
    if (v.empty())
      return e;
    if (e.type == _VECT) {
      const_iterateur it = e._VECTptr->begin(), itend = e._VECTptr->end();
      vecteur res;
      res.reserve(itend - it);
      for (; it != itend; ++it)
        res.push_back(subst(*it, v, w, quotesubst, contextptr));
      return gen(take_vector(res), e.subtype);
    }
    if (e.type != _SYMB)
      return e;
    if (e._SYMBptr->sommet == at_ans)
      return gensizeerr(contextptr);
    gen arg = subst(e._SYMBptr->feuille, v, w, quotesubst, contextptr);
    int n = equalposcomp(v, &e._SYMBptr->sommet);
    if (!n) {
      if (quotesubst) {
        gen res = symbolic(e._SYMBptr->sommet, arg);
        res.subtype = e.subtype;
        return res;
      }
      return e._SYMBptr->sommet(arg, contextptr);
    }
    gen tmp = w[n - 1](arg, contextptr);
    return tmp;
  }

  // Quick check if e contains some ptr of v
  bool has_op_list(const gen & e, const unary_function_ptr * v) {
    if (e.type == _SYMB) {
      if (equalposcomp(v, &e._SYMBptr->sommet))
        return true;
      return has_op_list(e._SYMBptr->feuille, v);
    }
    if (e.type == _VECT) {
      const_iterateur it = e._VECTptr->begin(), itend = e._VECTptr->end();
      for (; it != itend; ++it) {
        if (has_op_list(*it, v))
          return true;
      }
    }
    return false;
  }

  // Quick check if e contains v
  bool has_op(const gen & e, const unary_function_ptr & u) {
    if (e.type == _SYMB) {
      if (u == e._SYMBptr->sommet)
        return true;
      return has_op(e._SYMBptr->feuille, u);
    }
    if (e.type == _VECT) {
      const_iterateur it = e._VECTptr->begin(), itend = e._VECTptr->end();
      for (; it != itend; ++it) {
        if (has_op(*it, u))
          return true;
      }
    }
    return false;
  }

  gen subst(const gen & e, const unary_function_ptr * v, const gen_op_context * w, bool quotesubst,
            GIAC_CONTEXT, bool recursive_nonrat) {
    if (*v == 0 || !has_op_list(e, v))
      return e;
    if (e.type == _VECT) {
      const_iterateur it = e._VECTptr->begin(), itend = e._VECTptr->end();
      vecteur res;
      res.reserve(itend - it);
      for (; it != itend; ++it)
        res.push_back(subst(*it, v, w, quotesubst, contextptr, recursive_nonrat));
      return gen(take_vector(res), e.subtype);
    }
    if (e.type != _SYMB)
      return e;
    // recursive call only for rational operators
    gen arg = e._SYMBptr->feuille;
    int pos = -1;
    if (recursive_nonrat || ((pos = equalposcomp(analytic_sommets, e._SYMBptr->sommet)) &&
                             (pos <= 4 || (pos == 5 && is_integer(e._SYMBptr->feuille[1])))))
      arg = subst(arg, v, w, quotesubst, contextptr, recursive_nonrat);
    int n = equalposcomp(v, e._SYMBptr->sommet);
    if (!n) {
      if (quotesubst) {
        gen res = symbolic(e._SYMBptr->sommet, arg);
        res.subtype = e.subtype;
        return res;
      }
      return e._SYMBptr->sommet(arg, contextptr);
    }
    gen tmp = w[n - 1](arg, contextptr);
    return tmp;
  }

  gen subst(const gen & e, const vector<const unary_function_ptr *> & v, const vector<gen_op> & w,
            bool quotesubst, GIAC_CONTEXT) {
    if (v.empty())
      return e;
    if (e.type == _VECT) {
      const_iterateur it = e._VECTptr->begin(), itend = e._VECTptr->end();
      vecteur res;
      res.reserve(itend - it);
      for (; it != itend; ++it)
        res.push_back(subst(*it, v, w, quotesubst, contextptr));
      return gen(take_vector(res), e.subtype);
    }
    if (e.type != _SYMB)
      return e;
    gen arg = subst(e._SYMBptr->feuille, v, w, quotesubst, contextptr);
    int n = equalposcomp(v, &e._SYMBptr->sommet);
    if (!n) {
      if (quotesubst) {
        gen res = symbolic(e._SYMBptr->sommet, arg);
        res.subtype = e.subtype;
        return res;
      }
      return e._SYMBptr->sommet(arg, contextptr);
    }
    gen tmp = w[n - 1](arg);
    return tmp;
  }

  gen halftan(const gen & e, GIAC_CONTEXT) {
    return subst(e, sincostan_tab, halftan_tab, false, contextptr);
  }

  gen _halftan(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _halftan(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _halftan, contextptr);
    return halftan(args, contextptr);
  }
  static const char _halftan_s[] = "halftan";
  static define_unary_function_eval(__halftan, &_halftan, _halftan_s);
  define_unary_function_ptr5(at_halftan, alias_at_halftan, &__halftan, 0, true);

  // sin(x)=-cos(x+pi/2)
  static gen shift_sin(const gen & x, GIAC_CONTEXT) {
    return -symb_cos(ratnormal(x + cst_pi_over_2, contextptr));
  }
  // cos(x)=sin(x+pi/2)
  static gen shift_cos(const gen & x, GIAC_CONTEXT) {
    return symb_sin(ratnormal(x + cst_pi_over_2, contextptr));
  }
  // tan(x+pi/2)=-1/tan(x)
  static gen shift_tan(const gen & x, GIAC_CONTEXT) {
    return minus_one / symb_tan(ratnormal(x + cst_pi_over_2, contextptr));
  }
  const gen_op_context shift_phase_v_tab[] = {shift_sin, shift_cos, shift_tan};
  gen shift_phase(const gen & e, GIAC_CONTEXT) {
    return subst(e, sincostan_tab, shift_phase_v_tab, false, contextptr);
  }

  gen _shift_phase(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    if (is_equal(args))
      return apply_to_equal(args, _shift_phase, contextptr);
    return shift_phase(args, contextptr);
  }
  static const char _shift_phase_s[] = "shift_phase";
  static define_unary_function_eval(__shift_phase, &_shift_phase, _shift_phase_s);
  define_unary_function_ptr5(at_shift_phase, alias_at_shift_phase, &__shift_phase, 0, true);

  gen inv_test_exp(const gen & e, GIAC_CONTEXT) {
    if ((e.type == _SYMB) && (e._SYMBptr->sommet == at_exp))
      return symb_exp(-e._SYMBptr->feuille);
    return inv(e, contextptr);
  }

  gen rewrite_hyper(const gen & e, GIAC_CONTEXT) {
    /*
    vector<const unary_function_ptr *> vu;
    vu.push_back(at_sinh);
    vu.push_back(at_cosh);
    vu.push_back(at_tanh);
    vu.push_back(at_inv);
    vector <gen_op_context> vv(hyp2exp_tab,hyp2exp_tab+3);
    vv.push_back(inv_test_exp);
    return subst(e,vu,vv,false,contextptr);
    */
    return subst(e, sinhcoshtanhinv_tab, hypinv2exp_tab, false, contextptr);
  }

  gen hyp2exp(const gen & e, GIAC_CONTEXT) {
    return subst(e, sinhcoshtanh_tab, hyp2exp_tab, false, contextptr);
  }
  gen _hyp2exp(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _hyp2exp(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _hyp2exp, contextptr);
    return hyp2exp(args, contextptr);
  }
  static const char _hyp2exp_s[] = "hyp2exp";
  static define_unary_function_eval(__hyp2exp, &_hyp2exp, _hyp2exp_s);
  define_unary_function_ptr5(at_hyp2exp, alias_at_hyp2exp, &__hyp2exp, 0, true);

  gen sincos(const gen & e, GIAC_CONTEXT) {
    //grad
    if (angle_radian(contextptr)) {
      gen tmp = subst(e, tan_tab, tan2sincos_tab, true, contextptr);
      tmp = _pow2exp(tmp, contextptr);
      tmp = subst(tmp, exp_tab, exp2sincos_tab, false, contextptr);
      tmp = _exp2pow(tmp, contextptr);
      return tmp;
    } else
      return e;
  }
  gen _sincos(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _sincos(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _sincos, contextptr);
    return sincos(args, contextptr);
  }
  static const char _sincos_s[] = "sincos";
  static define_unary_function_eval(__sincos, &_sincos, _sincos_s);
  define_unary_function_ptr5(at_sincos, alias_at_sincos, &__sincos, 0, true);

  gen trig2exp(const gen & e, GIAC_CONTEXT) {
    //grad
    if (angle_radian(contextptr))
      return subst(e, sincostan_tab, trig2exp_tab, false, contextptr);
    else
      return e;
  }
  gen _trig2exp(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _trig2exp(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _trig2exp, contextptr);
    return trig2exp(args, contextptr);
  }
  static const char _trig2exp_s[] = "trig2exp";
  static define_unary_function_eval(__trig2exp, &_trig2exp, _trig2exp_s);
  define_unary_function_ptr5(at_trig2exp, alias_at_trig2exp, &__trig2exp, 0, true);

  gen halftan_hyp2exp(const gen & e, GIAC_CONTEXT) {
    return subst(e, sincostansinhcoshtanh_tab, halftan_hyp2exp_tab, false, contextptr);
  }

  gen _halftan_hyp2exp(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _halftan_hyp2exp(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _halftan_hyp2exp, contextptr);
    return halftan_hyp2exp(args, contextptr);
  }
  static const char _halftan_hyp2exp_s[] = "halftan_hyp2exp";
  static define_unary_function_eval(__halftan_hyp2exp, &_halftan_hyp2exp, _halftan_hyp2exp_s);
  define_unary_function_ptr5(at_halftan_hyp2exp, alias_at_halftan_hyp2exp, &__halftan_hyp2exp, 0,
                             true);

  gen asin2acos(const gen & e, GIAC_CONTEXT) {
    return subst(e, asin_tab, asin2acos_tab, false, contextptr);
  }
  gen _asin2acos(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _asin2acos(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _asin2acos, contextptr);
    return asin2acos(args, contextptr);
  }
  static const char _asin2acos_s[] = "asin2acos";
  static define_unary_function_eval(__asin2acos, &_asin2acos, _asin2acos_s);
  define_unary_function_ptr5(at_asin2acos, alias_at_asin2acos, &__asin2acos, 0, true);

  gen asin2atan(const gen & e, GIAC_CONTEXT) {
    return subst(e, asin_tab, asin2atan_tab, false, contextptr);
  }
  gen _asin2atan(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _asin2atan(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _asin2atan, contextptr);
    return asin2atan(args, contextptr);
  }
  static const char _asin2atan_s[] = "asin2atan";
  static define_unary_function_eval(__asin2atan, &_asin2atan, _asin2atan_s);
  define_unary_function_ptr5(at_asin2atan, alias_at_asin2atan, &__asin2atan, 0, true);

  gen acos2asin(const gen & e, GIAC_CONTEXT) {
    return subst(e, acos_tab, acos2asin_tab, false, contextptr);
  }
  gen _acos2asin(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _acos2asin(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, acos2asin, contextptr);
    return acos2asin(args, contextptr);
  }
  static const char _acos2asin_s[] = "acos2asin";
  static define_unary_function_eval(__acos2asin, &_acos2asin, _acos2asin_s);
  define_unary_function_ptr5(at_acos2asin, alias_at_acos2asin, &__acos2asin, 0, true);

  gen acos2atan(const gen & e, GIAC_CONTEXT) {
    return subst(e, acos_tab, acos2atan_tab, false, contextptr);
  }
  gen _acos2atan(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _acos2atan(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _acos2atan, contextptr);
    return acos2atan(args, contextptr);
  }
  static const char _acos2atan_s[] = "acos2atan";
  static define_unary_function_eval(__acos2atan, &_acos2atan, _acos2atan_s);
  define_unary_function_ptr5(at_acos2atan, alias_at_acos2atan, &__acos2atan, 0, true);

  gen atan2asin(const gen & e, GIAC_CONTEXT) {
    return subst(e, atan_tab, atan2asin_tab, false, contextptr);
  }
  gen _atan2asin(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _atan2asin(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _atan2asin, contextptr);
    return atan2asin(args, contextptr);
  }
  static const char _atan2asin_s[] = "atan2asin";
  static define_unary_function_eval(__atan2asin, &_atan2asin, _atan2asin_s);
  define_unary_function_ptr5(at_atan2asin, alias_at_atan2asin, &__atan2asin, 0, true);

  gen atan2acos(const gen & e, GIAC_CONTEXT) {
    return subst(e, atan_tab, atan2acos_tab, false, contextptr);
  }
  gen _atan2acos(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _atan2acos(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _atan2acos, contextptr);
    return atan2acos(args, contextptr);
  }
  static const char _atan2acos_s[] = "atan2acos";
  static define_unary_function_eval(__atan2acos, &_atan2acos, _atan2acos_s);
  define_unary_function_ptr5(at_atan2acos, alias_at_atan2acos, &__atan2acos, 0, true);

  gen atrig2ln(const gen & e, GIAC_CONTEXT) {
    if (angle_radian(contextptr))
      return subst(e, asinacosatan_tab, atrig2ln_tab, false, contextptr);
    else
      return e;
  }
  gen _atrig2ln(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _atrig2ln(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _atrig2ln, contextptr);
    return atrig2ln(args, contextptr);
  }
  static const char _atrig2ln_s[] = "atrig2ln";
  static define_unary_function_eval(__atrig2ln, &_atrig2ln, _atrig2ln_s);
  define_unary_function_ptr5(at_atrig2ln, alias_at_atrig2ln, &__atrig2ln, 0, true);

  bool is_rational(const gen & g) {
    if (is_integer(g))
      return true;
    if (g.type != _FRAC)
      return false;
    return is_integer(g._FRACptr->num) && is_integer(g._FRACptr->den);
  }
  // if g is a symbolic depending linearly and rationnaly on a ln,
  // factors out this term before taking the exp
  // N.B. this should probably also extract constants otherwise tsimplify(exp(x+1)+exp(x-1)) is left as is
  static gen rewrite_strong_exp(const gen & g_orig, GIAC_CONTEXT) {
    if (g_orig.type != _SYMB)
      return exp(g_orig, contextptr);
    gen g(g_orig), res(plus_one);
    vecteur v(lop(lvar(g), at_ln));
    v.insert(v.begin(), cst_pi);
    int s = int(v.size());
    identificateur t(" t");
    for (int i = 0; i < s; ++i) {
      gen gt = quotesubst(g, v[i], t, contextptr);
      gen dg = normal(subst(derive(gt, t, contextptr), t, zero, false, contextptr), contextptr);
      if (is_undef(dg))
        return dg;
      gen gdg = g - dg * v[i];
      if (!i)
        dg = dg / cst_i;
      if (is_zero(dg))
        continue;
      if (!is_rational(dg) && !is_assumed_integer(dg, contextptr))
        continue;
      g = gdg;
      if (!i)
        res = res * expi(cst_pi * dg, contextptr);
      else {
        if (dg.is_symb_of_sommet(at_neg))
          res = res / pow(v[i]._SYMBptr->feuille, dg._SYMBptr->feuille, contextptr);
        else
          res = res * pow(v[i]._SYMBptr->feuille, dg, contextptr);
      }
    }
    return res * exp(normal(g, contextptr), contextptr);
  }

  // After extracting the cst coeff of g
  // if g is a linear combination of the components of wrt,
  // this will return the coeffs of the linear comb
  // otherwise it will add g at the end of wrt and return [0...0 1]
  // It assumes that g and the coeff of wrt are multivariate rat. fractions
  vecteur as_linear_combination(const gen & g, vecteur & wrt, GIAC_CONTEXT) {
    vecteur v(wrt);
    v.push_back(g);
    gen d;
    lcmdeno_converted(v, d, contextptr);
    gen cl = v.back();
    int n = int(wrt.size());
    vecteur res(n), mat;
    polynome p;
    if (cl.type < _POLY) {
      // code added 26 may 2015 for simplify(exp(1/2+t/2)-exp(t/2)*exp(1/2));
      for (unsigned i = 0; i < v.size(); ++i) {
        if (v[i].type == _POLY) {
          p = polynome(monomial<gen>(cl, v[i]._POLYptr->dim));
          break;
        }
      }
    }
    if (p.coord.empty() && cl.type != _POLY) { // search for a non poly in wrt
      gen gg;
      int i;
      for (i = 0; i < n; ++i) {
        if (v[i].type != _POLY) {
          gg = rdiv(g, wrt[i], contextptr);
          if (gg.type == _INT_)
            break;
          if ((gg.type == _FRAC) && (gg._FRACptr->num.type == _INT_) &&
              (gg._FRACptr->den.type == _INT_))
            break;
        }
      }
      if (i == n) {
        wrt.push_back(g);
        res.push_back(plus_one);
      } else
        res[i] = gg;
      return res;
    }
    // we are now back to express cl as linear comb with integer coeff
    // but here in multivariate polynomials
    // we build now a linear system and solve it
    if (p.coord.empty())
      p = *cl._POLYptr;
    vector<monomial<gen>>::const_iterator it = p.coord.begin(), itend = p.coord.end();
    for (; it != itend; ++it) {
      const index_m & i = it->index;
      vecteur tmp(n + 1);
      tmp.back() = it->value;
      for (int j = 0, k; j < n; ++j) {
        gen & gg = v[j];
        if (gg.type == _POLY) {
          if ((k = gg._POLYptr->position(i)) >= 0)
            tmp[j] = gg._POLYptr->coord[k].value;
        } else {
          if (i.is_zero())
            tmp[j] = gg;
        }
      }
      mat.push_back(tmp);
    }
    // add monomials that are not inside the last polynomial
    polynome fait(p);
    for (int j = 0, k; j < n; ++j) {
      gen & gg = v[j];
      if (gg.type != _POLY)
        continue;
      polynome & pj = *gg._POLYptr;
      vector<monomial<gen>>::const_iterator it = pj.coord.begin(), itend = pj.coord.end();
      for (; it != itend; ++it) {
        const index_m & i = it->index;
        k = fait.position(i);
        if (k >= 0) // this monomial is already in the system
          continue;
        fait = fait + monomial<gen>(plus_one, i);
        // make a new line in the system for this new monomial
        vecteur tmp(n + 1);
        tmp.back() = zero;
        for (int J = 0, K; J < n; ++J) {
          gen & GG = v[J];
          if (GG.type == _POLY) {
            if ((K = GG._POLYptr->position(i)) >= 0)
              tmp[J] = GG._POLYptr->coord[K].value;
          } else {
            if (i.is_zero())
              tmp[J] = GG;
          }
        }
        mat.push_back(tmp);
      }
    }
    // take re and im since coeffs are reals
    // FIXME: should have a better algo for rational coeffs
    mat = mergevecteur(*re(mat, contextptr)._VECTptr, *im(mat, contextptr)._VECTptr);
    // find solutions in kernel of mat
    matrice noyau = mker(mat, contextptr);
    // try each row of noyau that has a non-zero last coeff
    // since the first row coeff is -1 all coeff must be rationals
    int ns = int(noyau.size());
    for (int i = 0; i < ns; ++i) {
      vecteur & w = *noyau[i]._VECTptr;
      if (is_zero(w.back()))
        continue;
      gen gg;
      lcmdeno(w, gg, contextptr); // lcmdeno_converted?
      // check that all coeff are integers
      const_iterateur jt = w.begin(), jtend = w.end();
      for (; jt != jtend; ++jt) {
        if (jt->type != _INT_)
          break;
      }
      if (jt != jtend)
        continue;
      // additional check: w.v=0
      gen check = dotvecteur(w, v);
      if (!is_zero(check))
        continue;
      gg = w.back();
      w.pop_back();
      res = divvecteur(w, -gg);
      return res;
    }
    // no solution found
    wrt.push_back(g);
    res.push_back(plus_one);
    return res;
  }

  bool is_unit(const gen & g) {
    if (g.type == _INT_)
      return (g.val == 1) || (g.val == -1);
    if (g.type == _ZINT)
      return (g == 1) || (g == -1);
    if (g.type == _CPLX)
      return (g._CPLXptr->type == _INT_) && (g._CPLXptr->val == 0) &&
             ((g._CPLXptr + 1)->type == _INT_) &&
             (((g._CPLXptr + 1)->val == 1) || ((g._CPLXptr + 1)->val == -1));
    if (g.type == _POLY)
      return (g._POLYptr->coord.size() == 1) && (g._POLYptr->coord.front().index.is_zero()) &&
             is_unit(g._POLYptr->coord.front().value);
    return false;
  }

  bool is_algebraic_extension(const gen & g) {
    if (g.type == _EXT)
      return true;
    if (g.type == _POLY && g._POLYptr->dim == 0 && !g._POLYptr->coord.empty())
      return is_algebraic_extension(g._POLYptr->coord.front().value);
    return false;
  }

  // a is an extension, search if can be expressed as a product of powers of ext
  static bool ext_relation(const gen & a0, const vecteur & ext, const vecteur & vars,
                           vecteur & coeffs, GIAC_CONTEXT) {
    if (ext.empty())
      return false;
    gen a = r2e(a0, vars, contextptr);
    gen converted = r2e(ext, vars, contextptr);
    if (converted.type != _VECT || converted._VECTptr->size() != ext.size())
      return false;
    vecteur w = *converted._VECTptr;
    w.push_back(a);
    vecteur l(lidnt(w));
    if (!l.empty()) { // check for random values of the variables
      vecteur lval = vranm(int(l.size()), 0, 0);
      // should be improved to take care of assumptions and avoid bad eval points
      w = subst(w, l, lval, false, contextptr);
    }
    int s = int(w.size());
    matrice test(s);
    gen precision = 1 << 30; // 2^30
    for (int i = 0; i < s; i++) {
      vecteur tmp(s + 2);
      tmp[i] = 1;
      tmp[s] = _floor(precision * evalf(re(ln(w[i], contextptr), contextptr), 1, contextptr),
                      contextptr);
      tmp[s + 1] = _floor(precision * evalf(im(ln(w[i], contextptr), contextptr), 1, contextptr),
                          contextptr);
      test[i] = tmp;
    }
    matrice S, A, L, O;
    S = lll(test, L, O, A, contextptr);
    if (is_undef(S))
      return false;
    // if the first line of A has a small norm then it is the line of coeff
    if (A.empty() || A[0].type != _VECT)
      return false;
    coeffs = *A[0]._VECTptr;
    if (is_greater(linfnorm(coeffs, contextptr), 20, contextptr))
      return false;
    // found a probable relation, check it
    if (int(coeffs.size()) != s + 2)
      return false;
    coeffs.pop_back();
    coeffs.pop_back();
    gen num(1), den(1);
    for (int i = 0; i < s; ++i) {
      if (is_positive(coeffs[i], contextptr))
        num = num * pow((i == s - 1 ? a0 : ext[i]), coeffs[i], contextptr);
      else
        den = den * pow((i == s - 1 ? a0 : ext[i]), -coeffs[i], contextptr);
    }
    return is_zero(num - den);
  }

  // Complete a list of prime together factors primeargs such that
  // a is a product of these factors
  static void decompose(const gen & a_orig, vecteur & primeargs, vecteur & extargs, int begin,
                        const vecteur & vars, GIAC_CONTEXT) {
    if (is_unit(a_orig))
      return;
    if (is_algebraic_extension(a_orig)) {
      vecteur coeffs;
      if (!ext_relation(a_orig, extargs, vars, coeffs, contextptr))
        extargs.push_back(a_orig);
      return;
    }
    if (primeargs.empty()) {
      primeargs.push_back(a_orig);
      return;
    }
    gen a(a_orig);
    for (int i = begin; i < signed(primeargs.size());) {
      gen g = simplify3(a, primeargs[i]);
      if (is_strictly_positive(r2e(-g, vars, contextptr), contextptr)) {
        g = -g;
        a = -a;
        primeargs[i] = -primeargs[i];
      }
      if (is_unit(g)) { // prime together -> go to the next element of primeargs
        ++i;
        continue;
      }
      if (is_unit(primeargs[i])) {
        primeargs[i] = g;
        continue;
      }
      decompose(g, primeargs, extargs, i, vars, contextptr);
    }
    if (!is_unit(a))
      primeargs.push_back(a);
  }

  static gen branch_evalf(const gen & g, GIAC_CONTEXT) {
    if (is_undef(g))
      return g;
    gen names = _lname(evalf(g, 1, contextptr), contextptr);
    if (names.type != _VECT)
      return g;
    const vecteur & v = *names._VECTptr;
    gen gg(g);
    int s = int(v.size());
    for (int i = 0; i < s; ++i) {
      if (v[i].type != _IDNT)
        return g;
      vecteur w;
      gen point = 0;
      int direction = 1;
      find_range(v[i], w, contextptr);
      if (w.size() == 1 && w.front().type == _VECT) {
        w = *w.front()._VECTptr;
        if (w.size() == 2) {
          gen l = w.front(), m = w.back();
#if 1
          if (l == minus_inf && m == plus_inf)
            point = 0;
          else
            point = ratnormal((l + m) / 2, contextptr);
          if (!is_inf(point) && !is_undef(point)) {
            *logptr(contextptr) << gettext("Simplification assuming ") << v[i] << " near " << point
                                << endl;
            point = subst(gg, *v[i]._IDNTptr, point, false, contextptr);
            if (!is_inf(point) && !is_undef(point)) {
              return evalf(point, 1, contextptr);
            }
          }
#endif
          if (!is_inf(m)) {
            point = m;
            direction = -1;
          } else {
            if (!is_inf(l))
              point = l;
          }
        }
      }
      if (!is_inf(point) && !is_undef(point))
        *logptr(contextptr) << gettext("Simplification assuming ") << v[i] << " near " << point
                            << (direction == 1 ? "+" : "-") << endl;
#ifdef NO_STDEXCEPT
      gg = limit(gg, *v[i]._IDNTptr, point, direction, contextptr);
#ifdef TIMEOUT
      control_c();
#endif
      if (ctrl_c || interrupted)
        return gensizeerr(contextptr);
      if (is_undef(gg))
        gg = 0;
#else
    try {
      gg = limit(gg, *v[i]._IDNTptr, point, direction, contextptr);
    } catch (std::runtime_error &) {
      last_evaled_argptr(contextptr) = NULL;
      gg = 0;
    }
#endif
    }
    return evalf(gg, 1, contextptr);
  }
  static gen expanded_ln(const gen & a_orig, const vecteur & primeargs, const vecteur & extargs,
                         const vecteur & lnprimeargs, const vecteur & lnextargs,
                         const vecteur & vars, GIAC_CONTEXT) {
#ifdef TIMEOUT
    control_c();
#endif
    if (ctrl_c || interrupted)
      return gensizeerr(contextptr);
    gen res, gg, a = a_orig;
    int k;
    if (is_algebraic_extension(a)) {
      vecteur coeffs;
      if (ext_relation(a, extargs, vars, coeffs, contextptr)) {
        int s = int(coeffs.size()) - 1;
        for (int i = 0; i < s; ++i) {
          res = res + coeffs[i] * lnextargs[i];
        }
        res = -res / coeffs[s];
      } else
        res = ln(r2e(a, vars, contextptr), contextptr);
      return res;
    }
    int p = int(primeargs.size());
    for (int j = 0; j < p; ++j) {
      for (k = 0;; ++k) {
        gen gp = primeargs[j];
        gg = simplify3(a, gp);
        if (is_unit(gg))
          break;
      }
      if (k)
        res = res + gen(k) * lnprimeargs[j];
      res = res + ln(r2e(gg, vars, contextptr), contextptr);
    }
    res = res + ln(r2e(a, vars, contextptr), contextptr);
    gg = re(branch_evalf(rdiv(ln(r2e(a_orig, vars, contextptr), contextptr) - res,
                              cst_pi_over_2 * cst_i, contextptr),
                         contextptr),
            contextptr);
    if (gg.type == _DOUBLE_)
      res = res + cst_pi_over_2 * cst_i * gen(int(std::floor(gg._DOUBLE_val + 0.5)));
    return res;
  }

  polynome gen2poly(const gen & g, int s) {
    if (g.type == _POLY)
      return *g._POLYptr;
    else
      return polynome(g, s);
  }
  // If g has exponential variables, factors out powers of
  // these exponential variables and return the ln of g simplified
  // plus the arg of the exponential vars
  static gen simplifylnarg(const gen & g, GIAC_CONTEXT) {
    gen res;
    vecteur l(lvar(g));
    int s = int(l.size());
    fraction f(sym2r(g, l, contextptr));
    gen nf, df;
    fxnd(f, nf, df);
    polynome n(gen2poly(nf, s)), d(gen2poly(df, s));
    // for every exp variable inside l, look if n or d has a valuation
    // with respect to this degree
    const_iterateur it = l.begin(), itend = l.end();
    for (int i = 0; it != itend; ++it, ++i) {
      if (!it->is_symb_of_sommet(at_exp))
        continue;
      index_t shift_index(s);
      int nv = n.valuation(i);
      shift_index[i] = -nv;
      n = n.shift(shift_index);
      int dv = d.valuation(i);
      shift_index[i] = -dv;
      d = d.shift(shift_index);
      int v = nv - dv;
      res = res + v * it->_SYMBptr->feuille;
    }
    res = res + ln(r2sym(n, l, contextptr) / r2sym(d, l, contextptr), contextptr);
    return res;
  }
  static gen simplifylnexp(const gen & g, GIAC_CONTEXT) {
    vecteur l(lop(g, at_ln));
    int s = int(l.size());
    if (!s)
      return g;
    vecteur lsub;
    for (int i = 0; i < s; ++i)
      lsub.push_back(simplifylnarg(l[i]._SYMBptr->feuille, contextptr));
    return quotesubst(g, l, lsub, contextptr);
  }

  static void rlvar(const gen & e, vecteur & res, bool alg) {
    vecteur v;
    if (alg) {
      vecteur tmp = alg_lvar(e);
      // make one list from the matrix
      const_iterateur it = tmp.begin(), itend = tmp.end();
      for (; it != itend; ++it) {
        if (it->type == _VECT) {
          const_iterateur jt = it->_VECTptr->begin(), jtend = it->_VECTptr->end();
          for (; jt != jtend; ++jt) {
            if (!equalposcomp(v, *jt))
              v.push_back(*jt);
          }
        }
      }
    } else
      v = lvar(e);
    vecteur::const_iterator it = v.begin(), itend = v.end();
    for (; it != itend; ++it) {
      if (!equalposcomp(res, *it)) {
        // recursive call
        res.push_back(*it);
        if (it->type == _SYMB) {
          rlvar(it->_SYMBptr->feuille, res, alg);
          if (it->_SYMBptr->sommet == at_pow)
            rlvar(symb_ln((*(it->_SYMBptr->feuille._VECTptr))[0]), res, alg);
        }
      }
    }
  }

  // recursive (alg) list of var
  vecteur rlvar(const gen & e, bool alg) {
    vecteur res;
    rlvar(e, res, alg);
    gen_sort_f(res.begin(), res.end(), symb_size_less);
    return res;
  }

  gen _pow2exp(const gen & e, GIAC_CONTEXT) {
    if (e.type == _STRNG && e.subtype == -1)
      return e;
    if (e.type == _VECT) {
      const_iterateur it = e._VECTptr->begin(), itend = e._VECTptr->end();
      vecteur v;
      v.reserve(itend - it);
      for (; it != itend; ++it)
        v.push_back(_pow2exp(*it, contextptr));
      return gen(v, e.subtype);
    }
    if (e.type != _SYMB)
      return e;
    gen var, res;
    if (is_algebraic_program(e, var, res))
      return symb_prog3(var, 0, _pow2exp(res, contextptr));
    if ((e._SYMBptr->sommet == at_pow || e._SYMBptr->sommet == at_surd ||
         e._SYMBptr->sommet == at_NTHROOT) &&
        e._SYMBptr->feuille.type == _VECT && e._SYMBptr->feuille._VECTptr->size() == 2) {
      vecteur v = *e._SYMBptr->feuille._VECTptr;
      if (e._SYMBptr->sommet == at_NTHROOT)
        swapgen(v[0], v[1]);
      /*
      if (v[0].type==_VECT)
	return gensizeerr(gettext("Conversion of ^ of list/matrices to exp/ln not allowed. For symbolic power of square matrices, try matpow instead of ^"));
      */
      if (v[1].type != _INT_ && v[1].type != _FRAC) {
        gen tmp = -v[0];
        gen tmp1 = (e._SYMBptr->sommet == at_surd || e._SYMBptr->sommet == at_NTHROOT)
                       ? inv(v[1], contextptr)
                       : v[1];
        tmp1 = _pow2exp(tmp1, contextptr);
        if (is_strictly_positive(tmp, contextptr))
          return exp(tmp1 * _pow2exp(ln(tmp, contextptr), contextptr), contextptr) *
                 symb_exp(v[1] * cst_ipi());
        else
          return exp(tmp1 * _pow2exp(ln(v[0], contextptr), contextptr), contextptr);
      }
    }
    return e._SYMBptr->sommet(_pow2exp(e._SYMBptr->feuille, contextptr), contextptr);
  }
  static const char _pow2exp_s[] = "pow2exp";
  static define_unary_function_eval(__pow2exp, &_pow2exp, _pow2exp_s);
  define_unary_function_ptr5(at_pow2exp, alias_at_pow2exp, &__pow2exp, 0, true);

  gen pow2expln(const gen & e, const identificateur & x, GIAC_CONTEXT) {
    if (e.type == _VECT) {
      const_iterateur it = e._VECTptr->begin(), itend = e._VECTptr->end();
      vecteur v;
      v.reserve(itend - it);
      for (; it != itend; ++it)
        v.push_back(pow2expln(*it, x, contextptr));
      return v;
    }
    if (e.type != _SYMB)
      return e;
    if (e._SYMBptr->feuille.type == _VECT) {
      vecteur & v = *e._SYMBptr->feuille._VECTptr;
      if ((e._SYMBptr->sommet == at_pow) &&
          (contains(v[1], x) || (v[1].type != _INT_ && contains(v[0], x))))
        return symb_exp(pow2expln(v[1], x, contextptr) * symb_ln(pow2expln(v[0], x, contextptr)));
    }
    return e._SYMBptr->sommet(pow2expln(e._SYMBptr->feuille, x, contextptr), contextptr);
  }

  gen pow2expln(const gen & e, GIAC_CONTEXT) {
    if (e.type == _VECT)
      return apply(e, pow2expln, contextptr);
    if (e.type != _SYMB)
      return e;
    if (e._SYMBptr->feuille.type == _VECT) {
      vecteur & v = *e._SYMBptr->feuille._VECTptr;
      if (e._SYMBptr->sommet == at_pow && v[1].type != _INT_ &&
          !(v[1].type == _FRAC && is_integer(v[0])))
        return symb_exp(pow2expln(v[1], contextptr) * symb_ln(pow2expln(v[0], contextptr)));
    }
    return e._SYMBptr->sommet(pow2expln(e._SYMBptr->feuille, contextptr), contextptr);
  }

  gen simplifyfactorial(const gen & g, GIAC_CONTEXT) {
    vecteur l(lop(g, at_factorial));
    int s = int(l.size());
    if (s < 2)
      return g;
    // look if difference of arguments in l are integers
    vecteur newl(s);
    // newl will contain couples of arg of factorials and integers shift
    newl[0] = makevecteur(l[0]._SYMBptr->feuille, zero);
    for (int i = 1; i < s; ++i) {
      // look in newl for an arg of factorial with integer difference
      gen current = l[i]._SYMBptr->feuille;
      newl[i] = makevecteur(current, zero);
      for (int j = 0; j < i; ++j) {
        if (!is_zero(newl[j][1]))
          continue;
        gen base = newl[j][0];
        gen difference = current - base;
        difference = simplify(difference, contextptr); // recursive call
        if (difference.type != _INT_)
          continue;
        int k = difference.val;
        if (k >= 0) {
          newl[i] = makevecteur(base, difference);
          break;
        }
        // current is the new factorial basis, change base in newl
        newl[i] = makevecteur(current, zero);
        for (k = 0; k < i; ++k) {
          vecteur & n = *newl[k]._VECTptr;
          if (n[0] == base) {
            n[0] = current;
            n[1] = n[1] - difference;
          }
        }
        break;
      }
    }
    // now replace in newl the couple by a factorial*a product
    for (int i = 0; i < s; ++i) {
      gen base = newl[i][0];
      gen offset = newl[i][1];
      if (offset.type != _INT_ || offset.val < 0 || offset.val > LIST_SIZE_LIMIT)
        return g;
      gen product = plus_one;
      for (int j = offset.val; j > 0; --j) {
        if (ctrl_c || interrupted)
          return gensizeerr(contextptr);
        product = product * (base + j);
      }
      newl[i] = product * symbolic(at_factorial, base);
    }
    return subst(g, l, newl, false, contextptr);
  }

  gen simplifypsi(const gen & g, GIAC_CONTEXT) {
    vecteur l(lop(g, at_Psi));
    int s = int(l.size());
    if (s < 2)
      return g;
    // look if difference of arguments in l are integers
    vecteur newl(s);
    // newl will contain couples of arg of Psi and integers shift
    newl[0] = makevecteur(l[0]._SYMBptr->feuille, zero);
    for (int i = 1; i < s; ++i) {
      // look in newl for an arg of Psi with integer difference
      gen current = l[i]._SYMBptr->feuille;
      newl[i] = makevecteur(current, zero);
      for (int j = 0; j < i; ++j) {
        if (!is_zero(newl[j][1]))
          continue;
        gen base = newl[j][0];
        gen difference = current - base;
        difference = simplify(difference, contextptr); // recursive call
        if (difference.type == _VECT && difference._VECTptr->size() == 2 &&
            difference._VECTptr->back() == 0)
          difference = difference._VECTptr->front();
        if (difference.type != _INT_)
          continue;
        int k = difference.val;
        if (k >= 0) {
          newl[i] = makevecteur(base, difference);
          break;
        }
        // current is the new Psi basis, change base in newl
        newl[i] = makevecteur(current, zero);
        for (k = 0; k < i; ++k) {
          vecteur & n = *newl[k]._VECTptr;
          if (n[0] == base) {
            n[0] = current;
            n[1] = n[1] - difference;
          }
        }
        break;
      }
    }
    // now replace in newl the couple by a factorial*a product
    for (int i = 0; i < s; ++i) {
      gen base = newl[i][0];
      gen expo = -1;
      gen base0 = base;
      if (base.type == _VECT && base._VECTptr->size() == 2) {
        expo = -1 - base._VECTptr->back();
        base0 = base._VECTptr->front();
      }
      gen offset = newl[i][1];
      if (offset.type != _INT_ || offset.val < 0 || offset.val > LIST_SIZE_LIMIT)
        return g;
      gen somme = 0;
      for (int j = offset.val - 1; j >= 0; --j) {
        if (ctrl_c || interrupted)
          return gensizeerr(contextptr);
        somme += pow(base0 + j, expo, contextptr);
      }
      newl[i] = somme + symbolic(at_Psi, base);
    }
    return subst(g, l, newl, false, contextptr);
  }

  gen gammatofactorial(const gen & x, GIAC_CONTEXT) {
    if (x.is_symb_of_sommet(at_plus) && x._SYMBptr->feuille.type == _VECT) {
      vecteur v = *x._SYMBptr->feuille._VECTptr;
      if (v.size() == 2 && v.back() == plus_one)
        return symbolic(at_factorial, v.front());
      if (v.size() > 2 && v.back() == plus_one) {
        v.pop_back();
        return symbolic(at_factorial, symb_plus(v));
      }
    }
    if (x.type == _VECT)
      return symbolic(at_Gamma, x);
    return symbolic(at_factorial, x - 1);
  }

  gen gamma2factorial(const gen & g, GIAC_CONTEXT) {
    return subst(g, gamma_tab, gamma2factorial_tab, false, contextptr);
  }

  gen factorialtogamma(const gen & g, GIAC_CONTEXT) {
    return symbolic(at_Gamma, g + 1);
  }

  gen factorial2gamma(const gen & g, GIAC_CONTEXT) {
    return subst(g, factorial_tab, factorial2gamma_tab, false, contextptr);
  }

  gen tsimplify_common(const gen & e, GIAC_CONTEXT) {
    gen g = pow2expln(e, contextptr);
    g = gamma2factorial(g, contextptr);
    g = simplifyfactorial(g, contextptr);
    g = simplifypsi(g, contextptr);
    // analyse of args of ln
    g = simplifylnexp(g, contextptr);
    vecteur l(lop(g, at_ln));
    int s = int(l.size());
    if (s > 1) {
      vecteur argln(s);
      for (int i = 0; i < s; ++i)
        argln[i] = tsimplify_common(
            l[i]._SYMBptr->feuille,
            contextptr); // was tsimplify, but replacing sin/cos in arg of ln is bad
      // check for common factors between args
      // now we make a vector of prime together values and rewrite
      // each arg as a product of these values + a multiple of 2*pi*i
      // arg <--> [ powers multiple_2*pi ]
      // Initialization
      vecteur vars(alg_lvar(argln));
      // FIXME alg_lvar for alg ext but requires decompose to work!
      for (int i = 0; i < s; ++i)
        argln[i] = e2r(argln[i], vars, contextptr);
      // extensions must be treated separately
      gen num, den;
      vecteur primeargs, extargs;
      for (int i = 0; i < s; ++i) {
        // check for common factors between argln[i] and primeargs
        fxnd(argln[i], num, den);
        decompose(num, primeargs, extargs, 0, vars, contextptr);
        decompose(den, primeargs, extargs, 0, vars, contextptr);
      }
      // now rewrite ln[argln[i]] as a sum of ln[primeargs[]]
      // int p=primeargs.size();
      gen lp = apply(r2e(primeargs, vars, contextptr), at_ln, contextptr);
      gen le = apply(r2e(extargs, vars, contextptr), at_ln, contextptr);
      if (lp.type != _VECT || le.type != _VECT || lp._VECTptr->size() != primeargs.size() ||
          le._VECTptr->size() != extargs.size())
        return e;
      const vecteur &lnprimeargs = *lp._VECTptr, &lnextargs = *le._VECTptr;
      vecteur chk(lidnt(lop(lnextargs, at_rootof)));
      if (!chk.empty())
        return e;
      vecteur newln(s);
      for (int i = 0; i < s; ++i) {
#ifdef TIMEOUT
        control_c();
#endif
        if (ctrl_c || interrupted)
          return gensizeerr(contextptr);
        fxnd(argln[i], num, den);
        newln[i] = expanded_ln(num, primeargs, extargs, lnprimeargs, lnextargs, vars, contextptr) -
                   expanded_ln(den, primeargs, extargs, lnprimeargs, lnextargs, vars, contextptr);
#ifdef TIMEOUT
        control_c();
#endif
        if (ctrl_c || interrupted)
          return gensizeerr(contextptr);
        gen gg = evalf_double(
            re(branch_evalf(rdiv(l[i] - newln[i], cst_two_pi * cst_i, contextptr), contextptr),
               contextptr),
            0, contextptr);
#ifdef TIMEOUT
        control_c();
#endif
        if (ctrl_c || interrupted)
          return gensizeerr(contextptr);
        if (gg.type == _DOUBLE_)
          newln[i] = newln[i] + cst_two_pi * cst_i * gen(int(std::floor(gg._DOUBLE_val + 0.5)));
      }
      g = subst(g, l, newln, false, contextptr);
    }
    // analyse of arguments of exp:
    l = lop(g, at_exp);
    s = int(l.size());
    if (!s)
      return recursive_normal(g, contextptr);
    // recursively simplify inside exp
    vecteur newl(s); // vector of args of the exponential
    for (int i = 0; i < s; ++i)
      newl[i] = tsimplify_common(
          l[i]._SYMBptr->feuille,
          contextptr); // was tsimplify, but replacing sin/cos in terms of complex exp is bad
    // check for linear relations with rational coefficients between args
    // add i*pi and ln to the linear relations checking
    // First convert everything to multivariate fractions
    vecteur vars(1, cst_pi);
    lvar(newl, vars);
    vecteur ln_vars(lop(newl, at_ln));
    gen ln_rational = e2r(ln_vars, vars, contextptr);
    if (is_undef(ln_rational))
      return ln_rational;
    if (ln_rational.type != _VECT || ln_rational._VECTptr->size() != ln_vars.size())
      return e;
    vecteur independant(*ln_rational._VECTptr);
    int n_ln = int(independant.size());
    independant.push_back(e2r(cst_ipi(), vars, contextptr));
    matrice m;
    int st = step_infolevel(contextptr);
    step_infolevel(0, contextptr);
    for (int i = 0; i < s; ++i) {
      m.push_back(as_linear_combination(e2r(newl[i], vars, contextptr), independant, contextptr));
    }
    step_infolevel(st, contextptr);
    // we have a matrix of rational numbers and a vector "independant"
    // so that newl[i]=i-th line of the matrix dot independant
    // For each column of the matrix we take the lcm of the denominators
    // and multiply the column by the lcm, dividing the corresponding
    // coeff of independant
    // then we use exp[r2e(independant,vars)]^[i-th line] for exp[newl[i]]
    // we do the substitution l by exp[newl] in g
    // and we return normal(g)
    // First make m a rectangular array
    if (ctrl_c || interrupted)
      return gensizeerr(contextptr);
    if (m.empty() || m.back().type != _VECT || m.back()._VECTptr->empty())
      return e;
    int c = int(m.back()._VECTptr->size()), r = int(m.size());
    if (unsigned(c) > independant.size())
      return e;
    for (int i = 0; i < r; ++i) {
      if (m[i].type != _VECT || m[i]._VECTptr->size() > unsigned(c))
        return e;
      int ms = int(m[i]._VECTptr->size());
      if (ms < c)
        m[i] = mergevecteur(*m[i]._VECTptr, vecteur(c - ms, zero));
    }
    // lcm
    matrice mt = mtran(m);
    if (mt.size() != unsigned(c) || !ckmatrix(mt))
      return e;
    gen lcmg;
    for (int i = 0; i < c; ++i) {
      lcmdeno_converted(*mt[i]._VECTptr, lcmg, contextptr);
      // check for arg of the form ln()/deno
      if (i < n_ln)
        independant[i] = pow(ln_vars[i]._SYMBptr->feuille, inv(lcmg, contextptr), contextptr);
      else
        independant[i] = rewrite_strong_exp(
            r2e(rdiv(independant[i], lcmg, contextptr), vars, contextptr), contextptr);
    }
    m = mtran(mt);
    // compute exp[newl]
    for (int i = 0; i < s; ++i) {
      vecteur & ligne = *m[i]._VECTptr;
      gen res(plus_one);
      for (int j = 0; j < c; ++j) {
        res = res * pow(independant[j], ligne[j], contextptr);
      }
      newl[i] = res;
    }
    g = subst(g, l, newl, false, contextptr);
    g = normal(g, contextptr);
    return g; // ratnormal(g,contextptr);
  }
  gen tsimplify(const gen & e, GIAC_CONTEXT) {
    // replace trig/inv trig expressions with exp/ln
    gen g = trig2exp(e, contextptr);
    g = atrig2ln(g, contextptr);
    return tsimplify_common(g, contextptr);
  }
  gen tsimplify_noexpln(const gen & e, int s1, int s2, GIAC_CONTEXT) {
    int te = taille(e, 65536);
    gen g = e;
    if (s1 > 1 && angle_radian(contextptr)) {
#ifdef FXCG
      vecteur v1(loptab(e, sincostan_tab));
      // Quoted integrals/powers may have removed some of the trig nodes
      // counted by the caller. Check this expression's actual vector size.
      if (v1.size() > 1 && (!v1[0].is_symb_of_sommet(at_tan) || !v1[1].is_symb_of_sommet(at_tan)))
#endif
        g = subst(e, sincostan_tab, trig2exp_tab, false, contextptr,
                  false); // g=trig2exp(e,contextptr);
    }
    if (s2 > 1 && angle_radian(contextptr))
      g = subst(g, asinacosatan_tab, atrig2ln_tab, false, contextptr,
                false); //g=atrig2ln(g,contextptr);
    bool b = complex_mode(contextptr);
    complex_mode(true, contextptr);
    g = tsimplify_common(g, contextptr);
    complex_mode(b, contextptr);
    int tg = taille(g, 8 * te); // since sin/cos are coded as exp(i*...)
    if (tg >= 8 * te) {
      g = gamma2factorial(e, contextptr);
      g = simplifyfactorial(g, contextptr);
      return g;
    }
    return g;
  }
  gen _tsimplify(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _tsimplify(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _tsimplify, contextptr);
    return tsimplify(args, contextptr);
  }
  static const char _tsimplify_s[] = "tsimplify";
  static define_unary_function_eval(__tsimplify, &_tsimplify, _tsimplify_s);
  define_unary_function_ptr5(at_tsimplify, alias_at_tsimplify, &__tsimplify, 0, true);

  // find symbolic vars in g that have u has sommet
  vecteur lop(const gen & g, const unary_function_ptr & u) {
    if (!has_op(g, u))
      return vecteur(0);
    if (g.type == _SYMB) {
      vecteur vrec = lop(g._SYMBptr->feuille, u);
      if (g._SYMBptr->sommet == u)
        vrec.push_back(g);
      return vrec;
    }
    if (g.type != _VECT)
      return vecteur(0);
    vecteur res;
    const_iterateur it = g._VECTptr->begin(), itend = g._VECTptr->end();
    for (; it != itend; ++it)
      res = mergeset(res, lop(*it, u));
    return res;
  }

  // find symbolic vars in g that have u has sommet
  vecteur lop(const gen & g, const unary_function_ptr * u) {
    if (!has_op(g, *u))
      return vecteur(0);
    if (g.type == _SYMB) {
      vecteur vrec = lop(g._SYMBptr->feuille, u);
      if (g._SYMBptr->sommet == u)
        vrec.push_back(g);
      return vrec;
    }
    if (g.type != _VECT)
      return vecteur(0);
    vecteur res;
    const_iterateur it = g._VECTptr->begin(), itend = g._VECTptr->end();
    for (; it != itend; ++it)
      res = mergeset(res, lop(*it, u));
    return res;
  }

  // find symbolic vars in g that have u has sommet
  vecteur loptab(const gen & g, const unary_function_ptr * v) {
    if (g.type == _SYMB) {
      if (equalposcomp(v, g._SYMBptr->sommet))
        return vecteur(1, g);
      else
        return loptab(g._SYMBptr->feuille, v);
    }
    if (g.type != _VECT)
      return vecteur(0);
    vecteur res;
    const_iterateur it = g._VECTptr->begin(), itend = g._VECTptr->end();
    for (; it != itend; ++it)
      res = mergeset(res, loptab(*it, v));
    return res;
  }

  // find symbolic vars in g that have u has sommet
  vecteur lop(const gen & g, const vector<const unary_function_ptr *> & v) {
    if (g.type == _SYMB) {
      if (equalposcomp(v, &g._SYMBptr->sommet))
        return vecteur(1, g);
      else
        return lop(g._SYMBptr->feuille, v);
    }
    if (g.type != _VECT)
      return vecteur(0);
    vecteur res;
    const_iterateur it = g._VECTptr->begin(), itend = g._VECTptr->end();
    for (; it != itend; ++it)
      res = mergeset(res, lop(*it, v));
    return res;
  }

  gen expln2trig(const gen & g, GIAC_CONTEXT) {
    if (g.type == _VECT)
      return apply(g, contextptr, expln2trig);
    if (g.type != _SYMB)
      return g;
    if (g._SYMBptr->sommet == at_inv) {
      // inv[*]=*[inv]
      // inv[exp]=exp[neg]
      const gen & f = g._SYMBptr->feuille;
      if (f.type == _SYMB) {
        const unary_function_ptr & s = f._SYMBptr->sommet;
        const gen & ff = f._SYMBptr->feuille;
        if (s == at_exp)
          return expln2trig(symb_exp(-ff), contextptr);
        if (s == at_prod)
          return _prod(expln2trig(inv(ff, contextptr), contextptr), contextptr);
        if (s == at_pow)
          return pow(expln2trig(inv(ff._VECTptr->front(), contextptr), contextptr),
                     ff._VECTptr->back(), contextptr);
      }
      // otherwise multiply by the conjugate
      gen tmp = expln2trig(g._SYMBptr->feuille, contextptr);
      gen retmp = re(tmp, contextptr);
      gen imtmp = im(tmp, contextptr);
      return gen(retmp, -imtmp) * inv(pow(retmp, 2) + pow(imtmp, 2), contextptr);
    }
    if (g._SYMBptr->sommet == at_exp)
      return sincos(g, contextptr);
    gen f = expln2trig(g._SYMBptr->feuille, contextptr);
    if (g._SYMBptr->sommet != at_plus && g._SYMBptr->sommet != at_prod &&
        g._SYMBptr->sommet != at_inv && g._SYMBptr->sommet != at_pow &&
        g._SYMBptr->sommet != at_neg)
      f = normal(f, contextptr);
    if (g._SYMBptr->sommet == at_ln) {
#if 0
      gen gre,gim;
      reim(f,gre,gim,contextptr);
      gre=simplify(gre,contextptr);
      gim=simplify(gim,contextptr);
#else
      gen gre = simplify(re(f, contextptr), contextptr);
      gen gim = simplify(im(f, contextptr), contextptr);
#endif
      if (is_zero(gre))
        return ln(pow(gim, 2), contextptr) / 2 + sign(gim, contextptr) * cst_i * cst_pi_over_2;
      if (is_zero(gim)) {
        if (complex_mode(contextptr))
          return rdiv(ln(pow(gre, 2), contextptr), plus_two, contextptr) +
                 cst_i * (plus_one - sign(gre, contextptr)) * cst_pi_over_2;
        else
          return ln(gre, contextptr);
      }
      return rdiv(ln(pow(gre, 2) + pow(gim, 2), contextptr), plus_two, contextptr) +
             cst_i * (atan(gim / gre, contextptr) +
                      sign(gim, contextptr) * (plus_one - sign(gre, contextptr)) * cst_pi_over_2);
    }
    return symbolic(g._SYMBptr->sommet, f);
  }

  gen gen_feuille(const gen & g) {
    if (g.type == _SYMB)
      return g._SYMBptr->feuille;
    return g;
  }

  gen cossinexp2rootof(const gen & e, GIAC_CONTEXT) {
    gen f = trig2exp(e, contextptr);
    vecteur l(lvar(f)), l1, l2;
    int n, d, q, r;
    for (unsigned i = 0; i < l.size(); ++i) {
      if (l[i].is_symb_of_sommet(at_exp)) {
        gen li = l[i]._SYMBptr->feuille;
        if (contains(li, cst_pi)) {
          li = ratnormal(li / cst_pi / cst_i, contextptr);
          if (li.type == _FRAC && li._FRACptr->num.type == _INT_ &&
              li._FRACptr->den.type == _INT_) {
            n = li._FRACptr->num.val;
            d = li._FRACptr->den.val;
            if (d < 0) {
              n = -n;
              d = -d;
            }
            q = n / d;
            r = n % d;
            if (q % 2)
              q = -1;
            else
              q = 1;
            if (r < 0)
              r += 2 * d;
            // exp(r*i*pi/d) -> use rootof([1,..,0],cyclotomic(2*d))
            vecteur vr(r + 1);
            vr[0] = 1;
            vecteur vc(cyclotomic(2 * d));
            vr = vr % vc;
            if (!is_undef(vc)) {
              l1.push_back(l[i]);
              l2.push_back(q * symb_rootof(vr, vc, contextptr));
            }
          }
        }
      }
    }
    if (l1.empty())
      return e;
    f = subst(f, l1, l2, false, contextptr);
    return f;
  }

  gen powneg2invpow(const gen & e, GIAC_CONTEXT) {
    return subst(e, pow_tab, powneg2invpow_tab, false, contextptr);
  }

  gen ataninvtoatan(const gen & g, GIAC_CONTEXT) {
    if (g.is_symb_of_sommet(at_inv))
      return cst_pi_over_2 * sign(g._SYMBptr->feuille, contextptr) -
             atan(g._SYMBptr->feuille, contextptr);
    return symb_atan(g);
  }

  gen ataninv2atan(const gen & g, GIAC_CONTEXT) {
    const vector<const unary_function_ptr *> atan_v(1, at_atan);
    const vector<gen_op_context> ataninv2atan_v(1, ataninvtoatan);
    return subst(g, atan_v, ataninv2atan_v, quotesubst, contextptr);
  }

  bool in_cklin(const gen & tmp) {
    if (tmp.is_symb_of_sommet(at_neg))
      return in_cklin(tmp._SYMBptr->feuille);
    if (tmp.is_symb_of_sommet(at_exp) && has_i(tmp))
      return true;
    if (tmp.is_symb_of_sommet(at_pow))
      return in_cklin(tmp._SYMBptr->feuille[0]);
    if (tmp.is_symb_of_sommet(at_prod)) {
      gen t = tmp._SYMBptr->feuille;
      if (t.type == _VECT) {
        const_iterateur it = t._VECTptr->begin(), itend = t._VECTptr->end();
        for (; it != itend; ++it)
          if (in_cklin(*it))
            return true;
      }
    }
    return false;
  }

  // ck if g has a denominator with exponentials, if so linearize
  gen cklin(const gen & g, GIAC_CONTEXT) {
    vecteur gn, gd;
    prod2frac(g, gn, gd);
    if (gd.empty())
      return g;
    for (unsigned i = 0; i < gd.size(); ++i) {
      gen tmp = simplifier(gd[i], contextptr);
      if (in_cklin(tmp))
        return _lin(g, contextptr);
    }
    return g;
  }

  gen lvar_ratnormal(const gen & e, GIAC_CONTEXT) {
    vecteur v = lvar(e);
    vecteur w(v);
    for (int j = 0; j < v.size(); ++j) {
      if (w[j].type != _SYMB)
        continue;
      if (w[j]._SYMBptr->feuille.type == _SYMB)
        w[j] = symbolic(w[j]._SYMBptr->sommet,
                        expand(recursive_normal(w[j]._SYMBptr->feuille, contextptr), contextptr));
      else
        w[j] = recursive_ratnormal(w[j], contextptr);
    }
    if (v == w)
      return e;
    gen res = subst(e, v, w, false, contextptr);
    return res;
  }

  // Inspect syntax before recursive preprocessing. The explicit DFS stack
  // borrows gen pointers; it neither copies expressions nor expands powers.
  // Heuristic recursion needs a tighter bound than a syntax-only depth limit.
  static bool simplify_preflight(const gen & input, bool & large_power) {
    struct frame {
      const gen * node;
      unsigned child;
      unsigned functions;
    };
    frame pending[33];
    unsigned used = 1, remaining = 2048;
    bool variable_power = false, logarithm = false;
    pending[0].node = &input;
    pending[0].child = 0;
    pending[0].functions = 0;
    large_power = false;
    while (used) {
      frame & top = pending[used - 1];
      const gen & g = *top.node;
      if (!top.child) {
        if (!remaining)
          return false;
        --remaining;
        if (g.type == _SYMB) {
          const unary_function_ptr & op = g._SYMBptr->sommet;
          if (op == at_ln)
            logarithm = true;
          if (op != at_plus && op != at_prod && op != at_neg && op != at_inv && op != at_division &&
              op != at_equal) {
            if (++top.functions > 6)
              return false;
          }
          if (op == at_pow && g._SYMBptr->feuille.type == _VECT) {
            const vecteur & p = *g._SYMBptr->feuille._VECTptr;
            if (p.size() == 2 && (p[1].type == _IDNT || p[1].type == _SYMB) &&
                (p[0].type == _IDNT || p[0].type == _SYMB))
              variable_power = true;
            if (input.type == _SYMB && p.size() == 2 && p[1].type == _FRAC &&
                p[1] == plus_one_half && p[0].is_symb_of_sommet(at_inv))
              large_power = true;
            // sqrt(a*b) and sqrt(a)*sqrt(b) can differ by a sign. Never
            // choose a branch for two symbolic factors from a test point.
            if (input.type == _SYMB && p.size() == 2 && p[1].type == _FRAC &&
                p[1] == plus_one_half && p[0].is_symb_of_sommet(at_prod) &&
                p[0]._SYMBptr->feuille.type == _VECT) {
              const vecteur & factors = *p[0]._SYMBptr->feuille._VECTptr;
              unsigned unknown = 0;
              for (unsigned j = 0; j < factors.size(); ++j)
                if ((factors[j].type == _IDNT || factors[j].type == _SYMB) && ++unknown > 1) {
                  large_power = true;
                  break;
                }
            }
            if (p.size() == 2 && p[1].type == _INT_ && (p[1].val >= 64 || p[1].val <= -64) &&
                p[0].type == _SYMB)
              large_power = true;
          }
        }
      }
      const gen * child = 0;
      unsigned index = top.child++;
      if (g.type == _SYMB) {
        if (!index)
          child = &g._SYMBptr->feuille;
      } else if (g.type == _VECT) {
        if (index < g._VECTptr->size())
          child = &(*g._VECTptr)[index];
      } else if (g.type == _FRAC) {
        if (index < 2)
          child = index ? &g._FRACptr->den : &g._FRACptr->num;
      } else if (g.type == _CPLX) {
        if (index < 2)
          child = &g._CPLXptr[index];
      }
      if (!child) {
        --used;
        continue;
      }
      if (used == 33)
        return false;
      unsigned functions = top.functions;
      pending[used].node = child;
      pending[used].child = 0;
      pending[used].functions = functions;
      ++used;
    }
    // Keep factored logarithmic products with variable powers. Converting
    // u^v to exp(v*ln(u)) inside an existing product can duplicate v at
    // every level and change the domain of a real expression.
    if (variable_power && logarithm && input.is_symb_of_sommet(at_prod))
      large_power = true;
    return true;
  }

  // Flatten a bounded unary/singleton-vector chain, simplify its small leaf
  // once, then rebuild syntax without invoking functions recursively. This
  // retains cheap x+x -> 2*x algebra even in deeply nested sin/erf expressions.
  static gen simplify_shallow_leaf(const gen & input, GIAC_CONTEXT) {
    const gen *shells[64], *leaf = &input;
    unsigned count = 0;
    while (count < 64) {
      const gen * next = 0;
      if (leaf->type == _VECT && leaf->_VECTptr->size() == 1)
        next = &leaf->_VECTptr->front();
      else if (leaf->type == _SYMB && leaf->_SYMBptr->feuille.type != _VECT) {
        const unary_function_ptr & op = leaf->_SYMBptr->sommet;
        if (op == at_sin || op == at_cos || op == at_tan || op == at_sinh || op == at_cosh ||
            op == at_tanh || op == at_exp || op == at_ln || op == at_erf || op == at_atan ||
            op == at_asin || op == at_acos || op == at_abs)
          next = &leaf->_SYMBptr->feuille;
      }
      if (!next)
        break;
      shells[count++] = leaf;
      leaf = next;
    }
    bool large = false;
    if (!count || !simplify_preflight(*leaf, large) || large)
      return input;
    gen result = simplify(*leaf, contextptr);
    while (count) {
      const gen & shell = *shells[--count];
      if (shell.type == _VECT)
        result = gen(vecteur(1, result), shell.subtype);
      else
        result = symbolic(shell._SYMBptr->sommet, result);
    }
    return result;
  }

  // Saturating upper bound for expanded arithmetic terms. Special functions
  // are atoms: their arguments are inspected only to find nested Psi nodes.
  // This bounds the check itself and avoids allocating an expanded expression.
  static unsigned simplify_special_terms(const gen & g, bool & psi, unsigned & budget,
                                         unsigned depth) {
    if (!budget || depth > 32) {
      budget = 0;
      return 257;
    }
    --budget;
    if (g.is_symb_of_sommet(at_Psi)) {
      psi = true;
      return 1;
    }
    if (g.is_symb_of_sommet(at_atan) || g.is_symb_of_sommet(at_asin) ||
        g.is_symb_of_sommet(at_acos) || g.is_symb_of_sommet(at_abs))
      psi = true;
    if (g.type == _FRAC) {
      unsigned a = simplify_special_terms(g._FRACptr->num, psi, budget, depth + 1);
      unsigned b = simplify_special_terms(g._FRACptr->den, psi, budget, depth + 1);
      return a > b ? a : b;
    }
    if (g.type == _VECT) {
      unsigned count = 1;
      const vecteur & v = *g._VECTptr;
      for (unsigned i = 0; i < v.size() && budget; ++i) {
        unsigned next = simplify_special_terms(v[i], psi, budget, depth + 1);
        if (next > count)
          count = next;
      }
      return !budget ? 257 : count;
    }
    if (g.type != _SYMB)
      return 1;
    const gen & f = g._SYMBptr->feuille;
    if (f.type != _VECT) {
      unsigned n = simplify_special_terms(f, psi, budget, depth + 1);
      return n;
    }
    const vecteur & v = *f._VECTptr;
    if (g.is_symb_of_sommet(at_pow) && v.size() == 2 && v[1].type == _INT_ && v[1].val >= 0) {
      unsigned base = simplify_special_terms(v[0], psi, budget, depth + 1), count = 1;
      if (base <= 1)
        return base;
      for (int k = 0; k < v[1].val; ++k) {
        count *= base;
        if (count >= 257)
          return 257;
      }
      return count;
    }
    bool product = g.is_symb_of_sommet(at_prod), sum = g.is_symb_of_sommet(at_plus);
    unsigned count = product ? 1 : 0;
    for (unsigned i = 0; i < v.size() && budget; ++i) {
      unsigned next = simplify_special_terms(v[i], psi, budget, depth + 1);
      if (product)
        count = count * next;
      else if (sum)
        count += next;
      else if (next > count)
        count = next;
      if (count > 257)
        count = 257;
    }
    return !budget ? 257 : count;
  }
#include "simplify.h"
#include "school_forms.inc"

  static gen simplify_special_core(const gen & e_orig, GIAC_CONTEXT) {
    // An unresolved integral is an opaque atom, as in simplifier(). Avoid
    // expanding its integrand and restarting a failed integration search.
    if (e_orig.is_symb_of_sommet(at_integrate) || e_orig.is_symb_of_sommet(at_when) ||
        e_orig.is_symb_of_sommet(at_piecewise))
      return e_orig;
    if (e_orig.type <= _IDNT || is_inf(e_orig))
      return e_orig;
    // Principal complex logarithms do not preserve products. Keep their
    // atoms separate; squares in a proved half-plane have a short exact
    // correction, including the negative-real cut endpoint.
    if (taille(e_orig, 129) <= 128 && contains(e_orig, *at_ln)) {
      if (contains(e_orig, *at_sqrt) && has_i(e_orig))
        return e_orig;
      vecteur logs = lop(e_orig, at_ln), from, to;
      bool complex_log = false;
      for (unsigned j = 0; j < logs.size(); ++j) {
        const gen & argument = logs[j]._SYMBptr->feuille;
        if (taille(argument, 33) > 32)
          continue;
        if (!is_zero(im(argument, contextptr)))
          complex_log = true;
        if (!argument.is_symb_of_sommet(at_pow) || argument._SYMBptr->feuille.type != _VECT)
          continue;
        const vecteur & p = *argument._SYMBptr->feuille._VECTptr;
        if (p.size() != 2 || p[1] != 2)
          continue;
        gen imaginary = im(p[0], contextptr);
        bool upper = is_strictly_positive(imaginary, contextptr),
             lower = is_strictly_positive(-imaginary, contextptr);
        if (!upper && !lower)
          continue;
        gen real = re(p[0], contextptr);
        gen condition = upper ? symb_superieur_egal(real, 0) : symb_superieur_strict(real, 0);
        gen correction =
            symbolic(at_when, makesequence(condition, 0, (upper ? -2 : 2) * cst_pi * cst_i));
        from.push_back(logs[j]);
        to.push_back(2 * symbolic(at_ln, p[0]) + correction);
      }
      if (complex_log || !from.empty())
        return ratnormal(from.empty() ? e_orig : quotesubst(e_orig, from, to, contextptr),
                         contextptr);
    }
    if (e_orig.type == _SYMB) {
      unsigned kind = scalar_kind(e_orig);
      if (kind == scalar_exact) {
        gen normal_form = ratnormal(e_orig, contextptr);
        if (is_undef(normal_form) && !ctrl_c && !interrupted && e_orig.is_symb_of_sommet(at_pow))
          return e_orig;
        return normal_form;
      }
      if (!(kind & scalar_other) && (kind & scalar_decimal))
        return simplifier(e_orig, contextptr);
      gen reduced;
      if (kind & scalar_other && (consecutive_factorials(e_orig, reduced, contextptr) ||
                                  compact_hyper(e_orig, reduced, contextptr)))
        return reduced;
      if (kind == scalar_function) {
        if (log_ratio(e_orig, reduced, contextptr) ||
            (e_orig.is_symb_of_sommet(at_plus) && has_op(e_orig, *at_ln) &&
             combine_real_logs(e_orig, reduced, contextptr)))
          return reduced;
        if (has_op(e_orig, *at_ln) && has_op(e_orig, *at_pow) &&
            radical_log_sum().collect(e_orig, reduced, contextptr))
          return reduced;
        if (trig_identity(e_orig, reduced, contextptr) || combine_exp(e_orig, reduced, contextptr))
          return reduced;
        if (linear_radicals(e_orig))
          return ratnormal(e_orig, contextptr);
        if (e_orig.is_symb_of_sommet(at_neg) && e_orig._SYMBptr->feuille.is_symb_of_sommet(at_ln) &&
            reduce_log(e_orig._SYMBptr->feuille._SYMBptr->feuille, reduced, contextptr))
          return -reduced;
      }
      if (fold_exp_powers(e_orig, reduced, contextptr)) {
        if (reduced.is_symb_of_sommet(at_exp))
          return reduced;
        // Each recursive pass must strictly decrease the number of powers.
        if (lop(reduced, at_pow).size() < lop(e_orig, at_pow).size())
          return simplify(reduced, contextptr);
      }
      if (e_orig.is_symb_of_sommet(at_asinh) && !has_i(e_orig) && !complex_variables(contextptr))
        return e_orig;
      if (e_orig.is_symb_of_sommet(at_ln)) {
        const gen & a = e_orig._SYMBptr->feuille;
        if (a.is_symb_of_sommet(at_abs) && a._SYMBptr->feuille.type == _IDNT)
          return e_orig;
        if (a.is_symb_of_sommet(at_abs) &&
            (has_op(a, *at_sec) || has_op(a, *at_csc) || has_op(a, *at_tanh) ||
             has_op(a, *at_sinh) || has_op(a, *at_tan)))
          return e_orig;
        if (reduce_log(a, reduced, contextptr))
          return reduced;
        if (a.is_integer() || a.type == _IDNT || a.type == _FRAC)
          return e_orig;
      }
    }
    if (e_orig.type <= _POLY || has_num_coeff(e_orig))
      return e_orig;
    // Short logarithmic arithmetic needs no expansion of the phase inside
    // abs(sin(u))/abs(cos(u)). Such expansion can construct a cyclotomic
    // extension even though the existing real logarithms are already short.
    if (taille(e_orig, 129) <= 128) {
      vecteur atoms = lvar(e_orig);
      bool logarithmic = true, trig_abs = false;
      for (unsigned j = 0; j < atoms.size(); ++j) {
        const gen & atom = atoms[j];
        if (atom.type == _IDNT)
          continue;
        if (!atom.is_symb_of_sommet(at_ln)) {
          logarithmic = false;
          break;
        }
        const gen & arg = atom._SYMBptr->feuille;
        trig_abs = trig_abs ||
                   (contains(arg, *at_abs) && (contains(arg, *at_sin) || contains(arg, *at_cos)));
      }
      if (logarithmic && trig_abs) {
        vecteur from, to;
        for (unsigned j = 0; j < atoms.size(); ++j) {
          const gen & atom = atoms[j];
          if (!atom.is_symb_of_sommet(at_ln))
            continue;
          const gen & arg = atom._SYMBptr->feuille;
          vecteur absolute = lop(arg, at_abs);
          gen a, b;
          if (absolute.size() != 1 || !is_linear_wrt(arg, absolute[0], a, b, contextptr) ||
              !is_zero(b))
            continue;
          bool rational = a.type == _INT_ || a.type == _ZINT ||
                          (a.type == _FRAC &&
                           (a._FRACptr->num.type == _INT_ || a._FRACptr->num.type == _ZINT) &&
                           (a._FRACptr->den.type == _INT_ || a._FRACptr->den.type == _ZINT));
          const gen & trig = absolute[0]._SYMBptr->feuille;
          if (!rational || !is_strictly_positive(a, contextptr) ||
              (!trig.is_symb_of_sommet(at_sin) && !trig.is_symb_of_sommet(at_cos)))
            continue;
          gen reduced =
              symbolic(trig._SYMBptr->sommet, ratnormal(trig._SYMBptr->feuille, contextptr));
          from.push_back(atom);
          to.push_back(ln(a, contextptr) + symbolic(at_ln, symbolic(at_abs, reduced)));
        }
        return ratnormal(quotesubst(e_orig, from, to, contextptr), contextptr);
      }
      // A short sum of higher trig powers in a denominator is already a
      // useful rational form (including polar radii). The general trig
      // rewrite can multiply it into a much larger quotient and exhaust
      // a small stack. Normalize rational arithmetic without that rewrite.
      if (contains(e_orig, *at_sin) && contains(e_orig, *at_cos)) {
        vecteur inverses = lop(e_orig, at_inv);
        for (unsigned j = 0; j < inverses.size(); ++j) {
          const gen & den = inverses[j]._SYMBptr->feuille;
          if (!den.is_symb_of_sommet(at_plus))
            continue;
          vecteur powers = lop(den, at_pow);
          for (unsigned k = 0; k < powers.size(); ++k) {
            const gen & f = powers[k]._SYMBptr->feuille;
            if (f.type != _VECT || f._VECTptr->size() != 2)
              continue;
            const gen &base = f._VECTptr->front(), &n = f._VECTptr->back();
            if (n.type != _INT_ || n.val < 3 ||
                (!base.is_symb_of_sommet(at_sin) && !base.is_symb_of_sommet(at_cos)))
              continue;
            gen reduced = ratnormal(e_orig, contextptr);
            return taille(reduced, 129) <= taille(e_orig, 129) ? reduced : e_orig;
          }
        }
      }
    }
    // A single logarithm of a multivariate radical already is a compact
    // atom. Rational arithmetic outside it can cancel coefficients without
    // constructing the multivariate algebraic extension or expanding logs.
    // In particular this retains branches and avoids deep cold-call stacks.
    if (e_orig.is_symb_of_sommet(at_prod) && taille(e_orig, 97) <= 96) {
      vecteur logs = lop(e_orig, at_ln);
      if (logs.size() == 1) {
        const gen & arg = logs[0]._SYMBptr->feuille;
        vecteur ids = lidnt(arg);
        unsigned variables = 0;
        for (unsigned i = 0; i < ids.size(); ++i)
          if (ids[i] != cst_pi)
            ++variables;
        bool radical = contains(arg, *at_sqrt);
        if (!radical) {
          vecteur powers = lop(arg, at_pow);
          for (unsigned i = 0; i < powers.size(); ++i) {
            const gen & f = powers[i]._SYMBptr->feuille;
            if (f.type == _VECT && f._VECTptr->size() == 2 && f._VECTptr->back().type == _FRAC) {
              radical = true;
              break;
            }
          }
        }
        if (variables > 1 && radical)
          return ratnormal(e_orig, contextptr);
      }
    }
    // A*cos(u)+B*sin(u)+C is defined at every finite real u. A
    // half-angle rewrite introduces tan(u/2) poles and loses curve points.
    // Keep this affine harmonic chart compact; quadratic identities such
    // as sin(u)^2+cos(u)^2 still use the general simplifier.
    if (taille(e_orig, 257) <= 256) {
      vecteur trig = loptab(e_orig, sincostan_tab);
      if (trig.size() == 2 &&
          ((trig[0].is_symb_of_sommet(at_sin) && trig[1].is_symb_of_sommet(at_cos)) ||
           (trig[0].is_symb_of_sommet(at_cos) && trig[1].is_symb_of_sommet(at_sin))) &&
          trig[0]._SYMBptr->feuille == trig[1]._SYMBptr->feuille &&
          !lidnt(trig[0]._SYMBptr->feuille).empty()) {
        gen a, b, c, d;
        if (is_linear_wrt(e_orig, trig[0], a, b, contextptr) && !contains(a, trig[1]) &&
            is_linear_wrt(b, trig[1], c, d, contextptr))
          return ratnormal(e_orig, contextptr);
      }
    }
    if (taille(e_orig, 129) <= 128) {
      vecteur angles = lop(e_orig, at_atan);
      if (angles.size() > 1 && !lidnt(angles).empty()) {
        bool reciprocal = false;
        if (angles.size() == 2) {
          const gen &a = angles[0]._SYMBptr->feuille, &b = angles[1]._SYMBptr->feuille;
          reciprocal = is_zero(im(a, contextptr)) && is_zero(im(b, contextptr)) &&
                       is_zero(ratnormal(a * b - 1, contextptr));
        }
        // The explicit reciprocal pair already excludes its zero/pole.
        // Other variable atan combinations stay as atoms: logarithmic
        // branch repair can otherwise create atan(1/x) at a regular x=0.
        if (!reciprocal)
          return ratnormal(e_orig, contextptr);
      }
    }
    gen e = simplifier(e_orig, contextptr);
    // An algebraic extension for (a+x^(1/q))^(1/p) may have degree p*q.
    // Keep these powers as atoms while simplifying their rational coefficient
    // expressions. Normalizing them first can turn a short primitive into a
    // large rootof before the later power-protection stage is reached.
    vecteur nested, opaque;
    vecteur powers = lvar(e);
    for (unsigned j = 0; j < powers.size(); ++j) {
      if (!powers[j].is_symb_of_sommet(at_pow))
        continue;
      const gen & f = powers[j]._SYMBptr->feuille;
      if (f.type != _VECT || f._VECTptr->size() != 2 || f._VECTptr->back().type != _FRAC)
        continue;
      const gen & base = f._VECTptr->front();
      // A large base is also kept opaque; do not allocate a second unbounded
      // traversal merely to decide whether optional normalization is useful.
      bool deep = taille(base, 129) >= 129;
      if (!deep) {
        vecteur inner = lop(base, at_pow);
        for (unsigned k = 0; k < inner.size(); ++k) {
          const gen & p = inner[k]._SYMBptr->feuille;
          if (p.type == _VECT && p._VECTptr->size() == 2 && p._VECTptr->back().type == _FRAC) {
            deep = true;
            break;
          }
        }
      }
      if (deep) {
        if (nested.size() == 32)
          return e;
        nested.push_back(powers[j]);
      }
    }
    if (!nested.empty()) {
      for (unsigned j = 0, k = 0; j < nested.size(); ++j) {
        gen name;
        do {
          if (k >= 128)
            return e;
          name = identificateur(" nested_power_" + print_INT_(int(k++)));
        } while (contains(e, name) || eval(name, 1, contextptr) != name);
        opaque.push_back(name);
      }
      gen masked = quotesubst(e, nested, opaque, contextptr);
      gen reduced = simplify(masked, contextptr);
      reduced = quotesubst(reduced, opaque, nested, contextptr);
      // Reconstruct integer powers after restoring atoms, e.g. (u^(1/3))^3,
      // and merge sqrt/power spellings. These passes use rational algebra,
      // never the common algebraic-extension construction in normal().
      reduced = recursive_ratnormal(reduced, contextptr);
      return ratnormal(simplifier(reduced, contextptr), contextptr);
    }

    if (e.type == _FRAC)
      return _evalc(e_orig, contextptr);
    // sign(u) is defined at zero. Replacing it by abs(u)/u creates a
    // new hole, even when a vanishing smooth factor removes the cusp.
    // Keep sign as an exact atom while simplifying the surrounding algebra.
    vecteur vabs;
    // ratnormal added for E:=2*exp(t/25)/(19+exp(t/25)); F:=simplifier(int(E,t));
    // M:=(1/50)*int(E,t,50,100); simplify(M)
    vecteur lnv = lop(e, at_ln);
    if (!lnv.empty()) {
      vecteur oldlogs, newlogs;
      bool principal = complex_mode(contextptr) || complex_variables(contextptr) || has_i(e);
      for (unsigned i = 0; i < lnv.size(); ++i) {
        const gen & a = lnv[i]._SYMBptr->feuille;
        gen replacement;
        if (reduce_log(a, replacement, contextptr)) {
          oldlogs.push_back(lnv[i]);
          newlogs.push_back(replacement);
        }
      }
      if (!oldlogs.empty()) {
        e = ratnormal(subst(e, oldlogs, newlogs, true, contextptr), contextptr);
        if (e.type != _SYMB || !has_op(e, *at_ln))
          return e;
        lnv = lop(e, at_ln);
      }
      // Never merge branch-dependent logs by adding their arguments' phases.
      if (principal) {
        for (unsigned i = 0; i < lnv.size(); ++i) {
          const gen & a = lnv[i]._SYMBptr->feuille;
          if (!(a.is_integer() || a.type == _FRAC) || !is_strictly_positive(a, contextptr))
            return ratnormal(e, contextptr);
        }
      }
      if (lnv.size() > 1) {
        // With a variable of unknown sign, combining logs can both change
        // the principal value and remove a zero of a previous denominator.
        for (unsigned i = 0; i < lnv.size(); ++i) {
          const gen & a = lnv[i]._SYMBptr->feuille;
          if (!lidnt(a).empty() && !is_strictly_positive(a, contextptr))
            return e;
        }
        gen combined = lncollect(ratnormal(e, contextptr), contextptr);
        if (!is_undef(combined) && lop(combined, at_ln).size() < lnv.size())
          e = combined;
      }
      if (e.is_symb_of_sommet(at_ln)) {
        const gen & a = e._SYMBptr->feuille;
        gen reduced;
        if (reduce_log(a, reduced, contextptr))
          return reduced;
        if (a.is_integer() || a.type == _IDNT || a.type == _FRAC)
          return e;
      }
    }
    if (has_op(e, *at_exp)) {
#ifdef NO_STDEXCEPT
      gen et = ratnormal(_texpand(e, contextptr), contextptr);
      if (!is_undef(et) && lvar(et).size() < lvar(e).size())
        e = et;
#else
    try {
      gen et = ratnormal(_texpand(e, contextptr), contextptr);
      if (lvar(et).size() < lvar(e).size())
        e = et;
    } catch (std::runtime_error & err) {
      last_evaled_argptr(contextptr) = NULL;
    }
#endif
      e = _exp2pow(e, contextptr);
    }
    if (has_op(e, *at_pow))
      e = powneg2invpow(e, contextptr);
    if (has_op(e, *at_atan))
      e = ataninv2atan(e, contextptr);
    if (contains(e, cst_pi)) {
      e = cossinexp2rootof(e, contextptr);
      e = normal(e, contextptr);
    }
    if (e.type == _SYMB && e._SYMBptr->feuille.type != _VECT) {
      if (e._SYMBptr->sommet != at_inv && e._SYMBptr->sommet != at_neg)
        return e._SYMBptr->sommet(simplify(e._SYMBptr->feuille, contextptr), contextptr);
    }
    vabs = lop(e, at_abs);
    vecteur vabs2(vabs);
    iterateur it = vabs2.begin(), itend = vabs2.end();
    for (; it != itend; ++it) {
      *it = symbolic(at_abs, factor(it->_SYMBptr->feuille, false, contextptr));
    }
    e = quotesubst(e, vabs, vabs2, contextptr);
    vabs = lop(lvar(e), at_pow);
    vabs2 = vabs;
    it = vabs2.begin();
    itend = vabs2.end();
    for (; it != itend; ++it) {
      gen tmp = it->_SYMBptr->feuille;
      if (tmp.type == _VECT && tmp._VECTptr->size() == 2) {
        gen tmp1 = simplify(tmp._VECTptr->front(), contextptr);
        tmp1 = pow(tmp1, tmp._VECTptr->back(), contextptr);
        gen tmp2 = normal(tmp1, contextptr);
        *it = tmp2;
      }
    }
    // try to rewrite powers with less indep. vars
    vecteur bases, bases2;
    if (vabs2.size() > 1) {
      // tsimplify_common can return an error rather than a vector.
      // Check the tagged value before accessing its payload (no exceptions on SH4).
      gen common = tsimplify_common(vabs2, contextptr);
      if (is_undef(common))
        return common;
      if (common.type != _VECT || common._VECTptr->size() != vabs2.size())
        return gensizeerr("Invalid common-power simplification result");
      vabs2 = *common._VECTptr;
      if (1) {
        int S = int(vabs2.size());
        vector<int> base(S), expo(S);
        for (int i = 0; i < int(S); ++i) {
          gen g = vabs2[i];
          if (!g.is_symb_of_sommet(at_pow)) {
            bases.push_back(g);
            base[i] = int(bases.size() - 1);
            expo[i] = 1;
            continue;
          }
          gen b = g[1], e = g[2];
          if (has_op(b, *at_pow)) {
            bases.push_back(g);
            base[i] = int(bases.size() - 1);
            expo[i] = 1;
            continue;
          }
          if (e.type != _FRAC || e._FRACptr->num != 1 || e._FRACptr->den.type != _INT_) {
            bases.push_back(g);
            base[i] = int(bases.size() - 1);
            expo[i] = 1;
            continue;
          }
          int p = equalposcomp(bases, b);
          if (p == 0) {
            bases.push_back(b);
            base[i] = int(bases.size() - 1);
            expo[i] = e._FRACptr->den.val;
            continue;
          }
          base[i] = p - 1;
          expo[i] = e._FRACptr->den.val;
        }
        // find lcm of exponent of indices i having the same base
        vector<int> lcms(bases.size(), 1);
        for (int i = 0; i < S; ++i) {
          int p = base[i];
          // Divide first and bound the product before multiplying: long is
          // only 32 bits on SH4. A larger common field is optional work.
          if (expo[i] <= 0)
            return e_orig;
          int quotient = lcms[p] / gcd(lcms[p], expo[i]);
          if (quotient > 256 / expo[i])
            return e_orig;
          lcms[p] = quotient * expo[i];
        }
        for (int p = 0; p < int(bases.size()); ++p) {
          bases[p] = symb_pow(bases[p], fraction(1, lcms[p]));
          bases2.push_back(identificateur(" simplify_pow" + print_INT_(p)));
        }
        // rewrite vabs2
        for (int i = 0; i < S; ++i) {
          int p = base[i];
          if (lcms[p] == 1)
            continue;
          gen basesp1 = bases[p][1];
          if (basesp1.type < _IDNT)
            continue;
          // bases[p]^expo[i] is rewritten as (bases[p]^1/lcms[p])^(1/(lcms[p]/expo[i]))
          vabs2[i] = symb_pow(bases2[p], lcms[p] / expo[i]);
          vabs.push_back(basesp1);
          vabs2.push_back(symb_pow(bases2[p], lcms[p]));
        }
      }
    }
    e = quotesubst(e, vabs, vabs2, contextptr);
    e = quotesubst(e, vabs, vabs2,
                   contextptr); // second replacement because vabs2 might contain expression in vabs
    e = recursive_normal(e, contextptr);
    if (is_undef(e))
      return e;
    if (!bases.empty())
      e = quotesubst(e, bases2, bases, contextptr);
    // Don't touch fractional powers and absolute value anymore
    vabs2 = lvar(e);
    vabs.clear();
    for (unsigned int i = 0; i < vabs2.size(); ++i) {
      if (vabs2[i].is_symb_of_sommet(at_abs) || vabs2[i].is_symb_of_sommet(at_pow) ||
          vabs2[i].is_symb_of_sommet(at_integrate)) {
        vabs.push_back(vabs2[i]);
        continue;
      }
      if (vabs2[i].is_symb_of_sommet(at_exp)) {
        // detect sin/cos/tan/exp/ inside an exp
        gen tmp = _lin(_trig2exp(lvar(vabs2[i]._SYMBptr->feuille), contextptr), contextptr);
        if (has_op(tmp, *at_exp))
          vabs.push_back(vabs2[i]);
      }
    }
    if (!vabs.empty() && debug_infolevel)
      *logptr(contextptr) << gettext("simplify preserving ") << vabs << endl;
    int s = int(vabs.size());
    vabs2 = vecteur(s);
    for (int i = 0; i < s; ++i) {
      // vabs2[i]=identificateur(" "+vabs[i].print(contextptr));
      vabs2[i] = identificateur(" simplify_" + print_INT_(i));
    }
    gen esave = e;
    // check for the presence of trig/atrig functions
    vecteur v1(loptab(e, sincostan_tab));
    int s1 = int(v1.size()), s2 = int(loptab(e, asinacosatan_tab).size());
    if (s1 && s2) {
      // retry with e texpanded
      gen e2 = _texpand(v1, contextptr);
      if (e2.type == _VECT) {
        vecteur v2(loptab(e2, asinacosatan_tab));
        if (int(v2.size()) < s2) {
          e2 = simplify(e2, contextptr);
          if (e2.type == _VECT && e2 != v1) {
            e = subst(e, v1, e2, false, contextptr);
            return simplify(e, contextptr);
          }
        }
      }
    }
    if (s1 > 1) {
      // retry with trigtan/trigcos/trigsin/halftan
      vecteur existing_tangents = lop(v1, at_tan);
      gen e2;
      if (!existing_tangents.empty()) {
        e2 = recursive_normal(_trigtan(e, contextptr), contextptr);
        vecteur tangents = lop(e2, at_tan);
        bool same_domain = true;
        for (unsigned j = 0; j < tangents.size(); ++j)
          if (!equalposcomp(existing_tangents, tangents[j])) {
            same_domain = false;
            break;
          }
        if (same_domain && int(loptab(e2, sincostan_tab).size()) < s1)
          return simplify(e2, contextptr);
      }
      e2 = recursive_normal(_trigcos(e, contextptr), contextptr);
      if (int(loptab(e2, sincostan_tab).size()) < s1)
        return simplify(e2, contextptr);
      e2 = recursive_normal(_trigsin(e, contextptr), contextptr);
      if (int(loptab(e2, sincostan_tab).size()) < s1)
        return simplify(e2, contextptr);
      if (!existing_tangents.empty()) {
        e2 = _halftan(v1, contextptr);
        if (e2.type == _VECT) {
          vecteur w1(loptab(e2, sincostan_tab)), new_tangents = lop(e2, at_tan);
          bool same_domain = true;
          for (unsigned j = 0; j < new_tangents.size(); ++j)
            if (!equalposcomp(existing_tangents, new_tangents[j])) {
              same_domain = false;
              break;
            }
          // A new half-angle tangent can be infinite where the original
          // expression is regular. Fewer atoms alone is not a valid reason
          // to accept that loss of parameter points.
          if (same_domain && w1.size() < v1.size()) {
            e = subst(e, v1, e2, false, contextptr);
            return simplify(e, contextptr);
          }
        }
      }
    }
    e = quotesubst(e, vabs, vabs2, contextptr);
#if defined NO_STDEXCEPT // GIAC_HAS_STO_38
    {
      vecteur v2 = loptab(e, asinacosatan_tab);
      if (!v2.empty()) {
        unsigned count = 0;
        for (unsigned i = 0; i < v2.size(); ++i) {
          if (v2[i].is_symb_of_sommet(at_asin) || v2[i].is_symb_of_sommet(at_acos))
            count += int(lidnt(v2[i]).size());
        }
        if (count > 1)
          return quotesubst(e, vabs2, vabs, contextptr);
      }
    }
#endif
    // Counts taken before quotesubst include functions hidden inside the
    // protected atoms. Do not expand or index those now-absent functions.
    s1 = int(loptab(e, sincostan_tab).size());
    s2 = int(loptab(e, asinacosatan_tab).size());
    gen g = tsimplify_noexpln(e, s1, s2, contextptr);
    gen glin = cklin(g, contextptr);
    bool glinb = glin != g;
    g = glin;
    g = _exp2pow(g, contextptr);
    if (s1 <= 1 && s2 <= 1) {
      g = quotesubst(g, vabs2, vabs, contextptr);
      return ratnormal(g, contextptr); //glinb?g:ratnormal(g,contextptr);
    }
    int te = taille(e, RAND_MAX);
    int tg = taille(g, 10 * te);
    if (tg >= 10 * te)
      return esave;
    // convert back to trig and atrig functions
    g = expln2trig(g, contextptr);
    if (!complex_mode(contextptr) && !has_i(g)) {
      if (s1) {
        if (v1.front().is_symb_of_sommet(at_sin)) {
          g = trigsin(g, contextptr);
          g = recursive_normal(g, contextptr);
          return quotesubst(g, vabs2, vabs, contextptr);
        }
      }
#ifdef FXCG
      if (s1 != 2 || v1.size() != 2 || !v1[0].is_symb_of_sommet(at_tan) ||
          !v1[1].is_symb_of_sommet(at_tan))
#endif
        g = recursive_normal(trigcos(g, contextptr), contextptr);
      return quotesubst(g, vabs2, vabs, contextptr);
    }
    gen reg, img;
    reim(g, reg, img, contextptr);
    reg = recursive_normal(reg, contextptr);
    img = recursive_normal(img, contextptr);
    if (s1) {
      gen g1(normal(trigcos(reg, contextptr), contextptr),
             normal(trigcos(img, contextptr), contextptr));
      gen g2(normal(trigsin(reg, contextptr), contextptr),
             normal(trigsin(img, contextptr), contextptr));
      g1 = quotesubst(g1, vabs2, vabs, contextptr);
      g2 = quotesubst(g2, vabs2, vabs, contextptr);
      int g1s = int(lvar(g1).size()), g2s = int(lvar(g2).size());
      if (g1s != g2s)
        return g1s < g2s ? g1 : g2;
      g1s = taille(g1, RAND_MAX), g2s = taille(g2, RAND_MAX);
      if (g1s != g2s)
        return g1s < g2s ? g1 : g2;
      if (v1.front().is_symb_of_sommet(at_sin))
        return g2;
      return g1;
    }
    g = gen(normal(trigcos(reg, contextptr), contextptr),
            normal(trigcos(img, contextptr), contextptr));
    g = quotesubst(g, vabs2, vabs, contextptr);
    return g;
  }

  gen simplify(const gen & e_orig, GIAC_CONTEXT) {
    if (ctrl_c || interrupted)
      return gensizeerr(contextptr);
    bool large_power = false;
    if (!simplify_preflight(e_orig, large_power))
      return simplify_shallow_leaf(e_orig, contextptr);
    if (large_power)
      return e_orig;
    // A rational normalization may replace cos(u)^(2m) by
    // (1-sin(u)^2)^m, expanding a compact integer trig product. Preserve
    // this already compact form once its degree is large. No real-only
    // placeholder is used: the original entire functions remain intact.
    if (e_orig.is_symb_of_sommet(at_prod) && e_orig._SYMBptr->feuille.type == _VECT &&
        e_orig._SYMBptr->feuille._VECTptr->size() <= 4 && taille(e_orig, 65) <= 64) {
      const vecteur & factors = *e_orig._SYMBptr->feuille._VECTptr;
      bool simple = true, large = false;
      for (unsigned i = 0; i < factors.size() && simple; ++i) {
        const gen & factor = factors[i];
        if (factor.type == _INT_ || factor.type == _ZINT || factor.type == _FRAC ||
            factor.type == _IDNT || factor.is_symb_of_sommet(at_sin) ||
            factor.is_symb_of_sommet(at_cos))
          continue;
        if (factor.is_symb_of_sommet(at_inv)) {
          const gen & den = factor._SYMBptr->feuille;
          if (den.type == _INT_ || den.type == _ZINT || den.type == _FRAC)
            continue;
        }
        if (!factor.is_symb_of_sommet(at_pow) || factor._SYMBptr->feuille.type != _VECT) {
          simple = false;
          break;
        }
        const vecteur & power = *factor._SYMBptr->feuille._VECTptr;
        if (power.size() != 2 || power[1].type != _INT_ || power[1].val < 1 ||
            (!power[0].is_symb_of_sommet(at_sin) && !power[0].is_symb_of_sommet(at_cos))) {
          simple = false;
          break;
        }
        large = large || power[1].val >= 32;
      }
      if (simple && large)
        return e_orig;
    }
    bool psi = false;
    unsigned budget = 2048;
    unsigned terms = simplify_special_terms(e_orig, psi, budget, 0);
    if (!budget)
      return e_orig;
    // Saturate at 257 so the existing 64-term special-function gate and
    // a 256-term general distribution gate share one bounded traversal.
    // Multivariate normalization can expand short nested powers into
    // thousands of monomials. Keep the same 64-term distribution budget
    // before constructing polynomial coefficient arrays.
    if (terms > 64 && (lidnt(e_orig).size() > 1 || terms > 256))
      return e_orig;
    if (terms > 64) {
      if (contains(e_orig, *at_sqrt))
        return e_orig;
      vecteur roots = lop(e_orig, at_pow);
      for (unsigned j = 0; j < roots.size(); ++j) {
        const gen & f = roots[j]._SYMBptr->feuille;
        if (f.type == _VECT && f._VECTptr->size() == 2 && f[1] == gen(1) / 2)
          return e_orig;
      }
    }
    // Factored trigonometric products can create exponentially many
    // independent polynomial terms before trig identities are applied.
    if (terms > 64 && (contains(e_orig, *at_sin) || contains(e_orig, *at_cos)))
      return e_orig;
    // Treat dilogarithms and lazy conditional values as algebraic atoms.
    // Expanding their phases can construct large cyclotomic extensions;
    // descending into when can evaluate an undefined unselected branch.
    if (contains(e_orig, *at_Li2) || contains(e_orig, *at_when) || contains(e_orig, *at_piecewise))
      return terms > 64 ? e_orig : ratnormal(e_orig, contextptr);
    // Keep large closed trig constants out of algebraic-extension/trig
    // rewriting. Only explicit rational multiples of pi are masked: these
    // sin/cos values are real, even when other constants in the expression
    // are complex. Small identities and expressions with variables retain
    // the ordinary simplifier; other special-function guards keep priority.
    if (!psi && e_orig.type == _SYMB && budget < 1920) {
      unsigned constant_size = taille(e_orig, 513);
      if (constant_size > 128 && constant_size < 513) {
        vecteur ids = lidnt(e_orig);
        bool pure = true;
        for (unsigned j = 0; j < ids.size(); ++j)
          if (ids[j] != cst_pi) {
            pure = false;
            break;
          }
        vecteur atoms = pure ? lvar(e_orig) : vecteur(0), closed, names;
        for (unsigned j = 0; j < atoms.size(); ++j) {
          const gen & atom = atoms[j];
          if (!(atom.is_symb_of_sommet(at_sin) || atom.is_symb_of_sommet(at_cos)))
            continue;
          gen argument = atom._SYMBptr->feuille;
          if (taille(argument, 17) > 16)
            continue;
          // Read a small scalar*pi product without normalizing its argument.
          // In particular a short syntax tree containing an enormous power
          // is not permission to evaluate that power during this guard.
          vecteur factors;
          if (argument.is_symb_of_sommet(at_division) && argument._SYMBptr->feuille.type == _VECT) {
            const vecteur & v = *argument._SYMBptr->feuille._VECTptr;
            if (v.size() != 2)
              continue;
            factors.push_back(symbolic(at_inv, v[1]));
            argument = gen(v[0]);
          }
          if (argument.is_symb_of_sommet(at_neg)) {
            factors.push_back(-1);
            argument = gen(argument._SYMBptr->feuille);
          }
          if (argument.is_symb_of_sommet(at_prod) && argument._SYMBptr->feuille.type == _VECT) {
            const vecteur & v = *argument._SYMBptr->feuille._VECTptr;
            if (v.size() > 4)
              continue;
            for (unsigned k = 0; k < v.size(); ++k)
              factors.push_back(v[k]);
          } else
            factors.push_back(argument);
          gen q = 1;
          unsigned pi_count = 0;
          bool valid = true;
          for (unsigned k = 0; k < factors.size(); ++k) {
            gen factor = factors[k];
            if (factor == cst_pi) {
              ++pi_count;
              continue;
            }
            bool inverse = factor.is_symb_of_sommet(at_inv);
            if (inverse)
              factor = gen(factor._SYMBptr->feuille);
            gen numerator = factor, denominator = 1;
            if (factor.type == _FRAC) {
              numerator = factor._FRACptr->num;
              denominator = factor._FRACptr->den;
            }
            if (numerator.type != _INT_ || denominator.type != _INT_ || numerator.val < -4096 ||
                numerator.val > 4096 || denominator.val < -4096 || denominator.val > 4096 ||
                !denominator.val || (inverse && !numerator.val)) {
              valid = false;
              break;
            }
            q = q * rdiv(inverse ? denominator : numerator, inverse ? numerator : denominator,
                         contextptr);
          }
          if (!valid || pi_count != 1 || q.type != _FRAC || q._FRACptr->num.type != _INT_ ||
              q._FRACptr->den.type != _INT_ || q._FRACptr->den.val <= 6 ||
              q._FRACptr->den.val > 4096)
            continue;
          closed.push_back(atom);
        }
        if (closed.size() >= 2 && closed.size() <= 8) {
          if (terms > 64)
            return e_orig;
          for (unsigned j = 0, k = 0; j < closed.size(); ++j) {
            gen name;
            do {
              if (k >= 32)
                return e_orig;
              name = identificateur(" simplify_closed_trig_" + print_INT_(int(k++)));
            } while (contains(e_orig, name) || eval(name, 1, contextptr) != name);
            names.push_back(name);
          }
          gen masked = quotesubst(e_orig, closed, names, contextptr);
          // Rational arithmetic still performs exact cancellations, but does
          // not rewrite trigonometric functions or grow an algebraic field.
          gen result = ratnormal(masked, contextptr);
          result = quotesubst(result, names, closed, contextptr);
          return taille(result, constant_size + 1) <= constant_size ? result : e_orig;
        }
      }
    }
    if (!psi)
      return simplify_special_core(e_orig, contextptr);
    // Keep real odd-root factors intact through rational/trigonometric
    // simplification. In particular sign(g) must stay defined at g=0.
    vecteur root_powers = lop(e_orig, at_pow), root_signs = lop(e_orig, at_sign);
    vecteur real_roots, root_names;
    for (unsigned i = 0; i < root_powers.size(); ++i) {
      const gen & f = root_powers[i]._SYMBptr->feuille;
      if (f.type != _VECT || f._VECTptr->size() != 2)
        continue;
      const gen &base = (*f._VECTptr)[0], &exponent = (*f._VECTptr)[1];
      if (!base.is_symb_of_sommet(at_abs) || exponent.type != _FRAC ||
          !is_one(exponent._FRACptr->num) || exponent._FRACptr->den.type != _INT_)
        continue;
      int n = exponent._FRACptr->den.val;
      if (n < 3 || n > 9 || !(n % 2))
        continue;
      const gen & argument = base._SYMBptr->feuille;
      if (taille(argument, 129) > 128 || !is_zero(im(argument, contextptr)))
        continue;
      real_roots.push_back(root_powers[i]);
      for (unsigned j = 0; j < root_signs.size(); ++j)
        if (root_signs[j]._SYMBptr->feuille == argument && !equalposcomp(real_roots, root_signs[j]))
          real_roots.push_back(root_signs[j]);
      if (real_roots.size() > 32)
        return e_orig;
    }
    if (!real_roots.empty()) {
      unsigned k = 0;
      for (unsigned i = 0; i < real_roots.size(); ++i) {
        gen name;
        do {
          if (k >= 128)
            return e_orig;
          name = identificateur(" simplify_real_root_" + print_INT_(int(k++)));
        } while (contains(e_orig, name) || eval(name, 1, contextptr) != name);
        root_names.push_back(name);
      }
      gen masked = quotesubst(e_orig, real_roots, root_names, contextptr);
      return quotesubst(simplify(masked, contextptr), root_names, real_roots, contextptr);
    }
    vecteur psi_atoms = lop(e_orig, at_Psi), special, replacement;
    // The real placeholders below are valid for positive rational Psi
    // arguments and nonnegative integer orders. Inspect their syntax without
    // evaluating a possibly expensive or complex special function.
    if (!psi_atoms.empty() && terms > 64)
      return e_orig;
    for (unsigned i = 0; i < psi_atoms.size(); ++i) {
      const gen & f = psi_atoms[i]._SYMBptr->feuille;
      const gen * argument = &f;
      if (f.type == _VECT) {
        const vecteur & v = *f._VECTptr;
        if (v.size() != 2 || v[1].type != _INT_ || v[1].val < 0)
          continue;
        argument = &v[0];
      }
      const gen & a = *argument;
      bool rational = a.type == _INT_ || a.type == _ZINT;
      if (a.type == _FRAC)
        rational = (a._FRACptr->num.type == _INT_ || a._FRACptr->num.type == _ZINT) &&
                   (a._FRACptr->den.type == _INT_ || a._FRACptr->den.type == _ZINT) &&
                   !is_zero(a._FRACptr->den);
      if (rational && is_strictly_positive(a, contextptr))
        special.push_back(psi_atoms[i]);
    }
    // Protect closed inverse angles when integer powers make logarithmic
    // rewrites grow. Simple angle sums still use the normal identities,
    // including atan(a)+atan(1/a) and asin(a)+acos(a).
    vecteur atoms = lvar(e_orig);
    vecteur powers = lop(e_orig, at_pow);
    bool angle_power = false;
    for (unsigned i = 0; i < powers.size() && !angle_power; ++i) {
      const gen & f = powers[i]._SYMBptr->feuille;
      if (f.type != _VECT || f._VECTptr->size() != 2)
        continue;
      const gen &base = (*f._VECTptr)[0], &exponent = (*f._VECTptr)[1];
      if (exponent.type == _INT_ && exponent.val >= 2 &&
          (base.is_symb_of_sommet(at_atan) || base.is_symb_of_sommet(at_asin) ||
           base.is_symb_of_sommet(at_acos)) &&
          equalposcomp(atoms, base))
        angle_power = true;
    }
    // Multiplication may retain h*h instead of constructing the power h^2.
    // Detect that spelling too, without expanding a sum or a product.
    if (!angle_power) {
      vecteur products = lop(e_orig, at_prod);
      for (unsigned i = 0; i < products.size() && !angle_power; ++i) {
        const gen & f = products[i]._SYMBptr->feuille;
        if (f.type != _VECT)
          continue;
        const vecteur & v = *f._VECTptr;
        for (unsigned j = 0; j < v.size() && !angle_power; ++j) {
          if (!(v[j].is_symb_of_sommet(at_atan) || v[j].is_symb_of_sommet(at_asin) ||
                v[j].is_symb_of_sommet(at_acos)) ||
              !equalposcomp(atoms, v[j]))
            continue;
          for (unsigned k = 0; k < j; ++k)
            if (v[k] == v[j]) {
              angle_power = true;
              break;
            }
        }
      }
    }
    for (unsigned i = 0; i < atoms.size(); ++i) {
      const gen & atom = atoms[i];
      if (!angle_power ||
          !(atom.is_symb_of_sommet(at_atan) || atom.is_symb_of_sommet(at_asin) ||
            atom.is_symb_of_sommet(at_acos)) ||
          taille(atom, 65) > 64)
        continue;
      vecteur names = lidnt(atom);
      bool closed = true;
      for (unsigned j = 0; j < names.size(); ++j)
        if (names[j] != cst_pi) {
          closed = false;
          break;
        }
      if (!closed)
        continue;
      const gen & argument = atom._SYMBptr->feuille;
      if (!is_zero(im(argument, contextptr)))
        continue;
      if (!atom.is_symb_of_sommet(at_atan) &&
          (!(is_zero(1 - argument) || is_strictly_positive(1 - argument, contextptr)) ||
           !(is_zero(1 + argument) || is_strictly_positive(1 + argument, contextptr))))
        continue;
      special.push_back(atom);
    }
    if (special.empty())
      return simplify_special_core(e_orig, contextptr);
    // Retain factored special-function arithmetic when distributing it
    // would exceed the same 64-term budget used by the integration rules.
    if (terms > 64)
      return e_orig;
    if (special.size() > 64)
      return e_orig;
    unsigned candidate = 0;
    for (unsigned i = 0; i < special.size(); ++i) {
      gen atom;
      do {
        if (candidate >= 128)
          return e_orig;
        atom = identificateur(" simplify_Psi_" + print_INT_(int(candidate++)));
      } while (contains(e_orig, atom) || eval(atom, 1, contextptr) != atom);
      replacement.push_back(atom);
    }
    gen masked = quotesubst(e_orig, special, replacement, contextptr);
    gen result = simplify_special_core(masked, contextptr);
    return quotesubst(result, replacement, special, contextptr);
  }
  static const char _expln2trig_s[] = "expln2trig";
  static define_unary_function_eval(__expln2trig, &expln2trig, _expln2trig_s);
  define_unary_function_ptr5(at_expln2trig, alias_at_expln2trig, &__expln2trig, 0, true);

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool simplify_root_domain(const gen & args) {
    if (taille(args, 257) > 256)
      return false;
    // Preserve inherited holes of explicit factored quotients. Exact
    // shared-factor detection needs no expansion or polynomial root search.
    if (args.is_symb_of_sommet(at_prod) && args._SYMBptr->feuille.type == _VECT) {
      const vecteur & f = *args._SYMBptr->feuille._VECTptr;
      for (unsigned j = 0; j < f.size(); ++j) {
        if (!f[j].is_symb_of_sommet(at_inv))
          continue;
        const gen & den = f[j]._SYMBptr->feuille;
        if (den.type == _INT_ || den.type == _ZINT)
          continue;
        for (unsigned k = 0; k < f.size(); ++k)
          if (f[k] == den)
            return true;
      }
    }
    // Algebraic normalization of an additive radical denominator can
    // multiply by a vanishing conjugate, creating new holes. Preserve the
    // original denominator through products and powers as well as 1/(a+r).
    if (has_op(args, *at_sqrt) || has_op(args, *at_pow)) {
      vecteur quotients = mergevecteur(lop(args, at_inv), lop(args, at_division));
      for (unsigned j = 0; j < quotients.size(); ++j) {
        gen den = quotients[j]._SYMBptr->feuille;
        if (quotients[j].is_symb_of_sommet(at_division)) {
          if (den.type != _VECT || den._VECTptr->size() != 2)
            continue;
          den = gen(den[1]);
        }
        if (!has_op(den, *at_plus))
          continue;
        if (has_op(den, *at_sqrt))
          return true;
        vecteur powers = lop(den, at_pow);
        for (unsigned k = 0; k < powers.size(); ++k) {
          const gen & f = powers[k]._SYMBptr->feuille;
          if (f.type == _VECT && f._VECTptr->size() == 2 && f[1] == gen(1) / 2)
            return true;
        }
      }
    }
    // Principal complex roots and real logarithm magnitudes carry domain
    // information that a real algebraic surrogate cannot discard.
    if (has_i(args) || contains(args, *at_ln)) {
      if (has_op(args, *at_sqrt))
        return true;
      vecteur powers = lop(args, at_pow);
      for (unsigned j = 0; j < powers.size(); ++j) {
        const gen & f = powers[j]._SYMBptr->feuille;
        if (f.type == _VECT && f._VECTptr->size() == 2 && f[1] == gen(1) / 2)
          return true;
      }
    }
    // Logarithms of even powers encode excluded zeros. Combining them
    // with a quotient log can otherwise erase its sign/domain restriction.
    if (!has_i(args) && has_op(args, *at_ln)) {
      vecteur logs = lop(args, at_ln);
      bool square = false, quotient = false;
      for (unsigned j = 0; j < logs.size() && logs.size() > 1; ++j) {
        const gen & u = logs[j]._SYMBptr->feuille;
        quotient = quotient || has_op(u, *at_inv) || has_op(u, *at_division);
        if (u.is_symb_of_sommet(at_pow) && u._SYMBptr->feuille.type == _VECT &&
            u._SYMBptr->feuille._VECTptr->size() == 2) {
          const gen & n = u._SYMBptr->feuille[1];
          if (n.type == _INT_ && n.val > 0 && n.val % 2 == 0)
            square = true;
        }
      }
      if (square && quotient)
        return true;
    }
    // Half-angle root quotients retain periodic domain information in abs.
    // Conjugate rationalization can cancel a separate cosine denominator.
    if (has_op(args, *at_abs) && (has_op(args, *at_sin) || has_op(args, *at_cos))) {
      vecteur inverses = lop(args, at_inv), divisions = lop(args, at_division);
      for (unsigned j = 0; j < inverses.size(); ++j) {
        const gen & den = inverses[j]._SYMBptr->feuille;
        if (has_op(den, *at_sin) || has_op(den, *at_cos))
          return true;
      }
      for (unsigned j = 0; j < divisions.size(); ++j) {
        const gen & f = divisions[j]._SYMBptr->feuille;
        if (f.type == _VECT && f._VECTptr->size() == 2 &&
            (has_op(f[1], *at_sin) || has_op(f[1], *at_cos)))
          return true;
      }
    }
    // Rationalizing a trig atan argument can multiply numerator and
    // denominator by a vanishing conjugate, adding holes to a global chart.
    if (has_op(args, *at_atan) && (has_op(args, *at_sin) || has_op(args, *at_cos)))
      return true;
    // Rational inner arguments of real roots must not be replaced by a
    // principal complex power during algebraic normalization.
    if (has_op(args, *at_surd) || has_op(args, *at_NTHROOT)) {
      vecteur roots = mergevecteur(lop(args, at_surd), lop(args, at_NTHROOT));
      for (unsigned j = 0; j < roots.size(); ++j) {
        const gen & f = roots[j]._SYMBptr->feuille;
        if (f.type == _VECT && f._VECTptr->size() == 2) {
          bool nth = roots[j].is_symb_of_sommet(at_NTHROOT);
          const gen &u = f[nth ? 1 : 0], &n = f[nth ? 0 : 1];
          if ((n.type == _INT_ && n.val > 1 && n.val % 2) || has_op(u, *at_inv) ||
              has_op(u, *at_division))
            return true;
        }
      }
    }
    return false;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool simplify_atan_addition(const gen & g, gen & result, GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr) || !angle_radian(contextptr) ||
        taille(g, 129) > 128)
      return false;
    vecteur angles = lop(g, at_atan);
    if (angles.size() != 3)
      return false;
    gen remaining = g;
    vecteur coefficients;
    for (unsigned j = 0; j < 3; ++j) {
      gen c, next;
      if (!is_linear_wrt(remaining, angles[j], c, next, contextptr) || !equation_rational(c) ||
          is_zero(c))
        return false;
      coefficients.push_back(c);
      remaining = next;
    }
    if (!equation_rational(remaining))
      return false;
    for (unsigned j = 0; j < 3; ++j) {
      unsigned k = (j + 1) % 3, l = (j + 2) % 3;
      if (coefficients[k] != coefficients[l] || coefficients[j] != -coefficients[k])
        continue;
      gen u = angles[k]._SYMBptr->feuille, v = angles[l]._SYMBptr->feuille;
      unsigned budget = 128;
      equation_polynomial_budget ub, vb, nb, db;
      if (!equation_polynomial_bound(u, budget, 0, ub) ||
          !equation_polynomial_bound(v, budget, 0, vb) || ub.degree > 4 || vb.degree > 4 ||
          !is_zero(im(u, contextptr)) || !is_zero(im(v, contextptr)))
        continue;
      const gen & argument = angles[j]._SYMBptr->feuille;
      gen N = 1, D = 1;
      vecteur factors =
          argument.is_symb_of_sommet(at_prod) && argument._SYMBptr->feuille.type == _VECT
              ? *argument._SYMBptr->feuille._VECTptr
              : makevecteur(argument);
      for (unsigned f = 0; f < factors.size(); ++f) {
        if (factors[f].is_symb_of_sommet(at_inv))
          D = D * factors[f]._SYMBptr->feuille;
        else if (factors[f].is_symb_of_sommet(at_division) &&
                 factors[f]._SYMBptr->feuille.type == _VECT &&
                 factors[f]._SYMBptr->feuille._VECTptr->size() == 2) {
          N = N * factors[f]._SYMBptr->feuille[0];
          D = D * factors[f]._SYMBptr->feuille[1];
        } else
          N = N * factors[f];
      }
      if (!equation_polynomial_bound(N, budget, 0, nb) ||
          !equation_polynomial_bound(D, budget, 0, db) || nb.degree > 8 || db.degree > 8)
        continue;
      gen d = 1 - u * v, scale = ratnormal(D / d, contextptr);
      // Proportional original denominators are essential: equality only
      // after cancelling an extra factor would silently fill its holes.
      if (!equation_rational(scale) || is_zero(scale) ||
          !is_zero(ratnormal(N - scale * (u + v), contextptr)))
        continue;
      gen value = symbolic(at_when, makesequence(symbolic(at_superieur_strict, makesequence(d, 0)),
                                                 0, cst_pi * symbolic(at_sign, u + v)));
      result = symbolic(at_when,
                        makesequence(symb_equal(d, 0), undef, remaining + coefficients[k] * value));
      return true;
    }
    return false;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool simplify_minmax_clamp(const gen & g, gen & result, GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr) ||
        !g.is_symb_of_sommet(at_plus) || taille(g, 65) > 64)
      return false;
    const gen & terms = g._SYMBptr->feuille;
    if (terms.type != _VECT || terms._VECTptr->size() != 2)
      return false;
    gen left = terms[0], right = terms[1], cl = equation_numeric_factor(left),
        cr = equation_numeric_factor(right);
    if (left.is_symb_of_sommet(at_min)) {
      gen tmp = left;
      left = right;
      right = tmp;
      tmp = cl;
      cl = cr;
      cr = tmp;
    }
    if (!left.is_symb_of_sommet(at_max) || !right.is_symb_of_sommet(at_min) ||
        !equation_rational(cl) || is_zero(cl) || cl != -cr)
      return false;
    const gen &lv = left._SYMBptr->feuille, &rv = right._SYMBptr->feuille;
    if (lv.type != _VECT || rv.type != _VECT || lv._VECTptr->size() != 2 ||
        rv._VECTptr->size() != 2)
      return false;
    for (unsigned j = 0; j < 2; ++j)
      for (unsigned k = 0; k < 2; ++k) {
        if (!lv[j].is_symb_of_sommet(at_min) || !rv[k].is_symb_of_sommet(at_max))
          continue;
        const gen &inner = lv[j]._SYMBptr->feuille, &other = rv[k]._SYMBptr->feuille;
        if (inner.type != _VECT || other.type != _VECT || inner._VECTptr->size() != 2 ||
            other._VECTptr->size() != 2)
          continue;
        gen a = lv[1 - j], b = rv[1 - k];
        for (unsigned l = 0; l < 2; ++l)
          for (unsigned m = 0; m < 2; ++m) {
            if (inner[l] != b || other[m] != a || inner[1 - l] != other[1 - m])
              continue;
            unsigned budget = 96;
            equation_polynomial_budget bound;
            gen vars = makevecteur(a, b, inner[1 - l]);
            bool real = true;
            for (unsigned n = 0; n < 3; ++n)
              if (!equation_polynomial_bound(vars[n], budget, 0, bound) || bound.degree > 8 ||
                  bound.terms > 32 || !is_zero(im(vars[n], contextptr)))
                real = false;
            if (!real)
              continue;
            // For a<=b both clamp orders agree. For a>b they are the
            // constants a and b, regardless of the middle argument.
            result = cl * (a - b + symbolic(at_abs, a - b)) / 2;
            return true;
          }
      }
    return false;
  }

#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((noinline, optimize("Os")))
#endif
  static bool simplify_conjugate_roots(const gen & g, gen & result, GIAC_CONTEXT) {
    if (complex_mode(contextptr) || complex_variables(contextptr) ||
        !g.is_symb_of_sommet(at_plus) || taille(g, 97) > 96)
      return false;
    const gen & f = g._SYMBptr->feuille;
    if (f.type != _VECT || f._VECTptr->size() != 2)
      return false;
    gen radicands[2];
    for (unsigned j = 0; j < 2; ++j) {
      const gen & root = f[j];
      if (root.is_symb_of_sommet(at_sqrt))
        radicands[j] = root._SYMBptr->feuille;
      else if (root.is_symb_of_sommet(at_pow) && root._SYMBptr->feuille.type == _VECT &&
               root._SYMBptr->feuille._VECTptr->size() == 2 &&
               root._SYMBptr->feuille[1] == plus_one_half)
        radicands[j] = root._SYMBptr->feuille[0];
      else
        return false;
    }
    vecteur roots = mergevecteur(lop(radicands[0], at_sqrt), lop(radicands[0], at_pow));
    for (unsigned j = 0; j < roots.size(); ++j) {
      gen W;
      if (roots[j].is_symb_of_sommet(at_sqrt))
        W = roots[j]._SYMBptr->feuille;
      else {
        const gen & v = roots[j]._SYMBptr->feuille;
        if (v.type != _VECT || v._VECTptr->size() != 2 || v[1] != plus_one_half)
          continue;
        W = v[0];
      }
      unsigned budget = 128;
      equation_polynomial_budget wb, ub, vb;
      if (!equation_polynomial_bound(W, budget, 0, wb) || wb.degree > 4 || wb.terms > 16)
        continue;
      gen B, U;
      if (!is_linear_wrt(radicands[0], roots[j], B, U, contextptr) || !equation_rational(B) ||
          is_zero(B) || !equation_polynomial_bound(U, budget, 0, ub) || ub.degree > 2 ||
          ub.terms > 8 || !is_zero(im(U, contextptr)) || !is_zero(im(W, contextptr)) ||
          !is_zero(ratnormal(radicands[1] - U + B * roots[j], contextptr)))
        continue;
      gen V = ratnormal(U * U - B * B * W, contextptr);
      if (!equation_polynomial_bound(V, budget, 0, vb) || vb.terms > 16)
        continue;
      // The exact real domain is V>=0 and U>=sqrt(V), equivalent to
      // W>=0 and both outer radicands nonnegative (B is nonzero).
      gen magnitude = symbolic(at_sqrt, V);
      bool square = false;
      if (V.is_symb_of_sommet(at_pow) && V._SYMBptr->feuille.type == _VECT &&
          V._SYMBptr->feuille._VECTptr->size() == 2) {
        const gen & v = V._SYMBptr->feuille;
        if (v[1].type == _INT_ && v[1].val > 0 && v[1].val % 2 == 0) {
          magnitude = symbolic(at_abs, pow(v[0], v[1].val / 2, contextptr));
          square = true;
        }
      }
      gen value = symbolic(at_sqrt, 2 * (U + magnitude));
      value =
          symbolic(at_when, makesequence(symbolic(at_inferieur_strict, makesequence(U, magnitude)),
                                         undef, value));
      result = square ? value
                      : gen(symbolic(at_when,
                                     makesequence(symbolic(at_inferieur_strict, makesequence(V, 0)),
                                                  undef, value)));
      return true;
    }
    return false;
  }

  // On nonzero real t, the two principal roots multiply to sign(t).
  // Keep t=0 excluded. Never choose either sign for a free complex symbol.
  static bool principal_pair(const gen & g, gen & result, GIAC_CONTEXT) {
    if (!g.is_symb_of_sommet(at_prod) || g._SYMBptr->feuille.type != _VECT ||
        g._SYMBptr->feuille._VECTptr->size() != 2 || complex_variables(contextptr))
      return false;
    const vecteur & pair = *g._SYMBptr->feuille._VECTptr;
    gen x, invx;
    for (unsigned i = 0; i < 2; ++i) {
      if (!pair[i].is_symb_of_sommet(at_pow))
        return false;
      const gen & f = pair[i]._SYMBptr->feuille;
      if (f.type != _VECT || f._VECTptr->size() != 2 || f[1] != plus_one_half)
        return false;
      if (f[0].is_symb_of_sommet(at_inv))
        invx = f[0]._SYMBptr->feuille;
      else
        x = f[0];
    }
    if (x.type != _IDNT || x != invx || !is_assumed_real(x, contextptr) || is_undef(x) || is_inf(x))
      return false;
    result = symb_when(symb_equal(x, 0), undef, symbolic(at_sign, x));
    return true;
  }

  gen _simplify(const gen & args, GIAC_CONTEXT) {
    if (ctrl_c || interrupted)
      return gensizeerr(contextptr);
    if (args.type <= _IDNT || (args.type == _STRNG && args.subtype == -1))
      return args;
    // A conditional value is a lazy branch boundary. Evaluating or
    // normalizing both branches can enter an undefined Gamma/log branch.
    if (args.is_symb_of_sommet(at_when)) {
      // subst may leave a quoted guard such as when(0=0,undef,...).
      // Select rational comparisons directly. A closed trig guard may
      // still contain radicals; let when resolve it for scalar results.
      const gen & f = args._SYMBptr->feuille;
      if (f.type == _VECT && f._VECTptr->size() == 3 && f[0].is_symb_of_sommet(at_equal)) {
        const gen & eq = f._VECTptr->front()._SYMBptr->feuille;
        if (eq.type == _VECT && eq._VECTptr->size() == 2) {
          const gen &left = eq._VECTptr->front(), &right = eq._VECTptr->back();
          if (equation_rational(left) && equation_rational(right))
            return f[left == right ? 1 : 2];
          unsigned budget = 32;
          if (is_exactly_zero(right) && f[1] == undef && equation_rational(f[2]) &&
              conditional_pure_constant(left, budget, 0))
            return _when(f, contextptr);
        }
      }
      return args;
    }
    if (args.is_symb_of_sommet(at_piecewise))
      return args;
    bool large_power = false;
    if (!simplify_preflight(args, large_power))
      return simplify_shallow_leaf(args, contextptr);
    gen atan_addition;
    if (large_power)
      return principal_pair(args, atan_addition, contextptr) ? atan_addition : args;
    if (args.type == _SYMB &&
        (args.is_symb_of_sommet(at_plus) || args.is_symb_of_sommet(at_prod) ||
         args.is_symb_of_sommet(at_pow)) &&
        !complex_mode(contextptr) && !complex_variables(contextptr) && !approx_mode(contextptr) &&
        !step_infolevel(contextptr) && taille(args, 97) <= 96) {
      if (args.is_symb_of_sommet(at_plus) && args._SYMBptr->feuille.type == _VECT &&
          args._SYMBptr->feuille._VECTptr->size() == 2) {
        const vecteur & v = *args._SYMBptr->feuille._VECTptr;
        if (v[0].is_symb_of_sommet(at_floor) && v[1].is_symb_of_sommet(at_floor)) {
          unsigned i = v[0]._SYMBptr->feuille.type == _IDNT ? 0 : 1;
          const gen &x = v[i]._SYMBptr->feuille, &neg = v[1 - i]._SYMBptr->feuille;
          if (x.type == _IDNT && neg.is_symb_of_sommet(at_neg) && neg._SYMBptr->feuille == x &&
              !is_undef(x) && !is_inf(x) && is_assumed_real(x, contextptr))
            return symb_when(symb_equal(x, v[i]), zero, minus_one);
        }
      }
      if (simplify_wave_ratios(args, atan_addition, contextptr) ||
          inverse_trig_quotient(args, atan_addition, contextptr) ||
          school_hyperbolic_pair(args, atan_addition, contextptr) ||
          scaled_double_angles(args, atan_addition, contextptr))
        return atan_addition;
      if (has_op(args, *at_ln) && log_monomials().read(args, atan_addition, contextptr))
        return atan_addition;
      if (school_collected_sum(args, atan_addition, contextptr))
        return atan_addition;
    }
    if (simplify_minmax_clamp(args, atan_addition, contextptr) ||
        simplify_conjugate_roots(args, atan_addition, contextptr) ||
        simplify_atan_addition(args, atan_addition, contextptr))
      return atan_addition;
    if (simplify_root_domain(args)) {
      // Closed positive radicals have no variable-dependent holes. Only
      // use identities whose factors are proved positive by the matcher.
      if (args.type == _SYMB && !complex_mode(contextptr) && !complex_variables(contextptr) &&
          has_op(args, *at_ln) && has_op(args, *at_pow) && !has_i(args) && lidnt(args).empty()) {
        gen reduced;
        bool negative = args.is_symb_of_sommet(at_neg);
        const gen & term = negative ? args._SYMBptr->feuille : args;
        if (term.is_symb_of_sommet(at_ln) &&
            reduce_log(term._SYMBptr->feuille, reduced, contextptr))
          return negative ? -reduced : reduced;
        if (radical_log_sum().collect(args, reduced, contextptr))
          return reduced;
      }
      return args;
    }
    // surd2pow's algebraic surrogate may be assumed nonnegative while a
    // real odd root changes sign. Keep real logarithm magnitudes intact.
    if (taille(args, 129) <= 128 && contains(args, *at_ln) && contains(args, *at_abs) &&
        (has_op(args, *at_surd) || has_op(args, *at_NTHROOT)))
      return ratnormal(args, contextptr);
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _simplify(res, contextptr));
    if (args.type == _VECT) {
      vecteur & v = *args._VECTptr;
      int vs = int(v.size());
      if ((vs == 2 || vs == 3) && args.subtype == _SEQ__VECT && args[1].type == _VECT &&
          !ckmatrix(args) && !ckmatrix(args._VECTptr->back())) {
        // simplify with side relations
#ifdef NO_STDEXCEPT
        return _greduce(args, contextptr);
#else
      try {
        return _greduce(args, contextptr);
      } catch (std::runtime_error & e) {
        last_evaled_argptr(contextptr) = NULL;
        *logptr(contextptr) << e.what() << endl;
      }
#endif
      }
      if (args.subtype != _SEQ__VECT && ckmatrix(v, false, false))
        return simplify_matrix(args, contextptr);
      return apply(args, _simplify, contextptr);
    }
    if (is_equal(args)) {
      if (equation_primitive(args, res, contextptr))
        return res;
      return apply_to_equal(args, _simplify, contextptr);
    }
    int st = step_infolevel(contextptr);
    step_infolevel(0, contextptr);
    int c = calc_mode(contextptr);
    calc_mode(0, contextptr);
    vecteur sub1, sub2;
    if (has_op(args, *at_surd) || has_op(args, *at_NTHROOT))
      surd2pow(args, sub1, sub2, contextptr);
    if (!sub2.empty())
      sub2 = subst(sub2, at_abs, at_nop, false, contextptr);
    res = args;
    if (!sub1.empty())
      res = subst(res, sub1, sub2, false, contextptr);
#ifdef NO_STDEXCEPT
    res = simplify(res, contextptr);
#else
  try {
    res = simplify(res, contextptr);
  } catch (...) {
    last_evaled_argptr(contextptr) = NULL;
  }
#endif
    if (!sub1.empty())
      res = subst(res, sub2, sub1, false, contextptr);
    step_infolevel(st, contextptr);
    calc_mode(c, contextptr);
    if ((c == 1 || c == -38 || c == 38) && has_op(res, *at_rootof))
      res = ratnormal(args, contextptr);
    return res;
  }
  static const char _simplify_s[] = "simplify";
  static define_unary_function_eval(__simplify, &_simplify, _simplify_s);
  define_unary_function_ptr5(at_simplify, alias_at_simplify, &__simplify, 0, true);

  gen trigcos(const gen & e, GIAC_CONTEXT) {
    return subst(simplifier(e, contextptr), pow_tab, trigcos_tab, false, contextptr);
  }
  gen _trigcos(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _trigcos(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _trigcos, contextptr);
    gen g = ratnormal(_tan2sincos(args, contextptr), contextptr);
    return recursive_ratnormal(trigcos(g, contextptr), contextptr);
  }
  static const char _trigcos_s[] = "trigcos";
  static define_unary_function_eval(__trigcos, &_trigcos, _trigcos_s);
  define_unary_function_ptr5(at_trigcos, alias_at_trigcos, &__trigcos, 0, true);

  gen trigsin(const gen & e, GIAC_CONTEXT) {
    return subst(simplifier(e, contextptr), pow_tab, trigsin_tab, false, contextptr);
  }
  gen _trigsin(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _trigsin(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _trigsin, contextptr);
    gen g = ratnormal(_tan2sincos(args, contextptr), contextptr);
    g = trigsin(g, contextptr);
    g = recursive_ratnormal(
        g,
        contextptr); //normal(g,contextptr); // recursive_ratnormal(g,contextptr); // should be normal
    // confirm("trigsin",g.print().c_str());
    return g;
  }
  static const char _trigsin_s[] = "trigsin";
  static define_unary_function_eval(__trigsin, &_trigsin, _trigsin_s);
  define_unary_function_ptr5(at_trigsin, alias_at_trigsin, &__trigsin, 0, true);

  gen trigtan(const gen & e, GIAC_CONTEXT) {
    return subst(simplifier(e, contextptr), pow_tab, trigtan_tab, false, contextptr);
  }
  gen _sin2costan(const gen & args, GIAC_CONTEXT);
  gen _trigtan(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _trigtan(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _trigtan, contextptr);
    gen g = ratnormal(_sin2costan(args, contextptr), contextptr);
    return recursive_ratnormal(trigtan(g, contextptr), contextptr);
  }
  static const char _trigtan_s[] = "trigtan";
  static define_unary_function_eval(__trigtan, &_trigtan, _trigtan_s);
  define_unary_function_ptr5(at_trigtan, alias_at_trigtan, &__trigtan, 0, true);

  gen tan2sincos(const gen & e, GIAC_CONTEXT) {
    return subst(e, tan_tab, tan2sincos_tab, false, contextptr);
  }
  gen _tan2sincos(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _tan2sincos(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _tan2sincos, contextptr);
    return tan2sincos(args, contextptr);
  }
  static const char _tan2sincos_s[] = "tan2sincos";
  static define_unary_function_eval(__tan2sincos, &_tan2sincos, _tan2sincos_s);
  define_unary_function_ptr5(at_tan2sincos, alias_at_tan2sincos, &__tan2sincos, 0, true);

  static gen sintocostan(const gen & e, GIAC_CONTEXT) {
    return tan(e, contextptr) * cos(e, contextptr);
  }
  gen sin2_costan(const gen & e, GIAC_CONTEXT) {
    vector<gen_op_context> sin2costan_v(1, sintocostan);
    vector<const unary_function_ptr *> sin_v(1, at_sin);
    return subst(e, sin_v, sin2costan_v, false, contextptr);
  }
  gen _sin2costan(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _sin2costan(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _sin2costan, contextptr);
    return sin2_costan(args, contextptr);
  }
  static const char _sin2costan_s[] = "sin2costan";
  static define_unary_function_eval(__sin2costan, &_sin2costan, _sin2costan_s);
  define_unary_function_ptr5(at_sin2costan, alias_at_sin2costan, &__sin2costan, 0, true);

  static gen costosintan(const gen & e, GIAC_CONTEXT) {
    return sin(e, contextptr) / tan(e, contextptr);
  }
  gen cos2sintan(const gen & e, GIAC_CONTEXT) {
    vector<gen_op_context> cos2sintan_v(1, costosintan);
    vector<const unary_function_ptr *> cos_v(1, at_cos);
    return subst(e, cos_v, cos2sintan_v, false, contextptr);
  }
  gen _cos2sintan(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _cos2sintan(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _cos2sintan, contextptr);
    return cos2sintan(args, contextptr);
  }
  static const char _cos2sintan_s[] = "cos2sintan";
  static define_unary_function_eval(__cos2sintan, &_cos2sintan, _cos2sintan_s);
  define_unary_function_ptr5(at_cos2sintan, alias_at_cos2sintan, &__cos2sintan, 0, true);

  gen tan2sincos2(const gen & e, GIAC_CONTEXT) {
    return subst(e, tan_tab, tan2sincos2_tab, false, contextptr);
  }
  gen _tan2sincos2(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _tan2sincos2(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _tan2sincos2, contextptr);
    return tan2sincos2(args, contextptr);
  }
  static const char _tan2sincos2_s[] = "tan2sincos2";
  static define_unary_function_eval(__tan2sincos2, &_tan2sincos2, _tan2sincos2_s);
  define_unary_function_ptr5(at_tan2sincos2, alias_at_tan2sincos2, &__tan2sincos2, 0, true);

  gen tan2cossin2(const gen & e, GIAC_CONTEXT) {
    return subst(e, tan_tab, tan2cossin2_tab, false, contextptr);
  }
  gen _tan2cossin2(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _tan2cossin2(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _tan2cossin2, contextptr);
    return tan2cossin2(args, contextptr);
  }
  static const char _tan2cossin2_s[] = "tan2cossin2";
  static define_unary_function_eval(__tan2cossin2, &_tan2cossin2, _tan2cossin2_s);
  define_unary_function_ptr5(at_tan2cossin2, alias_at_tan2cossin2, &__tan2cossin2, 0, true);

  gen tcollect(const gen & args, bool output_cos, GIAC_CONTEXT) {
    gen errcode = checkanglemode(contextptr);
    if (is_undef(errcode))
      return errcode;
    vecteur v;
    tlin(args, v, contextptr);
    // v= [coeff, sin/cos/1]
    int s = int(v.size());
    vector<int> deja;
    gen res, argu;
    for (int i = 1; i < s; i += 2) {
      if (equalposcomp(deja, i))
        continue;
      if (v[i].type != _SYMB) {
        res = res + v[i - 1] * v[i];
        continue;
      }
      argu = v[i]._SYMBptr->feuille;
      int j = i + 2;
      for (; j < s; j += 2) {
        if ((v[j].type == _SYMB) && (v[j]._SYMBptr->feuille == argu))
          break;
      }
      if (j >= s)
        res = res + v[i - 1] * v[i];
      else { // found 2 trig terms with the same arg, combine
        deja.push_back(j);
        gen coscoeff, sincoeff;
        if (v[i]._SYMBptr->sommet == at_cos) {
          coscoeff = v[i - 1];
          sincoeff = v[j - 1];
        } else {
          coscoeff = v[j - 1];
          sincoeff = v[i - 1];
        }
        gen newcoeff = normal(sqrt(pow(coscoeff, 2) + pow(sincoeff, 2), contextptr), contextptr);
        if (output_cos) {
          gen angle(normal(
              arg(gen(coscoeff, sincoeff), contextptr),
              contextptr)); // gen angle=normal(arg(coscoeff+cst_i*sincoeff,contextptr),contextptr);
          res = res + newcoeff * symb_cos(argu - angle);
        } else {
          gen angle(normal(
              arg(gen(sincoeff, coscoeff), contextptr),
              contextptr)); //gen angle=normal(arg(sincoeff+cst_i*coscoeff,contextptr),contextptr);
          res = res + newcoeff * symb_sin(argu + angle);
        }
      }
    }
    return res;
  }
  gen tcollect(const gen & args, GIAC_CONTEXT) {
    return tcollect(args, true, contextptr);
  }
  gen _tcollect(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _tcollect(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _tcollect, contextptr);
    return apply(args, contextptr, tcollect);
  }
  static const char _tcollect_s[] = "tcollect";
  static define_unary_function_eval(__tcollect, &_tcollect, _tcollect_s);
  define_unary_function_ptr5(at_tcollect, alias_at_tcollect, &__tcollect, 0, true);

  gen tcollectsin(const gen & args, GIAC_CONTEXT) {
    return tcollect(args, false, contextptr);
  }
  gen _tcollectsin(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _tcollectsin(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _tcollectsin, contextptr);
    return apply(args, contextptr, tcollectsin);
  }
  static const char _tcollectsin_s[] = "tcollectsin";
  static define_unary_function_eval(__tcollectsin, &_tcollectsin, _tcollectsin_s);
  define_unary_function_ptr5(at_tcollectsin, alias_at_tcollectsin, &__tcollectsin, 0, true);

  static const char _rassembler_trigo_s[] = "rassembler_trigo";
  static define_unary_function_eval(__rassembler_trigo, &_tcollect, _rassembler_trigo_s);
  define_unary_function_ptr5(at_rassembler_trigo, alias_at_rassembler_trigo, &__rassembler_trigo, 0,
                             true);

  static void postlncollect(vecteur & rescoeff, vecteur & resargln, vecteur & res, GIAC_CONTEXT) {
    gen d;
    lcmdeno(rescoeff, d, contextptr);
    const_iterateur it = rescoeff.begin(), itend = rescoeff.end();
    const_iterateur jt = resargln.begin();
    gen lnint(plus_one);
    res.reserve(2 * (itend - it));
    for (; it != itend; ++it, ++jt) {
      if (is_zero(*it))
        continue;
      if (it->type == _INT_ && absint(it->val) < MAX_ALG_EXT_ORDER_SIZE)
        lnint = lnint * pow(*jt, it->val);
      else {
        res.push_back(*it / d);
        res.push_back(*jt);
      }
    }
    if (!is_one(lnint)) {
      res.push_back(inv(d, contextptr));
      res.push_back(lnint);
    }
  }

  // -> [ coeffln argln ...]
  static vecteur inlncollect(const gen & args, GIAC_CONTEXT) {
    if (args.type != _SYMB)
      return makevecteur(args, symb_exp(1));
    const unary_function_ptr & u = args._SYMBptr->sommet;
    gen g = args._SYMBptr->feuille;
    if (u == at_ln)
      return makevecteur(1, g);
    if (u == at_plus) {
      if (g.type != _VECT)
        return inlncollect(g, contextptr);
      vecteur rescoeff, resargln;
      const_iterateur it = g._VECTptr->begin(), itend = g._VECTptr->end(), jt, jtend;
      for (; it != itend; ++it) {
        vecteur tmp(inlncollect(*it, contextptr));
        jt = tmp.begin();
        jtend = tmp.end();
        for (; jt != jtend; jt += 2) {
          int i;
          if ((i = equalposcomp(resargln, *(jt + 1)))) {
            rescoeff[i - 1] = normal(rescoeff[i - 1] + *jt, contextptr);
          } else {
            rescoeff.push_back(*jt);
            resargln.push_back(*(jt + 1));
          }
        }
      }
      vecteur res;
      postlncollect(rescoeff, resargln, res, contextptr);
      return res;
    }
    if (u == at_neg) {
      vecteur tmp(inlncollect(g, contextptr));
      iterateur it = tmp.begin(), itend = tmp.end();
      for (; it != itend; it += 2) {
        *it = -*it;
      }
      return tmp;
    }
    if (u == at_prod) {
      if (g.type != _VECT)
        return inlncollect(g, contextptr);
      // is there a ln in g?
      const_iterateur it = g._VECTptr->begin(), it0 = g._VECTptr->begin(),
                      itend = g._VECTptr->end();
      for (; it != itend; ++it) {
        if ((it->type == _SYMB) && (it->_SYMBptr->sommet == at_ln))
          break;
      }
      if (it != itend) {
        vecteur v(mergevecteur(vecteur(it0, it), vecteur(it + 1, itend)));
        gen tmp = _prod(v, contextptr);
        vecteur vcoeff(1, tmp), varg(1, it->_SYMBptr->feuille), res;
        postlncollect(vcoeff, varg, res, contextptr);
        return res;
      }
    }
    return makevecteur((u)(_lncollect(g, contextptr), contextptr), symb_exp(1));
  }
  gen lncollect(const gen & args, GIAC_CONTEXT) {
    vecteur v(inlncollect(args, contextptr));
    gen res;
    const_iterateur it = v.begin(), itend = v.end();
    for (; it != itend; it += 2) {
      res = res + (*it) * ln(*(it + 1), contextptr);
    }
    return res;
  }
  gen _lncollect(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _lncollect(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _lncollect, contextptr);
    return apply(args, lncollect, contextptr);
  }
  static const char _lncollect_s[] = "lncollect";
  static define_unary_function_eval(__lncollect, &_lncollect, _lncollect_s);
  define_unary_function_ptr5(at_lncollect, alias_at_lncollect, &__lncollect, 0, true);

  gen powexpand(const gen & e, GIAC_CONTEXT) {
    return subst(e, pow_tab, powexpand_tab, false, contextptr);
  }
  gen _powexpand(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _powexpand(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _powexpand, contextptr);
    return apply(args, powexpand, contextptr);
  }
  static const char _powexpand_s[] = "powexpand";
  static define_unary_function_eval(__powexpand, &_powexpand, _powexpand_s);
  define_unary_function_ptr5(at_powexpand, alias_at_powexpand, &__powexpand, 0, true);

  gen exp2pow(const gen & e, GIAC_CONTEXT) {
    return subst(e, exp_tab, exp2power_tab, false, contextptr);
  }
  gen _exp2pow(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _exp2pow(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _exp2pow, contextptr);
    return apply(args, exp2pow, contextptr);
  }
  static const char _exp2pow_s[] = "exp2pow";
  static define_unary_function_eval(__exp2pow, &_exp2pow, _exp2pow_s);
  define_unary_function_ptr5(at_exp2pow, alias_at_exp2pow, &__exp2pow, 0, true);

  gen factor_xn(const gen & args, const gen & x, GIAC_CONTEXT) {
    vecteur l(1, x);
    lvar(args, l);
    gen temp = e2r(args, l, contextptr);
    gen n, d;
    fxnd(temp, n, d);
    l.erase(l.begin());
    vecteur nv(gen2vecteur(r2e(polynome2poly1(n, 1), l, contextptr)));
    vecteur dv(gen2vecteur(r2e(polynome2poly1(d, 1), l, contextptr)));
    int ns = int(nv.size()), ds = int(dv.size());
    int n1 = ns - ds;
    return pow(x, n1) * symb_horner(nv, x, ns - 1) / symb_horner(dv, x, ds - 1);
  }
  gen factor_xn(const gen & args, GIAC_CONTEXT) {
    return factor_xn(args, vx_var, contextptr);
  }
  gen _factor_xn(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    gen var, res;
    if (is_algebraic_program(args, var, res))
      return symb_prog3(var, 0, _factor_xn(res, contextptr));
    if (is_equal(args))
      return apply_to_equal(args, _factor_xn, contextptr);
    return apply(args, factor_xn, contextptr);
  }
  static const char _factor_xn_s[] = "factor_xn";
  static define_unary_function_eval(__factor_xn, &_factor_xn, _factor_xn_s);
  define_unary_function_ptr5(at_factor_xn, alias_at_factor_xn, &__factor_xn, 0, true);

  static const char _developper_s[] = "developper";
  static define_unary_function_eval(__developper, &expand, _developper_s);
  define_unary_function_ptr5(at_developper, alias_at_developper, &__developper, 0, true);

  static const char _factoriser_s[] = "factoriser";
  static define_unary_function_eval(__factoriser, &_factor, _factoriser_s);
  define_unary_function_ptr5(at_factoriser, alias_at_factoriser, &__factoriser, 0, true);

  static const char _factoriser_xn_s[] = "factoriser_xn";
  static define_unary_function_eval(__factoriser_xn, &_factor_xn, _factoriser_xn_s);
  define_unary_function_ptr5(at_factoriser_xn, alias_at_factoriser_xn, &__factoriser_xn, 0, true);

  static const char _resoudre_s[] = "resoudre";
  static define_unary_function_eval_quoted(__resoudre, &_solve, _resoudre_s);
  define_unary_function_ptr5(at_resoudre, alias_at_resoudre, &__resoudre, _QUOTE_ARGUMENTS, true);

  static const char _substituer_s[] = "substituer";
  static define_unary_function_eval(__substituer, &_subst, _substituer_s);
  define_unary_function_ptr5(at_substituer, alias_at_substituer, &__substituer, 0, true);

  static const char _deriver_s[] = "deriver";
  static define_unary_function_eval(__deriver, &_derive, _deriver_s);
  define_unary_function_ptr5(at_deriver, alias_at_deriver, &__deriver, 0, true);

  static const char _integrer_s[] = "integrer";
  static define_unary_function_eval(__integrer, &_integrate, _integrer_s);
  define_unary_function_ptr5(at_integrer, alias_at_integrer, &__integrer, 0, true);

  static const char _limite_s[] = "limite";
  static define_unary_function_eval(__limite, &_limit, _limite_s);
  define_unary_function_ptr5(at_limite, alias_at_limite, &__limite, 0, true);

  static gen symb_inv_mult_conjugate(const gen & e, GIAC_CONTEXT) {
    // find fractional powers in e and multiply by conjugate expression
    // this should speedup normal because inv_EXT is slow
    // with common extensions
    vecteur l(lvarfracpow(e));
    if (l.empty())
      return symb_inv(e);
    int pos = 3, prevpos = 0, prevtaille(taille(l[0], RAND_MAX)), curtaille;
    for (pos = 3; pos < l.size(); pos += 3) {
      curtaille = taille(l[pos], RAND_MAX);
      if (curtaille > prevtaille) {
        prevpos = pos;
        curtaille = prevtaille;
      }
    }
    gen varbase(l[prevpos]), varexpo(l[prevpos + 1]);
    int deg = 0;
    if (varexpo.type != _INT_ || (deg = varexpo.val) < 2)
      return symb_inv(e);
    l = vecteur(1, l[prevpos + 2]);
    lvar(e, l);
    lvar(varbase, l);
    gen tmp = e2r(e, l, contextptr), num(1), den(tmp), tmpvar = e2r(varbase, l, contextptr);
    if (tmpvar.type > _POLY)
      return symb_inv(e);
    if (tmp.type == _FRAC) {
      num = tmp._FRACptr->den;
      den = tmp._FRACptr->num;
    }
    if (den.type != _POLY)
      return symb_inv(e);
    const polynome & pden = *den._POLYptr;
    // now find min poly of var and invert pden
    polynome pmin(pden.dim), pu(pden.dim), pv(pden.dim), pd(pden.dim);
    pmin.coord.push_back(monomial<gen>(1, deg, 1, pden.dim));
    if (tmpvar.type == _POLY)
      pmin = pmin - *tmpvar._POLYptr;
    else
      pmin.coord.push_back(monomial<gen>(-tmpvar, 0.1, pden.dim));
    egcd(pden, pmin, pu, pv, pd);
    // 1/pden=pu/pd
    num = r2e(pu, l, contextptr) * r2e(num, l, contextptr);
    den = ratnormal(r2e(pd, l, contextptr), contextptr);
    if (is_exactly_zero(den))
      return symb_inv(e);
    den = symb_inv_mult_conjugate(den, contextptr);
    if (is_exactly_zero(den))
      return symb_inv(e);
    return num * den;
  }

  static gen do_invfracpow(const gen & e, GIAC_CONTEXT) {
    if (e.type != _SYMB)
      return symb_inv(e);
    const unary_function_ptr & u = e._SYMBptr->sommet;
    if (u == at_prod) {
      // distribute inv on arguments
      gen f = e._SYMBptr->feuille;
      if (f.type == _VECT) {
        vecteur v(*f._VECTptr), v1, v2;
        for (int i = 0; i < v.size(); ++i) {
          gen g = do_invfracpow(v[i], contextptr);
          if (g.is_symb_of_sommet(at_inv))
            v2.push_back(g._SYMBptr->feuille);
          else
            v1.push_back(g);
        }
        if (v1.empty())
          return symb_inv(e);
        gen g1(symbolic(at_prod, gen(v1, _SEQ__VECT)));
        if (v1.size() == 1)
          g1 = v1.front();
        if (v2.empty())
          return g1;
        gen g2(symbolic(at_prod, gen(v2, _SEQ__VECT)));
        if (v2.size() == 1)
          g2 = v2.front();
        return g1 * symb_inv_mult_conjugate(g2, contextptr);
      }
    }
    if (u == at_neg) {
      gen f = do_invfracpow(e._SYMBptr->feuille, contextptr);
      if (f.is_symb_of_sommet(at_inv))
        return symb_inv(-f._SYMBptr->feuille);
      return -f;
    }
    if (u != at_pow)
      return symb_inv_mult_conjugate(e, contextptr);
    gen f = e._SYMBptr->feuille;
    if (f.type != _VECT || f._VECTptr->size() != 2)
      return symb_inv(e);
    gen base = f._VECTptr->front(), expo = f._VECTptr->back();
    if (expo.type == _INT_) {
      if (!base.is_symb_of_sommet(at_pow) || base._SYMBptr->feuille[1].type != _FRAC)
        return symb_inv(e);
      expo = expo * base._SYMBptr->feuille[1];
      base = base._SYMBptr->feuille[0];
    }
    if (expo.type != _FRAC)
      return symb_inv(e);
    expo = -expo;
    // inv(pow(base,original_exponent))=pow(base,expo)
    if (is_positive(expo, contextptr))
      return pow(base, expo, contextptr);
    gen expo1 = _floor(expo, contextptr); // expo1 is an integer <0
    expo = expo - expo1;                  // expo>0
    return pow(base, expo, contextptr) * inv(pow(base, -expo1, contextptr), contextptr);
  }
  gen do_same_nop(const gen & g, GIAC_CONTEXT) {
    return symbolic(at_same, g);
  }
  gen invfracpow(const gen & e, GIAC_CONTEXT) {
    //if (e.is_symb_of_sommet(at_same)) return symbolic(at_same,makesequence(invfracpow(e._SYMBptr->feuille[0],contextptr),invfracpow(e._SYMBptr->feuille[1],contextptr)));
    vector<gen_op_context> invfracpow_v(1, do_invfracpow);
    invfracpow_v.push_back(do_same_nop);
    vector<const unary_function_ptr *> inv_v(1, at_inv);
    inv_v.push_back(at_same);
    return subst(e, inv_v, invfracpow_v, false, contextptr);
  }

  static void find_conjugates(const gen & g, vecteur & v_in, vecteur & v_out) {
    v_in.clear();
    v_out.clear();
    vecteur v1(lop(g, at_pow));
    int n = int(v1.size());
    for (int i = 0; i < n; ++i) {
      gen & tmp = v1[i]._SYMBptr->feuille;
      if (tmp.type != _VECT)
        continue;
      vecteur & v = *tmp._VECTptr;
      if (v.size() == 2 && v.back().type == _FRAC && v.back()._FRACptr->den == plus_two) {
        v_in.push_back(v1[i]);
        v_out.push_back(-v1[i]);
        break; // change only 1 sqrt
      }
    }
  }

  gen _mult_conjugate(const gen & g0, GIAC_CONTEXT) {
    if (g0.type == _STRNG && g0.subtype == -1)
      return g0;
    gen g(g0);
    bool deno = true;
    if (g.type == _VECT && g._VECTptr->size() == 2) {
      if (g._VECTptr->back() == at_numer)
        deno = false;
      g = g._VECTptr->front();
    }
    gen n, d;
    vecteur v_in, v_out;
    prod2frac(g, v_in, v_out);
    n = _prod(v_in, contextptr);
    d = _prod(v_out, contextptr);
    find_conjugates(d, v_in, v_out);
    // search sqrt in d
    if (!deno || v_in.empty()) {
      find_conjugates(n, v_in, v_out);
      gen mult = subst(n, v_in, v_out, false, contextptr);
      n = n * mult; // n=simplify(n*mult);
      d = d * mult;
    } else {
      gen mult = subst(d, v_in, v_out, false, contextptr);
      d = d * mult; // d=simplify(d*mult);
      n = n * mult;
    }
    return n / d;
  }
  static const char _mult_conjugate_s[] = "mult_conjugate";
  static define_unary_function_eval(__mult_conjugate, &_mult_conjugate, _mult_conjugate_s);
  define_unary_function_ptr5(at_mult_conjugate, alias_at_mult_conjugate, &__mult_conjugate, 0,
                             true);

  gen _mult_c_conjugate(const gen & g0, GIAC_CONTEXT) {
    if (g0.type == _STRNG && g0.subtype == -1)
      return g0;
    gen g(g0);
    bool deno = true;
    if (g.type == _VECT && g._VECTptr->size() == 2) {
      if (g._VECTptr->back() == at_numer)
        deno = false;
      g = g._VECTptr->front();
    }
    gen n, d;
    vecteur v_in, v_out;
    prod2frac(g, v_in, v_out);
    n = _prod(v_in, contextptr);
    d = _prod(v_out, contextptr);
    if (deno && !is_zero(im(d, contextptr))) {
      gen mult = conj(d, contextptr);
      if (n == 1)
        n = mult;
      else
        n = symb_prod2(n, mult);
      if (d == 1)
        d = mult;
      else
        d = symb_prod2(d, mult);
    } else {
      if (!is_zero(im(n, contextptr))) {
        gen mult = conj(n, contextptr);
        if (n == 1)
          n = mult;
        else
          n = symb_prod2(n, mult);
        if (d == 1)
          d = mult;
        else
          d = symb_prod2(d, mult);
      }
    }
    return n / d;
  }
  static const char _mult_c_conjugate_s[] = "mult_c_conjugate";
  static define_unary_function_eval_quoted(__mult_c_conjugate, &_mult_c_conjugate,
                                           _mult_c_conjugate_s);
  define_unary_function_ptr5(at_mult_c_conjugate, alias_at_mult_c_conjugate, &__mult_c_conjugate,
                             _QUOTE_ARGUMENTS, true);

  static const char _multiplier_conjugue_s[] = "multiplier_conjugue";
  static define_unary_function_eval(__multiplier_conjugue, &_mult_conjugate,
                                    _multiplier_conjugue_s);
  define_unary_function_ptr5(at_multiplier_conjugue, alias_at_multiplier_conjugue,
                             &__multiplier_conjugue, 0, true);

  static const char _multiplier_conjugue_complexe_s[] = "multiplier_conjugue_complexe";
  static define_unary_function_eval(__multiplier_conjugue_complexe, &_mult_c_conjugate,
                                    _multiplier_conjugue_complexe_s);
  define_unary_function_ptr5(at_multiplier_conjugue_complexe, alias_at_multiplier_conjugue_complexe,
                             &__multiplier_conjugue_complexe, 0, true);

  gen _combine(const gen & args, const context * contextptr) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    if (args.type != _VECT)
      return gensizeerr(contextptr);
    vecteur & v = *args._VECTptr;
    int s = int(v.size());
    if (s < 2)
      return gensizeerr(contextptr);
    gen & f = v[s - 1];
    gen g = v.front();
    if (f.type == _FUNC) {
      if (f == at_sincos || f == at_sin || f == at_cos)
        return tcollect(g, contextptr);
      if (f == at_exp)
        return _lin(g, contextptr);
      if (f == at_ln)
        return lncollect(g, contextptr);
      return gensizeerr(contextptr);
    }
    if (f.type == _INT_ && f.val >= 0) {
      int i = f.val;
      if (f.subtype == _INT_MAPLECONVERSION) {
        switch (i) {
        case _TRIG:
          return tcollect(g, contextptr);
        case _EXPLN:
          return _lin(lncollect(g, contextptr), contextptr);
        default:
          return gensizeerr(contextptr);
        }
      }
    }
    return gensizeerr(contextptr);
  }
  static const char _combine_s[] = "combine";
  static define_unary_function_eval(__combine, &_combine, _combine_s);
  define_unary_function_ptr5(at_combine, alias_at_combine, &__combine, 0, true);

  static gen rectangular2polar(const gen & g, const context * contextptr) {
    gen args(g);
    gen module = abs(args, contextptr), argument = arg(args, contextptr);
    module = normal(module, contextptr);
    if (is_zero(argument))
      return module;
    gen res = module * symb_exp(cst_i * argument);
    if (calc_mode(contextptr) == 1)
      return symb_quote(res);
    return res;
  }

  gen _rectangular2polar(const gen & args, const context * contextptr) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    return apply(args, rectangular2polar, contextptr);
  }
  static const char _rectangular2polar_s[] = "rectangular2polar";
  static define_unary_function_eval(__rectangular2polar, &_rectangular2polar, _rectangular2polar_s);
  define_unary_function_ptr5(at_rectangular2polar, alias_at_rectangular2polar, &__rectangular2polar,
                             0, true);

  static gen polar2rectangular(const gen & g, const context * contextptr) {
#if 1
    gen reel, imag;
    reim(g, reel, imag, contextptr);
    return gen(reel, imag);
#else
  gen args(g);
  gen reel = re(args, contextptr), imag = im(args, contextptr);
  return reel + cst_i * imag;
#endif
  }

  gen _polar2rectangular(const gen & args, const context * contextptr) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    return apply(args, polar2rectangular, contextptr);
  }
  static const char _polar2rectangular_s[] = "polar2rectangular";
  static define_unary_function_eval(__polar2rectangular, &_polar2rectangular, _polar2rectangular_s);
  define_unary_function_ptr5(at_polar2rectangular, alias_at_polar2rectangular, &__polar2rectangular,
                             0, true);

  // x,y,z->rho,theta in [-pi/2..pi/2],psi
  // x=rho*cos(theta)*cos(phi), y=rho*cos(theta)*sin(phi), z=rho*sin(theta)
  // rho=sqrt(x^2+y^2+z^2)
  static gen rectangular2spherical(const gen & g, const context * contextptr) {
    if (g.type != _VECT || g._VECTptr->size() != 3)
      return gensizeerr(contextptr);
    vecteur & v = *g._VECTptr;
    gen x = v[0], y = v[1], z = v[2];
    gen rho2 = x * x + y * y + z * z;
    gen rho = sqrt(rho2, contextptr);
    gen theta = asin(z / rho, contextptr);
    gen phi = arg(gen(x, y), contextptr); // arg(x+cst_i*y,contextptr);
    return makevecteur(rho, theta, phi);
  }

  gen _rectangular2spherical(const gen & args, const context * contextptr) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    if (args.type == _VECT && args._VECTptr->size() == 3 && args._VECTptr->front().type != _VECT)
      return rectangular2spherical(args, contextptr);
    return apply(args, rectangular2spherical, contextptr);
  }
  static const char _rectangular2spherical_s[] = "rectangular2spherical";
  static define_unary_function_eval(__rectangular2spherical, &_rectangular2spherical,
                                    _rectangular2spherical_s);
  define_unary_function_ptr5(at_rectangular2spherical, alias_at_rectangular2spherical,
                             &__rectangular2spherical, 0, true);

  static gen spherical2rectangular(const gen & g, const context * contextptr) {
    if (g.type != _VECT || g._VECTptr->size() != 3)
      return gensizeerr(contextptr);
    vecteur & v = *g._VECTptr;
    gen rho = v[0], theta = v[1], phi = v[2];
    gen rhocos = rho * cos(theta, contextptr);
    return makevecteur(rhocos * cos(phi, contextptr), rhocos * sin(phi, contextptr),
                       rho * sin(theta, contextptr));
  }

  gen _spherical2rectangular(const gen & args, const context * contextptr) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    if (args.type == _VECT && args._VECTptr->size() == 3 && args._VECTptr->front().type != _VECT)
      return spherical2rectangular(args, contextptr);
    return apply(args, spherical2rectangular, contextptr);
  }
  static const char _spherical2rectangular_s[] = "spherical2rectangular";
  static define_unary_function_eval(__spherical2rectangular, &_spherical2rectangular,
                                    _spherical2rectangular_s);
  define_unary_function_ptr5(at_spherical2rectangular, alias_at_spherical2rectangular,
                             &__spherical2rectangular, 0, true);

  static gen heavisidetosign(const gen & args, GIAC_CONTEXT) {
    return (1 + sign(args, contextptr)) / 2;
  }
  const gen_op_context heaviside2sign_tab[] = {heavisidetosign, 0};

  gen Heavisidetosign(const gen & args, GIAC_CONTEXT) {
    return subst(args, Heaviside_tab, heaviside2sign_tab, false, contextptr);
    // return subst(args,vector<const unary_function_ptr *>(1,at_Heaviside), vector< gen_op_context >(1,heavisidetosign),false,contextptr);
  }
  gen _Heavisidetosign(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    if (is_equal(args))
      return apply_to_equal(args, Heavisidetosign, contextptr);
    return apply(args, Heavisidetosign, contextptr);
  }

  static gen heavisidetopiecewise(const gen & args, GIAC_CONTEXT) {
    return symbolic(at_piecewise, makesequence(symb_superieur_strict(args, 0), 1, 0));
  }
  const gen_op_context heaviside2piecewise_tab[] = {heavisidetopiecewise, 0};

  gen Heavisidetopiecewise(const gen & args, GIAC_CONTEXT) {
    return subst(args, Heaviside_tab, heaviside2piecewise_tab, false, contextptr);
    // return subst(args,vector<const unary_function_ptr *>(1,at_Heaviside), vector< gen_op_context >(1,heavisidetopiecewise),false,contextptr);
  }
  gen _Heavisidetopiecewise(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    if (is_equal(args))
      return apply_to_equal(args, Heavisidetopiecewise, contextptr);
    return apply(args, Heavisidetopiecewise, contextptr);
  }

#if defined FXCG || !defined USE_GMP_REPLACEMENTS
  // find simplest between some trig simplifications, by Luka Marohnić
  gen _trigsimplify(const gen & g, GIAC_CONTEXT) {
    if (g.type == _STRNG && g.subtype == -1)
      return g;
    vecteur can(1, _simplify(g, contextptr));
    can.push_back(_texpand(can.back(), contextptr));
    can.push_back(_tcollect(can.back(), contextptr));
    for (int i = 1; i < 3; ++i) {
      can.push_back(_trigtan(can[i], contextptr));
      can.push_back(_trigsin(can[i], contextptr));
      can.push_back(_trigcos(can[i], contextptr));
      can.push_back(_tlin(can[i], contextptr));
    }
    int n = can.size();
    for (int i = 0; i < n; ++i) {
      can.push_back(_tcollect(can[i], contextptr));
    }
    n = can.size();
    for (int i = 0; i < n; ++i) {
      can.push_back(_trigtan(can[i], contextptr));
    }
    gen simplest = g;
    int len = taille(g, 0);
    for (const_iterateur it = can.begin(); it != can.end(); ++it) {
      int c = taille(*it, len);
      if (c < len) {
        simplest = *it;
        len = c;
      }
    }
    return simplest;
  }
  static const char _trigsimplify_s[] = "trigsimplify";
  static define_unary_function_eval(__trigsimplify, &_trigsimplify, _trigsimplify_s);
  define_unary_function_ptr5(at_trigsimplify, alias_at_trigsimplify, &__trigsimplify, 0, true)
#endif

#ifndef NO_NAMESPACE_GIAC
} // namespace giac
#endif // ndef NO_NAMESPACE_GIAC
