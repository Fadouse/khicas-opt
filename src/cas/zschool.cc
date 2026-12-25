// Small exact integration rules for the real, radian-mode calculator.
// Reject unproved cases and fall through to Giac, including approximate data,
// complex parameters, non-linear substitutions and possible interior poles.
#include "giacPCH.h"
#include "cas_bounds.h"
#include "solve_bounds.h"
#include "hyper.h"

namespace giac {
  namespace {
    gen log_abs(const gen & u) {
      return symb_ln(symb_abs(u));
    }

    // Bounded coefficient arithmetic. No sampling, approximate comparisons,
    // conversion of arbitrary functions to polynomials, or unbounded expansion.
    struct polynomial {
      static const int limit = 6;
      gen c[limit + 1];
      int degree;
      polynomial() : degree(0) {}

      bool multiply(const polynomial & p) {
        if (degree + p.degree > limit)
          return false;
        polynomial r;
        for (int i = 0; i <= degree; ++i)
          for (int j = 0; j <= p.degree; ++j)
            r.c[i + j] += c[i] * p.c[j];
        r.degree = degree + p.degree;
        *this = r;
        return true;
      }

      bool read(const gen & g, const gen & x, unsigned depth = 0) {
        if (depth > 14 || ctrl_c || interrupted)
          return false;
        if (school_number(g)) {
          c[0] = g;
          return true;
        }
        if (g == x) {
          c[1] = 1;
          degree = 1;
          return true;
        }
        if (g.type != _SYMB)
          return false;
        const gen & f = g._SYMBptr->feuille;
        if (g.is_symb_of_sommet(at_inv) && school_number(f) && !is_exactly_zero(f)) {
          c[0] = 1 / f;
          return true;
        }
        if (g.is_symb_of_sommet(at_neg)) {
          if (!read(f, x, depth + 1))
            return false;
          for (int j = 0; j <= degree; ++j)
            c[j] = -c[j];
          return true;
        }
        if (f.type != _VECT || f._VECTptr->empty())
          return false;
        const vecteur & v = *f._VECTptr;
        if (g.is_symb_of_sommet(at_pow) && v.size() == 2 && v.back().type == _INT_) {
          int n = v.back().val;
          if (n < 1 || n > limit)
            return false;
          if (v.front() == x) {
            c[n] = 1;
            degree = n;
            return true;
          }
          if (!read(v.front(), x, depth + 1))
            return false;
          polynomial base = *this;
          for (int j = 1; j < n; ++j)
            if (!multiply(base))
              return false;
          return true;
        }
        bool mul = g.is_symb_of_sommet(at_prod);
        // The evaluator flattens k*cot(t) into k*cos(t)*(1/sin(t)).
        // Accept the scalar and exactly the same two factors as the basis.
        if (mul && v.size() == 3 && x.is_symb_of_sommet(at_prod) &&
            x._SYMBptr->feuille.type == _VECT && x._SYMBptr->feuille._VECTptr->size() == 2) {
          const vecteur & pair = *x._SYMBptr->feuille._VECTptr;
          for (unsigned j = 0; j < 3; ++j)
            if (school_number(v[j])) {
              const gen &a = v[(j + 1) % 3], &b = v[(j + 2) % 3];
              if ((a == pair[0] && b == pair[1]) || (a == pair[1] && b == pair[0])) {
                c[1] = v[j];
                degree = 1;
                return true;
              }
            }
        }
        bool subtract = v.size() == 2 && g.is_symb_of_sommet(at_binary_minus);
        if ((!mul && !subtract && !g.is_symb_of_sommet(at_plus)) || v.size() > 24)
          return false;
        if (!read(v.front(), x, depth + 1))
          return false;
        for (unsigned i = 1; i < v.size(); ++i) {
          polynomial part;
          if (!part.read(v[i], x, depth + 1))
            return false;
          if (mul) {
            if (!multiply(part))
              return false;
          } else {
            if (part.degree > degree)
              degree = part.degree;
            for (int j = 0; j <= part.degree; ++j)
              c[j] += subtract ? -part.c[j] : part.c[j];
          }
        }
        while (degree && is_exactly_zero(c[degree]))
          --degree;
        return true;
      }

      gen value(const gen & x, GIAC_CONTEXT) const {
        gen s = 0;
        for (int i = degree; i >= 0; --i)
          if (!is_exactly_zero(c[i]))
            s += i ? school_scale(c[i], pow(x, i, contextptr)) : c[i];
        return s;
      }

      gen integral(const gen & x, GIAC_CONTEXT) const {
        gen s = 0;
        for (int i = degree; i >= 0; --i)
          if (!is_exactly_zero(c[i]))
            s += school_scale(c[i] / (i + 1), pow(x, i + 1, contextptr));
        return s;
      }
    };

    bool affine(const gen & u, const gen & x, gen & a, gen & b) {
      polynomial p;
      if (!p.read(u, x) || p.degree != 1 || is_exactly_zero(p.c[1]))
        return false;
      a = p.c[1];
      b = p.c[0];
      return true;
    }

    struct exact_product {
      gen k;
      vecteur factors;
      exact_product() : k(1) {}

      bool read(const gen & g, unsigned depth = 0) {
        if (depth > 10 || ctrl_c || interrupted)
          return false;
        if (school_number(g))
          k = k * g;
        else if (g.is_symb_of_sommet(at_neg)) {
          k = -k;
          return read(g._SYMBptr->feuille, depth + 1);
        } else if (g.is_symb_of_sommet(at_inv) && school_number(g._SYMBptr->feuille)) {
          if (is_exactly_zero(g._SYMBptr->feuille))
            return false;
          k = k / g._SYMBptr->feuille;
        } else if (g.is_symb_of_sommet(at_prod) && g._SYMBptr->feuille.type == _VECT) {
          const vecteur & v = *g._SYMBptr->feuille._VECTptr;
          for (const_iterateur it = v.begin(); it != v.end(); ++it)
            if (!read(*it, depth + 1))
              return false;
        } else {
          if (factors.size() >= 3)
            return false;
          factors.push_back(g);
        }
        return true;
      }
    };

    bool split_power(const gen & g, gen & u, gen & n) {
      bool inverse = g.is_symb_of_sommet(at_inv);
      const gen & power = inverse ? g._SYMBptr->feuille : g;
      if (power.is_symb_of_sommet(at_pow)) {
        const gen & v = power._SYMBptr->feuille;
        if (v.type != _VECT || v._VECTptr->size() != 2)
          return false;
        u = v._VECTptr->front();
        n = v._VECTptr->back();
        if (n.type != _INT_ && n != plus_one_half && n != -plus_one_half)
          return false;
        if (n.type == _INT_ && (n.val > 1000 || n.val < -1000))
          return false;
        if (inverse)
          n = -n;
        return true;
      }
      if (!inverse)
        return false;
      u = power;
      n = -1;
      return true;
    }

    gen power_primitive(const gen & u, const gen & n, const gen & k, GIAC_CONTEXT) {
      if (n == -1)
        return school_scale(k, log_abs(u));
      gen m = n + 1;
      if (m.type == _INT_ && m.val < 0) {
        gen coef = k / m, den = pow(u, -m, contextptr);
        if (coef.type == _FRAC)
          return coef._FRACptr->num / (coef._FRACptr->den * den);
        return coef / den;
      }
      gen raised =
          m.type == _FRAC && m != plus_one_half ? gen(symb_pow(u, m)) : pow(u, m, contextptr);
      return school_scale(k / m, raised);
    }

    // Complete the square Q = sign * (A*x+B)^2 + h. A is required to be
    // rational. In particular, do not silently replace log|u+sqrt(u^2-a^2)|
    // by acosh(u/a) on the negative real component.
    bool quadratic(const polynomial & q, const gen & n, const gen & m, const gen & b, const gen & x,
                   gen & out, GIAC_CONTEXT) {
      gen a = q.c[2], shift = q.c[1], k = m / (2 * a), rem = b - k * shift;
      gen Q = q.value(x, contextptr);
      if (is_exactly_zero(rem)) {
        if (n == -1 && is_strictly_positive(4 * a * q.c[0] - shift * shift, contextptr))
          out = school_scale(k, symb_ln(is_strictly_positive(a, contextptr) ? Q : -Q));
        else
          out = power_primitive(Q, n, k, contextptr);
        return true;
      }
      if (n != -1 && n != plus_one_half && n != -plus_one_half)
        return false;
      bool plus = is_strictly_positive(a, contextptr);
      gen A = sqrt(plus ? a : -a, contextptr);
      if (!school_number(A) || is_exactly_zero(A))
        return false;
      gen B = shift / (plus ? 2 * A : -2 * A);
      gen u = school_scale(A, x) + B;
      gen h = q.c[0] + (plus ? -B * B : B * B);
      if (is_exactly_zero(h))
        return false;
      bool positive = is_strictly_positive(h, contextptr);
      gen d = sqrt(positive ? h : -h, contextptr), term;
      if (n == -1) {
        if (!school_number(d))
          return false;
        if (positive == plus) {
          term = school_scale(rem / (A * d), symbolic(at_atan, u / d));
          if (!plus)
            term = -term;
          if (!is_exactly_zero(k))
            term += school_scale(k, symb_ln(plus ? Q : -Q));
        } else {
          if (!is_exactly_zero(k))
            return false;
          gen top = ratnormal(plus ? u - d : u + d, contextptr);
          gen bot = ratnormal(plus ? u + d : d - u, contextptr);
          term = school_scale(rem / (2 * A * d), log_abs(top / bot));
        }
      } else {
        if (!plus && !positive)
          return false;
        gen root = symb_pow(plus ? Q : h - pow(u, 2, contextptr), plus_one_half);
        if (positive)
          term = symbolic(plus ? at_asinh : at_asin, u / d);
        else
          term = log_abs(u + root);
        if (n == plus_one_half)
          term = school_scale(rem / (2 * A), u * root) + school_scale(h * rem / (2 * A), term);
        else
          term = school_scale(rem / A, term);
        if (!is_exactly_zero(k))
          term += power_primitive(Q, n, k, contextptr);
      }
      out = term;
      return true;
    }

    // Integrate a polynomial times a power of an affine expression by u=a*x+b.
    bool power_rule(const gen & base, const gen & n, const polynomial & p, const gen & x, gen & out,
                    GIAC_CONTEXT) {
      polynomial q;
      if (!q.read(base, x))
        return false;
      if (q.degree == 2 && p.degree <= 1)
        return quadratic(q, n, p.c[1], p.c[0], x, out, contextptr);
      if (q.degree != 1 || is_exactly_zero(q.c[1]))
        return false;
      gen a = q.c[1], b = q.c[0];
      if (!p.degree) {
        out = power_primitive(base, n, p.c[0] / a, contextptr);
        return true;
      }
      if (p.degree > 3 || n.type == _INT_)
        return false;
      polynomial linear, coef;
      linear.degree = 1;
      linear.c[0] = -b / a;
      linear.c[1] = 1 / a;
      coef.c[0] = p.c[p.degree];
      for (int j = p.degree - 1; j >= 0; --j) {
        if (!coef.multiply(linear))
          return false;
        coef.c[0] += p.c[j];
      }
      gen r = 0;
      for (int j = coef.degree; j >= 0; --j)
        if (!is_exactly_zero(coef.c[j]))
          r += power_primitive(base, n + j, coef.c[j] / a, contextptr);
      out = r;
      return true;
    }

    // Repeated integration by parts, evaluated on polynomial coefficients.
    // The degree strictly decreases, including for the sine/cosine pair.
    bool parts(const gen & f, const polynomial & p, const gen & x, gen & out, GIAC_CONTEXT) {
      if (f.type != _SYMB)
        return false;
      const gen & u = f._SYMBptr->feuille;
      const unary_function_ptr & op = f._SYMBptr->sommet;
      if (op != at_exp && op != at_ln && op != at_sin && op != at_cos && op != at_sinh &&
          op != at_cosh && op != at_atan && op != at_asin)
        return false;
      gen a, b;
      if (!affine(u, x, a, b))
        return false;
      if (op == at_ln) {
        if (p.degree && !is_exactly_zero(b))
          return false;
        if (!p.degree) {
          out = school_scale(p.c[0] / a, u * f) - school_scale(p.c[0], x);
          return true;
        }
        gen r = 0;
        for (int i = p.degree; i >= 0; --i) {
          if (is_exactly_zero(p.c[i]))
            continue;
          gen k = p.c[i] / (i + 1), z = pow(x, i + 1, contextptr);
          r += school_scale(k, z * f) - school_scale(k / (i + 1), z);
        }
        out = r;
        return true;
      }
      if (op == at_atan || op == at_asin) {
        if (p.degree == 1 && is_exactly_zero(b) && is_exactly_zero(p.c[0])) {
          gen k = p.c[1];
          out = school_scale(k / 2, pow(x, 2) * f);
          if (op == at_atan)
            out = out - school_scale(k / (2 * a), x) + school_scale(k / (2 * a * a), f);
          else {
            gen root = symb_pow(1 - ratnormal(pow(u, 2, contextptr), contextptr), plus_one_half);
            out = out + school_scale(k / (4 * a), x * root) - school_scale(k / (4 * a * a), f);
          }
          return true;
        }
        if (p.degree)
          return false;
        gen k = p.c[0] / a;
        gen v = ratnormal(pow(u, 2, contextptr), contextptr);
        out = is_exactly_zero(b) ? school_scale(p.c[0], x * f) : school_scale(k, u * f);
        if (op == at_atan)
          out -= school_scale(k / 2, symb_ln(v + 1));
        else
          out += school_scale(k, symb_pow(1 - v, plus_one_half));
        return true;
      }
      if (op == at_exp) {
        if (!p.degree) {
          out = school_scale(p.c[0] / a, f);
          return true;
        }
        polynomial q;
        q.degree = p.degree;
        for (int i = p.degree; i >= 0; --i) {
          gen next = i == p.degree ? zero : (i + 1) * q.c[i + 1];
          q.c[i] = (p.c[i] - next) / a;
        }
        out = ratnormal(q.value(x, contextptr), contextptr) * f;
        return true;
      }
      bool circular = op == at_sin || op == at_cos;
      bool sine = op == at_sin || op == at_sinh;
      gen s = symbolic(circular ? at_sin : at_sinh, u);
      gen c = symbolic(circular ? at_cos : at_cosh, u);
      gen r = 0;
      for (int i = p.degree; i >= 0; --i) {
        if (is_exactly_zero(p.c[i]))
          continue;
        gen k = p.c[i];
        bool odd = sine;
        for (int j = i; j >= 0; --j) {
          k = (odd && circular ? -k : k) / a;
          r += school_scale(k, pow(x, j, contextptr) * (odd ? c : s));
          k = -j * k;
          odd = !odd;
        }
      }
      out = r;
      return true;
    }

    bool harmonic(const gen & f) {
      return f.is_symb_of_sommet(at_sin) || f.is_symb_of_sommet(at_cos);
    }

    gen wave(bool sine, const gen & arg, const gen & frequency, const gen & x, const gen & k,
             GIAC_CONTEXT) {
      gen u = ratnormal(arg, contextptr);
      if (is_exactly_zero(frequency))
        return school_scale(k, x * (sine ? sin(u, contextptr) : cos(u, contextptr)));
      return school_scale((sine ? -k : k) / frequency,
                          sine ? cos(u, contextptr) : sin(u, contextptr));
    }

    // Product-to-sum identities and the exponential times sine/cosine cycle.
    bool mixed_waves(const gen & f, const gen & g, const gen & x, const gen & k, gen & out,
                     GIAC_CONTEXT) {
      if (!harmonic(f) || (!harmonic(g) && !g.is_symb_of_sommet(at_exp)))
        return false;
      const gen &u = f._SYMBptr->feuille, &v = g._SYMBptr->feuille;
      gen a, b, c, d;
      if (!affine(u, x, a, b) || !affine(v, x, c, d))
        return false;
      bool sine = f.is_symb_of_sommet(at_sin);
      if (g.is_symb_of_sommet(at_exp)) {
        gen cross = symbolic(sine ? at_cos : at_sin, u);
        gen terms = school_scale(c, f) + school_scale(sine ? -a : a, cross);
        out = school_scale(k / (a * a + c * c), g * terms);
      } else {
        bool sin2 = g.is_symb_of_sommet(at_sin);
        gen plus = wave(sine != sin2, u + v, a + c, x, (sine && sin2 ? -k : k) / 2, contextptr);
        gen minus = wave(sine != sin2, u - v, a - c, x, (!sine && sin2 ? -k : k) / 2, contextptr);
        out = plus + minus;
      }
      return true;
    }

    bool trig_power(const gen & base, const gen & n, const gen & x, const gen & k, gen & out,
                    GIAC_CONTEXT) {
      if (n.type != _INT_ || n.val < 3 || n.val > 4)
        return false;
      bool inverse = base.is_symb_of_sommet(at_inv);
      const gen & f = inverse ? base._SYMBptr->feuille : base;
      if (f.type != _SYMB)
        return false;
      const gen & u = f._SYMBptr->feuille;
      gen a, b;
      if (!affine(u, x, a, b))
        return false;
      gen weight = k / a;
      if (f.is_symb_of_sommet(at_tan) && !inverse) {
        if (n.val == 3)
          out = school_scale(weight / 2, pow(f, 2, contextptr)) +
                school_scale(weight, log_abs(symb_cos(u)));
        else
          out = school_scale(weight / 3, pow(f, 3, contextptr)) - school_scale(weight, f) +
                school_scale(k, x);
        return true;
      }
      bool odd = f.is_symb_of_sommet(at_sin) || f.is_symb_of_sommet(at_sinh);
      if (harmonic(f)) {
        if (inverse) {
          gen t = symbolic(odd ? at_cot : at_tan, u);
          gen sec = symbolic(odd ? at_csc : at_sec, u);
          if (n.val == 3)
            out = school_scale((odd ? -weight : weight) / 2, sec * t) +
                  school_scale(weight / 2, log_abs(odd ? gen(symbolic(at_tan, u / 2)) : sec + t));
          else
            out = school_scale(odd ? -weight : weight, t + pow(t, 3, contextptr) / 3);
        } else if (n.val == 3) {
          gen partner = symbolic(odd ? at_cos : at_sin, u);
          out = school_scale(odd ? -weight : weight, partner - pow(partner, 3, contextptr) / 3);
        } else {
          out = school_scale(3 * k / 8, x) +
                school_scale((odd ? -weight : weight) / 4, symb_sin(ratnormal(2 * u, contextptr))) +
                school_scale(weight / 32, symb_sin(ratnormal(4 * u, contextptr)));
        }
        return true;
      }
      if (!inverse && n.val == 3 && (odd || f.is_symb_of_sommet(at_cosh))) {
        gen partner = symbolic(odd ? at_cosh : at_sinh, u);
        out = school_scale(weight / 3, pow(partner, 3, contextptr)) +
              school_scale(odd ? -weight : weight, partner);
        return true;
      }
      return false;
    }

    bool log_power_rule(const gen & base, const gen & n, const gen & x, const gen & k, gen & out,
                        GIAC_CONTEXT) {
      if (n.type != _INT_ || n.val < 2 || n.val > 6 || !base.is_symb_of_sommet(at_ln))
        return false;
      const gen & u = base._SYMBptr->feuille;
      gen a, b;
      if (!affine(u, x, a, b))
        return false;
      bool centered = is_exactly_zero(b);
      gen r = 0, weight = centered ? k : k / a;
      for (int j = n.val; j >= 0; --j) {
        r += school_scale(weight, (centered ? x : u) * pow(base, j, contextptr));
        weight = -weight * j;
      }
      out = r;
      return true;
    }

    // Squaring the entire ordinate before integrating a volume is equivalent
    // to squaring its polynomial and wave factors independently.
    bool square_wave(const gen & base, const polynomial & p, const gen & x, gen & out,
                     GIAC_CONTEXT) {
      if (base.type != _SYMB)
        return false;
      if (base.is_symb_of_sommet(at_prod)) {
        exact_product terms;
        if (!terms.read(base) || terms.factors.size() != 2)
          return false;
        for (unsigned i = 0; i < 2; ++i) {
          const gen & wave = terms.factors[i];
          if (!harmonic(wave) && !wave.is_symb_of_sommet(at_exp))
            continue;
          polynomial coeff;
          if (!coeff.read(terms.factors[1 - i], x) || !coeff.multiply(coeff) || !coeff.multiply(p))
            return false;
          for (int j = 0; j <= coeff.degree; ++j)
            coeff.c[j] = coeff.c[j] * terms.k * terms.k;
          return square_wave(wave, coeff, x, out, contextptr);
        }
        return false;
      }
      if (!harmonic(base) && !base.is_symb_of_sommet(at_exp))
        return false;
      const gen & u = base._SYMBptr->feuille;
      gen a, b;
      if (!affine(u, x, a, b))
        return false;
      gen angle = ratnormal(2 * u, contextptr);
      if (base.is_symb_of_sommet(at_exp))
        return parts(symb_exp(angle), p, x, out, contextptr);
      polynomial half = p;
      for (int i = 0; i <= p.degree; ++i)
        half.c[i] = half.c[i] / 2;
      gen oscillating;
      if (!parts(symb_cos(angle), half, x, oscillating, contextptr))
        return false;
      out = half.integral(x, contextptr) +
            (base.is_symb_of_sommet(at_sin) ? -oscillating : oscillating);
      return true;
    }

    bool squared_pair(const gen & a, const gen & b, const gen & x, const gen & k, gen & out,
                      GIAC_CONTEXT) {
      gen u, v, m, n, w, z;
      if (!split_power(a, u, m) || !split_power(b, v, n) || m != 2 || n != 2 || !harmonic(u) ||
          !harmonic(v) || u._SYMBptr->sommet == v._SYMBptr->sommet ||
          u._SYMBptr->feuille != v._SYMBptr->feuille || !affine(u._SYMBptr->feuille, x, w, z))
        return false;
      out = school_scale(k / 8, x) -
            school_scale(k / (32 * w), symb_sin(ratnormal(4 * u._SYMBptr->feuille, contextptr)));
      return true;
    }

    // Integration by parts with a reciprocal square. Avoid half-angle
    // substitutions, which introduce artificial poles in a real primitive.
    bool reciprocal_square(gen base, gen n, const polynomial & p, const gen & x, gen & out,
                           GIAC_CONTEXT) {
      if (p.degree > 1)
        return false;
      if (base.is_symb_of_sommet(at_inv)) {
        base = base._SYMBptr->feuille;
        n = -n;
      }
      if (n != -2 || base.type != _SYMB)
        return false;
      const gen & u = base._SYMBptr->feuille;
      gen a, b;
      if (!affine(u, x, a, b))
        return false;
      gen t, logterm = log_abs(base);
      if (base.is_symb_of_sommet(at_cos))
        t = symbolic(at_tan, u);
      else if (base.is_symb_of_sommet(at_sin))
        t = -gen(symbolic(at_cot, u));
      else if (base.is_symb_of_sommet(at_cosh)) {
        t = tanh(u, contextptr);
        logterm = -symb_ln(base);
      } else if (base.is_symb_of_sommet(at_sinh))
        t = -gen(symbolic(at_coth, u));
      else
        return false;
      out = school_scale(1 / a, p.value(x, contextptr) * t);
      if (p.degree)
        out += school_scale(p.c[1] / (a * a), logterm);
      return true;
    }

    bool log_product(const gen & f, const gen & g, const gen & k, const gen & x, gen & out,
                     GIAC_CONTEXT) {
      if (!f.is_symb_of_sommet(at_ln))
        return false;
      const gen & u = f._SYMBptr->feuille;
      gen a, b, base, n;
      if (!affine(u, x, a, b) || !split_power(g, base, n))
        return false;
      if (base == x && is_exactly_zero(b))
        a = 1;
      else if (base != u)
        return false;
      if (n == -1) {
        out = school_scale(k / (2 * a), pow(f, 2, contextptr));
        return true;
      }
      gen r = n + 1;
      gen t = r == plus_one_half ? sqrt(base, contextptr) : gen(symb_pow(base, r));
      out = school_scale(k / (a * r), t * f) - school_scale(k / (a * r * r), t);
      return true;
    }

    // A constant plus one trig function. Match the logarithmic derivative
    // structurally so differently scaled or shifted angles cannot be confused.
    bool trig_fraction(const gen & den, const gen & top, const gen & k, const gen & x, gen & out,
                       GIAC_CONTEXT) {
      if (!den.is_symb_of_sommet(at_inv))
        return false;
      const gen & q = den._SYMBptr->feuille;
      if (!q.is_symb_of_sommet(at_plus) || q._SYMBptr->feuille.type != _VECT)
        return false;
      const vecteur & v = *q._SYMBptr->feuille._VECTptr;
      if (v.size() != 2)
        return false;
      unsigned i = school_number(v[0]) ? 0 : 1;
      bool minus = v[1 - i].is_symb_of_sommet(at_neg);
      const gen & f = minus ? v[1 - i]._SYMBptr->feuille : v[1 - i];
      if (!school_number(v[i]) || !harmonic(f))
        return false;
      bool sine = f.is_symb_of_sommet(at_sin);
      const gen & u = f._SYMBptr->feuille;
      gen a, b;
      if (!affine(u, x, a, b))
        return false;
      if (top == 1 && v[i] == 1) {
        if (sine)
          out = school_scale((minus ? k : -k) / a, symb_cos(u) / q);
        else
          out = school_scale((minus ? -k : k) / a, symbolic(minus ? at_cot : at_tan, u / 2));
        return true;
      }
      if (!top.is_symb_of_sommet(sine ? at_cos : at_sin) || top._SYMBptr->feuille != u)
        return false;
      gen logterm = is_greater(v[i], 1, contextptr) ? symb_ln(q) : log_abs(q);
      out = school_scale((sine != minus ? k : -k) / a, logterm);
      return true;
    }

#include "school_collect.inc"
#include "school_steps.inc"
#include "school_powers.inc"
#include "school_trig.inc"
#include "school_radicals.inc"
#include "school_hyper.inc"
    bool real_endpoint(const gen & g, GIAC_CONTEXT);
#include "school_rational.inc"
#include "school_parameters.inc"
#include "school_waves.inc"
#include "school_parts.inc"
#include "school_change.inc"
#include "school_limits.inc"
#include "school_exp.inc"
#include "school_sums.inc"
#include "school_reduction.inc"
#include "school_sparse.inc"

    bool school_mode(const vecteur & v, GIAC_CONTEXT) {
      return (v.size() == 2 || v.size() == 4) && v[1].type == _IDNT && angle_radian(contextptr) &&
             !complex_mode(contextptr) && !complex_variables(contextptr) &&
             !approx_mode(contextptr) && calc_mode(contextptr) != 1 &&
             !step_infolevel(contextptr) && is_assumed_real(v[1], contextptr);
    }

    // Only inspect pure, bounded expressions before Giac installs integration
    // assumptions. Programs, stores and other side effects must never run twice.
    bool elementary(const gen & g, const gen & x, unsigned & budget, unsigned depth = 0,
                    bool radical = false) {
      if (depth > 16 || !budget || ctrl_c || interrupted)
        return false;
      --budget;
      if (school_number(g) || g == x || g == cst_pi)
        return true;
      if (g.type != _SYMB)
        return false;
      const unary_function_ptr & op = g._SYMBptr->sommet;
      const gen & f = g._SYMBptr->feuille;
      if (radical && op != at_division && op != at_binary_minus && op != at_plus && op != at_neg &&
          op != at_prod && op != at_pow && op != at_sqrt)
        return false;
      if (op != at_division && op != at_binary_minus && op != at_plus && op != at_neg &&
          op != at_prod && op != at_inv && op != at_pow && op != at_sqrt && op != at_surd &&
          op != at_NTHROOT && op != at_sin && op != at_cos && op != at_sec && op != at_csc &&
          op != at_tan && op != at_cot && op != at_exp && op != at_ln && op != at_sinh &&
          op != at_cosh && op != at_sech && op != at_tanh && op != at_asinh && op != at_acosh &&
          op != at_atan && op != at_asin && op != at_acos)
        return false;
      if (f.type != _VECT)
        return elementary(f, x, budget, depth + 1, radical);
      if (f.subtype != _SEQ__VECT)
        return false;
      const vecteur & v = *f._VECTptr;
      if (radical && op == at_division &&
          (v.size() != 2 || (v[1] != cst_pi && (!school_number(v[1]) || is_exactly_zero(v[1])) &&
                             (depth || !v[1].is_symb_of_sommet(at_sqrt)))))
        return false;
      if (radical && op == at_pow &&
          (v.size() != 2 || v[0] != x || v[1].type != _INT_ || v[1].val < 1 || v[1].val > 6))
        return false;
      if (op == at_pow && v.size() == 2 && v[1].type == _INT_ && (v[1].val > 60 || v[1].val < -60))
        return false;
      for (unsigned i = 0; i < v.size(); ++i)
        if (!elementary(v[i], x, budget, depth + 1, radical))
          return false;
      return true;
    }

  } // namespace

#include "school_algebra.inc"

  // A stored value for x must not replace the integration variable. Use an
  // independent symbol for the calculation, leaving the user's symbol table,
  // including all assumptions and the endpoint expressions, untouched.
  static const context * binding_context(const gen & x, GIAC_CONTEXT) {
    for (const context * c = contextptr; c; c = c->previous) {
      if (!c->tabptr)
        continue;
      sym_tab::const_iterator it = c->tabptr->find(x._IDNTptr->id_name);
      if (it == c->tabptr->end())
        continue;
      const gen & value = it->second;
      if (value.type == _VECT && value.subtype == _ASSUME__VECT)
        return 0;
      return c;
    }
    return 0;
  }

  // A display-only rename also visits held integrals. A full substitution
  // there would differentiate the new variable and try to solve for bounds.
  gen integral_name(const gen & g, const gen & from, const gen & to) {
    if (g.type == _IDNT)
      return g == from ? to : g;
    if (g.type == _SYMB)
      return symbolic(g._SYMBptr->sommet, integral_name(g._SYMBptr->feuille, from, to));
    if (g.type == _VECT) {
      const vecteur & v = *g._VECTptr;
      vecteur r;
      r.reserve(v.size());
      for (unsigned i = 0; i < v.size(); ++i)
        r.push_back(integral_name(v[i], from, to));
      return gen(take_vector(r), g.subtype);
    }
    return g;
  }

  // Circular primitives at special angles contain only rational numbers,
  // pi, square roots and real logs. Collect the linear terms directly and
  // collapse e.g. 2/sqrt(3)+sqrt(3)/3 in a log before the general simplifier.
  // Reject mixed logarithms and arbitrary symbolic arguments.
  bool compact_circle(const gen & g, gen & out, GIAC_CONTEXT) {
    if (school_number(g)) {
      out = g;
      return true;
    }
    linear_sum t;
    if (!t.read(g, 1))
      return false;
    bool logarithm = false;
    for (unsigned i = 0; i < t.used; ++i) {
      gen & key = t.key[i];
      if (key == cst_pi || is_exactly_zero(t.weight[i]))
        continue;
      gen d, n;
      if (split_power(key, d, n) && n == plus_one_half && d.type == _INT_ && d.val > 0)
        continue;
      if (logarithm || !key.is_symb_of_sommet(at_ln))
        return false;
      logarithm = true;
      linear_sum arg;
      if (!arg.read(key._SYMBptr->feuille, 1) || arg.used != 1 || !split_power(arg.key[0], d, n) ||
          n != plus_one_half || d.type != _INT_ || d.val <= 0 ||
          !is_strictly_positive(arg.weight[0], contextptr))
        return false;
      if (is_exactly_zero(arg.constant)) {
        gen square = arg.weight[0] * arg.weight[0] * d;
        if (is_strictly_greater(1, square, contextptr)) {
          t.weight[i] = -t.weight[i];
          square = 1 / square;
        }
        key = ln(square, contextptr);
        t.weight[i] = t.weight[i] / 2;
      } else if (arg.constant.type == _INT_ && arg.constant.val > 0 && arg.weight[0] == 1)
        key = symb_ln(arg.constant + arg.key[0]);
      else
        return false;
    }
    out = common_fraction(t.value(), 2, 12);
    return true;
  }

  bool bind_integral(vecteur & v, GIAC_CONTEXT) {
    if ((v.size() != 2 && v.size() != 4) || v[1].type != _IDNT || !contextptr)
      return false;
    gen x = v[1];
    const context * c = binding_context(x, contextptr);
    if (!c)
      return false;
    gen tmp = identificateur(" _int");
    for (unsigned i = 0; binding_context(tmp, contextptr) || contains(v[0], tmp); ++i)
      tmp = identificateur(" _int" + print_INT_(i));
    if (!c->previous && c->quoted_global_vars) {
      c->quoted_global_vars->push_back(x);
      gen value = eval(v[0], 1, contextptr);
      c->quoted_global_vars->pop_back();
      v[0] = value;
    }
    v[0] = integral_name(v[0], x, tmp);
    v[1] = tmp;
    return true;
  }

  // Share one bounded walk between the lesson size guard and the dispatch
  // tests. A trigonometric product cannot also be a rational power sum.
  namespace {
    struct lesson_shape {
      unsigned nodes;
      bool circular, hyperbolic, exp, power, other, parameter, floor;

      bool read(const gen & g, const gen & x, unsigned depth = 0) {
        if (depth > 22 || ctrl_c || interrupted)
          return false;
        if (g.type == _VECT) {
          const vecteur & items = *g._VECTptr;
          if (items.size() >= 96)
            return false;
          for (unsigned i = 0; i < items.size(); ++i)
            if (!read(items[i], x, depth + 1))
              return false;
          return true;
        }
        if (g.type != _SYMB) {
          if (g.type == _IDNT && g != x)
            parameter = true;
          nodes += g.type == _INT_ || g.type == _IDNT ? 1 : taille(g, 96);
          return nodes < 96;
        }
        if (++nodes >= 96)
          return false;
        const unary_function_ptr & op = g._SYMBptr->sommet;
        if (op == at_pow)
          power = true;
        else if (op != at_plus && op != at_prod && op != at_inv && op != at_neg &&
                 op != at_NTHROOT) {
          other = true;
          if (op == at_sin || op == at_cos || op == at_tan)
            circular = true;
          else if (op == at_sinh || op == at_cosh || op == at_tanh)
            hyperbolic = true;
          else if (op == at_exp)
            exp = true;
          else if (op == at_floor)
            floor = true;
        }
        return read(g._SYMBptr->feuille, x, depth + 1);
      }
    };
  } // namespace

  bool exact_lesson(const vecteur & v, gen & out, bool steps, GIAC_CONTEXT) {
    lesson_shape form = {};
    if (!school_mode(v, contextptr) || v[0].type == _VECT || !form.read(v[0], v[1]))
      return false;
    lesson s(v, steps, contextptr);
    if (form.exp && s.definite && s.hi() == plus_inf &&
        school_decay(s.g, s.x, s.lo(), out, steps, contextptr))
      return true;
    bool matched =
        (form.floor && floor_area(s, contextptr)) ||
        (form.parameter && form.exp && linear_exponential(s, contextptr)) ||
        (form.power && !form.other && unit_moment(s, contextptr)) ||
        (form.hyperbolic && hyper_lesson(s, contextptr)) ||
        (!form.other &&
         (power_lesson(s, contextptr) || (form.parameter && parameter_term(s, contextptr)))) ||
        (form.circular && trig_lesson(s, contextptr)) ||
        (form.power && radical_lesson(s, contextptr)) || changes(s, contextptr) ||
        coupled_limits(s, contextptr) ||
        (form.exp && (exponential_sum(s, contextptr) || exponential_wave(s, contextptr))) ||
        sum_lesson(s, contextptr) || (form.power && quadratic_reduction(s, contextptr)) ||
        (form.parameter && periodic_parts(s, contextptr)) ||
        (form.power && affine_inverse_square(s, contextptr)) ||
        (form.power && !s.definite && sparse_powers(s, contextptr)) ||
        (form.circular && wave_sum(s, contextptr));
    if (!matched) {
      // The circular rule certifies the denominator on the whole interval
      // before using endpoints. Preserve the general limit path near poles.
      if (!s.definite || !has_op(s.g, *at_tan) || s.lo() == s.hi() ||
          !integrate_hyper(v, s.answer, contextptr))
        return false;
      if (steps) {
        if (!integrate_hyper(makevecteur(s.g, s.x), s.F, contextptr))
          return false;
        s.first = s.first_step();
      }
    }
    out = s.finish();
    return true;
  }

  bool bounded_integral(const vecteur & v, gen & out, GIAC_CONTEXT, bool early) {
    if (v.size() != 4 || !school_mode(v, contextptr) || has_num_coeff(v[2]) || has_num_coeff(v[3]))
      return false;
    unsigned budget = 80;
    bool radical = early &&
                   (v[0].is_symb_of_sommet(at_prod) || v[0].is_symb_of_sommet(at_division)) &&
                   !has_op(v[0], *at_acosh) && !has_op(v[0], *at_asinh);
    if (!elementary(v[0], v[1], budget, 0, radical))
      return false;
    vecteur clean = v;
    if (early) {
      // Evaluate only closed elementary limits, or an independent real
      // parameter of asinh. No program or store is run speculatively.
      for (int j = 2; j <= 3; ++j) {
        if (school_number(v[j]))
          continue;
        if (v[0].is_symb_of_sommet(at_asinh) && parameter(v[j], v[1], contextptr) &&
            !binding_context(v[j], contextptr))
          continue;
        unsigned nodes = 12;
        if (!elementary(v[j], cst_pi, nodes))
          return false;
        clean[j] = eval(v[j], 1, contextptr);
        if (is_undef(clean[j]) || is_inf(clean[j]))
          return false;
      }
    }
    clean[0] = eval(v[0], 1, contextptr);
    return !is_undef(clean[0]) && exact_lesson(clean, out, false, contextptr);
  }

  bool integrate_school(const vecteur & v, gen & out, GIAC_CONTEXT) {
    if (v.size() != 2 || v[1].type != _IDNT || !angle_radian(contextptr) ||
        complex_mode(contextptr) || complex_variables(contextptr) || approx_mode(contextptr) ||
        calc_mode(contextptr) == 1 || step_infolevel(contextptr) ||
        !is_assumed_real(v[1], contextptr))
      return false;
    const gen &g = v[0], &x = v[1];
    if (g.type != _SYMB)
      return false;
    exact_product p;
    if (!p.read(g))
      return false;
    const vecteur & terms = p.factors;
    if (terms.size() == 2 && (squared_pair(terms[0], terms[1], x, p.k, out, contextptr) ||
                              mixed_waves(terms[0], terms[1], x, p.k, out, contextptr) ||
                              mixed_waves(terms[1], terms[0], x, p.k, out, contextptr)))
      return true;
    for (unsigned i = 0; i < terms.size(); ++i) {
      if (terms.size() == 2 && log_product(terms[i], terms[1 - i], p.k, x, out, contextptr))
        return true;
      if (terms.size() <= 2 && trig_fraction(terms[i], terms.size() == 1 ? plus_one : terms[1 - i],
                                             p.k, x, out, contextptr))
        return true;
      gen base, n;
      bool power = split_power(terms[i], base, n);
      if (terms.size() == 1 && power &&
          (trig_power(base, n, x, p.k, out, contextptr) ||
           log_power_rule(base, n, x, p.k, out, contextptr)))
        return true;
      polynomial multiplier;
      multiplier.c[0] = p.k;
      bool ok = true;
      for (unsigned j = 0; j < terms.size(); ++j) {
        if (i == j)
          continue;
        polynomial q;
        if (!q.read(terms[j], x) || !multiplier.multiply(q)) {
          ok = false;
          break;
        }
      }
      if (!ok)
        continue;
      if (power && n == 2 && square_wave(base, multiplier, x, out, contextptr))
        return true;
      if (power && (reciprocal_square(base, n, multiplier, x, out, contextptr) ||
                    power_rule(base, n, multiplier, x, out, contextptr)))
        return true;
      if (parts(terms[i], multiplier, x, out, contextptr))
        return true;
    }
    polynomial poly;
    if (g.is_symb_of_sommet(at_plus) && poly.read(g, x)) {
      out = poly.integral(x, contextptr);
      return true;
    }
    return false;
  }

  namespace {
    gen lesson::first_step() const {
      const context * contextptr = ctx;
      gen r;
      if (fold_exp_powers(g, r, contextptr))
        return held(r);
      exact_product p;
      if (p.read(g)) {
        const vecteur & v = p.factors;
        // Products in volume and area problems. Keep the polynomial factored
        // so the double-angle identity is visible on the calculator screen.
        if (v.size() == 1) {
          gen base, n;
          exact_product t;
          if (split_power(v[0], base, n) && n == 2 && t.read(base) && t.factors.size() == 2) {
            for (unsigned i = 0; i < 2; ++i) {
              const gen &w = t.factors[i], &z = t.factors[1 - i];
              polynomial q;
              if (!harmonic(w) || !q.read(z, x))
                continue;
              gen c = symb_cos(ratnormal(2 * w._SYMBptr->feuille, contextptr));
              r = school_scale(p.k * t.k * t.k / 2,
                               pow(z, 2, contextptr) *
                                   (w.is_symb_of_sommet(at_cos) ? 1 + c : 1 - c));
              return held(r);
            }
          }
        }
        if (v.size() == 2 && harmonic(v[0]) && harmonic(v[1])) {
          const gen &a = v[0]._SYMBptr->feuille, &b = v[1]._SYMBptr->feuille;
          bool m = v[0].is_symb_of_sommet(at_sin), n = v[1].is_symb_of_sommet(at_sin);
          gen sum = ratnormal(a + b, contextptr), diff = ratnormal(m ? a - b : b - a, contextptr);
          if (m != n)
            r = sin(sum, contextptr) + sin(diff, contextptr);
          else
            r = cos(diff, contextptr) + (m ? -cos(sum, contextptr) : cos(sum, contextptr));
          return held(school_scale(p.k / 2, r));
        }
        if (trig_rewrite(g, r, contextptr))
          return held(r);
        if (v.size() == 2) {
          for (int i = 0; i < 2; ++i) {
            const gen &f = v[i], &other = v[1 - i];
            polynomial q;
            gen a, b;
            if (f.type != _SYMB)
              continue;
            if (harmonic(f) && other.is_symb_of_sommet(at_exp) &&
                affine(other._SYMBptr->feuille, x, a, b)) {
              gen V = school_scale(p.k / a, other);
              gen remaining = ratnormal(V * derive(f, x, contextptr), contextptr);
              return by_parts(V * f, remaining);
            }
            if (!q.read(other, x) || !q.degree)
              continue;
            gen base, n;
            if (q.degree == 1 && split_power(f, base, n)) {
              polynomial unit;
              unit.c[0] = p.k;
              gen V;
              if (reciprocal_square(base, n, unit, x, V, contextptr))
                return by_parts(other * V, q.c[1] * V);
              if (base != x && affine(base, x, a, b)) {
                V = power_primitive(base, n, p.k / a, contextptr);
                return by_parts(other * V, q.c[1] * V);
              }
            }
            if (!affine(f._SYMBptr->feuille, x, a, b))
              continue;
            if (f.is_symb_of_sommet(at_atan) || f.is_symb_of_sommet(at_asin)) {
              gen V = school_scale(p.k, q.integral(x, contextptr));
              return by_parts(V * f, V * derive(f, x, contextptr));
            }
            if (f.is_symb_of_sommet(at_ln) && is_exactly_zero(b)) {
              gen V = school_scale(p.k, q.integral(x, contextptr));
              return by_parts(V * f, ratnormal(V / x, contextptr));
            }
            if (f.is_symb_of_sommet(at_exp) || harmonic(f) || f.is_symb_of_sommet(at_sinh) ||
                f.is_symb_of_sommet(at_cosh)) {
              polynomial one;
              one.c[0] = p.k;
              gen V;
              if (!parts(f, one, x, V, contextptr))
                continue;
              return by_parts(other * V, derive(other, x, contextptr) * V);
            }
          }
        }
        if (v.size() <= 2) {
          bool rational = true, quotient = false;
          for (unsigned i = 0; i < v.size(); ++i) {
            polynomial q;
            bool inv = v[i].is_symb_of_sommet(at_inv);
            if (!q.read(inv ? v[i]._SYMBptr->feuille : v[i], x) || q.degree > 3)
              rational = false;
            if (inv)
              quotient = true;
          }
          if (rational && quotient) {
            gen split = _partfrac(makesequence(g, x), contextptr);
            if (!is_undef(split))
              return held(split);
          }
        }
      } else if (trig_rewrite(g, r, contextptr))
        return held(r);
      return held(g);
    }

    // Keep work, primitive and value separate until the components of a
    // vector have been assembled. Only the public intsteps result is flat.
    gen school_steps(const vecteur & v, GIAC_CONTEXT) {
      if (v[0].type == _VECT) {
        const vecteur & components = *v[0]._VECTptr;
        if (components.empty() || components.size() > unsigned(LIST_SIZE_LIMIT) ||
            (v[0].subtype != 0 && v[0].subtype != _VECTOR__VECT && v[0].subtype != _LIST__VECT))
          return gensizeerr(contextptr);
        vecteur rows;
        for (unsigned j = 0; j < (v.size() == 4 ? 3u : 2u); ++j) {
          rows.push_back(gen(new_ref_vecteur(0), v[0].subtype == _LIST__VECT ? 0 : v[0].subtype));
          rows.back()._VECTptr->reserve(components.size());
        }
        vecteur single = v;
        for (unsigned i = 0; i < components.size(); ++i) {
          if (components[i].type == _VECT)
            return gensizeerr(contextptr);
          if (ctrl_c || interrupted)
            return undef;
          single[0] = components[i];
          gen component = school_steps(single, contextptr);
          if (component.type != _VECT || component._VECTptr->size() != rows.size())
            return component;
          const gen & work = component._VECTptr->front();
          if (work.type == _VECT && work.subtype == _LIST__VECT)
            rows.front().subtype = _LIST__VECT;
          for (unsigned j = 0; j < rows.size(); ++j)
            rows[j]._VECTptr->push_back((*component._VECTptr)[j]);
        }
        return gen(take_vector(rows), _LIST__VECT);
      }
      gen result;
      if (exact_lesson(v, result, true, contextptr))
        return result;
      lesson s(v, true, contextptr);
      if (ctrl_c || interrupted)
        return undef;
      s.F = _integrate(makesequence(s.g, s.x), contextptr);
      if (ctrl_c || interrupted || is_undef(s.F))
        return s.F;
      // Retain the definite integrator's singularity checks. F(b)-F(a) alone is
      // not a valid test of convergence across an interior pole.
      if (s.definite)
        s.answer = _integrate(gen(v, _SEQ__VECT), contextptr);
      if (ctrl_c || interrupted)
        return undef;
      if (angle_radian(contextptr) && !complex_mode(contextptr) && !complex_variables(contextptr) &&
          !approx_mode(contextptr))
        s.first = s.first_step();
      return s.finish();
    }

    // Only descend through groups of teaching lines. A vector, an integral
    // argument and a held expression each represent a single mathematical item.
    bool append_work(vecteur & out, const gen & line, int depth) {
      if (ctrl_c || interrupted || !depth || out.size() >= unsigned(LIST_SIZE_LIMIT))
        return false;
      if (line.type != _VECT || line.subtype != _LIST__VECT) {
        out.push_back(line);
        return true;
      }
      const vecteur & lines = *line._VECTptr;
      for (unsigned i = 0; i < lines.size(); ++i)
        if (!append_work(out, lines[i], depth - 1))
          return false;
      return true;
    }

    gen ordered_steps(const gen & result, GIAC_CONTEXT) {
      if (result.type != _VECT || result.subtype != _LIST__VECT)
        return result;
      const vecteur & slots = *result._VECTptr;
      if ((slots.size() != 2 && slots.size() != 3) || slots.front().type != _VECT ||
          slots.front().subtype != _LIST__VECT)
        return result;
      const vecteur & work = *slots.front()._VECTptr;
      gen flat(new_ref_vecteur(0), _LIST__VECT);
      vecteur & lines = *flat._VECTptr;
      lines.reserve(work.size() + slots.size() - 1);
      if (!append_work(lines, slots.front(), 8) ||
          lines.size() + slots.size() - 1 > unsigned(LIST_SIZE_LIMIT))
        return ctrl_c || interrupted ? undef : gensizeerr(contextptr);
      // An explicit upper-minus-lower substitution follows the primitive.
      // Test the outer group before flattening so a subproblem cannot move it.
      if (slots.size() == 3 && !work.empty() && work.back().is_symb_of_sommet(at_binary_minus)) {
        lines.back() = slots[1];
        lines.push_back(work.back());
      } else
        lines.push_back(slots[1]);
      if (slots.size() == 3)
        lines.push_back(slots[2]);
      return flat;
    }
  } // namespace

  static gen quoted_steps(const gen & args, GIAC_CONTEXT) {
    if (args.type == _STRNG && args.subtype == -1)
      return args;
    // A single vector is an integrand, not a comma-separated argument list.
    vecteur v = args.type == _VECT && args.subtype == _SEQ__VECT ? *args._VECTptr
                                                                 : makevecteur(args, vx_var);
    if ((v.size() != 2 && v.size() != 4) || v[1].type != _IDNT)
      return gensizeerr(contextptr);
    gen original = v[1];
    v[0] = integral_radicands(v[0], contextptr);
    bool bound = bind_integral(v, contextptr);
    for (unsigned i = 0; i < v.size(); ++i)
      if (i != 1)
        v[i] = eval(v[i], 1, contextptr);
    gen result = ordered_steps(school_steps(v, contextptr), contextptr);
    return bound ? integral_name(result, v[1], original) : result;
  }

  static const char steps_name[] = "intsteps";
  static define_unary_function_eval_quoted(steps_fn, &quoted_steps, steps_name);
  define_unary_function_ptr5(at_intsteps, alias_at_intsteps, &steps_fn, _QUOTE_ARGUMENTS, true);
} // namespace giac
