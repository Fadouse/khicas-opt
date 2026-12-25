// Machine arithmetic used by both the SH4 evaluator and the proof harness.
// These operators apply only to plain signed integer components.
#ifndef KHICAS_CAS_EXACT_H
#define KHICAS_CAS_EXACT_H

#include "cas_bounds.h"

typedef struct {
  int num, den;
} cas_ratio;

enum cas_operation { CAS_ADD, CAS_SUB, CAS_MUL, CAS_DIV };

typedef struct {
  int64_t num, den;
} cas_wide_ratio;

// SH4 has a widening 32x32 multiply. Two signed cross products fit
// together in int64_t, since 2 * INT_MAX^2 < INT64_MAX. Commit only a
// complete pair representable by the machine reducer. Giac handles misses.
static inline int cas_products(cas_ratio a, cas_ratio b, enum cas_operation op,
                               cas_wide_ratio * raw) {
  if (a.num == INT_MIN || b.num == INT_MIN || a.den <= 0 || b.den <= 0)
    return 0;
  int64_t n, d;
  switch (op) {
  case CAS_ADD:
  case CAS_SUB: {
    int64_t left = a.num, right = b.num;
    d = a.den;
    if (a.den != b.den) {
      left *= b.den;
      right *= a.den;
      d *= b.den;
    }
    n = op == CAS_ADD ? left + right : left - right;
    break;
  }
  case CAS_MUL:
    n = (int64_t)a.num * b.num;
    d = (int64_t)a.den * b.den;
    break;
  case CAS_DIV:
    if (!b.num)
      return 0;
    n = (int64_t)a.num * b.den;
    d = (int64_t)a.den * b.num;
    break;
  default:
    return 0;
  }
  raw->num = n;
  raw->den = d;
  return 1;
}

static inline int cas_narrow_ratio(cas_wide_ratio raw, cas_ratio * out) {
  if (raw.num < -INT_MAX || raw.num > INT_MAX || raw.den < -INT_MAX || raw.den > INT_MAX)
    return 0;
  out->num = (int)raw.num;
  out->den = (int)raw.den;
  return 1;
}

static inline int cas_combine(cas_ratio a, cas_ratio b, enum cas_operation op, cas_ratio * out) {
  cas_wide_ratio raw;
  return cas_products(a, b, op, &raw) && cas_narrow_ratio(raw, out);
}

// Work on unsigned magnitudes, never on a signed INT_MIN / -1.
static inline void cas_euclid_step(unsigned * x, unsigned * y) {
  unsigned r = *x % *y;
  *x = *y;
  *y = r;
}

// Sorting avoids the first division on proper fractions. A remainder
// of one establishes coprimality without a final modulo or two divides.
static inline unsigned cas_common(unsigned numerator, unsigned denominator) {
  unsigned x = numerator, y = denominator;
  if (x < y) {
    x = denominator;
    y = numerator;
  }
  while (y > 1)
#ifdef CAS_EUCLID_CONTRACT
    CAS_EUCLID_CONTRACT
#endif
    {
      cas_euclid_step(&x, &y);
    }
  return y ? 1u : x;
}

// The caller excludes zero denominators and promotes INT_MIN to a Giac
// large integer. A positive common divisor leaves both quotients in int.
static inline cas_ratio cas_orient(cas_ratio a) {
  if (a.den < 0) {
    a.num = -a.num;
    a.den = -a.den;
  }
  return a;
}

static inline cas_ratio cas_cancel(cas_ratio a, unsigned divisor) {
  cas_ratio out = {a.num / (int)divisor, a.den / (int)divisor};
  return out;
}

static inline cas_ratio cas_reduce(cas_ratio a) {
  a = cas_orient(a);
  unsigned g = cas_common(cas_magnitude(a.num), (unsigned)a.den);
  return g == 1 ? a : cas_cancel(a, g);
}
#endif
