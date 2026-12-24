// Machine arithmetic used by both the SH4 evaluator and the proof harness.
// These operators apply only to plain signed integer components.
#ifndef KHICAS_CAS_EXACT_H
#define KHICAS_CAS_EXACT_H

#include "cas_bounds.h"

typedef struct {
  int num, den;
} cas_ratio;

enum cas_operation { CAS_ADD, CAS_SUB, CAS_MUL, CAS_DIV };

// 2 * 32767^2 < INT_MAX. A successful pair is the exact, possibly
// unreduced fraction. Decline zero divisors and non-canonical inputs.
static inline int cas_combine(cas_ratio a, cas_ratio b, enum cas_operation op, cas_ratio * out) {
  if (cas_magnitude(a.num) > 32767 || cas_magnitude(b.num) > 32767 || a.den <= 0 || a.den > 32767 ||
      b.den <= 0 || b.den > 32767)
    return 0;
  switch (op) {
  case CAS_ADD:
    out->num = a.num * b.den + b.num * a.den;
    break;
  case CAS_SUB:
    out->num = a.num * b.den - b.num * a.den;
    break;
  case CAS_MUL:
    out->num = a.num * b.num;
    break;
  case CAS_DIV:
    if (!b.num)
      return 0;
    out->num = a.num * b.den;
    out->den = a.den * b.num;
    return 1;
  default:
    return 0;
  }
  out->den = a.den * b.den;
  return 1;
}

// Each Euclidean step strictly decreases the nonnegative second operand.
// Work on unsigned magnitudes, never on a signed INT_MIN / -1.
static inline void cas_euclid_step(unsigned * x, unsigned * y) {
  unsigned r = *x % *y;
  *x = *y;
  *y = r;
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
  unsigned x = cas_magnitude(a.num), y = cas_magnitude(a.den);
  while (y)
    cas_euclid_step(&x, &y);
  return cas_cancel(cas_orient(a), x);
}
#endif
