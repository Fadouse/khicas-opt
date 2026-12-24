// Machine steps of the exact scalar kernel. The induction over all lengths
// of the Euclidean algorithm is in identities.py.
#include "../../src/cas/cas_exact.h"
#include <assert.h>

extern unsigned nondet_uint(void);
extern int nondet_int(void);

void combine(void) {
  cas_ratio a = {nondet_int(), nondet_int()}, b = {nondet_int(), nondet_int()};
  cas_ratio result = {0, 0};
  unsigned op = nondet_uint();
  int ok = cas_combine(a, b, (enum cas_operation)op, &result);
  int allowed = a.num >= -32767 && a.num <= 32767 && a.den > 0 && a.den <= 32767 &&
                b.num >= -32767 && b.num <= 32767 && b.den > 0 && b.den <= 32767 &&
                (op <= CAS_MUL || (op == CAS_DIV && b.num != 0));
  assert(ok == allowed);
  if (!ok) {
    assert(!result.num && !result.den);
    return;
  }
  assert(result.num != INT_MIN && result.den != INT_MIN && result.den);
  if (op == CAS_ADD)
    assert(result.num == a.num * b.den + b.num * a.den);
  if (op == CAS_SUB)
    assert(result.num == a.num * b.den - b.num * a.den);
  if (op == CAS_MUL)
    assert(result.num == a.num * b.num);
  if (op == CAS_DIV)
    assert(result.num == a.num * b.den && result.den == a.den * b.num);
  else
    assert(result.den == a.den * b.den);
}

void euclid(void) {
  unsigned x = nondet_uint(), y = nondet_uint(), a = x, b = y;
  __CPROVER_assume(x <= INT_MAX && y > 0 && y <= INT_MAX);
  cas_euclid_step(&x, &y);
  assert(x == b && y == a % b);
  assert(x > 0 && x <= INT_MAX && y < b);
}

void cancel(void) {
  cas_ratio a = {nondet_int(), nondet_int()};
  unsigned g = nondet_uint();
  __CPROVER_assume(a.num != INT_MIN && a.den != INT_MIN && a.den != 0);
  cas_ratio b = cas_orient(a);
  assert(b.den > 0 && b.num != INT_MIN);
  assert((unsigned)b.den == cas_magnitude(a.den));
  assert(b.num == (a.den < 0 ? -a.num : a.num));
  __CPROVER_assume(g && g <= (unsigned)b.den);
  cas_ratio r = cas_cancel(b, g);
  assert(r.num == b.num / (int)g && r.den == b.den / (int)g);
}

// Compose all the actual steps on a small domain. This is in addition to
// the arbitrary-width inductive argument and arbitrary 32-bit step checks.
void reduce_small(void) {
  cas_ratio a = {nondet_int(), nondet_int()};
  __CPROVER_assume(-31 <= a.num && a.num <= 31);
  __CPROVER_assume(-31 <= a.den && a.den <= 31 && a.den);
  cas_ratio r = cas_reduce(a);
  assert(r.den > 0 && r.num * a.den == r.den * a.num);
  unsigned d = nondet_uint();
  __CPROVER_assume(d >= 2 && d <= 31);
  assert(cas_magnitude(r.num) % d || (unsigned)r.den % d);
}
