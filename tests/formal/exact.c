// Machine checks complement the unrestricted normalization proof in Exact.lean.
#include "../../src/cas/cas_exact.h"
#include <assert.h>

extern unsigned nondet_uint(void);
extern int nondet_int(void);

extern int64_t nondet_wide(void);

void products(void) {
  cas_ratio a = {nondet_int(), nondet_int()}, b = {nondet_int(), nondet_int()};
  cas_wide_ratio result;
  unsigned op = nondet_uint();
  int ok = cas_products(a, b, (enum cas_operation)op, &result);
  int valid = a.num != INT_MIN && b.num != INT_MIN && a.den > 0 && b.den > 0 &&
              (op <= CAS_MUL || (op == CAS_DIV && b.num != 0));
  int64_t n = 0, d = 0;
  if (valid) {
    if (op == CAS_ADD || op == CAS_SUB) {
      if (a.den == b.den) {
        n = op == CAS_ADD ? (int64_t)a.num + b.num : (int64_t)a.num - b.num;
        d = a.den;
      } else {
        int64_t ad = (int64_t)a.num * b.den, bc = (int64_t)b.num * a.den;
        n = op == CAS_ADD ? ad + bc : ad - bc;
        d = (int64_t)a.den * b.den;
      }
    } else if (op == CAS_MUL) {
      n = (int64_t)a.num * b.num;
      d = (int64_t)a.den * b.den;
    } else {
      n = (int64_t)a.num * b.den;
      d = (int64_t)a.den * b.num;
    }
    assert(d != 0);
  }
  assert(ok == valid);
  if (ok)
    assert(result.num == n && result.den == d);
}

void narrow_ratio(void) {
  cas_wide_ratio raw = {nondet_wide(), nondet_wide()};
  __CPROVER_assume(raw.den != 0);
  cas_ratio saved = {nondet_int(), nondet_int()}, result = saved;
  int ok = cas_narrow_ratio(raw, &result);
  assert(ok == (INT_MIN < raw.num && raw.num <= INT_MAX && INT_MIN < raw.den && raw.den <= INT_MAX));
  if (ok) {
    assert(result.num != INT_MIN && result.den != INT_MIN && result.den);
    assert(result.num == raw.num && result.den == raw.den);
  } else
    assert(result.num == saved.num && result.den == saved.den);
}

// Check the actual short circuit and writeback, including rejection with
// an arbitrary preexisting result. The stage contracts above establish
// the mathematical meaning of the intermediates and the narrowing test.
void combine(void) {
  cas_ratio a = {nondet_int(), nondet_int()}, b = {nondet_int(), nondet_int()};
  cas_ratio saved = {nondet_int(), nondet_int()}, result = saved;
  unsigned op = nondet_uint();
  int ok = cas_combine(a, b, (enum cas_operation)op, &result);
  if (!ok) {
    assert(result.num == saved.num && result.den == saved.den);
    return;
  }
  assert(op <= CAS_DIV && (op != CAS_DIV || b.num != 0));
  assert(a.den > 0 && b.den > 0 && a.num != INT_MIN && b.num != INT_MIN);
  assert(result.num != INT_MIN && result.den != INT_MIN && result.den);
}

// The unique factorization used by split_unique in Exact.lean.
void factor_twos(void) {
  unsigned n = nondet_uint();
  __CPROVER_assume(n);
  unsigned k = cas_low_bit(n), odd = n >> k;
  assert(k < 32 && (odd & 1) && ((uint64_t)odd << k) == n);
}

void odd_step(void) {
  unsigned x = nondet_uint(), y = nondet_uint(), a = x, b = y;
  __CPROVER_assume((x & 1) && (y & 1) && x != y);
  cas_odd_step(&x, &y);
  unsigned delta = a < b ? b - a : a - b;
  assert(x == (a < b ? a : b) && (y & 1));
  assert(((uint64_t)y << cas_low_bit(delta)) == delta);
  assert((uint64_t)x + y < (uint64_t)a + b);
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
