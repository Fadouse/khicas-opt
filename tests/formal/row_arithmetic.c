// Local obligations of Matrix.single_safe and Matrix.pair_safe. All
// operands are signed 32-bit inputs. The reference uses 64-bit arithmetic.
#include <assert.h>
#include <limits.h>
#include <stdint.h>
extern int nondet_int(void);
typedef struct { int val; unsigned tag; } cas_matrix_cell;
#include "../../src/cas/cas_row.inc"

void row_product(void) {
  int x = nondet_int(), y = nondet_int();
  int64_t n = (int64_t)x * y;
  __CPROVER_assume(n >= -INT_MAX && n <= INT_MAX);
  assert(cas_row_product(x, y) == n);
}

void row_sum(void) {
  int first = nondet_int(), second = nondet_int(), old = nondet_int();
  int64_t pair = (int64_t)first + second;
  __CPROVER_assume(pair >= -INT_MAX && pair <= INT_MAX);
  int64_t total = pair + old;
  __CPROVER_assume(total >= -INT_MAX && total <= INT_MAX);
  assert(cas_row_sum(old, first, second) == total);
}

extern uint64_t nondet_u64(void);
extern int64_t nondet_i64(void);
extern unsigned nondet_uint(void);

void wide_guard(void) {
  unsigned n = nondet_uint();
  uint64_t term = nondet_u64();
  typedef unsigned __CPROVER_bitvector[96] u96;
  // Use the two exact limb products. Matrix.wide_guard shows that
  // recombining these 96 bits equals the unbounded n * term.
  uint64_t hi = term >> 32, lo = term & UINT_MAX;
  u96 exact = ((u96)(hi * n) << 32) + lo * n;
  assert(cas_wide_fits(n, term) == (n && exact <= INT64_MAX));
}

void wide_add(void) {
  int x = nondet_int(), y = nondet_int();
  int64_t old = nondet_i64(), product = (int64_t)x * y;
  typedef signed __CPROVER_bitvector[65] i65;
  i65 exact = (i65)old + product;
  __CPROVER_assume(exact >= -INT64_MAX && exact <= INT64_MAX);
  assert(cas_wide_add(old, x, y) == exact);
}
