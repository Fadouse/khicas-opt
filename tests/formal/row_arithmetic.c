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
