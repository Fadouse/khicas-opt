// The production selector handles a single leading column when needed.
// Every subsequent odd remainder consumes the immediately preceding second sum.
#include <assert.h>
#include <stdint.h>
#include <limits.h>
typedef unsigned cas_pair_cursor;
extern unsigned nondet_uint(void);
extern int64_t nondet_i64(void);
static unsigned count, width, column, produced;
static int64_t now, next;
static int64_t cas_wide_dot(unsigned a, unsigned b, unsigned n, unsigned j) {
  assert(!a && !b && n == count && !j && j == column && j < width && produced == j);
  ++produced;
  return now;
}
static int64_t cas_wide_pair(unsigned a, unsigned b, unsigned n, unsigned j, int64_t * other) {
  assert(!a && !b && n == count && j == column && j + 1 < width && produced == j);
  produced += 2;
  *other = next;
  return now;
}
#define CAS_PAIR_OBSERVER
#include "../../src/cas/cas_row_pair.inc"
void wide_columns(void) {
  count = nondet_uint();
  width = nondet_uint();
  __CPROVER_assume(count && count <= UINT_MAX / 8 && width && width <= UINT_MAX / 8);
  int64_t other = 0;
  now = nondet_i64();
  produced = 0;
  for (column = 0; column < width; ++column)
    __CPROVER_assigns(column, produced, now, next, other)
    __CPROVER_loop_invariant(column <= width && produced <= width &&
      (column && ((width - column) & 1u) ? (produced == column + 1 && other == now) : produced == column))
    __CPROVER_decreases(width - column)
    {
      next = nondet_i64();
      int64_t value = cas_wide_select(0, 0, count, column, width, &other);
      assert(value == now);
      now = next;
    }
  assert(produced == width);
}
