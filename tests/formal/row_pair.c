// The unsigned cursors are indices into distinct, already checked arrays.
// The target word/stride checks are local to this induction.
#include <assert.h>
#include <limits.h>
#include <stdint.h>
typedef unsigned cas_pair_cursor;
extern unsigned nondet_uint(void);
extern int nondet_int(void);
extern _Bool nondet_bool(void);
extern int64_t nondet_i64(void);

#define LIMIT (UINT_MAX / 8u)
#define RIGHT (LIMIT + 1u)
static unsigned count, width, col, calls, lane, reads, row_loads;
static _Bool ctrl_c, interrupted;
static int input, y0, y1;
static int64_t left, right;

static int cas_row_value(unsigned base, unsigned offset) {
  if (base < RIGHT) {
    assert(!lane && offset == 0 && base == calls && base < count);
    assert(reads == calls);
    ++reads;
    return input;
  }
  assert(base == RIGHT + col && offset == lane && lane < 2);
  assert(col + offset < width && calls < count && row_loads == calls + 1);
  return lane ? y1 : y0;
}

static unsigned cas_row_data(unsigned base, unsigned offset) {
  assert(base == calls && !offset && calls < count && !lane && row_loads == calls);
  assert(reads == calls + 1 && ((uint64_t)base + 1) * 8 <= UINT_MAX);
  ++row_loads;
  return RIGHT;
}

static int64_t cas_wide_add(int64_t sum, int x, int y) {
  assert(x == input && calls < count);
  if (!lane) {
    assert(y == y0 && sum == left);
    lane = 1;
    return left = nondet_i64();
  }
  assert(y == y1 && sum == right);
  lane = 0;
  ++calls;
  return right = nondet_i64();
}

static int64_t cas_wide_dot(unsigned coeff, unsigned rows, unsigned n, unsigned j);
#define CAS_PAIR_CONTRACT \
  __CPROVER_assigns(coeff, rows, a, b, calls, lane, reads, row_loads, left, right) \
  __CPROVER_loop_invariant(coeff == calls && rows == calls && calls <= stop && stop <= count && \
                           reads == calls && row_loads == calls && !lane && a == left && b == right) \
  __CPROVER_decreases(stop - calls)
#include "../../src/cas/cas_row_pair.inc"

void wide_pair(void) {
  calls = lane = reads = row_loads = 0;
  left = right = 0;
  count = nondet_uint();
  width = nondet_uint();
  col = nondet_uint();
  __CPROVER_assume(count && count <= LIMIT && width >= 2 && width <= LIMIT && col < width - 1);
  ctrl_c = nondet_bool();
  interrupted = nondet_bool();
  input = nondet_int();
  y0 = nondet_int();
  y1 = nondet_int();
  int64_t saved = nondet_i64(), other = saved;
  int64_t result = cas_wide_pair(0, 0, count, col, &other);
  if (ctrl_c || interrupted)
    assert(calls == (count >> 1) && result == INT64_MIN && other == saved);
  else
    assert(calls == count && result == left && other == right);
  assert(!lane && reads == calls && row_loads == calls);
}
