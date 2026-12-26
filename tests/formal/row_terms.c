// Track the exact sequence of coefficient reads and the contribution of
// any watched index. A zero product takes the empty traversal.
#include <limits.h>
#include <stdint.h>
#include <assert.h>
extern int nondet_int(void);
extern unsigned nondet_uint(void);
typedef struct { int val; unsigned tag; } cas_matrix_cell;

static cas_matrix_cell output, coefficients, rows_base, watched_row, other_row;
static unsigned count, watch, width, seen, charged, reads;
static int watched_value;
static unsigned column, calls;
static int input, factor;
static _Bool wide;
static int64_t prior;
extern int64_t nondet_i64(void);

static int cas_row_value(const cas_matrix_cell * coeff, unsigned k) {
  if (wide) {
    if (coeff == &coefficients) {
      assert(k == calls && k < count);
      return input;
    }
    assert(coeff == (calls == watch ? &watched_row : &other_row));
    assert(k == column && k < width);
    return factor;
  }
  assert(coeff == &coefficients && k == reads && k < count);
  ++reads;
  return k == watch ? watched_value : nondet_int();
}
static const cas_matrix_cell * cas_row_data(const cas_matrix_cell * rows, unsigned k) {
  assert(rows == &rows_base && k < count);
  if (wide)
    assert(k == calls);
  return k == watch ? &watched_row : &other_row;
}
static void cas_add_row(cas_matrix_cell * dst, const cas_matrix_cell * a,
                        const cas_matrix_cell * b, unsigned cols, int x, int y, int two) {
  assert(dst == &output && cols == width);
  assert(a && x && (two ? (b && y) : (!b && !y)));
  charged += two ? 2u : 1u;
  if (a == &watched_row) {
    assert(!seen && x == watched_value);
    ++seen;
  }
  if (two && b == &watched_row) {
    assert(!seen && y == watched_value);
    ++seen;
  }
}

static int64_t cas_wide_add(int64_t sum, int x, int y) {
  assert(calls < count && sum == prior && x == input && y == factor);
  ++calls;
  return prior = nondet_i64();
}
#define CAS_WIDE_CONTRACT \
  __CPROVER_assigns(k, calls, sum, prior) \
  __CPROVER_loop_invariant(k == calls && k <= n && sum == prior) \
  __CPROVER_decreases(n - k)
#define CAS_TERMS_CONTRACT \
  __CPROVER_assigns(k, seen, charged, reads) \
  __CPROVER_loop_invariant(k == reads && k <= n && charged <= k && \
                           seen == (watch < k && watched_value != 0)) \
  __CPROVER_decreases(n - k)
#include "../../src/cas/cas_row_terms.inc"

void full_terms(void) {
  count = nondet_uint();
  width = nondet_uint();
  watch = nondet_uint();
  watched_value = nondet_int();
  __CPROVER_assume((!count || watch < count) && count <= UINT_MAX / sizeof(cas_matrix_cell));
  __CPROVER_assume(width && width <= UINT_MAX / sizeof(cas_matrix_cell));
  wide = 0;
  reads = seen = charged = 0;
  cas_matrix_row(&output, &coefficients, &rows_base, count, width);
  assert(reads == count && seen == (count && watched_value != 0) && charged <= count);
}

void wide_terms(void) {
  count = nondet_uint();
  width = nondet_uint();
  column = nondet_uint();
  watch = nondet_uint();
  input = nondet_int();
  factor = nondet_int();
  __CPROVER_assume(watch < count && count <= UINT_MAX / sizeof(cas_matrix_cell));
  __CPROVER_assume(column < width && width <= UINT_MAX / sizeof(cas_matrix_cell));
  wide = 1;
  calls = 0;
  prior = 0;
  int64_t result = cas_wide_dot(&coefficients, &rows_base, count, column);
  assert(calls == count && result == prior);
}
