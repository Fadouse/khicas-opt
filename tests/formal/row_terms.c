// Projection on an arbitrary coefficient. Other coefficients may even
// change between reads, making the proof stronger than read-only inputs.
#include <limits.h>
#include <stdint.h>
#include <assert.h>
extern int nondet_int(void);
extern unsigned nondet_uint(void);
typedef struct { int val; unsigned tag; } cas_matrix_cell;

static cas_matrix_cell output, coefficients, rows_base, watched_row, other_row;
static unsigned count, watch, width, seen, charged;
static int watched_value;

static int cas_row_value(const cas_matrix_cell * coeff, unsigned k) {
  assert(coeff == &coefficients && k < count);
  return k == watch ? watched_value : nondet_int();
}
static const cas_matrix_cell * cas_row_data(const cas_matrix_cell * rows, unsigned k) {
  assert(rows == &rows_base && k < count);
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

#define CAS_TERMS_CONTRACT \
  __CPROVER_assigns(k, seen, charged) \
  __CPROVER_loop_invariant(k <= n && charged <= k && \
                           seen == (watch < k && watched_value != 0)) \
  __CPROVER_decreases(n - k)
#include "../../src/cas/cas_row_terms.inc"

void full_terms(void) {
  count = nondet_uint();
  width = nondet_uint();
  watch = nondet_uint();
  watched_value = nondet_int();
  __CPROVER_assume(watch < count && count <= UINT_MAX / sizeof(cas_matrix_cell));
  __CPROVER_assume(width && width <= UINT_MAX / sizeof(cas_matrix_cell));
  seen = charged = 0;
  cas_matrix_row(&output, &coefficients, &rows_base, count, width);
  assert(seen == (watched_value != 0) && charged <= count);
}
