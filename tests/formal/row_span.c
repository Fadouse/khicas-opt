// Check the production prefix and four-column loop at all target widths.
// Each call is observed before touching the cells. row_cell.c checks the
// actual field accesses and signed arithmetic of that call separately.
#include <limits.h>
#include <stdint.h>
#include <assert.h>
extern unsigned nondet_uint(void);
extern int nondet_int(void);
extern _Bool nondet_bool(void);
typedef struct { int val; unsigned tag; } cas_matrix_cell;

static cas_matrix_cell out, left, right;
static unsigned width, calls;
static int first, second, paired;

#define CAS_ROW_OBSERVER
static void cas_row_cell(cas_matrix_cell * dst, const cas_matrix_cell * a,
                         const cas_matrix_cell * b, unsigned j, int x, int y, int two) {
  assert(dst == &out && a == &left && b == (paired ? &right : 0));
  assert(x == first && y == second && two == paired);
  assert(j == calls && j < width);
  assert(((uint64_t)j + 1) * sizeof(cas_matrix_cell) <= UINT_MAX);
  ++calls;
}

#define CAS_ROW_PREFIX_CONTRACT \
  __CPROVER_assigns(j, calls) \
  __CPROVER_loop_invariant(j == calls && j <= stop && stop <= cols) \
  __CPROVER_decreases(stop - j)
#define CAS_ROW_BLOCK_CONTRACT \
  __CPROVER_assigns(j, calls) \
  __CPROVER_loop_invariant(j == calls && j <= cols && (j & 3u) == stop) \
  __CPROVER_decreases(cols - j)
#include "../../src/cas/cas_row.inc"

void full_row(void) {
  width = nondet_uint();
  __CPROVER_assume(width <= UINT_MAX / sizeof(cas_matrix_cell));
  first = nondet_int();
  paired = nondet_bool();
  second = paired ? nondet_int() : 0;
  calls = 0;
  cas_add_row(&out, &left, paired ? &right : 0, width, first, second, paired);
  assert(calls == width);
}
