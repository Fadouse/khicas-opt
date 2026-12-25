// A watched position in a live row. The two products are opaque scalars
// and the sum is arbitrary. row_arithmetic.c verifies their implementations.
#include <assert.h>
extern int nondet_int(void);
extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);

typedef struct { int val; unsigned tag; } cas_matrix_cell;
static int x, y, a_val, b_val, first_value, second_value, old_value, result;
static unsigned products, writes;
static _Bool paired;

#define CAS_ROW_ARITHMETIC_OBSERVER
static int cas_row_product(int factor, int a) {
  if (products++ == 0) {
    assert(factor == x && a == a_val);
    return first_value;
  }
  assert(products == 2 && paired && factor == y && a == b_val);
  return second_value;
}
static int cas_row_sum(int old, int a, int b) {
  assert(old == old_value && a == first_value && b == (paired ? second_value : 0));
  ++writes;
  return result;
}
#include "../../src/cas/cas_row.inc"

void row_cell(void) {
  cas_matrix_cell out[3], left[3], right[3];
  __CPROVER_havoc_object(out);
  __CPROVER_havoc_object(left);
  __CPROVER_havoc_object(right);
  unsigned j = nondet_uint(), watch = nondet_uint();
  __CPROVER_assume(j < 3 && watch < 3);
  paired = nondet_bool();
  x = nondet_int();
  y = paired ? nondet_int() : 0;
  a_val = left[j].val;
  b_val = right[j].val;
  old_value = out[j].val;
  first_value = nondet_int();
  second_value = nondet_int();
  result = nondet_int();
  cas_matrix_cell saved = out[watch];
  int l = left[watch].val, r = right[watch].val;
  cas_row_cell(out, left, paired ? &right[0] : 0, j, x, y, paired);
  assert(products == (paired ? 2 : 1) && writes == 1);
  assert(out[watch].tag == saved.tag);
  assert(out[watch].val == (watch == j ? result : saved.val));
  assert(left[watch].val == l && right[watch].val == r);
}
