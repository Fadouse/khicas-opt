// Project the arbitrary selected column, with an arbitrary cell value at
// each row. No other cells can be accessed by the production column loop.
#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
extern unsigned nondet_uint(void);
typedef struct {
  unsigned length, value;
} cas_column_item;
static cas_column_item input[CAS_SCAN_NODES], output[CAS_SCAN_NODES];
static const cas_column_item cas_column_zero = {0, 0};
static unsigned selected, witness;

#define cas_is_row(x) ((x)->length != UINT_MAX)
#define cas_bad_coefficient(x) ((x)->value == UINT_MAX)
static unsigned cas_row_size(const cas_column_item *row) {
  assert(cas_is_row(row));
  return row->length;
}
static cas_column_item cas_row_value(const cas_column_item *row, unsigned j) {
  assert(cas_is_row(row) && j == selected && j < row->length);
  cas_column_item x = {0, row->value};
  return x;
}
#define CORRECT_COLUMN (input[witness].length > 0 && input[witness].length <= width && \
    !cas_bad_coefficient(&output[witness]) && output[witness].value == \
    (selected < input[witness].length ? input[witness].value : 0))
#define CAS_COLUMN_CONTRACT \
  __CPROVER_assigns(i, output) \
  __CPROVER_loop_invariant(i <= count && (i <= witness || CORRECT_COLUMN)) \
  __CPROVER_decreases(count - i)
#include "../../src/cas/simplify_columns.inc"

void full_column(void) {
  unsigned count = nondet_uint(), width = nondet_uint();
  selected = nondet_uint();
  witness = nondet_uint();
  __CPROVER_assume(count <= CAS_SCAN_NODES && width <= CAS_SCAN_NODES);
  __CPROVER_assume(witness < CAS_SCAN_NODES);
  input[witness].length = nondet_uint();
  input[witness].value = nondet_uint();
  int ok = cas_column(input, count, width, selected, output, count);
  if (ok) {
    assert(count && selected < width);
    if (witness < count)
      assert(CORRECT_COLUMN);
  }
}
