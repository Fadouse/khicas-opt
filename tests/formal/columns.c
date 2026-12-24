#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);
enum { ROWS = 4, COLS = 4 };

typedef struct row row;
typedef struct {
  unsigned value;
  _Bool is_row, error;
  row *payload;
} cas_column_item;
struct row {
  unsigned size;
  cas_column_item cells[COLS];
};
#define cas_is_row(x) ((x)->is_row)
#define cas_row_size(x) ((x)->payload->size)
#define cas_row_value(x,i) ((x)->payload->cells[i])
#define cas_bad_coefficient(x) ((x)->error)
static const cas_column_item cas_column_zero = {0, 0, 0, 0};
#include "../../src/cas/simplify_columns.inc"

void column_read(void) {
  cas_column_item rows[ROWS], dst[ROWS];
  row actual[ROWS];
  unsigned n = nondet_uint(), width = nondet_uint(), j = nondet_uint();
  __CPROVER_assume(n <= ROWS && width <= COLS);
  int valid = n && j < width;
  for (unsigned i = 0; i < ROWS; ++i) {
    rows[i].is_row = nondet_bool();
    rows[i].payload = rows[i].is_row ? &actual[i] : 0;
    actual[i].size = nondet_uint();
    assert(cas_exact_width(&rows[i], width) ==
           (rows[i].is_row && actual[i].size == width));
    for (unsigned k = 0; k < COLS; ++k) {
      actual[i].cells[k].value = nondet_uint();
      actual[i].cells[k].error = nondet_bool();
      actual[i].cells[k].is_row = 0;
      actual[i].cells[k].payload = 0;
    }
    if (i < n && (!rows[i].is_row || !actual[i].size || actual[i].size > width ||
                  (j < width && j < actual[i].size && actual[i].cells[j].error)))
      valid = 0;
  }
  int ok = cas_column(rows, n, width, j, dst, n);
  assert(ok == valid);
  if (ok)
    for (unsigned i = 0; i < n; ++i) {
      assert(!dst[i].error);
      assert(dst[i].value == (j < actual[i].size ? actual[i].cells[j].value : 0));
    }
  unsigned capacity = nondet_uint();
  if (capacity != n)
    assert(!cas_column(0, n, width, j, 0, capacity));
}
