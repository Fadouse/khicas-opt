#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
#include <stdbool.h>
extern unsigned nondet_uint(void);
enum { _DOUBLE_ = 1 };

// The first seven bytes are opaque to the dispatch, including the
// subtype and every payload bit of the packed double.
typedef struct { unsigned char payload[7], type; } gen;
static gen row[CAS_SCAN_NODES];
static unsigned watch;
#define CAS_PLAIN_CONTRACT \
  __CPROVER_assigns(i) \
  __CPROVER_loop_invariant(i <= n && (watch >= i || cells[watch].type <= 1)) \
  __CPROVER_decreases(n - i)
#include "../../src/cas/cas_plain.inc"

void plain_row(void) {
  unsigned n = nondet_uint();
  watch = nondet_uint();
  __CPROVER_havoc_object(row);
  __CPROVER_assume(watch < CAS_SCAN_NODES && (!n || watch < n));
  if (cas_plain_row(row, n)) {
    assert(n && n <= CAS_SCAN_NODES);
    assert(row[watch].type == 0 || row[watch].type == 1);
    assert(!cas_counted(row[watch].type));
  }
}
