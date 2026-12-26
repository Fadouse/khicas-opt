// Both odd components fit after restoring the common power of two.
// The smaller component never increases. The sum strictly decreases.
#define CAS_ODD_CONTRACT \
  __CPROVER_assigns(x, y) \
  __CPROVER_loop_invariant((x & 1) && (y & 1) && shift < 31 && \
      x <= (INT_MAX >> shift) && y <= (INT_MAX >> shift) && \
      (x <= (denominator >> shift) || y <= (denominator >> shift))) \
  __CPROVER_decreases(x + y)
#include "../../src/cas/cas_exact.h"
#include <assert.h>
extern int nondet_int(void);

void full_reduce(void) {
  cas_ratio a = {nondet_int(), nondet_int()};
  __CPROVER_assume(a.num != INT_MIN && a.den != INT_MIN && a.den != 0);
  cas_ratio out = cas_reduce(a);
  assert(out.den > 0 && (unsigned)out.den <= cas_magnitude(a.den));
  assert(out.num != INT_MIN);
  assert(cas_magnitude(out.num) <= cas_magnitude(a.num));
  assert(!out.num || ((out.num < 0) == ((a.num < 0) != (a.den < 0))));
}
