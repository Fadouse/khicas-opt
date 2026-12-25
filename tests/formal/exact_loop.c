// Inductive safety and progress for the actual machine reducer. The
// decreasing second operand is also the recursion argument in Exact.lean.
#define CAS_EUCLID_CONTRACT \
  __CPROVER_assigns(x, y) \
  __CPROVER_loop_invariant(0 < x && x <= INT_MAX && y <= x && y <= denominator && \
                           (y != 0 || x <= denominator)) \
  __CPROVER_decreases(y)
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
