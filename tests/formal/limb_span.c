// The operation at a single index is verified separately. Observe the
// destination, source, factor and incoming carry at every loop step.
#include <assert.h>
#include <limits.h>
#include <stdint.h>

typedef uint32_t limb_t;
typedef uint64_t dlimb_t;
#define LIMB_BITS 32
extern unsigned nondet_uint(void);

#define MP_LIMB_OBSERVER
static limb_t src, dst, length, multiplier, calls, previous;

static limb_t mp_add_limb(limb_t * out, const limb_t * in, limb_t i, limb_t b, limb_t carry) {
  assert(out == &dst && in == &src && b == multiplier);
  assert(i == calls && i < length && carry == previous);
  assert(((uint64_t)i + 1) * sizeof(limb_t) <= UINT_MAX);
  ++calls;
  return previous = nondet_uint();
}
#define MP_LIMB_PREFIX_CONTRACT \
  __CPROVER_assigns(i, calls, carry, previous) \
  __CPROVER_loop_invariant(i == calls && i <= (n & 3u) && carry == previous) \
  __CPROVER_decreases((n & 3u) - i)
#define MP_LIMB_BLOCK_CONTRACT \
  __CPROVER_assigns(i, calls, carry, previous) \
  __CPROVER_loop_invariant(i == calls && i <= n && (i & 3u) == (n & 3u) && carry == previous) \
  __CPROVER_decreases(n - i)
#include "../../src/runtime/libbf_limb.inc"

void limb_span(void) {
  length = nondet_uint();
  __CPROVER_assume(length <= UINT_MAX / sizeof(limb_t));
  multiplier = nondet_uint();
  calls = previous = 0;
  limb_t high = mp_add_mul1(&dst, &src, length, multiplier);
  assert(calls == length && high == previous);
}
