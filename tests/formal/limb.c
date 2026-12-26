// Check the portable multiply-add and the adjacent word, including equal pointers.
#include <assert.h>
#include <limits.h>
#include <stdint.h>

typedef uint32_t limb_t;
typedef uint64_t dlimb_t;
#define LIMB_BITS 32
extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);

#include "../../src/runtime/libbf_limb.inc"

void limb_step(void) {
  limb_t in[2], out[2];
  __CPROVER_havoc_object(in);
  __CPROVER_havoc_object(out);
  unsigned j = nondet_uint();
  __CPROVER_assume(j < 2);
  limb_t * source = nondet_bool() ? in : out;
  limb_t saved = in[j], neighbour = out[1-j];
  limb_t factor = nondet_uint(), carry = nondet_uint();
  uint64_t product = (uint64_t)source[j] * factor;
  uint64_t expected = product + carry + out[j];
  limb_t high = mp_add_limb(out, source, j, factor, carry);
  assert(((uint64_t)high << 32 | out[j]) == expected);
  assert(in[j] == saved && out[1-j] == neighbour);
}
