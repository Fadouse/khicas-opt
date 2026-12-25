// Check the production reference transition up to the delete boundary.
#include <assert.h>
extern "C" unsigned char __CPROVER_memory[];
extern int nondet_int();
extern bool nondet_bool();

struct ref_index_t {
  int ref_count;
  int id;
};
#include "../../src/cas/cas_index_assign.inc"

void index_owner() {
  int left = nondet_int(), right = nondet_int();
  __CPROVER_assume(left >= 1 && left <= (1 << 29));
  __CPROVER_assume(right >= 1 && right <= (1 << 29));
  bool same = nondet_bool();
  ref_index_t a, b;
  ref_index_t * old = &a;
  ref_index_t * other = &b;
  old->ref_count = left;
  old->id = 1;
  other->ref_count = right;
  other->id = 2;
  ref_index_t * dst = old;
  ref_index_t * src = same ? old : other;
  ref_index_t * retired = cas_index_assign(dst, src);
  assert(dst == src && dst->id == (same ? 1 : 2));
  assert(other->ref_count == right + (same ? 0 : 1));
  assert(retired == (!same && left == 1 ? old : 0));
  assert(retired != dst && (!retired || !retired->ref_count));
  assert(old->ref_count == left - (same ? 0 : 1));
}
