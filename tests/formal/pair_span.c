// Induct over the actual in-place loops. An arbitrary pair is tracked
// through each swap; the order proof is independent, in Simplify.lean.
#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);
extern uint64_t nondet_cell(void);
typedef uint64_t cas_pair_item;
static cas_pair_item key_array[CAS_SCAN_NODES], value_array[CAS_SCAN_NODES];
static cas_pair_item supplied_array[CAS_SCAN_NODES];
static unsigned observed;
static cas_pair_item original_key, original_value;
static _Bool stopped;

#define cas_pair_less(a,b) ((a) < (b))
#define cas_pair_equal(a,b) ((a) == (b))
#define cas_pair_stop() (stopped = nondet_bool())
static void exchange(cas_pair_item *a, cas_pair_item *b) {
  if (a == &key_array[observed])
    ++observed;
  else if (b == &key_array[observed])
    --observed;
  cas_pair_item tmp = *a;
  *a = *b;
  *b = tmp;
}
#define cas_pair_swap(a,b) exchange(&(a), &(b))
#define ALIGNED (value_array[observed] == \
    (observed < supplied ? supplied_array[observed] : key_array[observed]))
#define TRACKED (observed < count && key_array[observed] == original_key && \
                 value_array[observed] == original_value)
#define CAS_FILL_CONTRACT \
  __CPROVER_assigns(j, value_array) \
  __CPROVER_loop_invariant(j <= n && (j <= observed || ALIGNED)) \
  __CPROVER_decreases(n - j)
#define CAS_SORT_CONTRACT \
  __CPROVER_assigns(n, observed, stopped, key_array, value_array) \
  __CPROVER_loop_invariant(1 <= n && n <= count && !stopped && TRACKED) \
  __CPROVER_decreases(n)
#define CAS_INSERT_CONTRACT \
  __CPROVER_assigns(j, observed, key_array, value_array) \
  __CPROVER_loop_invariant(j < count && TRACKED) \
  __CPROVER_decreases(count - j)
#define CAS_SEARCH_CONTRACT \
  __CPROVER_assigns(range) \
  __CPROVER_loop_invariant(range.lo <= range.hi && range.hi <= n) \
  __CPROVER_decreases(range.hi - range.lo)
#define CAS_TIES_CONTRACT \
  __CPROVER_assigns(j) \
  __CPROVER_loop_invariant(range.lo <= j && j <= n) \
  __CPROVER_decreases(n - j)
#include "../../src/cas/simplify_pairs.inc"

void full_align(void) {
  unsigned n = nondet_uint(), supplied = nondet_uint();
  __CPROVER_assume(n <= CAS_SCAN_NODES && supplied <= CAS_SCAN_NODES);
  observed = nondet_uint();
  __CPROVER_assume(observed < CAS_SCAN_NODES);
  key_array[observed] = nondet_cell();
  supplied_array[observed] = nondet_cell();
  cas_fill_values(key_array, n, supplied_array, supplied, value_array);
  if (observed < n)
    assert(ALIGNED);
}

void full_order(void) {
  unsigned count = nondet_uint();
  observed = nondet_uint();
  __CPROVER_assume(observed < count && count <= CAS_SCAN_NODES);
  original_key = key_array[observed] = nondet_cell();
  original_value = value_array[observed] = nondet_cell();
  stopped = 0;
  int ok = cas_order_pairs(key_array, count, value_array, count);
  assert(ok == !stopped);
  assert(TRACKED);
}

void full_find(void) {
  unsigned n = nondet_uint();
  __CPROVER_assume(n <= CAS_SCAN_NODES);
  uint64_t key = nondet_cell();
  int pos = cas_find_pair(key_array, n, &key);
  assert(!pos || (pos > 0 && (unsigned)pos <= n && key_array[pos - 1] == key));
}
