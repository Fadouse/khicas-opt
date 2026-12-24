// Model allocator results independently, including fragmentation with
// ample total space. No constructor may observe a failed allocation.
#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);
typedef uint64_t cas_scratch_item;
typedef struct {
  unsigned size;
  cas_scratch_item *cells;
} cas_scratch_owner;
static cas_scratch_item storage[CAS_SCAN_NODES];
static cas_scratch_owner header;
static unsigned requested, constructed, witness, address;
#define cas_storage_address(ptr) address
static _Bool fail_data, fail_header, allocated, owned, freed;

static void *cas_buffer_resize(void *p, unsigned bytes) {
  assert(!p && !allocated && !owned && !freed);
  assert(bytes && bytes == (uint64_t)requested * 8 && bytes <= 16384);
  allocated = !fail_data;
  return allocated ? &storage[0] : 0;
}

static cas_scratch_owner *cas_empty_owner(void) {
  assert(allocated && !freed && !owned && constructed == 0);
  return fail_header ? 0 : &header;
}

static void cas_buffer_free(void *p) {
  assert(p == &storage[0] && allocated && !freed && !owned && !constructed);
  freed = 1;
}

static void cas_construct_cell(cas_scratch_item *cell) {
  assert(allocated && !fail_header && !freed && !owned);
  assert(constructed < requested && cell == &storage[constructed]);
  *cell = 0;
  ++constructed;
}

static void cas_adopt_cells(cas_scratch_owner *owner, cas_scratch_item *cells, unsigned n) {
  assert(owner == &header && cells == &storage[0]);
  assert(allocated && !fail_header && !freed && !owned);
  assert(constructed == n && n == requested && storage[witness] == 0);
  owner->size = n;
  owner->cells = cells;
  owned = 1;
}
#define CAS_STORAGE_CONTRACT \
  __CPROVER_assigns(i, constructed, storage) \
  __CPROVER_loop_invariant(i == constructed && i <= n && \
                           (witness >= i || storage[witness] == 0)) \
  __CPROVER_decreases(n - i)
#include "../../src/cas/simplify_storage.inc"

void full_storage(void) {
  requested = nondet_uint();
  witness = nondet_uint();
  address = nondet_uint();
  fail_data = nondet_bool();
  fail_header = nondet_bool();
  allocated = owned = freed = 0;
  constructed = 0;
  int valid = requested && requested <= CAS_SCAN_NODES;
  __CPROVER_assume(!valid || witness < requested);
  cas_scratch_owner *result = try_simplify_vector(requested);
  assert(allocated == (valid && !fail_data));
  int usable = valid && cas_scratch_span(address, requested * 8);
  assert(freed == (allocated && (!usable || fail_header)));
  assert(owned == (allocated && usable && !fail_header));
  assert((result != 0) == owned);
  if (result)
    assert(result == &header && result->size == requested && result->cells == &storage[0]);
  else
    assert(constructed == 0 && (!allocated || freed));
}
