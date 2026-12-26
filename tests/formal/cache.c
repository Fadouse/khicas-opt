// Compile the same pool records and allocation adapters as kgen.cc. The
// model heap exposes the complete prefix copied during any migration.
#include "../../src/cas/cas_bounds.h"
#include "../../src/cas/cas_pools.inc"
#include <assert.h>
#include <stddef.h>
#include <string.h>

extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);
static unsigned char heap[160];
static unsigned requested, released, reallocated;
static _Bool fail, room16, room20, room32, room48, room160;
static void * copy_dst;
static const void * copy_src;
static size_t copied;
static unsigned * source_word, source_bit;

static void * record_copy(void * dst, const void * src, size_t size) {
  assert(!copied && dst && src && dst != src);
  assert(size == 16 || size == 32 || size == 48 || size == 160);
  assert(__CPROVER_r_ok(src, size) && __CPROVER_w_ok(dst, size));
  assert(source_word && (*source_word & source_bit));
  copy_src = src;
  copy_dst = dst;
  copied = size;
  return dst;
}
static void * mock_alloc(size_t size) {
  assert(size && !requested);
  requested = size;
  return fail ? NULL : heap;
}
static void mock_release(void * p) {
  assert(p == heap);
  ++released;
}
static void * mock_realloc(void * p, size_t size) {
  assert(p == heap);
  ++reallocated;
  return mock_alloc(size);
}
#define malloc mock_alloc
#define realloc mock_realloc
#define free mock_release
#define memcpy record_copy
#include "../../src/cas/cas_buffers.inc"
#include "../../src/cas/cas_owners.inc"
#undef memcpy
#undef free
#undef realloc
#undef malloc

// The general bitmap proof covers arbitrary first-free indices. Here
// each destination independently has a free slot zero or is exhausted.
#define CONFIGURE(pool, room) do { \
  (room) = nondet_bool(); \
  cas_maps.pool.first = (room) ? 0 : CAS_GROUPS(pool); \
  if (!(room)) memset(cas_maps.pool.used, 0xff, sizeof(cas_maps.pool.used)); \
} while (0)

static void prepare(void) {
  CONFIGURE(pool16, room16);
  CONFIGURE(pool20, room20);
  CONFIGURE(pool32, room32);
  CONFIGURE(pool48, room48);
  CONFIGURE(pool160, room160);
  fail = nondet_bool();
}

static void * destination(unsigned n, int header) {
  if (!n)
    return NULL;
  if (header && n > 16 && n <= 20)
    return room20 ? &cas_cells.pool20[0][0] : &heap[0];
  if (n <= 16 && room16)
    return cas_cells.pool16[0];
  if (n <= 32 && room32)
    return cas_cells.pool32[0];
  if (n <= 48 && room48)
    return cas_cells.pool48[0];
  if (n > 48 && n <= 160 && room160)
    return cas_cells.pool160[0];
  return heap;
}

#define MATCH(pool, room, p) \
  (cas_maps.pool.used[0] == ((room) ? (unsigned)((p) == cas_cells.pool[0]) : UINT_MAX))
static int bitmap_matches(void * p) {
  return MATCH(pool16, room16, p) && MATCH(pool20, room20, p) && MATCH(pool32, room32, p) &&
         MATCH(pool48, room48, p) && MATCH(pool160, room160, p);
}

static int acquire_test(int header) {
  prepare();
  unsigned n = nondet_uint();
  void * want = destination(n, header);
  void * p = header ? cas_owner_alloc(n) : cas_buffer_resize(NULL, n);
  int ok = p == (want == heap && fail ? NULL : want) && !reallocated && !released &&
           requested == (want == heap ? n : 0) && bitmap_matches(p);
  if (header)
    cas_owner_free(p);
  else
    cas_buffer_free(p);
  return ok && !copied && released == (p == heap) && bitmap_matches(NULL);
}

void acquire(void) { assert(acquire_test(0)); }
void owner(void) { assert(acquire_test(1)); }

// Select a live source anywhere in a saturated pool, so release must
// restore its cursor. Never allow another allocation to choose this
// same pool. In-place resizes leave the old bit set. Growth can fail.
#ifdef SOURCE
void MIGRATION(void) {
  prepare();
  unsigned cap = CAS_STRIDE(SOURCE);
  unsigned slot = nondet_uint(), n = nondet_uint();
  __CPROVER_assume(slot < 32 * CAS_GROUPS(SOURCE));
  memset(cas_maps.SOURCE.used, 0xff, sizeof(cas_maps.SOURCE.used));
  cas_maps.SOURCE.first = CAS_GROUPS(SOURCE);
  source_word = &cas_maps.SOURCE.used[slot / 32];
  source_bit = 1u << (slot % 32);
  void * p = cas_cells.SOURCE[slot];
  void * target = n > cap ? destination(n, 0) : NULL;
  void * out = cas_number_resize(NULL, p, n);
  int to_heap = target == heap;
  int moved = n > cap && (!to_heap || !fail);
  assert(!released && !reallocated);
  assert(requested == (to_heap ? n : 0));
  assert(out == (!n ? NULL : n <= cap ? p : moved ? target : NULL));
  if (moved)
    assert(copy_src == p && copy_dst == out && copied == cap);
  else
    assert(!copied);
  if (!n || moved) {
    assert(cas_maps.SOURCE.first == slot / 32);
    assert(*source_word == (UINT_MAX ^ source_bit));
  } else {
    assert(cas_maps.SOURCE.first == CAS_GROUPS(SOURCE));
    assert(*source_word == UINT_MAX);
  }
  if (moved && !to_heap) {
    cas_buffer_free(out);
    assert(!released && *source_word == (UINT_MAX ^ source_bit));
  }
}
#endif

void delegated(void) {
  unsigned size = nondet_uint();
  fail = nondet_bool();
  void * out = cas_number_resize(NULL, heap, size);
  assert(requested == size && reallocated == (size != 0));
  assert(released == (size == 0) && !copied);
  assert(out == (size && !fail ? heap : NULL));
  assert(!cas_maps.pool16.used[0] && !cas_maps.pool20.used[0] && !cas_maps.pool32.used[0] &&
         !cas_maps.pool48.used[0] && !cas_maps.pool160.used[0]);
}

// Verify the constant-stride addressing used by CAS_TAKE at every index.
#ifdef SELECTED
void slot_address(void) {
  unsigned slot = nondet_uint();
  __CPROVER_assume(slot < 32 * CAS_GROUPS(SELECTED));
  unsigned stride = CAS_STRIDE(SELECTED);
  void * p = NULL;
  assert(cas_slot_address(&cas_cells.SELECTED, stride, (int)slot, &p));
  assert(p == cas_cells.SELECTED[slot] && CAS_CONTAINS(SELECTED, p));
  assert(CAS_OFFSET(SELECTED, p) == slot * stride);
  assert(CAS_OFFSET(SELECTED, p) + stride <= sizeof(cas_cells.SELECTED));
  assert(!cas_slot_address(&cas_cells.SELECTED, stride, -1, &p));
  assert(p == cas_cells.SELECTED[slot]);
}
#endif
