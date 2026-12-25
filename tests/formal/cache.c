// Real CG50 slot and callback code. The model heap exposes the entire
// prefix copied by any migration. Allocation can fail independently of
// pool availability. Callers pass owned allocations or a null pointer.
#include "../../src/cas/cas_bounds.h"
#include <assert.h>
#include <stddef.h>
#include <string.h>

extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);
enum { ALLOC24 = 32 * 32, ALLOC48 = 16 * 32 };
typedef struct { unsigned char data[24]; } header;
typedef struct { unsigned char data[48]; } payload;
static header tab24[ALLOC24];
static payload tab48[ALLOC48];
static unsigned char heap[160];
static unsigned freeslot24[32], first_free24, freeslot48[16], first_free48;
static unsigned requested, released, reallocated;
static _Bool fail;
static void * copy_dst;
static const void * copy_src;
static size_t copied;
static unsigned mask_at_copy;
static unsigned medium_mask(void);

// Record the exact arguments and ownership at the time of the call.
// buffers.c checks the linked memcpy implementation at both capacities.
static void * record_copy(void * dst, const void * src, size_t size) {
  assert(!copied && size && dst && src && dst != src);
  assert(__CPROVER_r_ok(src, size) && __CPROVER_w_ok(dst, size));
  if (size == 48)
    assert(first_free48 == 16);
  else
    assert(size == 160);
  copy_src = src;
  copy_dst = dst;
  copied = size;
  mask_at_copy = medium_mask();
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

static unsigned medium_mask(void) {
  return freeslot160;
}

// From a live small slot to every target size. The medium tier may be
// exhausted. A successful migration must copy the entire physical slot.
void migrate(void) {
  unsigned slot = nondet_uint(), size = nondet_uint();
  unsigned dst = nondet_uint();
  __CPROVER_assume(slot < ALLOC48 && dst <= 32);
  first_free48 = 16;
  unsigned mask = dst < 32 ? 1u << dst : 0;
  freeslot160 = mask;
  fail = nondet_bool();
  payload * p = &tab48[slot];
  assert(cas_in_buffer_pool(p) && !cas_in_medium_pool(p));
  void * out = cas_buffer_resize(p, size);
  assert(!released && !reallocated);
  int moved = size > 48 && size <= 160 && mask;
  assert(freeslot160 == (moved ? 0 : mask));
  if (!size)
    assert(!out && !requested);
  else if (size <= 48)
    assert(out == p && !requested);
  else if (moved) {
    assert(out == tab160 + dst && !requested);
    assert(mask_at_copy == 0);
  } else {
    assert(requested == size);
    if (fail)
      assert(!out);
    else
      assert(out == heap);
  }
  if (size > 48 && out)
    assert(copy_src == p && copy_dst == out && copied == 48);
  else
    assert(!copied);
  if (!size || (size > 48 && (moved || !fail))) {
    assert(first_free48 == slot / 32);
    assert(freeslot48[slot / 32] == (1u << (slot % 32)));
  } else {
    assert(first_free48 == 16 && !freeslot48[slot / 32]);
  }
}

// Via the libbf adapter, including shrink, zero-size free and failed
// migration to the heap. Other live blocks and free bits are untouched.
void medium_migrate(void) {
  unsigned slot = nondet_uint(), size = nondet_uint();
  __CPROVER_assume(slot < 32);
  unsigned bit = 1u << slot;
  unsigned mask = nondet_uint() & ~bit;
  freeslot160 = mask;
  fail = nondet_bool();
  unsigned char * p = (unsigned char *)(tab160 + slot);
  assert(cas_in_medium_pool(p) && !cas_in_buffer_pool(p));
  void * out = cas_number_resize(NULL, p, size);
  assert(!released && !reallocated);
  if (!size)
    assert(!out && !requested);
  else if (size <= 160)
    assert(out == p && !requested);
  else {
    assert(requested == size);
    if (fail)
      assert(!out);
    else
      assert(out == heap);
  }
  if (size > 160 && out) {
    assert(copy_src == p && copy_dst == out && copied == 160);
    assert(mask_at_copy == mask);
  } else
    assert(!copied);
  int freed = !size || (size > 160 && !fail);
  assert(freeslot160 == (freed ? mask | bit : mask));
}

void acquire(void) {
  unsigned slot = nondet_uint(), size = nondet_uint(), med = nondet_uint();
  __CPROVER_assume(slot <= ALLOC48 && med <= 32);
  fail = nondet_bool();
  first_free48 = slot / 32;
  if (slot < ALLOC48)
    freeslot48[slot / 32] = 1u << (slot % 32);
  unsigned mask = med < 32 ? 1u << med : 0;
  freeslot160 = mask;
  void * p = cas_buffer_resize(NULL, size);
  if (!size)
    assert(p == NULL && !requested);
  else if (size <= 48 && slot < ALLOC48) {
    assert(p == tab48 + slot && !requested);
    assert(freeslot48[slot / 32] == 0 && freeslot160 == mask);
  } else if (size > 48 && size <= 160 && mask) {
    assert(p == tab160 + med && !requested && !freeslot160);
  } else {
    assert(requested == size && p == (fail ? NULL : heap));
  }
  assert(!reallocated && !released);
  cas_buffer_free(p);
  assert(released == (p == heap));
  if (slot < ALLOC48)
    assert(freeslot48[slot / 32] == (1u << (slot % 32)));
  assert(freeslot160 == mask);
}

void owner(void) {
  unsigned small = nondet_uint(), large = nondet_uint(), size = nondet_uint();
  __CPROVER_assume(small <= ALLOC24 && large <= ALLOC48 && size <= 48);
  fail = nondet_bool();
  first_free24 = small / 32;
  first_free48 = large / 32;
  if (small < ALLOC24)
    freeslot24[small / 32] = 1u << (small % 32);
  if (large < ALLOC48)
    freeslot48[large / 32] = 1u << (large % 32);
  void * p = cas_owner_alloc(size);
  if (!size)
    assert(!p && !requested);
  else if (size <= 24 && small < ALLOC24) {
    assert(p == tab24 + small && !requested);
    assert(!freeslot24[small / 32]);
  } else if (size > 24 && large < ALLOC48) {
    assert(p == tab48 + large && !requested);
    assert(!freeslot48[large / 32]);
  } else {
    assert(requested == size && p == (fail ? NULL : heap));
  }
  assert(!released && !reallocated);
  cas_owner_free(p);
  assert(released == (p == heap));
  if (small < ALLOC24)
    assert(freeslot24[small / 32] == (1u << (small % 32)));
  if (large < ALLOC48)
    assert(freeslot48[large / 32] == (1u << (large % 32)));
  assert(freeslot160 == UINT_MAX);
}

// Let the provider handle all non-null heap resizes, even small shrinks.
void delegated(void) {
  unsigned size = nondet_uint();
  fail = nondet_bool();
  void * out = cas_number_resize(NULL, heap, size);
  assert(requested == size && reallocated == (size != 0));
  assert(released == (size == 0));
  assert(out == (size && !fail ? heap : NULL));
  assert(!first_free48 && freeslot160 == UINT_MAX);
}
