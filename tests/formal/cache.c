// The production uSTL adapter with a nondeterministic heap. The heap model
// records delegation and can explicitly fail any migration request. It need
// only expose the first 48 bytes of a successful larger allocation.
#include "../../src/cas/cas_bounds.h"
#include <assert.h>
#include <stddef.h>
#include <string.h>

extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);
enum { ALLOC48 = 16 * 32 };
typedef struct {
  unsigned char data[48];
} payload;
static payload tab48[ALLOC48], heap;
static unsigned freeslot48[16], first_free48;
static unsigned requested, released, reallocated;
static _Bool fail;

static void * mock_alloc(size_t size) {
  requested = size;
  return fail ? NULL : &heap;
}
static void mock_release(void * p) {
  assert(p == &heap);
  ++released;
}
static void * mock_realloc(void * p, size_t size) {
  assert(!p || p == &heap);
  ++reallocated;
  return mock_alloc(size);
}
#define malloc mock_alloc
#define realloc mock_realloc
#define free mock_release
#include "../../src/cas/cas_buffers.inc"
#undef free
#undef realloc
#undef malloc

void migrate(void) {
  unsigned slot = nondet_uint(), byte = nondet_uint(), size = nondet_uint();
  __CPROVER_assume(slot < ALLOC48 && byte < 48);
  first_free48 = 16; // all slots in use
  fail = nondet_bool();
  payload * p = &tab48[slot];
  p->data[byte] = (unsigned char)nondet_uint();
  unsigned char old = p->data[byte];
  assert(cas_in_buffer_pool(p));
  void * out = cas_buffer_resize(p, size);
  assert(!released && !reallocated);
  assert(p->data[byte] == old);
  if (!size)
    assert(!out && !requested);
  else if (size <= 48)
    assert(out == p && !requested);
  else {
    assert(requested == size);
    if (fail)
      assert(!out);
    else
      assert(out == &heap && heap.data[byte] == old);
  }
  if (!size || (size > 48 && !fail)) {
    assert(first_free48 == slot / 32);
    assert(freeslot48[slot / 32] == (1u << (slot % 32)));
  } else {
    assert(first_free48 == 16 && !freeslot48[slot / 32]);
  }
}

void acquire(void) {
  unsigned slot = nondet_uint(), size = nondet_uint();
  __CPROVER_assume(slot <= ALLOC48 && size > 0);
  fail = nondet_bool();
  first_free48 = slot / 32;
  if (slot < ALLOC48)
    freeslot48[slot / 32] = 1u << (slot % 32);
  void * p = cas_buffer_resize(NULL, size);
  if (size <= 48 && slot < ALLOC48) {
    assert(p == &tab48[slot] && !reallocated && !requested);
    assert(freeslot48[slot / 32] == 0);
    cas_buffer_free(p);
    assert(freeslot48[slot / 32] == (1u << (slot % 32)));
  } else {
    assert(reallocated == 1 && requested == size);
    assert(p == (fail ? NULL : &heap));
  }
  assert(!released);
}
