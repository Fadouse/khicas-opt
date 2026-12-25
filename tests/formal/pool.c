// Every occupancy word, cursor and watched bit in the SH4 fixed-slot allocator.
// No assumed allocation pattern. The watched bit is arbitrary, so the
// per-bit assertions together describe the entire bitmap transition.
#include "../../src/cas/cas_bounds.h"
#include <assert.h>

extern unsigned nondet_uint(void);

void low_bit(void) {
  unsigned x = nondet_uint(), i = cas_low_bit(x);
  assert(i < 32);
  if (x) {
    unsigned bit = 1u << i;
    assert(x & bit);
    assert(!(x & (bit - 1u)));
    assert((x & (x - 1u)) == (x ^ bit));
  } else {
    assert(i == 31);
  }
}

void take(void) {
  unsigned slots[64];
  __CPROVER_havoc_object(slots);
  unsigned groups = nondet_uint(), first = nondet_uint(), watch = nondet_uint();
  __CPROVER_assume(groups > 0 && groups <= 64);
  __CPROVER_assume(first <= groups && watch < 32 * groups);
  unsigned word = watch / 32, bit = 1u << (watch % 32);
  unsigned before = slots[word], start = first;
  __CPROVER_assume(word >= first || before == UINT_MAX);
  int slot = cas_take_slot(slots, groups, &first);
  assert(start <= first && first <= groups);
  assert(word >= first || slots[word] == UINT_MAX);
  if (slot < 0) {
    assert(slot == -1 && first == groups);
    assert(before == UINT_MAX && slots[word] == before);
  } else {
    assert((unsigned)slot / 32 == first && first < groups);
    if (watch < (unsigned)slot)
      assert(before & bit);
    if (watch == (unsigned)slot) {
      assert(!(before & bit));
      assert(slots[word] == (before ^ bit));
    } else {
      assert((slots[word] & bit) == (before & bit));
    }
  }
}

#ifdef SLOT_BYTES
// Admissible releases are exactly the aligned, previously allocated slots.
// An interior address, one-past-end or double release changes no word.
void release(void) {
  unsigned slots[64];
  __CPROVER_havoc_object(slots);
  unsigned first = nondet_uint(), watched = nondet_uint(), offset = nondet_uint();
  __CPROVER_assume(first <= GROUPS && watched < GROUPS);
  unsigned before = slots[watched], start = first;
  __CPROVER_assume(watched >= first || before == UINT_MAX);
  int ok = cas_release_slot(slots, GROUPS, &first, offset, SLOT_BYTES);
  assert(first <= start && (watched >= first || slots[watched] == UINT_MAX));
  if (offset >= SLOT_BYTES * 32 * GROUPS || offset % SLOT_BYTES) {
    assert(!ok);
  } else {
    unsigned i = offset / SLOT_BYTES;
    if (watched == i / 32) {
      unsigned bit = 1u << (i % 32);
      assert(ok == ((before & bit) != 0));
      assert(slots[watched] == (before & ~bit));
    } else {
      assert(slots[watched] == before);
    }
    if (ok)
      assert(first == (start < i / 32 ? start : i / 32));
  }
  if (!ok)
    assert(first == start && slots[watched] == before);
}
#endif
