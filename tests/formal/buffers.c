// Check byte semantics of the actual freestanding implementation. This
// bounded model includes the unrolled loop, word tails, differing alignments,
// both overlap directions and zero-length calls with a one-past pointer.
#include "../../src/runtime/memory.c"
#include <assert.h>

extern unsigned nondet_uint(void);
extern int nondet_int(void);
enum { CAP = 24 };
typedef union {
  word_t word[CAP / 4];
  unsigned char bytes[CAP];
} buffer;

void move_bytes(void) {
  buffer storage;
  __CPROVER_havoc_object(&storage);
  unsigned d = nondet_uint(), s = nondet_uint(), n = nondet_uint(), watch = nondet_uint();
  __CPROVER_assume(n <= CAP && d <= CAP - n && s <= CAP - n && watch < CAP);
  unsigned char * b = storage.bytes;
  unsigned char expected = watch >= d && watch < d + n ? b[s + (watch - d)] : b[watch];
  void * returned = __wrap_memmove(b + d, b + s, n);
  assert(returned == b + d);
  assert(b[watch] == expected);
}

void copy_bytes(void) {
  buffer source, destination;
  __CPROVER_havoc_object(&source);
  __CPROVER_havoc_object(&destination);
  unsigned d = nondet_uint(), s = nondet_uint(), n = nondet_uint(), watch = nondet_uint();
  __CPROVER_assume(n <= CAP && d <= CAP - n && s <= CAP - n && watch < CAP);
  unsigned char old = source.bytes[watch];
  unsigned char expected =
      watch >= d && watch < d + n ? source.bytes[s + (watch - d)] : destination.bytes[watch];
  void * returned = __wrap_memcpy(destination.bytes + d, source.bytes + s, n);
  assert(returned == destination.bytes + d);
  assert(source.bytes[watch] == old && destination.bytes[watch] == expected);
}

void fill_bytes(void) {
  buffer storage;
  __CPROVER_havoc_object(&storage);
  int value = nondet_int();
  unsigned d = nondet_uint(), n = nondet_uint(), watch = nondet_uint();
  __CPROVER_assume(n <= CAP && d <= CAP - n && watch < CAP);
  unsigned char expected =
      watch >= d && watch < d + n ? (unsigned char)value : storage.bytes[watch];
  void * returned = __wrap_memset(storage.bytes + d, value, n);
  assert(returned == storage.bytes + d);
  assert(storage.bytes[watch] == expected);
}
