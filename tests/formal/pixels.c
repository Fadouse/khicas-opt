// CBMC uses the host preprocessor even in --big-endian mode. Mirror the
// preprocessor value supplied by sh3eb-elf-g++ -mb in this translation unit.
#undef __BYTE_ORDER__
#define __BYTE_ORDER__ __ORDER_BIG_ENDIAN__
#include "../../src/ui/mathpixels.h"
#include <assert.h>

extern unsigned nondet_uint(void);

void unpack(void) {
  uint8_t packed = nondet_uint();
  uint32_t expanded = math_pixels(packed);
  unsigned i = nondet_uint();
  __CPROVER_assume(i < 4);
  assert(((unsigned char *)&expanded)[i] == 5 * ((packed >> (2 * i)) & 3));
}

// Two bilinear passes with 8-bit weights. The new palette scale is moved
// before interpolation, not rounded at either intermediate step.
void blend(void) {
  unsigned a = nondet_uint(), b = nondet_uint(), w = nondet_uint();
  __CPROVER_assume(a <= 768 && b <= 768 && w < 256);
  int value = math_blend(5 * a, 5 * b, w);
  int old = (int)a * (256 - (int)w) + (int)b * (int)w;
  assert(value == 5 * old);
  assert(value >= 0 && value <= 15 * 65536);
  assert(((value + 32768) >> 16) <= 15);
  if (a <= 3 && b <= 3)
    assert(value <= 15 * 256 && !(value % 5));
}
