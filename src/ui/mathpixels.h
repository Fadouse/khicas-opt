// Expand four coverage samples into the 16-entry formula palette. The
// CG50 stores the leftmost pixel in the high byte of a big-endian word.
#ifndef KHICAS_MATHPIXELS_H
#define KHICAS_MATHPIXELS_H

#include <stdint.h>

static inline uint32_t math_pixels(uint8_t bits) {
  static const uint16_t pairs[] = {0x0000, 0x0500, 0x0a00, 0x0f00, 0x0005, 0x0505, 0x0a05, 0x0f05,
                                   0x000a, 0x050a, 0x0a0a, 0x0f0a, 0x000f, 0x050f, 0x0a0f, 0x0f0f};
  uint32_t word = (uint32_t)pairs[bits & 15] << 16 | pairs[bits >> 4];
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
  return __builtin_bswap32(word);
#else
  return word;
#endif
}

static inline int math_blend(int a, int b, int weight) {
  return (a << 8) + (b - a) * weight;
}
#endif
