/* libfxcg's memmove allocates a second buffer as large as the input. Use
   directional copies so vector insertion and erasure also work on a full heap.
   SH traps on unaligned word access. Keep byte copies for different alignments. */
#include <stddef.h>
#include <stdint.h>

typedef uint32_t word_t __attribute__((may_alias));

void * __wrap_memcpy(void * dest, const void * src, size_t n) {
  unsigned char * d = dest;
  const unsigned char * s = src;
  if (n >= 4 && !(((uintptr_t)d | (uintptr_t)s) & 3)) {
    while (n >= 16) {
      ((word_t *)d)[0] = ((const word_t *)s)[0];
      ((word_t *)d)[1] = ((const word_t *)s)[1];
      ((word_t *)d)[2] = ((const word_t *)s)[2];
      ((word_t *)d)[3] = ((const word_t *)s)[3];
      d += 16;
      s += 16;
      n -= 16;
    }
    while (n >= 4) {
      *(word_t *)d = *(const word_t *)s;
      d += 4;
      s += 4;
      n -= 4;
    }
  }
  while (n--)
    *d++ = *s++;
  return dest;
}

void * __wrap_memmove(void * dest, const void * src, size_t n) {
  unsigned char * d = dest;
  const unsigned char * s = src;
  if (d == s || !n)
    return dest;
  if ((uintptr_t)d - (uintptr_t)s >= n)
    return __wrap_memcpy(dest, src, n);
  if (!(((uintptr_t)d | (uintptr_t)s) & 3)) {
    while (n & 3) {
      --n;
      d[n] = s[n];
    }
    while (n) {
      n -= 4;
      *(word_t *)(d + n) = *(const word_t *)(s + n);
    }
  } else {
    while (n) {
      --n;
      d[n] = s[n];
    }
  }
  return dest;
}

void * __wrap_memset(void * dest, int value, size_t n) {
  unsigned char * d = dest;
  if (n >= 4 && !((uintptr_t)d & 3)) {
    word_t w = (unsigned char)value * 0x01010101u;
    while (n >= 4) {
      *(word_t *)d = w;
      d += 4;
      n -= 4;
    }
  }
  while (n--)
    *d++ = (unsigned char)value;
  return dest;
}
