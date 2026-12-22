/* Compare the freestanding copies to Darwin libc across alignment boundaries. */
#include <assert.h>
#include <stdio.h>
#include <string.h>

void * __wrap_memcpy(void *, const void *, size_t);
void * __wrap_memmove(void *, const void *, size_t);
void * __wrap_memset(void *, int, size_t);

int main(void) {
  _Alignas(16) unsigned char source[320], reference[320], test[320];
  unsigned cases = 0;
  for (unsigned i = 0; i < sizeof(source); ++i)
    source[i] = (unsigned char)(47 * i + 23);
  for (unsigned n = 0; n <= 256; ++n) {
    for (unsigned dest = 0; dest < 32; ++dest) {
      for (unsigned src = 0; src < 32; ++src) {
        memcpy(reference, source, sizeof(source));
        memcpy(test, source, sizeof(source));
        memmove(reference + dest, reference + src, n);
        assert(__wrap_memmove(test + dest, test + src, n) == test + dest);
        assert(!memcmp(test, reference, sizeof(test)));
        memcpy(reference + dest, source + src, n);
        assert(__wrap_memcpy(test + dest, source + src, n) == test + dest);
        assert(!memcmp(test, reference, sizeof(test)));
        const int value = (int)src * 257 - 17;
        memset(reference + dest, value, n);
        assert(__wrap_memset(test + dest, value, n) == test + dest);
        assert(!memcmp(test, reference, sizeof(test)));
        cases += 3;
      }
    }
  }
  printf("%u memory comparisons passed\n", cases);
  return 0;
}
