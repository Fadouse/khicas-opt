#include <assert.h>
extern "C" unsigned char __CPROVER_memory[];
extern unsigned nondet_uint();
extern bool nondet_bool();
static const char * source;
static char * target;
static unsigned total, copied;

// Over-approximate the encoding. Every byte may start a two-byte character.
#define is_wchar(c) nondet_bool()
static void transfer(char * dst, const char * src, unsigned n) {
  assert(src == source && dst == target && n <= total && n < 128);
  copied = n;
}
#define memcpy transfer
#include "../../src/ui/console_token.inc"

void display_piece() {
  char word[128], input[128];
  __CPROVER_havoc_object(input);
  __CPROVER_havoc_object(word);
  source = &input[0];
  target = &word[0];
  total = nondet_uint();
  unsigned n = console_piece(word, input, total);
  assert(n == copied && n <= total && n < 128 && !word[n]);
  assert(!total || (n > 0 && total - n < total));
  assert(total < 128 ? n == total : n >= 126);
}
