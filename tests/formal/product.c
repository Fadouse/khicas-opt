// Both inputs are live nonempty arrays of SH4 monomials. Check both
// directions of the diagonal enumeration, including its two short ends.
#include "../../src/cas/cas_product.h"
#include <assert.h>
#include <limits.h>

extern unsigned nondet_uint(void);
extern int nondet_int(void);

void product_span(void) {
  unsigned a = nondet_uint(), b = nondet_uint(), k = nondet_uint(), j = nondet_uint();
  __CPROVER_assume(a && b && a <= UINT_MAX / 12 && b <= UINT_MAX / 12);
  __CPROVER_assume(k < a + b - 1);
  cas_diagonal span = cas_product_span(a, b, k);
  assert(span.begin < span.end && span.end <= b);
  assert((j >= span.begin && j < span.end) == (j < b && j <= k && k - j < a));
  unsigned i = nondet_uint();
  __CPROVER_assume(i < a && j < b);
  cas_diagonal pair = cas_product_span(a, b, i + j);
  assert(i + j < a + b - 1 && pair.begin <= j && j < pair.end && (i + j) - j == i);
}

void product_space(void) {
  unsigned a = nondet_uint(), b = nondet_uint();
  __CPROVER_assume(a && b && a <= UINT_MAX / 12 && b <= UINT_MAX / 12);
  unsigned n = cas_product_reserve(a, b, nondet_int());
  assert(n >= 1 && n <= 4096 && n <= (uint64_t)a * b);
  assert(12 * n <= 49152);
}

// Power IDs stand in for sorted multi-indices. Watch an arbitrary key
// and compare the output against an independent sum over the saved input.
typedef int gen;
typedef struct { int index; gen value; } cas_term;
static int is_zero(gen value) { return !value; }
#include "../../src/cas/cas_collect.inc"

void collect_terms(void) {
  cas_term terms[6];
  __CPROVER_havoc_object(terms);
  unsigned n = nondet_uint();
  __CPROVER_assume(n <= 6);
  int key = nondet_int(), expected = 0;
  for (unsigned i = 0; i < n; ++i) {
    __CPROVER_assume(!i || terms[i - 1].index <= terms[i].index);
    __CPROVER_assume(terms[i].value >= -1000000 && terms[i].value <= 1000000);
    if (terms[i].index == key)
      expected += terms[i].value;
  }
  unsigned used = cas_collect_terms(terms, n);
  assert(used <= n);
  int actual = 0;
  for (unsigned i = 0; i < used; ++i) {
    assert(terms[i].value && (!i || terms[i - 1].index < terms[i].index));
    if (terms[i].index == key)
      actual = terms[i].value;
  }
  assert(expected == actual);
}

// Encode independently chosen exponents. Bytewise addition must reproduce
// every component, including the high byte, without overflowing next + 1.
void product_keys(void) {
  short a[4], b[4];
  __CPROVER_havoc_object(a);
  __CPROVER_havoc_object(b);
  unsigned n = nondet_uint();
  __CPROVER_assume(n <= 4);
  int c = nondet_int(), valid = c >= -1024 && c <= 1024;
  for (unsigned i = 0; i < n; ++i)
    valid &= a[i] >= 0 && a[i] <= 127;
  cas_factor x, y;
  int ok = cas_pack_factor(&x, c, a, n);
  assert(ok == valid);
  if (!ok || !cas_pack_factor(&y, 1, b, n))
    return;
  assert(x.coeff == c && x.key <= 0x7f7f7f7fu && y.key <= 0x7f7f7f7fu);
  unsigned key = x.key + y.key;
  assert(key < UINT_MAX);
  for (unsigned i = n; i;) {
    --i;
    assert((key & 255u) == a[i] + b[i]);
    key >>= 8;
  }
  assert(!key);
}

// One merge step at an arbitrary row and column. The new head must be
// strictly smaller than the old maximum, and every tie contributes once.
void product_head(void) {
  // Only the current cell and its successor can be read from the suffix.
  cas_factor a, b[2];
  __CPROVER_havoc_object(&a);
  __CPROVER_havoc_object(b);
  unsigned m = nondet_uint(), j = nondet_uint(), key = nondet_uint(), pending = nondet_uint();
  __CPROVER_assume(m && m <= CAS_FACTOR_LIMIT && j <= m && pending <= key);
  __CPROVER_assume(a.key <= 0x7f7f7f7fu && a.coeff >= -1024 && a.coeff <= 1024);
  if (j < m) {
    __CPROVER_assume(b[0].key <= 0x7f7f7f7fu && a.key + b[0].key <= key);
    __CPROVER_assume(b[0].coeff >= -1024 && b[0].coeff <= 1024);
    if (j + 1 < m)
      __CPROVER_assume(b[1].key < b[0].key);
  }
  int bound = (CAS_FACTOR_LIMIT - 1) * 1024 * 1024;
  int old = nondet_int(), sum = old;
  __CPROVER_assume(old >= -bound && old <= bound);
  unsigned char cursor = j;
  unsigned next = cas_merge_head(&a, b, m - j, &cursor, key, &sum, pending);
  int take = j < m && a.key + b[0].key == key;
  assert(cursor == j + take && cursor <= m);
  assert(sum == old + (take ? a.coeff * b[0].coeff : 0));
  assert(sum >= -bound - 1024 * 1024 && sum <= bound + 1024 * 1024);
  unsigned row = cursor < m ? a.key + b[take].key + 1 : 0;
  assert(next == (row > pending ? row : pending) && next <= key);
}
