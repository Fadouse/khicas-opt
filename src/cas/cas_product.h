// A diagonal contains the pairs (k - j, j) with both indices in range.
// A representable pair of monomial arrays has a + b <= UINT_MAX.
#ifndef KHICAS_CAS_PRODUCT_H
#define KHICAS_CAS_PRODUCT_H
#include <stdint.h>

typedef struct {
  unsigned begin, end;
} cas_diagonal;

static inline cas_diagonal cas_product_span(unsigned a, unsigned b, unsigned k) {
  cas_diagonal span = {k < a ? 0 : k - a + 1, k < b ? k + 1 : b};
  return span;
}

// A capacity hint only. Dense univariate products often have just one
// sum per diagonal. Avoid reserving a quadratic buffer up front for them
// or for large sparse inputs. The vector can still grow as needed.
static inline unsigned cas_product_reserve(unsigned a, unsigned b, int univariate) {
  if (univariate || (uint64_t)a * b > 4096)
    return a + b - 1 < 4096 ? a + b - 1 : 4096;
  return a * b;
}

// Pack at most four nonnegative degrees, most significant byte first.
// Two keys add componentwise without carries and leave room for a +1
// sentinel. A matching row contributes at most 1024^2 to the signed sum.
enum { CAS_FACTOR_LIMIT = 32 };
typedef struct {
  unsigned key;
  int coeff;
} cas_factor;

static inline int cas_pack_factor(cas_factor * out, int coeff, const short * powers, unsigned dim) {
  if (coeff < -1024 || coeff > 1024)
    return 0;
  unsigned key = 0;
  for (unsigned i = 0; i < dim; ++i) {
    unsigned x = powers[i];
    if (x > 127)
      return 0;
    key = (key << 8) | x;
  }
  out->key = key;
  out->coeff = coeff;
  return 1;
}

// Each row is a translated, strictly decreasing copy of b. Consume its
// head when it matches the current maximum. Return the next maximum + 1
// across all rows visited so far, or zero when all are exhausted.
static inline unsigned cas_merge_head(const cas_factor * a, const cas_factor * b, unsigned left,
                                      unsigned char * cursor, unsigned key, int * sum,
                                      unsigned pending) {
  if (!left)
    return pending;
  unsigned head = a->key + b[0].key;
  if (head == key) {
    *sum += a->coeff * b[0].coeff;
    ++(*cursor);
    if (left == 1)
      return pending;
    head = a->key + b[1].key;
  }
  return head >= pending ? head + 1 : pending;
}
#endif
