// Machine-level contracts shared by the CG50 simplifier and tests/formal.
// All limits apply to optional transformations. Refusal preserves the input.
#ifndef KHICAS_SIMPLIFY_BOUNDS_H
#define KHICAS_SIMPLIFY_BOUNDS_H
#include "cas_bounds.h"

enum {
  CAS_SCAN_DEPTH = 33, CAS_SCAN_NODES = 2048, CAS_FUNCTION_DEPTH = 6,
  CAS_SIMPLIFY_DEPTH = 16, CAS_SIMPLIFY_CALLS = 4096,
  CAS_TERM_LIMIT = 257, CAS_SHIFT_LIMIT = 64, CAS_MEMO_SIZE = 8
};

// One run covers all nested simplify, _simplify and tsimplify_common calls.
// An unsuccessful entry has no matching leave. Failure remains visible to
// every owner until the next independent top-level call.
typedef struct {
  unsigned depth, left;
  int refused;
} cas_simplify_run;

// Factor extraction may retry the same slot, including after an error.
// Charge those attempts from the same finite run as recursive rewrites.
static inline int cas_simplify_charge(cas_simplify_run *r) {
  if (r->refused || !r->left) {
    r->refused = 1;
    return 0;
  }
  --r->left;
  return 1;
}

static inline int cas_simplify_enter(cas_simplify_run *r) {
  if (!r->depth) {
    r->left = CAS_SIMPLIFY_CALLS;
    r->refused = 0;
  }
  if (r->depth >= CAS_SIMPLIFY_DEPTH || !cas_simplify_charge(r)) {
    r->refused = 1;
    return 0;
  }
  ++r->depth;
  return 1;
}

static inline int cas_simplify_leave(cas_simplify_run *r, int cancelled) {
  if (!r->depth)
    return 0;
  --r->depth;
  if (cancelled)
    r->refused = 1;
  return !r->refused;
}

// The root already consumes one node. Each successful push consumes one
// more. The rank 2 * left + used strictly decreases on both transitions.
typedef struct {
  unsigned used, left;
} cas_scan;
enum { CAS_STOP = -1, CAS_POP = 0, CAS_PUSH = 1 };

// The largest scratch span is 16 KiB, smaller than either contiguous
// 32 KiB stack alias. Checking both endpoints therefore covers its interior.
static inline int cas_scratch_span(unsigned address, unsigned bytes) {
  if (!address || (address & 3u) || !bytes || bytes > CAS_SCAN_NODES * 8u ||
      address > UINT_MAX - (bytes - 1))
    return 0;
  return !cas_stack_alias(address) && !cas_stack_alias(address + (bytes - 1));
}

// A nonempty vector owns a depth slot until its map returns. Charges for
// its entries persist across siblings, even after its depth is restored.
static inline int cas_list_take(cas_scan *s, unsigned n) {
  if (!n || n > s->left || s->used >= CAS_SIMPLIFY_DEPTH)
    return 0;
  s->left -= n;
  ++s->used;
  return 1;
}

static inline int cas_list_release(cas_scan *s, int complete) {
  if (!s->used)
    return 0;
  --s->used;
  return complete;
}

static inline int cas_scan_step(cas_scan *s, unsigned *next, unsigned width) {
  if (!s->used || s->used > CAS_SCAN_DEPTH || *next > width)
    return CAS_STOP;
  if (*next == width) {
    --s->used;
    return CAS_POP;
  }
  if (!s->left || s->used == CAS_SCAN_DEPTH)
    return CAS_STOP;
  --s->left;
  ++s->used;
  ++*next;
  return CAS_PUSH;
}

// Counts belong to [0,257]. Saturate before they are reused. An integer
// negative power spends the same expansion budget in the denominator.
static inline unsigned cas_term_fold(unsigned a, unsigned b, int product, int sum) {
  unsigned n = product ? a * b : sum ? a + b : a > b ? a : b;
  return n < CAS_TERM_LIMIT ? n : CAS_TERM_LIMIT;
}

static inline unsigned cas_power_terms(unsigned base, int exponent) {
  unsigned n = cas_magnitude(exponent), p = 1;
  if (base <= 1 || !n)
    return 1;
  // 2^9 > 256, so the loop never needs more than eight iterations.
  if (n >= 9)
    return CAS_TERM_LIMIT;
  while (n && p < CAS_TERM_LIMIT) {
    p = cas_term_fold(p, base, 1, 0);
    --n;
  }
  return p;
}

// If x = b + old and the new basis is b + delta, the replacement
// offset is old - delta. Test before subtracting, even for INT_MIN.
static inline int cas_rebase_shift(int old, int delta) {
  if (old < 0 || old > CAS_SHIFT_LIMIT || delta > 0 || delta < old - CAS_SHIFT_LIMIT)
    return -1;
  return old - delta;
}

static inline int cas_take_shift(unsigned *remaining, int n) {
  if (n < 0 || (unsigned)n > *remaining)
    return 0;
  *remaining -= (unsigned)n;
  return 1;
}

// Use positive comparisons so NaN, either infinity, and a rounded value
// outside the representable range cannot reach the narrowing conversion.
static inline int cas_branch_index(double rounded, int *index) {
  if (!(rounded >= -2147483647.0 && rounded <= 2147483647.0))
    return 0;
  *index = (int)rounded;
  return 1;
}

// Split e without abs(e) or -e. Even INT_MIN admits this decomposition.
typedef struct {
  int half, remainder;
} cas_trig_power;

static inline cas_trig_power cas_split_power(int e) {
  cas_trig_power p = {e / 2, e % 2};
  return p;
}

static inline int cas_common_degree(int quotient, int exponent) {
  if (quotient < 1 || exponent < 1 || quotient > 256 / exponent)
    return 0;
  return quotient * exponent;
}

typedef struct {
  unsigned size, next;
} cas_memo;

static inline unsigned cas_memo_slot(cas_memo *m) {
  unsigned slot = m->next;
  if (m->size < CAS_MEMO_SIZE)
    ++m->size;
  m->next = (slot + 1) % CAS_MEMO_SIZE;
  return slot;
}

static inline int cas_rectangular(unsigned rows, unsigned columns) {
  return rows && columns && rows <= CAS_SCAN_NODES / columns;
}

#endif
