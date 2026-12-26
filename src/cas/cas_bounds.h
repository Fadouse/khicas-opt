// Shared by the calculator and the 32-bit verification harnesses.
// Keep these operations independent of gen, uSTL, the heap and the OS.
#ifndef KHICAS_CAS_BOUNDS_H
#define KHICAS_CAS_BOUNDS_H

#include <limits.h>
#include <stdint.h>

#if UINT_MAX != 0xffffffffu
#error "CAS bitmap words must have 32 bits"
#endif

// SH4A has no trailing-zero instruction. Multiplication wraps modulo 2^32.
static inline unsigned cas_bit_index(unsigned mask) {
  static const unsigned char bit[32] = {0,  1,  28, 2,  29, 14, 24, 3,  30, 22, 20,
                                        15, 25, 17, 4,  8,  31, 27, 13, 23, 21, 19,
                                        16, 7,  26, 12, 18, 6,  11, 5,  10, 9};
  return bit[(mask * 0x077cb531u) >> 27];
}

static inline unsigned cas_low_bit(unsigned n) {
  return n ? cas_bit_index(n & (0u - n)) : 31;
}

// Set exactly the first zero bit of a word known not to be full.
static inline unsigned cas_claim_bit(unsigned * address, unsigned word) {
  unsigned next = word | (word + 1);
  *address = next;
  // The changed bit is already isolated, including when it is bit 31.
  return cas_bit_index(word ^ next);
}

// A set bit denotes an occupied slot, so empty pools need no ROM image.
// Words before *first are full. Release can recover an exhausted cursor.
static inline int cas_take_slot(unsigned * slots, unsigned groups, unsigned * first) {
  unsigned i = *first;
  // Specialize only the three large pools (cursor plus bitmap > 32 B).
  // The first 32 slots need neither a variable word address nor a group offset.
  if (!i && groups >= 8) {
    unsigned word = slots[0];
    if (word != UINT_MAX)
      return (int)cas_claim_bit(slots, word);
    *first = ++i;
  }
  if (i >= groups)
    return -1;
  // The common path fills the current word without a cursor write.
  unsigned word = slots[i];
  if (word == UINT_MAX) {
    do {
      if (++i == groups) {
        *first = groups;
        return -1;
      }
      word = slots[i];
    } while (word == UINT_MAX);
    *first = i;
  }
  return (int)(i * 32 + cas_claim_bit(slots + i, word));
}

// Check the byte offset, including alignment, before changing the bitmap.
// A pointer inside a slot must not release a live neighbour.
static inline int cas_release_slot(unsigned * slots, unsigned groups, unsigned * first,
                                   unsigned offset, unsigned stride) {
  unsigned index;
  if (stride == 20 || stride == 48 || stride == 160) {
    // Factor out 4, 16 or 32, then undo the remaining factor of 5 or 3
    // with a single low-word multiply. A recovered index below the slot
    // count reconstructs the exact offset without wrap, even for 160 B.
    unsigned shift = stride == 20 ? 2 : stride == 48 ? 4 : 5;
    unsigned multiplier = stride == 48 ? 0xaaaaaaabu : 0xcccccccdu;
    if (offset & ((1u << shift) - 1))
      return 0;
    index = (offset >> shift) * multiplier;
    if (index >= groups * 32)
      return 0;
  } else {
    if (!stride || offset >= groups * 32 * stride || offset % stride)
      return 0;
    index = offset / stride;
  }
  unsigned i = index / 32;
  unsigned mask = 1u << (index % 32);
  if (!(slots[i] & mask))
    return 0;
  // The bit is set. A single XOR clears it without forming ~mask.
  slots[i] ^= mask;
  if (i < *first)
    *first = i;
  return 1;
}

// The packed SH4 gen tag is a byte. Use one lookup in each copy and drop.
// All entries except INT, DOUBLE, FUNC and FLOAT keep the counted path.
static inline int cas_counted(unsigned char type) {
  static const unsigned char immediate[256] = {1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                               0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1};
  return !immediate[type];
}

// Packed gen owners use signed 32-bit counts. Static objects carry -1.
// A well-formed count is below 2^29 (each live gen takes eight bytes).
// Treat nonpositive counts as immutable. Only the last owner destroys.
static inline void cas_retain(volatile int * count) {
  // Add with unsigned wrap. On SH4 the signed result is above one
  // exactly for a prior count in [1, INT_MAX - 1].
  int next = (int)((unsigned)*count + 1u);
  if (next > 1)
    *count = next;
}

static inline int cas_drop(volatile int * count) {
  int n = *count;
  if (n <= 0)
    return 0;
  *count = n - 1;
  return n == 1;
}

// The CG50 and emulator addresses differ in bit 26. The last 32 KiB of
// the legacy OS heap can overlap the stack. The separate 1.5 MiB CAS arena
// has no such pages, even at offsets that share the low 19 address bits.
static inline int cas_stack_alias(unsigned address) {
  return (address & 0xfbff8000u) == 0x881f8000u;
}

enum { CAS_MAX_DEPTH = 192, CAS_STACK_BUDGET = 64 * 1024, CAS_HEAP_RESERVE = 32 * 1024 };

// The SH stack grows downwards. Compare to the saved outermost frame so
// nested evaluations cannot restart their stack budget.
static inline int cas_out_of_space(unsigned start, unsigned sp, unsigned available) {
  return available < CAS_HEAP_RESERVE || (sp <= start && start - sp >= CAS_STACK_BUDGET);
}

// The root already consumes one node. Each successful push consumes one
// more. The rank 2 * left + used strictly decreases on both transitions.
typedef struct {
  unsigned used, left;
} cas_scan;
enum { CAS_STOP = -1, CAS_POP = 0, CAS_PUSH = 1 };

static inline int cas_scan_step(cas_scan * s, unsigned * next, unsigned width, unsigned limit) {
  if (!s->used || s->used > limit || *next > width)
    return CAS_STOP;
  if (*next == width) {
    --s->used;
    return CAS_POP;
  }
  if (!s->left || s->used == limit)
    return CAS_STOP;
  --s->left;
  ++s->used;
  ++*next;
  return CAS_PUSH;
}

// Bound the worklist before pushing, including the very first node.
static inline int cas_push_frame(unsigned * depth) {
  if (*depth >= CAS_MAX_DEPTH)
    return 0;
  ++*depth;
  return 1;
}

// Keep the remaining formal derivative when the generic recurrence is too
// costly. In particular, never form order+1 for order == INT_MAX.
static inline int cas_derivative_step(int order, int remaining) {
  return remaining > 0 && remaining <= order && order - remaining < 256;
}

static inline int cas_geometric_count(int m, int n) {
  return m > 0 && n > 0 && m % n == 0 ? m / n : 0;
}

// Half-open search interval for the two parallel built-in tables.
typedef struct {
  unsigned lo, hi;
} cas_range;

static inline unsigned cas_middle(cas_range range) {
  return range.lo + (range.hi - range.lo) / 2;
}

static inline void cas_narrow(cas_range * range, unsigned mid, int comparison) {
  if (comparison < 0)
    range->hi = mid;
  else
    range->lo = mid + 1;
}

static inline int cas_token(signed char subtype) {
  return 256 + (unsigned char)subtype;
}

static inline unsigned cas_magnitude(int x) {
  return x < 0 ? 0u - (unsigned)x : (unsigned)x;
}

typedef struct {
  unsigned pos, span;
  int step;
} cas_slice;

// Giac intervals have inclusive ends. Colon notation adjusts the end
// before interpreting negative indices. Widen that adjustment and clamp
// both ends before any address is formed.
static inline int cas_slice_init(cas_slice * s, int length, int start, int stop, int step,
                                 int colon) {
  if (length <= 0 || !step)
    return 0;
  int64_t end = (int64_t)stop + (colon ? (step < 0 ? 1 : -1) : 0);
  if (start < 0)
    start += length;
  if (end < 0)
    end += length;
  if (start < 0 || start >= length)
    return 0;
  if (end >= length)
    end = length - 1;
  if ((step > 0 && end < start) || (step < 0 && end > start))
    return 0;
  if (end < 0)
    end = 0;
  s->pos = (unsigned)start;
  s->span = cas_magnitude((int)end - start);
  s->step = step;
  return 1;
}

static inline int cas_slice_next(cas_slice * s) {
  unsigned step = cas_magnitude(s->step);
  if (!step || step > s->span)
    return 0;
  s->span -= step;
  s->pos = s->step > 0 ? s->pos + step : s->pos - step;
  return 1;
}

// Leave room for unwinding the calculation. Subtract only after comparing
// the free counter with the reserve to avoid unsigned underflow.
static inline int cas_room_for(unsigned available, unsigned bytes) {
  return available >= CAS_HEAP_RESERVE && bytes <= available - CAS_HEAP_RESERVE;
}

static inline int cas_repeat_fits(unsigned size, unsigned count, unsigned limit) {
  return (uint64_t)size * count <= limit;
}

static inline int cas_dot_fits(unsigned count, unsigned left, unsigned right) {
  // Check the first product before scaling, so the second cannot wrap.
  uint64_t term = (uint64_t)left * right;
  return count && term <= INT_MAX && term * count <= INT_MAX;
}

#endif
