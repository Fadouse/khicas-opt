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
static inline unsigned cas_low_bit(unsigned n) {
  static const unsigned char bit[32] = {0,  1,  28, 2,  29, 14, 24, 3,  30, 22, 20,
                                        15, 25, 17, 4,  8,  31, 27, 13, 23, 21, 19,
                                        16, 7,  26, 12, 18, 6,  11, 5,  10, 9};
  return n ? bit[((n & (0u - n)) * 0x077cb531u) >> 27] : 31;
}

// Bits set denote free slots. Words before *first are full. Groups is at
// most 64, and exhaustion keeps a cursor from which release can recover.
static inline int cas_take_slot(unsigned * slots, unsigned groups, unsigned * first) {
  unsigned i = *first;
  while (i < groups && !slots[i])
    ++i;
  *first = i;
  if (i >= groups)
    return -1;
  unsigned word = slots[i];
  slots[i] = word & (word - 1);
  return (int)(i * 32 + cas_low_bit(word));
}

// Check the byte offset, including alignment, before changing the bitmap.
// A pointer inside a slot must not release a live neighbour.
static inline int cas_release_slot(unsigned * slots, unsigned groups, unsigned * first,
                                   unsigned offset, unsigned stride) {
  if (!stride || offset >= groups * 32 * stride || offset % stride)
    return 0;
  unsigned index = offset / stride, i = index / 32;
  unsigned mask = 1u << (index % 32);
  if (slots[i] & mask)
    return 0;
  slots[i] |= mask;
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
  int n = *count;
  if (n > 0 && n < INT_MAX)
    *count = n + 1;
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
