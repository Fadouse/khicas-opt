// A single class list fixes both layouts independently of linker ordering.
// The 32 KiB slab goes last, so its size cannot put the next class's
// first slot in the same cache set. Each row below gives words and stride.
#define CAS_CLASSES(X)                                                                             \
  X(34, 20)                                                                                        \
  X(9, 32)                                                                                         \
  X(3, 48)                                                                                         \
  X(1, 160)                                                                                        \
  X(64, 16)

// Only the two arrays need line alignment. A cursor stays next to its
// bitmap, and neither headers nor padding interrupt a span of slots.
#define CAS_BITMAP(words, bytes)                                                                   \
  struct {                                                                                         \
    unsigned first, used[words];                                                                   \
  } pool##bytes;
#define CAS_PAYLOAD(words, bytes) unsigned char pool##bytes[32 * (words)][bytes];
static struct {
  CAS_CLASSES(CAS_BITMAP)
} cas_maps __attribute__((aligned(32)));
static struct {
  CAS_CLASSES(CAS_PAYLOAD)
} cas_cells __attribute__((aligned(32)));
#undef CAS_PAYLOAD
#undef CAS_BITMAP

// Report success from the slot number, without another null check on
// the computed address. Leave the output unchanged on exhaustion.
static inline int cas_slot_address(void * base, unsigned stride, int slot, void ** out) {
  if (slot < 0)
    return 0;
  *out = (unsigned char *)base + (unsigned)slot * stride;
  return 1;
}

#define CAS_GROUPS(pool) (sizeof(cas_maps.pool.used) / sizeof(unsigned))
#define CAS_STRIDE(pool) sizeof(cas_cells.pool[0])
#define CAS_TAKE(pool, p)                                                                          \
  cas_slot_address(&cas_cells.pool, CAS_STRIDE(pool),                                              \
                   cas_take_slot(cas_maps.pool.used, CAS_GROUPS(pool), &cas_maps.pool.first), &(p))
#define CAS_OFFSET(pool, p) ((uintptr_t)(p) - (uintptr_t)cas_cells.pool)
#define CAS_CONTAINS(pool, p) (CAS_OFFSET(pool, p) < sizeof(cas_cells.pool))
#define CAS_RELEASE(pool, p)                                                                       \
  cas_release_slot(cas_maps.pool.used, CAS_GROUPS(pool), &cas_maps.pool.first,                    \
                   CAS_OFFSET(pool, p), CAS_STRIDE(pool))
