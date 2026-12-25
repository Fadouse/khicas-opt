// Each hot cursor shares its first cache line with its first bitmap words.
// Align the payload array as a whole. A 20-byte header stays 20 bytes.
// The layout uses only zero-initialized storage and has no runtime descriptors.
#define CAS_POOL(words, bytes)                                                                     \
  struct {                                                                                         \
    unsigned first;                                                                                \
    unsigned used[words];                                                                          \
    unsigned char cells[32 * (words)][bytes] __attribute__((aligned(32)));                         \
  }
// The SH4 linker emits these records in reverse order. Keep pool32 and
// pool16 apart at their first bitmap words.
static CAS_POOL(34, 20) pool20;
static CAS_POOL(1, 160) pool160;
static CAS_POOL(64, 16) pool16;
static CAS_POOL(3, 48) pool48;
static CAS_POOL(9, 32) pool32;
#undef CAS_POOL

static inline void * cas_slot_address(void * base, unsigned stride, int slot) {
  return slot < 0 ? 0 : (unsigned char *)base + (unsigned)slot * stride;
}

#define CAS_GROUPS(pool) (sizeof((pool).used) / sizeof(unsigned))
#define CAS_STRIDE(pool) sizeof((pool).cells[0])
#define CAS_TAKE(pool)                                                                             \
  cas_slot_address(&(pool).cells, CAS_STRIDE(pool),                                                \
                   cas_take_slot((pool).used, CAS_GROUPS(pool), &(pool).first))
#define CAS_OFFSET(pool, p) ((uintptr_t)(p) - (uintptr_t)(pool).cells)
#define CAS_CONTAINS(pool, p) (CAS_OFFSET(pool, p) < sizeof((pool).cells))
#define CAS_RELEASE(pool, p)                                                                       \
  cas_release_slot((pool).used, CAS_GROUPS(pool), &(pool).first, CAS_OFFSET(pool, p),              \
                   CAS_STRIDE(pool))
