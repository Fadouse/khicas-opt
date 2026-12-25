// The second tier holds common 8-20 element gen vectors. One bitmap word
// needs no persistent cursor. Leave the small slots for short-lived data.
typedef union {
  unsigned alignment;
  unsigned char data[160];
} cas_medium_buffer;
static cas_medium_buffer tab160[32];
static unsigned freeslot160 = UINT_MAX;

static inline int cas_in_medium_pool(const void * p) {
  return (uintptr_t)p - (uintptr_t)tab160 < sizeof(tab160);
}

static inline void * cas_take_medium(void) {
  unsigned cursor = 0;
  int slot = cas_take_slot(&freeslot160, 1, &cursor);
  return slot >= 0 ? tab160 + slot : 0;
}

// Each client owns its entire slot and tracks its own logical size.
static inline int cas_in_buffer_pool(const void * p) {
  return (uintptr_t)p - (uintptr_t)tab48 < sizeof(tab48);
}

void cas_buffer_free(void * p) {
  if (cas_in_buffer_pool(p)) {
    cas_release_slot(freeslot48, ALLOC48 / 32, &first_free48, (uintptr_t)p - (uintptr_t)tab48,
                     sizeof(tab48[0]));
  } else if (cas_in_medium_pool(p)) {
    unsigned cursor = 0;
    cas_release_slot(&freeslot160, 1, &cursor, (uintptr_t)p - (uintptr_t)tab160, sizeof(tab160[0]));
  } else if (p)
    free(p);
}

// Keep the copying slow path out of the tiny allocation entry point.
static __attribute__((noinline)) void * cas_resize_owned(void * p, size_t size) {
  size_t capacity;
  if (cas_in_buffer_pool(p))
    capacity = sizeof(tab48[0]);
  else if (cas_in_medium_pool(p))
    capacity = sizeof(tab160[0]);
  else
    return realloc(p, size);
  if (size <= capacity)
    return p;
  // The whole physical slot belongs to p. If migration fails, keep it
  // allocated and intact, as required by realloc.
  void * larger = size <= sizeof(tab160[0]) ? cas_take_medium() : 0;
  if (!larger)
    larger = malloc(size);
  if (larger) {
    memcpy(larger, p, capacity);
    cas_buffer_free(p);
  }
  return larger;
}

void * cas_buffer_resize(void * p, size_t size) {
  if (!size) {
    cas_buffer_free(p);
    return 0;
  }
  if (!p) {
    if (size <= sizeof(tab48[0])) {
      int slot = cas_take_slot(freeslot48, ALLOC48 / 32, &first_free48);
      if (slot >= 0)
        return tab48 + slot;
    } else if (size <= sizeof(tab160[0])) {
      void * fresh = cas_take_medium();
      if (fresh)
        return fresh;
    }
    return malloc(size);
  }
  return cas_resize_owned(p, size);
}
