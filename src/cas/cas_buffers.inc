// uSTL's memblock is the sole client of these entry points. Its capacity
// remains private to uSTL. One 48-byte slot can absorb several resizes.
// The general heap and non-uSTL allocations keep their original ABI.
static inline int cas_in_buffer_pool(const void * p) {
  return (uintptr_t)p - (uintptr_t)tab48 < sizeof(tab48);
}

void cas_buffer_free(void * p) {
  if (cas_in_buffer_pool(p)) {
    cas_release_slot(freeslot48, ALLOC48 / 32, &first_free48, (uintptr_t)p - (uintptr_t)tab48,
                     sizeof(tab48[0]));
  } else if (p)
    free(p);
}

void * cas_buffer_resize(void * p, size_t size) {
  if (!size) {
    cas_buffer_free(p);
    return 0;
  }
  if (!p && size <= sizeof(tab48[0])) {
    int slot = cas_take_slot(freeslot48, ALLOC48 / 32, &first_free48);
    if (slot >= 0)
      return tab48 + slot;
  }
  if (!cas_in_buffer_pool(p))
    return realloc(p, size);
  if (size <= sizeof(tab48[0]))
    return p;
  // The whole physical slot belongs to p. If migration fails, keep it
  // allocated and intact, as required by realloc.
  void * larger = malloc(size);
  if (larger) {
    memcpy(larger, p, sizeof(tab48[0]));
    cas_buffer_free(p);
  }
  return larger;
}
