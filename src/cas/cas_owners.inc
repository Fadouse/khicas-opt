// Small fixed-size reference objects never migrate. Keep their 20/24-byte
// headers separate from the variable-size buffers of the vectors they own.
void * cas_owner_alloc(size_t n) {
  if (n && n <= sizeof(tab24[0])) {
    int slot = cas_take_slot(freeslot24, ALLOC24 / 32, &first_free24);
    if (slot >= 0)
      return tab24 + slot;
    return malloc(n);
  }
  return cas_buffer_resize(0, n);
}

void cas_owner_free(void * p) {
  uintptr_t offset = (uintptr_t)p - (uintptr_t)tab24;
  if (offset < sizeof(tab24))
    cas_release_slot(freeslot24, ALLOC24 / 32, &first_free24, offset, sizeof(tab24[0]));
  else
    cas_buffer_free(p);
}

// Only the Giac bf_context uses this callback. Other libbf clients keep
// their own context and lifetime rules.
void * cas_number_resize(void * opaque, void * p, size_t n) {
  (void)opaque;
  return cas_buffer_resize(p, n);
}
