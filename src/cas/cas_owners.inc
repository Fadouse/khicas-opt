// Vector, fraction and index headers use the 20-byte slots. Only fixed
// owners can use this pool. Resizable buffers use the other size classes.
void * cas_owner_alloc(size_t n) {
  if (n > CAS_STRIDE(pool16) && n <= CAS_STRIDE(pool20)) {
    void * p;
    return CAS_TAKE(pool20, p) ? p : malloc(n);
  }
  return n ? cas_fresh_buffer(n) : 0;
}

void cas_owner_free(void * p) {
  if (CAS_CONTAINS(pool20, p))
    CAS_RELEASE(pool20, p);
  else
    cas_buffer_free(p);
}

// Only the Giac bf_context uses this callback. Other libbf clients keep
// their own context and lifetime rules.
void * cas_number_resize(void * opaque, void * p, size_t n) {
  (void)opaque;
  return cas_buffer_resize(p, n);
}
