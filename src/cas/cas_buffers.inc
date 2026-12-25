// Small vectors, numbers and immutable headers may share an arena, but
// every live allocation owns its entire slot. Keep 160-byte slots for
// medium vectors, even when a smaller pool is exhausted.
static void * cas_fresh_buffer(size_t size) {
  void * p;
  if (size <= CAS_STRIDE(pool16) && (p = CAS_TAKE(pool16)))
    return p;
  if (size <= CAS_STRIDE(pool32) && (p = CAS_TAKE(pool32)))
    return p;
  if (size <= CAS_STRIDE(pool48)) {
    if ((p = CAS_TAKE(pool48)))
      return p;
  } else if (size <= CAS_STRIDE(pool160) && (p = CAS_TAKE(pool160)))
    return p;
  return malloc(size);
}

void cas_buffer_free(void * p) {
  if (CAS_CONTAINS(pool16, p))
    CAS_RELEASE(pool16, p);
  else if (CAS_CONTAINS(pool32, p))
    CAS_RELEASE(pool32, p);
  else if (CAS_CONTAINS(pool48, p))
    CAS_RELEASE(pool48, p);
  else if (CAS_CONTAINS(pool160, p))
    CAS_RELEASE(pool160, p);
  else if (p)
    free(p);
}

// Keep the copying path out of the tiny allocation entry point.
static __attribute__((noinline)) void * cas_resize_owned(void * p, size_t size) {
  size_t capacity;
  if (CAS_CONTAINS(pool16, p))
    capacity = CAS_STRIDE(pool16);
  else if (CAS_CONTAINS(pool32, p))
    capacity = CAS_STRIDE(pool32);
  else if (CAS_CONTAINS(pool48, p))
    capacity = CAS_STRIDE(pool48);
  else if (CAS_CONTAINS(pool160, p))
    capacity = CAS_STRIDE(pool160);
  else
    return realloc(p, size);
  if (size <= capacity)
    return p;
  void * larger = cas_fresh_buffer(size);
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
  return p ? cas_resize_owned(p, size) : cas_fresh_buffer(size);
}
