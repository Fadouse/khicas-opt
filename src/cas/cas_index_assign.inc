// The pointer-only representation of a polynomial index can alias its
// source. Acquire the new reference before relinquishing the old one.
// Return the header to be deleted, or null when it is still owned.
static inline ref_index_t * cas_index_assign(ref_index_t *& dst, ref_index_t * src) {
  if (dst == src)
    return 0;
  ref_index_t * old = dst;
  ++src->ref_count;
  dst = src;
  return --old->ref_count ? 0 : old;
}
