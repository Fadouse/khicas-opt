// src may be owned by the object that dst is about to release.
// Retain and copy it before dropping the last reference to the parent.
static inline __attribute__((always_inline)) void retain_gen(const gen & g) {
  if (cas_counted(g.type) && g.__ZINTptr)
    cas_retain(&g.__ZINTptr->ref_count);
}

static inline void cas_assign_gen(gen & dst, const gen & src) {
  if (&dst == &src)
    return;
  retain_gen(src);
  if (!cas_counted(dst.type)) {
    copy_gen(dst, src);
    return;
  }
  int old_type = dst.type;
  ref_mpz_t * old = dst.__ZINTptr;
  copy_gen(dst, src);
  if (old && cas_drop(&old->ref_count))
    destroy_owner(old_type, old);
}
