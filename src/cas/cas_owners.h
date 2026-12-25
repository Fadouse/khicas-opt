// Only the CG50 build uses the fixed slots. Keep the layouts of Giac's
// reference objects (including their static aliases) completely unchanged.
#ifndef KHICAS_CAS_OWNERS_H
#define KHICAS_CAS_OWNERS_H

#if defined(FXCG) && defined(KMALLOC) && defined(USTL)
#define KHICAS_OWNER_SLOTS
#include <stddef.h>
extern "C" {
void * cas_owner_alloc(size_t);
void cas_owner_free(void *);
void * cas_number_resize(void *, void *, size_t);
}

// Class-local operators preserve the destructor and pair allocation with
// release, even when they occur in different translation units.
#define KHICAS_POOLED_OWNER                                                                        \
  static void * operator new(size_t n) noexcept {                                                  \
    return cas_owner_alloc(n);                                                                     \
  }                                                                                                \
  static void operator delete(void * p) noexcept {                                                 \
    cas_owner_free(p);                                                                             \
  }
#else
#define KHICAS_POOLED_OWNER
#endif
#endif
