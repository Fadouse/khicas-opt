// Read the actual free capacity without adding any instrumentation to
// the add-in. The first allocation billed to the arena ends the scan.
static unsigned available_slots(unsigned n, unsigned limit) {
  static void * live[1025];
  const volatile kmalloc_gint_stats_t * stats = kmalloc_get_gint_stats(&ram3M);
  unsigned before = stats->used_memory, count = 0;
  do {
    live[count] = cas_owner_alloc(n);
    if (!live[count])
      return 0;
    ++count;
  } while (count <= limit && stats->used_memory == before);
  unsigned slots = stats->used_memory > before ? count - 1 : 0;
  while (count)
    cas_owner_free(live[--count]);
  return stats->used_memory == before ? slots : 0;
}

static bool owner_test() {
  unsigned a = available_slots(20, 1024), b = available_slots(32, 512);
  unsigned c = available_slots(160, 32);
  if (!a || !b || !c)
    return false;
  {
    // Exercise the real pointer-only index, including aliasing of its
    // last reference and replacement while another owner remains live.
    giac::index_m x(3), y(2);
    x[0] = 41;
    y[0] = 19;
    giac::ref_index_t * original = x.riptr;
    giac::index_m & alias = x;
    x = alias;
    if (x.riptr != original || x.riptr->ref_count != 1 || x[0] != 41)
      return false;
    giac::index_m z(x);
    x = z;
    y = x;
    if (x.riptr != original || x.riptr->ref_count != 3 || y[0] != 41)
      return false;
    z = giac::index_m(5);
    if (x.riptr->ref_count != 2 || z.riptr->ref_count != 1)
      return false;
  }
  mpz_t number;
  mpz_init_set_ui(number, 123456789);
  char digits[32];
  mpz_get_str(digits, 10, number);
  mpz_clear(number);
  if (strcmp(digits, "123456789"))
    return false;

  // Grow actual limbs through both slot sizes and into the general
  // heap. Every live limb survives each growth and shrink.
  mpz_init(number);
  for (unsigned len = 1; len <= 64; ++len) {
    if (bf_resize(&number, len))
      return false;
    for (unsigned i = 0; i + 1 < len; ++i)
      if (number.tab[i] != 0x1030507u * (i + 1))
        return false;
    number.tab[len - 1] = 0x1030507u * len;
  }
  for (unsigned len = 63; len; --len) {
    if (bf_resize(&number, len) || number.tab[len - 1] != 0x1030507u * len)
      return false;
  }
  mpz_clear(number);
  return available_slots(20, 1024) == a && available_slots(32, 512) == b &&
         available_slots(160, 32) == c;
}

// Run in a separate guest. A deliberate failed allocation must leave
// the original buffer intact and unavailable for reuse until migration.
static bool owner_refusal(unsigned n) {
  unsigned char * p = (unsigned char *)cas_buffer_resize(NULL, n);
  if (!p)
    return false;
  for (unsigned i = 0; i < n; ++i)
    p[i] = (unsigned char)(3 * i + 7);
  vm_deny_fallback(1);
  void * failed = cas_buffer_resize(p, 2 * 1024 * 1024);
  vm_deny_fallback(0);
  if (failed)
    return false;
  void * other = cas_buffer_resize(NULL, n);
  if (!other || other == p)
    return false;
  cas_buffer_free(other);
  unsigned char * migrated = (unsigned char *)cas_buffer_resize(p, 192);
  if (!migrated)
    return false;
  for (unsigned i = 0; i < n; ++i)
    if (migrated[i] != (unsigned char)(3 * i + 7))
      return false;
  cas_buffer_free(migrated);
  void * reused = cas_buffer_resize(NULL, n);
  bool restored = reused == p;
  cas_buffer_free(reused);
  return restored;
}

#ifdef VM_PAIRED_ROWS
// Refuse the row data allocation after both inputs exist. The remaining
// arena still accommodates the diagnostic. Retry on the same operands.
static bool matrix_refusal() {
  using namespace giac;
  const unsigned n = CAS_SCAN_NODES;
  // Construct B in place. A copied temporary would leave a 16 KiB hole
  // before the live row and accidentally test fragmentation during setup.
  matrice a(1, gen(vecteur(1, gen(-3)))), b(1, gen(new_ref_vecteur(n))), result;
  for (unsigned j = 0; j < n; ++j)
    (*b.front()._VECTptr)[j] = 17;
  const volatile kmalloc_gint_stats_t * stats = kmalloc_get_gint_stats(&ram3M);
  if (stats->free_memory <= 8192)
    return false;
  void * pressure = malloc(stats->free_memory - 8192);
  if (!pressure || stats->free_memory >= n * sizeof(gen))
    return false;
  vm_deny_fallback(1);
  mmult(a, b, result);
  vm_deny_fallback(0);
  free(pressure);
  if (result.size() != 1 || !is_undef(result.front()))
    return false;
  mmult(a, b, result);
  if (result.size() != 1 || result.front().type != _VECT || result.front()._VECTptr->size() != n)
    return false;
  for (unsigned j = 0; j < n; ++j)
    if ((*result.front()._VECTptr)[j] != -51 || (*b.front()._VECTptr)[j] != 17)
      return false;
  return true;
}
#endif
