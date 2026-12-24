// C and C++ share the loops. The adapter supplies comparison, equality,
// swap and cancellation. Keys and values are disjoint contiguous arrays.
static void cas_fill_values(const cas_pair_item *keys, unsigned n,
                            const cas_pair_item *src, unsigned supplied, cas_pair_item *out) {
  for (unsigned j = 0; j < n; ++j)
#ifdef CAS_FILL_CONTRACT
    CAS_FILL_CONTRACT
#endif
    out[j] = j < supplied ? src[j] : keys[j];
}

// Insert from the right so equal keys keep the first supplied replacement.
static int cas_order_pairs(cas_pair_item *keys, unsigned n,
                           cas_pair_item *values, unsigned count) {
  if (n != count)
    return 0;
  while (n > 1)
#ifdef CAS_SORT_CONTRACT
    CAS_SORT_CONTRACT
#endif
  {
    if (cas_pair_stop())
      return 0;
    --n;
    unsigned j = n - 1;
    while (j + 1 < count && cas_pair_less(keys[j + 1], keys[j]))
#ifdef CAS_INSERT_CONTRACT
      CAS_INSERT_CONTRACT
#endif
    {
      cas_pair_swap(keys[j], keys[j + 1]);
      cas_pair_swap(values[j], values[j + 1]);
      ++j;
    }
  }
  return !cas_pair_stop();
}

// A zero result indicates no match. Never convert an index to a signed
// one-based position unless the whole domain fits.
static int cas_find_pair(const cas_pair_item *keys, unsigned n, const cas_pair_item *key) {
  if (n > INT_MAX)
    return 0;
  cas_range range = {0, n};
  while (range.lo < range.hi)
#ifdef CAS_SEARCH_CONTRACT
    CAS_SEARCH_CONTRACT
#endif
  {
    unsigned mid = cas_middle(range);
    cas_narrow(&range, mid, cas_pair_less(keys[mid], *key) ? 1 : -1);
  }
  // Distinct objects can compare equivalent in Giac's complexity order.
  for (unsigned j = range.lo; j < n; ++j)
#ifdef CAS_TIES_CONTRACT
    CAS_TIES_CONTRACT
#endif
  {
    if (cas_pair_equal(keys[j], *key))
      return (int)j + 1;
    if (cas_pair_less(*key, keys[j]))
      break;
  }
  return 0;
}
