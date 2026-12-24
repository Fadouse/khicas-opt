// A successful reservation does not guarantee a contiguous allocation.
// Check both allocations before constructing the first element. The owner
// adopts the whole buffer, including all initialized elements, exactly once.
cas_scratch_owner *try_simplify_vector(unsigned n) {
  if (!n || n > CAS_SCAN_NODES)
    return 0;
  cas_scratch_item *cells = (cas_scratch_item *)cas_buffer_resize(0, n * sizeof(cas_scratch_item));
  if (!cells)
    return 0;
  cas_scratch_owner *owner = cas_scratch_span(cas_storage_address(cells),
                                              n * sizeof(cas_scratch_item))
                                 ? cas_empty_owner() : 0;
  if (!owner) {
    cas_buffer_free(cells);
    return 0;
  }
  for (unsigned i = 0; i < n; ++i)
#ifdef CAS_STORAGE_CONTRACT
    CAS_STORAGE_CONTRACT
#endif
    cas_construct_cell(&cells[i]);
  cas_adopt_cells(owner, cells, n);
  return owner;
}
