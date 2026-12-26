// _simplifier returns these cells unchanged. Its vector result must still
// own separate writable storage, including when a matrix repeats a row.
static bool cas_plain_row(const gen * cells, unsigned n) {
  if (!n || n > CAS_SCAN_NODES)
    return false;
  for (unsigned i = 0; i < n; ++i)
#ifdef CAS_PLAIN_CONTRACT
    CAS_PLAIN_CONTRACT
#endif
    if (cells[i].type > _DOUBLE_)
      return false;
  return true;
}
