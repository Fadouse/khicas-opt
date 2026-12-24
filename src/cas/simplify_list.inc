// Input and scratch are disjoint spans of initialized objects. Only the
// caller can publish scratch, and only after a successful final poll.
// Inspection never evaluates syntax. A protected item bypasses reduction.
static int cas_map_list(const cas_list_item *src, unsigned n, cas_list_item *scratch,
                        unsigned capacity, cas_list_context *ctx) {
  if (n > CAS_SCAN_NODES || capacity != n)
    return 0;
  for (unsigned i = 0; i < n; ++i)
#ifdef CAS_LIST_CONTRACT
    CAS_LIST_CONTRACT
#endif
  {
    if (cas_list_stopped(ctx))
      return 0;
    if (cas_list_protected(&src[i], ctx))
      scratch[i] = src[i];
    else if (!cas_list_reduce(&src[i], &scratch[i], ctx))
      return 0;
  }
  return !cas_list_stopped(ctx);
}
