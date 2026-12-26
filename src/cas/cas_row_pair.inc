// cas_wide_fits excludes INT64_MIN from both sums, even during cancellation.
// Keep the two accumulators in registers. Within a pair, check the volatile
// interrupt flags halfway through the row, with no intervening allocation.
#ifndef CAS_PAIR_OBSERVER
static __attribute__((noinline)) int64_t
cas_wide_pair(cas_pair_cursor coeff, cas_pair_cursor rows, unsigned n, unsigned j,
              int64_t * other) {
  int64_t a = 0, b = 0;
  cas_pair_cursor end = coeff + n, stop = coeff + (n >> 1);
  for (;;) {
    for (; coeff != stop; ++coeff, ++rows)
#ifdef CAS_PAIR_CONTRACT
      CAS_PAIR_CONTRACT
#endif
      {
        int x = cas_row_value(coeff, 0);
        cas_pair_cursor row = cas_row_data(rows, 0) + j;
        a = cas_wide_add(a, x, cas_row_value(row, 0));
        b = cas_wide_add(b, x, cas_row_value(row, 1));
      }
    if (stop == end)
      break;
    if (ctrl_c || interrupted)
      return INT64_MIN;
    stop = end;
  }
  *other = b;
  return a;
}
#endif

// Peel column zero for odd widths. For each remaining pair, the leading
// column prepares the next sum, which stays private until its own poll.
static inline __attribute__((always_inline)) int64_t
cas_wide_select(cas_pair_cursor coeff, cas_pair_cursor rows, unsigned n, unsigned j,
                unsigned cols, int64_t * other) {
  if (!j && (cols & 1u))
    return cas_wide_dot(coeff, rows, n, j);
  if ((cols - j) & 1u)
    return *other;
  return cas_wide_pair(coeff, rows, n, j, other);
}
