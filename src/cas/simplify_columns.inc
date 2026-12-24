// Never form a pointer to a payload until its vector tag is established.
// Coefficient rows may be shorter than the final basis. Missing terms are
// exactly zero. A failed conversion is never a one-row coefficient matrix.
static int cas_exact_width(const cas_column_item *item, unsigned width) {
  return cas_is_row(item) && cas_row_size(item) == width;
}

static int cas_column(const cas_column_item *rows, unsigned count, unsigned width,
                      unsigned j, cas_column_item *dst, unsigned capacity) {
  if (!count || capacity != count || j >= width)
    return 0;
  for (unsigned i = 0; i < count; ++i)
#ifdef CAS_COLUMN_CONTRACT
    CAS_COLUMN_CONTRACT
#endif
  {
    const cas_column_item *row = &rows[i];
    if (!cas_is_row(row))
      return 0;
    unsigned n = cas_row_size(row);
    if (!n || n > width)
      return 0;
    dst[i] = j < n ? cas_row_value(row, j) : cas_column_zero;
    if (cas_bad_coefficient(&dst[i]))
      return 0;
  }
  return 1;
}
