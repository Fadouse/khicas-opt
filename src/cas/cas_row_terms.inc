// Consume each coefficient once. A zero lookahead needs no second row.
static inline void cas_matrix_row(cas_matrix_cell * dst, const cas_matrix_cell * coeff,
                                  const cas_matrix_cell * rows, unsigned n, unsigned cols) {
  for (unsigned k = 0; k < n; ++k)
#ifdef CAS_TERMS_CONTRACT
    CAS_TERMS_CONTRACT
#endif
    {
      int x = cas_row_value(coeff, k);
      if (!x)
        continue;
      const cas_matrix_cell * a = cas_row_data(rows, k);
      int y = k + 1 < n ? cas_row_value(coeff, ++k) : 0;
      if (y)
        cas_add_row(dst, a, cas_row_data(rows, k), cols, x, y, 1);
      else
        cas_add_row(dst, a, 0, cols, x, 0, 0);
    }
}

// On the wider path only the final sum may require a Giac big integer.
// Access B through its existing rows and keep the accumulator in registers.
static inline int64_t cas_wide_dot(const cas_matrix_cell * coeff, const cas_matrix_cell * rows,
                                   unsigned n, unsigned j) {
  int64_t sum = 0;
  for (unsigned k = 0; k < n; ++k)
#ifdef CAS_WIDE_CONTRACT
    CAS_WIDE_CONTRACT
#endif
    {
      int x = cas_row_value(coeff, k);
      int y = cas_row_value(cas_row_data(rows, k), j);
      sum = cas_wide_add(sum, x, y);
    }
  return sum;
}
