// Consume each coefficient in order. Never load a second row past n.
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
      int y = k + 1 < n ? cas_row_value(coeff, k + 1) : 0;
      if (y) {
        ++k;
        cas_add_row(dst, a, cas_row_data(rows, k), cols, x, y, 1);
      } else
        cas_add_row(dst, a, 0, cols, x, 0, 0);
    }
}
