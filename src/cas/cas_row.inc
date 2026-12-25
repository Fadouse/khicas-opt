// One or two rows of the right operand update one output row. With two
// nonzero coefficients the pair shares one load and store of the sum.
// The caller has checked count * maxAbs(left) * maxAbs(right) <= INT_MAX.
#ifndef CAS_ROW_ARITHMETIC_OBSERVER
static inline int cas_row_product(int x, int a) {
  return x * a;
}
static inline int cas_row_sum(int old, int first, int second) {
  return old + (first + second);
}
#endif

#ifndef CAS_ROW_OBSERVER
static inline __attribute__((always_inline)) void cas_row_cell(cas_matrix_cell * dst,
                                                               const cas_matrix_cell * a,
                                                               const cas_matrix_cell * b,
                                                               unsigned j, int x, int y, int two) {
  int first = cas_row_product(x, a[j].val);
  int second = two ? cas_row_product(y, b[j].val) : 0;
  dst[j].val = cas_row_sum(dst[j].val, first, second);
}
#endif

static inline __attribute__((always_inline)) void
cas_add_row(cas_matrix_cell * dst, const cas_matrix_cell * a, const cas_matrix_cell * b,
            unsigned cols, int x, int y, int two) {
  unsigned j = 0, stop = cols & ~3u;
  for (; j < stop; j += 4)
#ifdef CAS_ROW_BLOCK_CONTRACT
    CAS_ROW_BLOCK_CONTRACT
#endif
    {
      cas_row_cell(dst, a, b, j, x, y, two);
      cas_row_cell(dst, a, b, j + 1, x, y, two);
      cas_row_cell(dst, a, b, j + 2, x, y, two);
      cas_row_cell(dst, a, b, j + 3, x, y, two);
    }
  for (; j < cols; ++j)
#ifdef CAS_ROW_TAIL_CONTRACT
    CAS_ROW_TAIL_CONTRACT
#endif
    {
      cas_row_cell(dst, a, b, j, x, y, two);
    }
}
