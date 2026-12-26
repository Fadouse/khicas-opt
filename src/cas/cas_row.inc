#ifndef CAS_ROW_ARITHMETIC_OBSERVER
// Multiply the bound by n in two 32-bit limbs. A carry from the low
// product contributes to the upper word. No 96-bit type or division.
static inline int cas_wide_fits(unsigned n, uint64_t term) {
  uint64_t high = (uint64_t)(unsigned)(term >> 32) * n;
  uint64_t low = (uint64_t)(unsigned)term * n;
  return n && high + (low >> 32) <= INT_MAX;
}

static inline int64_t cas_wide_add(int64_t sum, int x, int y) {
  return sum + (int64_t)x * y;
}

// On the 32-bit path each pair shares one load and store of the sum.
// The caller has checked count * maxAbs(left) * maxAbs(right) <= INT_MAX.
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
  // Handle up to three leading cells before advancing in full blocks.
  unsigned j = 0, stop = cols & 3u;
  for (; j < stop; ++j)
#ifdef CAS_ROW_PREFIX_CONTRACT
    CAS_ROW_PREFIX_CONTRACT
#endif
    {
      cas_row_cell(dst, a, b, j, x, y, two);
    }
  for (; j < cols; j += 4)
#ifdef CAS_ROW_BLOCK_CONTRACT
    CAS_ROW_BLOCK_CONTRACT
#endif
    {
      cas_row_cell(dst, a, b, j, x, y, two);
      cas_row_cell(dst, a, b, j + 1, x, y, two);
      cas_row_cell(dst, a, b, j + 2, x, y, two);
      cas_row_cell(dst, a, b, j + 3, x, y, two);
    }
}
