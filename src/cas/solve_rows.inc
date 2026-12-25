// A failed row reduction may be represented by a single diagnostic row.
// Check the outer bound before accessing a row, then check its tag and width
// before using a coefficient or the augmented right-hand column.
static const vecteur * solve_row_at(const vecteur & rows, unsigned expected, unsigned vars,
                                    unsigned i) {
  if (rows.size() != expected || i >= expected)
    return 0;
  const gen & row = rows[i];
  if (row.type != _VECT || !row._VECTptr)
    return 0;
  unsigned width = row._VECTptr->size();
  return width && width - 1 == vars ? row._VECTptr : 0;
}
