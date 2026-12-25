// A unique solution x gives [I | x]. Build it in its final orientation.
// The public idn size limit can reject I even when [A | b] already exists.
static bool solve_augmented(matrice & result, const vecteur & x, unsigned n) {
  if (x.size() != n || !n || n == UINT_MAX)
    return false;
#ifdef KHICAS_OWNER_SLOTS
  ref_vecteur * storage = try_simplify_vector(n);
  if (!storage)
    return false;
  gen rows(storage);
  vecteur & tmp = *rows._VECTptr;
#else
  vecteur tmp(n);
#endif
  for (unsigned i = 0; i < n; ++i) {
#ifdef KHICAS_OWNER_SLOTS
    ref_vecteur * row = try_simplify_vector(n + 1);
    if (!row)
      return false;
    tmp[i] = gen(row);
#else
    tmp[i] = gen(vecteur(n + 1));
#endif
    vecteur & values = *tmp[i]._VECTptr;
    values[i] = 1;
    values[n] = x[i];
  }
  result.swap(tmp);
  return true;
}
