// Unequal combinations of these four tags always fell through to false.
// Keep all numeric conversions, geometry, type tokens, undef and user
// overloads in equal_general. In particular, two vectors still go there.
static inline bool cas_distinct_tag(unsigned type) {
  return type == _INT_ || (type >= _IDNT && type <= _SYMB);
}

bool operator_equal(const gen & a, const gen & b, GIAC_CONTEXT) {
  if (a.type == b.type) {
    switch (a.type) {
    case _INT_:
      return a.val == b.val;
    case _IDNT:
      return a._IDNTptr->id_name == b._IDNTptr->id_name ||
             strcmp(a._IDNTptr->id_name, b._IDNTptr->id_name) == 0;
    case _SYMB:
      if (a._SYMBptr == b._SYMBptr)
        return true;
      if (a._SYMBptr->sommet != b._SYMBptr->sommet)
        return false;
      return a._SYMBptr->feuille == b._SYMBptr->feuille;
    }
  } else if (cas_distinct_tag(a.type) && cas_distinct_tag(b.type))
    return false;
  return equal_general(a, b, contextptr);
}
