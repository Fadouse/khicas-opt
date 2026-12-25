#ifndef KHICAS_CAS_TREE_INC
#define KHICAS_CAS_TREE_INC
// Both callers initialize the root and advance one edge at a time.
// A push publishes the borrowed child pointer and a fresh cursor together.
static inline int cas_tree_step(cas_scan * scan, const gen ** pending, unsigned * cursor,
                                unsigned limit) {
  unsigned top = scan->used - 1;
  const gen & g = *pending[top];
  unsigned width = g.type == _SYMB                      ? 1
                   : g.type == _VECT                    ? g._VECTptr->size()
                   : g.type == _FRAC || g.type == _CPLX ? 2
                                                        : 0;
  unsigned index = cursor[top];
  int action = cas_scan_step(scan, &cursor[top], width, limit);
  if (action != CAS_PUSH)
    return action;
  unsigned next = scan->used - 1;
  cursor[next] = 0;
  if (g.type == _SYMB)
    pending[next] = &g._SYMBptr->feuille;
  else if (g.type == _VECT)
    pending[next] = &(*g._VECTptr)[index];
  else if (g.type == _FRAC)
    pending[next] = index ? &g._FRACptr->den : &g._FRACptr->num;
  else
    pending[next] = &g._CPLXptr[index];
  return CAS_PUSH;
}
#endif
