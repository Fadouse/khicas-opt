#ifndef KHICAS_CAS_TREE_INC
#define KHICAS_CAS_TREE_INC

// Save only ancestors with unvisited siblings, in increasing depth order.
// A cursor counts consumed children, each charged to the node budget.
// Actual vector widths always stay unsigned, even above UINT16_MAX.
struct cas_frame {
  uint16_t next;
  unsigned char depth, functions;
};

struct cas_tree {
  cas_scan scan;
  unsigned saved, functions;
};

static inline unsigned cas_arity(const gen & g) {
  if (g.type == _VECT)
    return g._VECTptr->size();
  return g.type == _FRAC || g.type == _CPLX ? 2u : 0u;
}

// A symbolic application has no siblings below its head, but still
// consumes one node and one level before its argument is inspected.
static inline bool cas_tree_unary(cas_tree & tree, unsigned limit) {
  unsigned cursor = 0;
  return cas_scan_step(&tree.scan, &cursor, 1, limit) == CAS_PUSH;
}

// For non-symbolic nodes, advance to the first child or resume the last
// pending parent. A null result means completion only when used is zero.
static inline const gen * cas_tree_next(cas_tree & tree, const gen * parent,
                                        const gen ** pending, cas_frame * stack, unsigned limit) {
  unsigned width = cas_arity(*parent), index = 0;
  if (!width) {
    if (!tree.saved) {
      tree.scan.used = 0;
      return 0;
    }
    const cas_frame & f = stack[--tree.saved];
    parent = pending[tree.saved];
    index = f.next;
    tree.scan.used = f.depth;
    tree.functions = f.functions;
    width = parent->type == _VECT ? parent->_VECTptr->size() : 2u;
  }
  unsigned next = index;
  if (cas_scan_step(&tree.scan, &next, width, limit) != CAS_PUSH)
    return 0;
  // saved was strictly below the parent depth. A successful push
  // implies that the parent depth is strictly below limit.
  if (next < width) {
    pending[tree.saved] = parent;
    cas_frame & f = stack[tree.saved++];
    f.next = next;
    f.depth = tree.scan.used - 1;
    f.functions = tree.functions;
  }
  const gen & g = *parent;
  if (g.type == _FRAC)
    return index ? &g._FRACptr->den : &g._FRACptr->num;
  if (g.type == _CPLX)
    return &g._CPLXptr[index];
  return &(*g._VECTptr)[index];
}
#endif
