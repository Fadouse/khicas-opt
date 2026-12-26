// Only symbolic applications and vectors are transparent to has_op.
// In particular, contains has a narrower traversal and keeps its own checks.
enum {
  op_power = 1, op_sqrt = 2, op_log = 4, op_abs = 8,
  op_atan = 16, op_sincos = 32, op_root = 64, op_quotient = 128
};

static inline unsigned simplify_op_bit(const unary_function_ptr & op) {
  if (op == at_pow)
    return op_power;
  if (op == at_inv || op == at_division)
    return op_quotient;
  if (op == at_plus || op == at_prod || op == at_neg)
    return 0;
  if (op == at_sqrt)
    return op_sqrt;
  if (op == at_ln)
    return op_log;
  if (op == at_abs)
    return op_abs;
  if (op == at_atan)
    return op_atan;
  if (op == at_sin || op == at_cos)
    return op_sincos;
  if (op == at_surd || op == at_NTHROOT)
    return op_root;
  return 0;
}

// Preflight bounds this traversal by CAS_SCAN_DEPTH and CAS_SCAN_NODES.
// All size predicates compare against thresholds up to 256. Cap individual
// leaf costs at 257 and keep collecting flags in the rest of the vector.
// Each visited node contributes at most 257, including a whole opaque leaf.
static_assert(CAS_SCAN_NODES <= UINT_MAX / 257, "summary size fits");
static unsigned simplify_summary(const gen & g, unsigned & flags) {
  unsigned weight = 0;
  const gen * node = &g;
  while (node->type == _SYMB) {
    flags |= simplify_op_bit(node->_SYMBptr->sommet);
    ++weight;
    node = &node->_SYMBptr->feuille;
  }
  if (node->type != _VECT) {
    if (cas_unit_weight(node->type))
      return weight + 1;
    unsigned cost = taille(*node, 257);
    return weight + (cost < 257 ? cost : 257);
  }
  const vecteur & v = *node->_VECTptr;
  for (const_iterateur it = v.begin(), end = v.end(); it != end; ++it)
    weight += cas_unit_weight(it->type) ? 1 : simplify_summary(*it, flags);
  return weight;
}
