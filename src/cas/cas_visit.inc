// Skip calls that are no-ops in the corresponding recursive walker.
// Keep these filters separate. Fractions, for example, are visited by
// lvar but not by lidnt. Each filter is checked over all 256 byte tags.
static inline bool cas_visit_identifier(unsigned type) {
  return type == _IDNT || type == _VECT || type == _SYMB;
}
static inline bool cas_visit_variable(unsigned type) {
  return type >= _IDNT;
}
static inline bool cas_visit_operator(unsigned type) {
  return type == _VECT || type == _SYMB;
}
static inline bool cas_visit_coefficient(unsigned type) {
  return type != _INT_;
}

// taille charges one unit for all of these tags. A large integer
// instead depends on the number of significant digits.
static inline bool cas_unit_weight(unsigned type) {
  return type <= _IDNT && type != _ZINT;
}

// Read-only binary operations can borrow two already evaluated integers.
// A tagged integer, nested sequence or comment must take the normal path.
template <class Vector> static inline bool cas_integer_pair(const Vector & v) {
  return v.size() == 2 && v.front().type == _INT_ && v.back().type == _INT_ &&
         !v.front().subtype && !v.back().subtype;
}

// On the HP target a name such as F1 can denote a program directly.
static inline bool cas_program_scalar(unsigned type) {
#ifdef GIAC_HAS_STO_38
  return type < _IDNT;
#else
  return type <= _IDNT;
#endif
}

// An ordinary name is inert on this target. Infinity and undef still
// need the caller's value checks, even with coefficient zero.
template <class Node> static inline bool cas_natural_identifier(const Node & n, const Node & x) {
  return n.type == _INT_ && x.type == _IDNT && !n.subtype && !x.subtype && n.val >= 0 &&
         cas_program_scalar(_IDNT);
}

// A power with an integer exponent contributes only its base to lvar.
// Treat incomplete powers as opaque and do not read a missing argument.
template <class Node> static inline const Node * cas_lvar_power(const Node & args) {
  if (args.type != _VECT || args.ref_VECTptr()->size() < 2 ||
      (*args.ref_VECTptr())[1].type != _INT_)
    return 0;
  return &args.ref_VECTptr()->front();
}

// Charge all outgoing edges before visiting any child. Siblings share
// one budget even when they refer to the same expression.
static inline bool cas_program_descend(unsigned & left, unsigned depth, unsigned children) {
  if (!depth || children > left)
    return false;
  left -= children;
  return true;
}
