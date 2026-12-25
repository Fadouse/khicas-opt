static bool plain_ratio(const fraction & f, cas_ratio & r) {
  if (f.num.type != _INT_ || f.den.type != _INT_ || f.num.subtype || f.den.subtype)
    return false;
  r.num = f.num.val;
  r.den = f.den.val;
  return true;
}

static gen combine_fractions(const fraction & a, const fraction & b, cas_operation op) {
  cas_ratio left, right, result;
  if (plain_ratio(a, left) && plain_ratio(b, right) && cas_combine(left, right, op, &result))
    return reduced_ratio(result);
  switch (op) {
  case CAS_ADD:
    return a + b;
  case CAS_SUB:
    return a - b;
  case CAS_MUL:
    return a * b;
  default:
    return a / b;
  }
}

// Only commutative addition and multiplication use this entry. Preserve
// operand order for every tagged or symbolic fallback.
static gen combine_integer(const gen & i, const fraction & f, cas_operation op, bool first) {
  cas_ratio right, result;
  if (i.type == _INT_ && !i.subtype && plain_ratio(f, right)) {
    cas_ratio left = {i.val, 1};
    if (cas_combine(left, right, op, &result))
      return reduced_ratio(result);
  }
  if (op == CAS_MUL)
    return first ? i * f : f * i;
  return first ? i + f : f + i;
}
