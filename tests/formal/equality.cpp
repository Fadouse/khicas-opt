// The caller owns valid Giac nodes. Payloads on wrong tags are null.
// Name contents, heads, and subexpression equality are opaque. Only their
// equality outcomes matter here, not recursive comparison or strcmp itself.
#include <assert.h>
extern "C" unsigned char __CPROVER_memory[];
extern int nondet_int();
extern unsigned char nondet_byte();
extern bool nondet_bool();

enum { _INT_ = 0, _ZINT = 2, _IDNT = 6, _VECT = 7, _SYMB = 8 };
struct identifier { const int * id_name; };
struct symbol { int sommet, feuille; };
struct gen {
  unsigned char type;
  int val;
  identifier * _IDNTptr;
  symbol * _SYMBptr;
};
static int name_cmp(const int * a, const int * b) {
  return *a == *b ? 0 : 1;
}
static bool delegated, oracle;
static int context;
#define GIAC_CONTEXT const int * contextptr
static bool equal_general(const gen & a, const gen & b, GIAC_CONTEXT) {
  assert(!delegated && contextptr == &context);
  delegated = true;
  return oracle;
}
#define strcmp name_cmp
#include "../../src/cas/cas_equal.inc"
#undef strcmp
#include "../../src/cas/cas_visit.inc"

void equality() {
  int u = nondet_int(), v = nondet_int();
  bool same_name = nondet_bool(), same_tree = nondet_bool();
  identifier m = {&u}, n = {same_name ? &u : &v};
  symbol s = {nondet_int(), nondet_int()}, t = {nondet_int(), nondet_int()};
  unsigned char x = nondet_byte(), y = nondet_byte();
  gen a = {x, nondet_int(), x == 6 ? &m : 0, x == 8 ? &s : 0};
  gen b = {y, nondet_int(), y == 6 ? &n : 0, y == 8 ? (same_tree ? &s : &t) : 0};
  oracle = nondet_bool();
  bool result = operator_equal(a, b, &context);
  // contains(v, b) can skip such a leaf without consulting a callback.
  if (x == _INT_ && cas_visit_identifier(y))
    assert(!result && !delegated);
  // Independent list of the exact pairs that cannot invoke a conversion,
  // user overload, vector comparison, type token or other general case.
  switch ((unsigned)x * 256 + y) {
  case 0x0000:
    assert(!delegated && result == (a.val == b.val));
    break;
  case 0x0606:
    assert(!delegated && result == (same_name || u == v));
    break;
  case 0x0808:
    assert(!delegated && result == (same_tree || (s.sommet == t.sommet && s.feuille == t.feuille)));
    break;
  case 0x0006: case 0x0007: case 0x0008:
  case 0x0600: case 0x0607: case 0x0608:
  case 0x0700: case 0x0706: case 0x0708:
  case 0x0800: case 0x0806: case 0x0807:
    assert(!delegated && !result);
    break;
  default:
    assert(delegated && result == oracle);
  }
}

// Size is arbitrary. Any access to a missing operand or payload on the
// wrong tag fails before the projection can return.
struct operand_list;
struct operand {
  unsigned char type;
  operand_list * data;
  operand_list * ref_VECTptr() const { return data; }
};
struct operand_list {
  unsigned length;
  operand base, exponent;
  unsigned size() const { return length; }
  operand & operator[](unsigned i) {
    assert(i == 1 && i < length);
    return exponent;
  }
  operand & front() {
    assert(length);
    return base;
  }
};
extern unsigned nondet_uint();

void visit_tags() {
  unsigned char t = nondet_byte();
  assert(cas_visit_identifier(t) == (t == 6 || t == 7 || t == 8));
  assert(cas_visit_operator(t) == (t == 7 || t == 8));
  // lvar can inspect identifiers, symbols, vectors, fractions, modular
  // pairs and sparse polynomials. has_num_coeff and is_undef both return
  // false for every _INT_, including those with a nonzero subtype.
  if (t == 6 || t == 7 || t == 8 || t == 9 || t == 10 || t == 15)
    assert(cas_visit_variable(t));
  assert(cas_visit_coefficient(t) == (t != 0));
  assert(cas_unit_weight(t) == (t == 0 || t == 1 || (3 <= t && t <= 6)));
  if (cas_program_scalar(t)) {
    assert(t != 7 && t != 8 && t != 12 && t != 13);
    assert(t <= 6 && (!cas_visit_variable(t) || t == 6));
#ifdef GIAC_HAS_STO_38
    assert(t != 6);
#endif
  }
  unsigned left = nondet_uint(), budget = left;
  unsigned depth = nondet_uint(), children = nondet_uint();
  bool ok = cas_program_descend(left, depth, children);
  assert(ok == (depth != 0 && children <= budget));
  if (ok)
    assert(depth - 1 < depth && left <= budget && budget - left == children);
  else
    assert(left == budget);
  operand_list v;
  v.length = nondet_uint();
  v.exponent.type = nondet_byte();
  operand args;
  args.type = t;
  args.data = t == 7 ? &v : 0;
  bool project = t == 7 && v.length >= 2 && !v.exponent.type;
  assert(cas_lvar_power(args) == (project ? &v.base : 0));
}

// Sequence arguments can carry type tags, packed numeric subtypes or
// commands. Check both accesses before allowing a caller to borrow them.
struct item {
  unsigned char type, subtype;
};
struct arguments {
  unsigned length;
  item * data;
  unsigned size() const { return length; }
  const item & front() const {
    assert(length == 2);
    return data[0];
  }
  const item & back() const {
    assert(length == 2);
    return data[1];
  }
};

void integer_pair() {
  item cells[2];
  arguments v;
  v.data = cells;
  v.length = nondet_uint();
  cells[0].type = nondet_byte();
  cells[0].subtype = nondet_byte();
  cells[1].type = nondet_byte();
  cells[1].subtype = nondet_byte();
  unsigned fields = cells[0].type | cells[0].subtype | cells[1].type | cells[1].subtype;
  assert(cas_integer_pair(v) == (v.length == 2 && fields == 0));
}

void natural_identifier() {
  struct value {
    unsigned char type, subtype;
    int val;
  };
  value n = {nondet_byte(), nondet_byte(), nondet_int()};
  value x = {nondet_byte(), nondet_byte(), nondet_int()};
  bool use = cas_natural_identifier(n, x);
#ifdef GIAC_HAS_STO_38
  assert(!use);
#else
  assert(use == (n.type == 0 && !n.subtype && n.val >= 0 && x.type == 6 && !x.subtype));
  if (use && n.val > 1)
    assert(-n.val < 0);
#endif
}
