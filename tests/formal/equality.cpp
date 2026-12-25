// The caller owns valid Giac nodes. Payloads on wrong tags are null.
// Name contents, heads, and subexpression equality are opaque. Only their
// equality outcomes matter here, not recursive comparison or strcmp itself.
#include <assert.h>
extern "C" unsigned char __CPROVER_memory[];
extern int nondet_int();
extern unsigned char nondet_byte();
extern bool nondet_bool();

enum { _INT_ = 0, _IDNT = 6, _VECT = 7, _SYMB = 8 };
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

#include "../../src/cas/cas_visit.inc"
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
}
