// Compile the real C++ entry points with opaque generic arithmetic.
// The machine kernel may succeed or decline independently of the inputs.
// exact.c checks when it may actually succeed and what it then computes.
#include <assert.h>
#include "../../src/cas/cas_exact.h"
extern bool nondet_bool();
extern int nondet_int();
extern signed char nondet_subtype();
extern unsigned char nondet_byte();
extern unsigned nondet_uint();
extern "C" unsigned char __CPROVER_memory[];

enum { _INT_ = 0 };
struct gen {
  unsigned char type;
  signed char subtype;
  int val;
};
struct fraction { gen num, den; };

static fraction a, b;
static gen integer;
static bool accepted;
static cas_ratio returned, lhs, rhs;
static unsigned tried, committed, fallback;
static cas_operation requested;

static gen scalar(int v) {
  gen r = {0, 0, v};
  return r;
}
static gen arbitrary() {
  gen r = {nondet_byte(), nondet_subtype(), nondet_int()};
  return r;
}
static bool plain(const gen & n) { return !n.type && !n.subtype; }
static bool ordinary(const fraction & f) { return plain(f.num) && plain(f.den); }

static int attempt(cas_ratio left, cas_ratio right, cas_operation op, cas_ratio * output) {
  ++tried;
  lhs = left;
  rhs = right;
  requested = op;
  if (accepted)
    *output = returned;
  return accepted;
}
static gen reduced_ratio(cas_ratio p) {
  ++committed;
  assert(accepted && p.num == returned.num && p.den == returned.den);
  return scalar(20);
}
static gen generic(int kind) {
  ++fallback;
  return scalar(kind);
}
#define PAIR_OP(symbol, code) \
  static gen operator symbol(const fraction & l, const fraction & r) { \
    assert(&l == &a && &r == &b); \
    return generic(code); \
  }
PAIR_OP(+, 0)
PAIR_OP(-, 1)
PAIR_OP(*, 2)
PAIR_OP(/, 3)
#define MIX_OP(symbol, code) \
  static gen operator symbol(const gen & i, const fraction & f) { \
    assert(&i == &integer && &f == &b); \
    return generic(code); \
  } \
  static gen operator symbol(const fraction & f, const gen & i) { \
    assert(&i == &integer && &f == &b); \
    return generic(code + 1); \
  }
MIX_OP(+, 4)
MIX_OP(*, 6)
#define cas_combine attempt
#include "../../src/cas/cas_fraction_dispatch.inc"
#undef cas_combine

static void prepare() {
  integer = arbitrary();
  a.num = arbitrary();
  a.den = arbitrary();
  b.num = arbitrary();
  b.den = arbitrary();
  accepted = nondet_bool();
  returned.num = nondet_int();
  returned.den = nondet_int();
}

void dispatch_pair() {
  prepare();
  unsigned code = nondet_uint();
  __CPROVER_assume(code <= 3);
  gen out = combine_fractions(a, b, (cas_operation)code);
  bool valid = ordinary(a) && ordinary(b);
  assert(tried == valid && committed == (valid && accepted) && fallback == !committed);
  assert(out.val == (committed ? 20 : (int)code));
  if (tried) {
    assert(requested == code && lhs.num == a.num.val && lhs.den == a.den.val);
    assert(rhs.num == b.num.val && rhs.den == b.den.val);
  }
}

void dispatch_integer() {
  prepare();
  bool first = nondet_bool(), mul = nondet_bool();
  gen out = combine_integer(integer, b, mul ? CAS_MUL : CAS_ADD, first);
  bool valid = plain(integer) && ordinary(b);
  assert(tried == valid && committed == (valid && accepted) && fallback == !committed);
  assert(out.val == (committed ? 20 : (mul ? 6 : 4) + !first));
  if (tried) {
    assert(requested == (mul ? CAS_MUL : CAS_ADD));
    assert(lhs.num == integer.val && lhs.den == 1);
    assert(rhs.num == b.num.val && rhs.den == b.den.val);
  }
}
