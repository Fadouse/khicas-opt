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

enum { _INT_ = 0, _FRAC = 10 };
struct fraction;
struct gen {
  unsigned char type;
  signed char subtype;
  int val;
  const fraction * _FRACptr;
};
struct fraction { gen num, den; };

static fraction a, b;
static gen integer;
static bool accepted, real_kernel;
static cas_ratio returned, lhs, rhs;
static unsigned tried, committed, fallback;
static cas_operation requested;

static gen scalar(int v) {
  gen r = {0, 0, v, 0};
  return r;
}
static gen arbitrary() {
  gen r = {nondet_byte(), nondet_subtype(), nondet_int(), 0};
  return r;
}
static bool plain(const gen & n) { return !n.type && !n.subtype; }
static bool ordinary(const fraction & f) { return plain(f.num) && plain(f.den); }

static int attempt(cas_ratio left, cas_ratio right, cas_operation op, cas_ratio * output) {
  ++tried;
  lhs = left;
  rhs = right;
  requested = op;
  if (real_kernel)
    return cas_combine(left, right, op, output);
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
// The exact gcd and narrowing contracts are checked separately. Give
// this dispatcher arbitrary success and refusal at both boundaries.
static unsigned divisor, examined;
static unsigned common(unsigned num, unsigned den) {
  ++examined;
  assert(b.den.val > 1 && b.num.val != INT_MIN);
  assert(den == (unsigned)b.den.val);
  assert(num == (unsigned)(b.num.val < 0 ? -b.num.val : b.num.val));
  return divisor;
}
#define cas_common common
#define cas_combine attempt
#include "../../src/cas/cas_fraction_dispatch.inc"
#undef cas_combine
#undef cas_common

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

void dispatch_order() {
  prepare();
  gen x = arbitrary(), y = arbitrary();
  x._FRACptr = x.type == _FRAC ? &b : 0;
  y._FRACptr = y.type == _FRAC ? &b : 0;
  divisor = nondet_uint();
  bool divide = nondet_bool();
  cas_operation op = divide ? CAS_DIV : CAS_SUB;
  cas_ratio saved = {nondet_int(), nondet_int()}, result = saved;
  bool ok = ordered_ratio(x, y, op, result);
  bool first = x.type == _INT_ && y.type == _FRAC;
  bool second = x.type == _FRAC && y.type == _INT_;
  bool valid = (first || second) && !x.subtype && !y.subtype && ordinary(b) &&
               b.den.val > 1 && b.num.val != INT_MIN;
  assert(tried == valid);
  assert(examined == (valid && accepted));
  if (tried) {
    assert(requested == op);
    assert(lhs.num == (first ? x.val : b.num.val));
    assert(lhs.den == (first ? 1 : b.den.val));
    assert(rhs.num == (first ? b.num.val : y.val));
    assert(rhs.den == (first ? b.den.val : 1));
  }
  assert(ok == (valid && divisor == 1 && accepted));
  if (ok)
    assert(result.num == returned.num && result.den == returned.den);
  else
    assert(result.num == saved.num && result.den == saved.den);
}

// Exercise the real products and narrowing checks. A rejected trial,
// including a zero divisor or overflow, keeps the caller's prior output.
void dispatch_domain() {
  prepare();
  real_kernel = true;
  divisor = nondet_uint();
  integer.type = _INT_;
  integer.subtype = 0;
  b.num.type = b.den.type = _INT_;
  b.num.subtype = b.den.subtype = 0;
  gen f = {_FRAC, 0, 0, &b};
  bool first = nondet_bool(), divide = nondet_bool();
  cas_operation op = divide ? CAS_DIV : CAS_SUB;
  cas_ratio saved = {nondet_int(), nondet_int()}, result = saved;
  bool ok = first ? ordered_ratio(integer, f, op, result)
                  : ordered_ratio(f, integer, op, result);
  if (!ok) {
    assert(result.num == saved.num && result.den == saved.den);
    return;
  }
  assert(integer.val != INT_MIN && b.num.val != INT_MIN && b.den.val > 1 && divisor == 1);
  assert(!divide || (first ? b.num.val : integer.val));
  assert(result.num != INT_MIN && result.den != INT_MIN && result.den);
  if (!divide)
    assert(result.den == b.den.val);
  else if (first)
    assert(result.den == b.num.val);
  else
    assert(result.num == b.num.val);
}
