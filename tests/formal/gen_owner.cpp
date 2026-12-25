// Actual packed-gen assignment with a two-field copy and an observable
// destructor. The source may be a child of the old owner or its alias.
#include "../../src/cas/cas_bounds.h"
#include <assert.h>
extern "C" unsigned char __CPROVER_memory[];
extern unsigned char nondet_uchar();
extern int nondet_int();
extern bool nondet_bool();

struct ref_mpz_t {
  int ref_count;
};
struct gen {
  unsigned char type;
  ref_mpz_t * __ZINTptr;
};
static gen dst, src;
static bool child, destroyed;
static unsigned released_tag;
static ref_mpz_t * released;

static void copy_gen(gen & a, const gen & b) {
  assert(!destroyed);
  a.type = b.type;
  a.__ZINTptr = b.__ZINTptr;
}

static void destroy_owner(unsigned tag, void * p) {
  assert(!destroyed && p);
  released_tag = tag;
  released = (ref_mpz_t *)p;
  assert(!released->ref_count);
  destroyed = true;
  if (child && cas_counted(src.type)) {
    bool retired = cas_drop(&src.__ZINTptr->ref_count);
    assert(!retired);
  }
}
#include "../../src/cas/cas_assign.inc"

static int count() {
  int n = nondet_int();
  __CPROVER_assume(n == -1 || (n > 0 && n < (1 << 29)));
  return n;
}

void gen_owner() {
  ref_mpz_t before, after;
  int a = before.ref_count = count(), b = after.ref_count = count();
  unsigned char old = dst.type = nondet_uchar(), next = src.type = nondet_uchar();
  bool shared = nondet_bool(), self = nondet_bool();
  child = nondet_bool();
  bool owns = cas_counted(old), takes = cas_counted(next);
  __CPROVER_assume(!shared || (owns && takes && a != 1));
  __CPROVER_assume(!child || (owns && !shared && !self));
  dst.__ZINTptr = &before;
  src.__ZINTptr = shared ? &before : &after;
  if (self)
    cas_assign_gen(dst, dst);
  else
    cas_assign_gen(dst, src);
  bool last = !self && owns && a == 1;
  assert(dst.type == (self ? old : next));
  assert(dst.__ZINTptr == (self || shared ? &before : &after));
  assert(destroyed == last);
  if (last)
    assert(released_tag == old && released == &before);
  bool drop = !self && !shared && owns && a > 0;
  bool retain = !self && !shared && takes && b > 0 && !(child && last);
  assert(before.ref_count == a - (int)drop);
  assert(after.ref_count == b + (int)retain);
}
