// Opaque syntax, protected status, reduction results and interruptions
// are all symbolic. Observe calls as well as the published values.
#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);
enum { N = 7 };

typedef struct {
  unsigned identity, value, reduced;
  _Bool protected, fails;
} cas_list_item;
typedef struct {
  unsigned polls, cancel_at, calls[N];
} cas_list_context;

static int cas_list_stopped(cas_list_context *ctx) {
  return ctx->polls++ >= ctx->cancel_at;
}
static int cas_list_protected(const cas_list_item *item, cas_list_context *ctx) {
  return item->protected;
}
static int cas_list_reduce(const cas_list_item *item, cas_list_item *dest, cas_list_context *ctx) {
  assert(!item->protected && item->identity < N);
  ++ctx->calls[item->identity];
  *dest = *item;
  dest->value = item->reduced;
  return !item->fails;
}
#include "../../src/cas/simplify_list.inc"

void list_map(void) {
  unsigned n = nondet_uint();
  __CPROVER_assume(n <= N);
  cas_list_item items[N], scratch[N];
  cas_list_context ctx = {0, nondet_uint(), {0}};
  // n polls before writes plus one after the final reduction.
  int expected = ctx.cancel_at > n;
  unsigned limit = n < ctx.cancel_at ? n : ctx.cancel_at;
  for (unsigned i = 0; i < N; ++i) {
    items[i].identity = i;
    items[i].value = nondet_uint();
    items[i].reduced = nondet_uint();
    items[i].protected = nondet_bool();
    items[i].fails = nondet_bool();
    scratch[i].identity = N;
    if (i < n && items[i].fails && !items[i].protected) {
      expected = 0;
      if (limit > i)
        limit = i + 1;
    }
  }
  int commit = cas_map_list(items, n, scratch, n, &ctx);
  assert(commit == expected);
  const cas_list_item *published = commit ? &scratch[0] : &items[0];
  for (unsigned i = 0; i < N; ++i) {
    assert(ctx.calls[i] == (i < limit && !items[i].protected));
    if (i >= limit)
      assert(scratch[i].identity == N);
    if (i < n) {
      assert(published[i].identity == i);
      if (!commit || items[i].protected)
        assert(published[i].value == items[i].value);
      else
        assert(published[i].value == items[i].reduced);
    }
  }
}

void list_invalid(void) {
  unsigned n = nondet_uint(), capacity = nondet_uint();
  __CPROVER_assume(n != capacity || n > CAS_SCAN_NODES);
  assert(!cas_map_list(0, n, 0, capacity, 0));
}
