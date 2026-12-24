// Values are opaque handles. The origin label makes coincident replacements
// distinguishable and allows checking stability even with duplicate keys.
#include "../../src/cas/cas_bounds.h"
#include <assert.h>
extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);
typedef struct {
  unsigned handle, origin;
} cas_pair_item;

#define cas_pair_less(a,b) ((a).handle < (b).handle)
#define cas_pair_equal(a,b) ((a).handle == (b).handle)
#define cas_pair_swap(a,b) do { cas_pair_item tmp = (a); (a) = (b); (b) = tmp; } while (0)
static int stopped;
#define cas_pair_stop() (stopped = nondet_bool())
#include "../../src/cas/simplify_pairs.inc"

enum { N = 5 };
void align_pairs(void) {
  cas_pair_item k[N], v[N], out[N];
  unsigned n = nondet_uint(), m = nondet_uint();
  __CPROVER_assume(n <= N && m <= N);
  for (unsigned i = 0; i < N; ++i) {
    k[i].handle = nondet_uint();
    v[i].handle = nondet_uint();
    out[i].handle = nondet_uint();
    k[i].origin = i;
    v[i].origin = i + N;
    out[i].origin = 2 * N;
  }
  cas_fill_values(n ? &k[0] : 0, n, m ? &v[0] : 0, m, n ? &out[0] : 0);
  for (unsigned i = 0; i < N; ++i) {
    if (i < n) {
      assert(out[i].origin == (i < m ? i + N : i));
      assert(out[i].handle == (i < m ? v[i].handle : k[i].handle));
    } else
      assert(out[i].origin == 2 * N);
  }
  if (m != n)
    assert(!cas_order_pairs(0, n, 0, m));
}

void order_pairs(void) {
  cas_pair_item k[N], v[N];
  unsigned n = nondet_uint(), original[N], payload[N];
  __CPROVER_assume(n <= N);
  for (unsigned i = 0; i < N; ++i) {
    original[i] = k[i].handle = nondet_uint();
    payload[i] = v[i].handle = nondet_uint();
    k[i].origin = v[i].origin = i;
  }
  int ok = cas_order_pairs(k, n, v, n);
  assert(ok == !stopped);
  unsigned seen = 0;
  for (unsigned i = 0; i < N; ++i) {
    unsigned o = k[i].origin;
    assert(o == v[i].origin);
    assert(i < n ? o < n : o == i);
    assert(k[i].handle == original[o]);
    assert(v[i].handle == payload[o]);
    assert(!(seen & (1u << o)));
    seen |= 1u << o;
    if (ok && i && i < n) {
      assert(k[i-1].handle <= k[i].handle);
      if (k[i-1].handle == k[i].handle)
        assert(k[i-1].origin < o);
    }
  }
  assert(seen == (1u << N) - 1);
}

void find_pair(void) {
  cas_pair_item k[N], key = {nondet_uint(), 0};
  unsigned n = nondet_uint();
  __CPROVER_assume(n <= N);
  int expected = 0;
  for (unsigned i = 0; i < n; ++i) {
    k[i].handle = nondet_uint();
    if (i)
      __CPROVER_assume(k[i-1].handle <= k[i].handle);
    if (!expected && k[i].handle == key.handle)
      expected = (int)i + 1;
  }
  int pos = cas_find_pair(n ? &k[0] : 0, n, &key);
  assert(pos == expected);
  if (pos)
    assert(pos > 0 && (unsigned)(pos - 1) < n && k[pos - 1].handle == key.handle);
  assert(!cas_find_pair(0, UINT_MAX, 0));
}
