// Compile the CG50 construction and commit path with zero-initialized cells.
// Model a missing outer owner, a failure at any row, and arbitrary components.
#include <assert.h>
#include <limits.h>
extern "C" unsigned char __CPROVER_memory[];
extern unsigned nondet_uint();
extern int nondet_int();
#define KHICAS_OWNER_SLOTS
struct vecteur;
typedef vecteur ref_vecteur;
typedef vecteur matrice;
struct gen {
  int val;
  vecteur * _VECTptr;
  gen() : val(0), _VECTptr(0) {}
  gen(int n) : val(n), _VECTptr(0) {}
  gen(vecteur * row) : val(0), _VECTptr(row) {}
};
struct vecteur {
  unsigned length;
  gen * data;
  unsigned size() const { return length; }
  gen & operator[](unsigned i) const {
    assert(i < length);
    return data[i];
  }
  void swap(vecteur & other) {
    gen * p = data;
    unsigned n = length;
    data = other.data;
    length = other.length;
    other.data = p;
    other.length = n;
  }
};
static unsigned requests, failure;
static vecteur headers[4];
static gen storage[4][4];
static ref_vecteur * try_simplify_vector(unsigned n) {
  assert(requests < 4 && n && n <= 4);
  if (requests == failure)
    return 0;
  vecteur * p = &headers[requests];
  p->data = storage[requests++];
  p->length = n;
  return p;
}
#include "../../src/cas/solve_augmented.inc"

void augmented(void) {
  unsigned n = nondet_uint();
  __CPROVER_assume(n <= 3);
  failure = nondet_uint();
  gen old[1], values[3];
  old[0].val = 19;
  vecteur res, x;
  res.length = 1;
  res.data = old;
  x.data = values;
  x.length = nondet_uint();
  for (unsigned i = 0; i < n; ++i)
    values[i].val = nondet_int();
  bool ok = solve_augmented(res, x, n);
  assert(ok == (n && x.length == n && failure > n));
  if (!ok) {
    assert(res.length == 1 && res.data == old && res[0].val == 19);
    return;
  }
  assert(res.length == n && requests == n + 1);
  unsigned i = nondet_uint(), j = nondet_uint();
  __CPROVER_assume(i < n && j < n);
  vecteur & row = *res[i]._VECTptr;
  assert(row.length == n + 1);
  assert(row[j].val == (int)(i == j));
  assert(row[n].val == x[i].val);
}
