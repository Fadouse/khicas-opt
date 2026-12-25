// A read at an arbitrary index returns an arbitrary tagged row. The bounds
// assertion and observation counter remain active for the whole ILP32 range.
#include <assert.h>
#include <stdint.h>
extern "C" unsigned char __CPROVER_memory[];
extern unsigned nondet_uint();
extern bool nondet_bool();
enum { _VECT = 7 };
struct vecteur;
struct gen {
  unsigned type;
  vecteur * _VECTptr;
};
static unsigned reads;
struct vecteur {
  unsigned length;
  gen * cell;
  unsigned size() const { return length; }
  const gen & operator[](unsigned i) const {
    assert(i < length);
    ++reads;
    return *cell;
  }
};
#include "../../src/cas/solve_rows.inc"

void solve_row_read() {
  vecteur outer, inner;
  gen entry;
  outer.cell = &entry;
  unsigned expected = nondet_uint(), vars = nondet_uint(), index = nondet_uint();
  outer.length = nondet_uint();
  inner.length = nondet_uint();
  entry.type = nondet_uint();
  bool present = nondet_bool();
  entry._VECTptr = present ? &inner : 0;
  const vecteur * p = solve_row_at(outer, expected, vars, index);
  bool compatible = expected == outer.length && index < outer.length;
  bool valid = compatible && present && entry.type == _VECT &&
               inner.length == (uint64_t)vars + 1;
  assert(reads == (unsigned)compatible);
  assert(p == (valid ? &inner : 0));
  if (p) {
    assert(vars < p->size());
    unsigned pivot = index < vars ? index : vars;
    assert(pivot < p->size());
    unsigned column = nondet_uint();
    __CPROVER_assume(column <= vars);
    assert(column < p->size());
    if (column < vars)
      assert(column + 1 <= vars);
  }
}
