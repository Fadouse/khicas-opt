// Check both sides of the production tree iterator, including all
// possible vector widths. Only entries within the node budget are needed.
#include "../../src/cas/simplify_bounds.h"
#include "../../src/cas/solve_bounds.h"
#include <assert.h>
extern "C" unsigned char __CPROVER_memory[];
extern unsigned nondet_uint();
extern bool nondet_bool();

enum { _INT_, _SYMB, _VECT, _FRAC, _CPLX };
struct vecteur;
struct sym;
struct fraction;
struct gen {
  unsigned type;
  vecteur * _VECTptr;
  sym * _SYMBptr;
  fraction * _FRACptr;
  gen * _CPLXptr;
};
struct vecteur {
  gen * cells;
  unsigned length;
  unsigned size() const { return length; }
  const gen & operator[](unsigned i) const {
    assert(i < length && i < CAS_SCAN_NODES);
    return cells[i];
  }
};
struct sym { gen feuille; };
struct fraction { gen num, den; };
#include "../../src/cas/cas_tree.inc"

static_assert(unsigned(CAS_SCAN_NODES) == unsigned(CAS_SOLVE_NODES) &&
                  unsigned(CAS_SCAN_DEPTH) <= unsigned(CAS_SOLVE_TREE),
              "both walkers fit the verification model");

void scan_enter() {
  unsigned depth = nondet_uint(), left = nondet_uint(), saved = nondet_uint();
  unsigned functions = nondet_uint(), width = nondet_uint();
  unsigned limit = nondet_bool() ? unsigned(CAS_SOLVE_TREE) : unsigned(CAS_SCAN_DEPTH);
  __CPROVER_assume(1 <= depth && depth <= limit && saved < depth);
  __CPROVER_assume(left < CAS_SCAN_NODES && functions <= CAS_FUNCTION_DEPTH && width);
  const gen * pending[unsigned(CAS_SOLVE_TREE) - 1];
  cas_frame stack[unsigned(CAS_SOLVE_TREE) - 1];
  gen cells[unsigned(CAS_SCAN_NODES)];
  vecteur v;
  v.cells = cells;
  v.length = width;
  gen parent = {_VECT, &v, 0, 0, 0};
  cas_tree tree = {{depth, left}, saved, functions};
  const gen * node = cas_tree_next(tree, &parent, pending, stack, limit);
  if (depth == limit || !left) {
    assert(!node && tree.scan.used == depth && tree.scan.left == left);
    return;
  }
  assert(node == cells && tree.scan.used == depth + 1 && tree.scan.left + 1 == left);
  assert(tree.saved == saved + (width > 1) && tree.saved < tree.scan.used);
  assert(tree.functions == functions);
  if (width > 1) {
    assert(pending[saved] == &parent && stack[saved].next == 1);
    assert(stack[saved].depth == depth && stack[saved].functions == functions);
  }
}

void scan_saved() {
  unsigned used = nondet_uint(), left = nondet_uint(), saved = nondet_uint();
  unsigned depth = nondet_uint(), functions = nondet_uint();
  unsigned index = nondet_uint(), width = nondet_uint();
  unsigned limit = nondet_bool() ? unsigned(CAS_SOLVE_TREE) : unsigned(CAS_SCAN_DEPTH);
  __CPROVER_assume(1 <= saved && saved <= depth && depth < used && used <= limit);
  __CPROVER_assume(functions <= CAS_FUNCTION_DEPTH && index && index < width);
  // Earlier siblings consumed at least index nodes in addition to the root.
  __CPROVER_assume(index < CAS_SCAN_NODES && left < CAS_SCAN_NODES - index);
  const gen * pending[unsigned(CAS_SOLVE_TREE) - 1];
  cas_frame stack[unsigned(CAS_SOLVE_TREE) - 1];
  gen cells[unsigned(CAS_SCAN_NODES)];
  vecteur v;
  v.cells = cells;
  v.length = width;
  gen parent = {_VECT, &v, 0, 0, 0};
  gen leaf = {_INT_, 0, 0, 0, 0};
  unsigned top = saved - 1;
  pending[top] = &parent;
  stack[top].next = index;
  stack[top].depth = depth;
  stack[top].functions = functions;
  cas_tree tree = {{used, left}, saved, nondet_uint()};
  const gen * node = cas_tree_next(tree, &leaf, pending, stack, limit);
  assert(tree.functions == functions);
  if (!left) {
    assert(!node && tree.scan.used == depth && !tree.scan.left);
    return;
  }
  assert(node == cells + index && tree.scan.used == depth + 1 && tree.scan.left + 1 == left);
  assert(tree.saved == top + (index + 1 < width) && tree.saved < tree.scan.used);
  if (index + 1 < width) {
    assert(pending[top] == &parent && stack[top].next == index + 1);
    assert(stack[top].next + tree.scan.left < CAS_SCAN_NODES);
    assert(stack[top].depth == depth && stack[top].functions == functions);
  }
}

void scan_single() {
  unsigned used = nondet_uint(), left = nondet_uint(), saved = nondet_uint();
  unsigned functions = nondet_uint();
  unsigned limit = nondet_bool() ? unsigned(CAS_SOLVE_TREE) : unsigned(CAS_SCAN_DEPTH);
  __CPROVER_assume(saved < used && used <= limit);
  __CPROVER_assume(left < CAS_SCAN_NODES && functions <= CAS_FUNCTION_DEPTH);
  cas_tree tree = {{used, left}, saved, functions};
  bool entered = cas_tree_unary(tree, limit);
  assert(entered == (used < limit && left != 0));
  assert(tree.scan.used == used + entered && tree.scan.left + entered == left);
  assert(tree.saved == saved && tree.functions == functions);
  if (!saved) {
    gen leaf = {_INT_, 0, 0, 0, 0};
    assert(!cas_tree_next(tree, &leaf, 0, 0, limit));
    assert(!tree.scan.used && tree.scan.left + entered == left);
  }
}
