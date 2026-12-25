// Inductive transitions of the device solver, at full ILP32 width.
#include "../../src/cas/solve_bounds.h"
#include <assert.h>
#include <stdint.h>
extern unsigned nondet_uint(void);
extern int nondet_int(void);

static int status(void) {
  int s = nondet_int();
  __CPROVER_assume(CAS_SOLVE_READY <= s && s <= CAS_SOLVE_LIMIT);
  return s;
}

void solve_entry(void) {
  cas_solve_run r = {nondet_uint(), nondet_uint(), status()}, before = r;
  __CPROVER_assume(r.depth <= CAS_SOLVE_DEPTH && r.left <= CAS_SOLVE_CALLS);
  int external = status();
  unsigned budget = before.depth ? before.left : CAS_SOLVE_CALLS;
  int reason = before.depth && before.stop ? before.stop : external;
  int owner = cas_solve_enter(&r, external);
  assert(owner == (!reason && budget && before.depth < CAS_SOLVE_DEPTH));
  if (!owner) {
    assert(r.depth == before.depth && r.left == budget);
    assert(r.stop == (reason ? reason : CAS_SOLVE_LIMIT));
    cas_solve_leave(&r, 0);
    assert(r.depth == before.depth);
    return;
  }
  assert(r.depth == before.depth + 1 && r.depth <= CAS_SOLVE_DEPTH && !r.stop);
  assert(r.left + 1 == budget);
  // Inductive hypothesis: any balanced child may consume further calls
  // and stop execution, but never replenishes its caller's remaining fuel.
  unsigned remaining = nondet_uint();
  __CPROVER_assume(remaining <= r.left);
  r.left = remaining;
  int child = r.stop = status();
  cas_solve_leave(&r, owner);
  assert(r.depth == before.depth && r.left == remaining && r.stop == child);
  if (!before.depth) {
    assert(cas_solve_enter(&r, CAS_SOLVE_READY));
    assert(r.depth == 1 && r.left == CAS_SOLVE_CALLS - 1 && !r.stop);
  } else if (child) {
    assert(!cas_solve_enter(&r, external));
    assert(r.stop == child && r.depth == before.depth && r.left == remaining);
  }
}

void solve_tree_step(void) {
  unsigned left = nondet_uint(), old = left, depth = nondet_uint();
  int ok = cas_solve_node(&left, depth);
  assert(ok == (old && depth < CAS_SOLVE_TREE));
  if (ok) {
    assert(left + 1 == old);
    assert(depth + 1 <= CAS_SOLVE_TREE);
  } else
    assert(left == old);
}

void solve_branch(void) {
  unsigned cost = nondet_uint(), old = cost;
  int order = nondet_int();
  __CPROVER_assume(cost && cost <= CAS_SOLVE_BRANCHES);
  uint64_t factor = order < 0 ? -(int64_t)order : order;
  int ok = cas_solve_branch(&cost, order);
  assert(ok == (order && old * factor <= CAS_SOLVE_BRANCHES));
  if (ok)
    assert(cost == old * factor && cost >= old && cost <= CAS_SOLVE_BRANCHES);
  else
    assert(cost == old);
}

void solve_rows(void) {
  unsigned used = nondet_uint(), added = nondet_uint(), width = nondet_uint();
  unsigned limit = nondet_uint();
  int ok = cas_solve_fits(used, added, width, limit);
  uint64_t rows = (uint64_t)used + added;
  assert(ok == (!width || (rows <= UINT32_MAX && rows * width <= limit)));
  if (ok && width)
    assert((used + added) * width <= limit);
}

void solve_integer(void) {
  int base = nondet_int(), order = nondet_int();
  int ok = cas_solve_literal(base, order);
  uint64_t magnitude = base < 0 ? -(int64_t)base : base;
  if (magnitude <= 1) {
    assert(ok);
    return;
  }
  unsigned bits = 1;
  while ((magnitude >> bits) != 0)
    ++bits;
  assert(2 <= bits && bits <= 32);
  assert(ok == (order > 0 && (int64_t)order * bits <= CAS_SOLVE_BITS));
}

void solve_dense(void) {
  int n = nondet_int(), split = nondet_int(), sum = nondet_int();
  int64_t magnitude = n < 0 ? -(int64_t)n : n;
  int reject = cas_solve_dense(sum, split, n);
  int64_t limit = sum ? CAS_SOLVE_DEGREE : SHRT_MAX;
  assert(reject == ((!split || n <= 0) && magnitude > limit));
  if (!reject && (!split || n <= 0)) {
    assert(magnitude <= SHRT_MAX);
    assert((short)magnitude == magnitude);
  }
  if (split && n > 0)
    assert(!reject);
}

void solve_signs(void) {
  int order = nondet_int(), value = nondet_int();
  unsigned signs = cas_solve_signs(order, value);
  int positive = order > 0, even = !(order & 1);
  assert(!(signs & ~7u));
  assert(!!(signs & SOLVE_ZERO) == (positive && value == 0));
  assert(!!(signs & SOLVE_POSITIVE) == (positive && value > 0));
  assert(!!(signs & SOLVE_NEGATIVE) == (positive && (even ? value > 0 : value < 0)));
}

void solve_rhs_shape(void) {
  unsigned n = nondet_uint(), rows = nondet_uint(), width = nondet_uint();
  int shape = cas_solve_rhs(n, rows, width);
  assert((shape == RHS_VECTOR) == (n && rows == n && !width));
  assert((shape == RHS_COLUMNS) == (n && width && rows == n));
  assert((shape == RHS_ROW) == (n > 1 && rows == 1 && width == n));
  if (shape != RHS_INVALID) {
    unsigned actual = shape == RHS_ROW ? width : rows;
    unsigned i = nondet_uint();
    __CPROVER_assume(i < actual);
    assert(i < n && actual == n && n);
  } else
    assert(!n || (rows != n && (rows != 1 || width != n)));
}

void solve_storage(void) {
  unsigned rows = nondet_uint(), vars = nondet_uint();
  unsigned bytes = cas_solve_storage(rows, vars);
  uint64_t cols = (uint64_t)vars + 1;
  int accepted = rows && cols <= CAS_SOLVE_NODES && rows * cols <= CAS_SOLVE_CELLS;
  assert((bytes != 0) == accepted);
  if (accepted) {
    assert(bytes == rows * (8 * cols + 36));
    assert(bytes <= CAS_SOLVE_CELLS * 44);
    assert(vars + 1 <= CAS_SOLVE_NODES);
  }
}

void solve_workspace(void) {
  unsigned rows = nondet_uint(), cols = nondet_uint(), free = nondet_uint();
  unsigned bytes = cas_solve_workspace(rows, cols);
  uint64_t cells = (uint64_t)rows * cols;
  assert((bytes != 0) == (cells > 0 && cells <= UINT32_MAX / 256u));
  if (!bytes)
    return;
  assert(bytes == 40 * cells + (uint64_t)216 * rows);
  assert(bytes <= 256 * cells);
  assert(cas_room_for(free, bytes) == ((uint64_t)bytes + CAS_HEAP_RESERVE <= free));
}

void solve_coefficients(void) {
  unsigned n = nondet_uint();
  unsigned cost = cas_solve_coefficients(n);
  if (n <= CAS_SOLVE_DEGREE) {
    uint64_t side = (uint64_t)n + 1;
    assert(cost == 16 * side * side && cost > 0);
  } else
    assert(!cost);
}

void solve_elimination(void) {
  unsigned count = nondet_uint(), cost = cas_solve_elimination(count);
  if (count <= CAS_SOLVE_BRANCHES)
    assert(cost == (uint64_t)4 * count * count * count && cost <= 1048576);
  else
    assert(!cost);
}

void solve_result(void) {
  unsigned used = nondet_uint(), add = nondet_uint(), width = nondet_uint();
  uint64_t rows = (uint64_t)used + add;
  unsigned cost = cas_solve_result(used, add, width);
  if (rows <= CAS_SOLVE_CELLS && rows * width <= CAS_SOLVE_CELLS)
    assert(cost == rows * width * 32);
  else
    assert(!cost);
  assert(cost <= 524288);
}
