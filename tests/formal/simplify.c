// Inductive steps for the actual CG50 limits. No small-model bounds here.
#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
extern unsigned nondet_uint(void);
extern int nondet_int(void);
extern _Bool nondet_bool(void);

void scan_step(void) {
  unsigned depth = nondet_uint();
  __CPROVER_assume(1 <= depth && depth <= 64);
  cas_scan s = {nondet_uint(), nondet_uint()}, before = s;
  unsigned i = nondet_uint(), first = i, width = nondet_uint();
  __CPROVER_assume(1 <= s.used && s.used <= depth && s.left < CAS_SCAN_NODES);
  __CPROVER_assume(i <= width);
  unsigned rank = 2 * s.left + s.used;
  int action = cas_scan_step(&s, &i, width, depth);
  assert(s.used <= depth && s.left < CAS_SCAN_NODES && i <= width);
  if (action == CAS_STOP) {
    assert(first < width && (!before.left || before.used == depth));
    assert(i == first && s.used == before.used && s.left == before.left);
    return;
  }
  assert(2 * s.left + s.used < rank);
  if (action == CAS_PUSH) {
    assert(s.used >= 2 && s.used - 1 < depth);
    assert(s.used == before.used + 1 && s.left + 1 == before.left);
    assert(first < width && i == first + 1);
    // Exactly the valid indices for each of the non-vector payloads.
    if (width == 1)
      assert(!first);
    if (width == 2)
      assert(first == 0 || first == 1);
  } else {
    assert(action == CAS_POP && i == width && i == first);
    assert(s.used + 1 == before.used && s.left == before.left);
  }
}

void simplify_scope(void) {
  cas_simplify_run r = {nondet_uint(), nondet_uint(), nondet_bool()}, before = r;
  __CPROVER_assume(r.depth <= CAS_SIMPLIFY_DEPTH && r.left <= CAS_SIMPLIFY_CALLS);
  int ok = cas_simplify_enter(&r);
  if (!ok) {
    assert(before.depth && (before.refused || !before.left || before.depth == CAS_SIMPLIFY_DEPTH));
    assert(r.refused && r.depth == before.depth && before.left == r.left);
    return;
  }
  assert(0 < r.depth && r.depth <= CAS_SIMPLIFY_DEPTH && !r.refused);
  assert(before.depth + 1 == r.depth);
  assert(r.left + 1 == (before.depth ? before.left : CAS_SIMPLIFY_CALLS));
  if (before.depth)
    assert(!before.refused && r.left < before.left);
  // The induction hypothesis of a balanced subtree. Its failure flag and
  // remaining budget are arbitrary, except that calls cannot mint fuel.
  unsigned remaining = nondet_uint();
  __CPROVER_assume(remaining <= r.left);
  r.left = remaining;
  int nested_error = r.refused = nondet_bool(), cancel = nondet_bool();
  int publish = cas_simplify_leave(&r, cancel);
  assert(r.depth == before.depth && r.left == remaining);
  assert(publish == !(nested_error || cancel));
  assert(r.refused == !publish);
  if (before.depth && !publish)
    assert(!cas_simplify_enter(&r));
  if (!before.depth) {
    assert(cas_simplify_enter(&r));
    assert(r.left == CAS_SIMPLIFY_CALLS - 1 && r.depth == 1 && !r.refused);
  }
}

void memo_slot(void) {
  cas_memo m = {nondet_uint(), nondet_uint()}, old = m;
  __CPROVER_assume(m.size <= CAS_MEMO_SIZE && m.next < CAS_MEMO_SIZE);
  __CPROVER_assume(m.size == CAS_MEMO_SIZE || m.size == m.next);
  unsigned slot = cas_memo_slot(&m);
  assert(slot < CAS_MEMO_SIZE && slot < m.size);
  assert(m.next < CAS_MEMO_SIZE && m.size <= CAS_MEMO_SIZE);
  assert(m.size == CAS_MEMO_SIZE || m.next == m.size);
  assert(m.size >= old.size && m.size <= old.size + 1);
  // Before the cache fills, every newly readable slot is the one written.
  unsigned j = nondet_uint();
  if (j < m.size)
    assert(j < old.size || j == slot);
  assert(slot == old.next && m.next == (slot == CAS_MEMO_SIZE - 1 ? 0 : slot + 1));
}

void shift_limits(void) {
  int old = nondet_int(), delta = nondet_int(), n = nondet_int();
  int moved = cas_rebase_shift(old, delta);
  int64_t exact = (int64_t)old - delta;
  assert((moved >= 0) == (old >= 0 && delta <= 0 && exact <= CAS_SHIFT_LIMIT));
  if (moved >= 0)
    assert(moved == exact && moved <= CAS_SHIFT_LIMIT);
  unsigned left = nondet_uint(), initial = left;
  __CPROVER_assume(left <= CAS_SHIFT_LIMIT);
  if (cas_take_shift(&left, n)) {
    assert(n >= 0 && (unsigned)n <= initial && left + (unsigned)n == initial);
    if (n)
      assert(left < initial && n - 1 >= 0);
  } else
    assert(left == initial && (n < 0 || (unsigned)n > left));
}

void expansion(void) {
  unsigned a = nondet_uint(), b = nondet_uint();
  __CPROVER_assume(a <= CAS_TERM_LIMIT && b <= CAS_TERM_LIMIT);
  int prod = nondet_bool(), sum = nondet_bool();
  unsigned out = cas_term_fold(a, b, prod, sum);
  uint64_t true_count = prod ? (uint64_t)a * b : sum ? (uint64_t)a + b : a > b ? a : b;
  assert(out == (true_count > 256 ? 257 : true_count));
  assert(out <= CAS_TERM_LIMIT);
}

void powers(void) {
  unsigned base = nondet_uint();
  __CPROVER_assume(base <= CAS_TERM_LIMIT);
  int exponent = nondet_int();
  int64_t degree = exponent < 0 ? -(int64_t)exponent : exponent;
  unsigned p = cas_power_terms(base, exponent);
  assert(1 <= p && p <= CAS_TERM_LIMIT);
  if (base <= 1 || degree == 0)
    assert(p == 1);
  else if (degree >= 9)
    assert(p == 257);
  else {
    // Independent 64-bit reference, for all unsaturated degrees. For
    // base > 256 the answer saturates at the first multiplication.
    if (base > 256)
      assert(p == 257);
    else {
      uint64_t exact = 1;
      for (int i = 0; i < degree; ++i) {
        if (exact > 256)
          break;
        exact *= base;
      }
      assert(p == (exact > 256 ? 257 : exact));
    }
  }
}

void degrees_and_shape(void) {
  int q = nondet_int(), e = nondet_int();
  int64_t true_degree = (int64_t)q * e;
  int d = cas_common_degree(q, e);
  assert(d == (q > 0 && e > 0 && true_degree <= 256 ? true_degree : 0));
  if (d)
    assert(d > 0 && d <= 256 && d / e == q && d % e == 0);
  unsigned rows = nondet_uint(), cols = nondet_uint();
  int ok = cas_rectangular(rows, cols);
  assert(ok == (rows && cols && (uint64_t)rows * cols <= CAS_SCAN_NODES));
  if (ok) {
    assert(rows * cols <= CAS_SCAN_NODES);
    unsigned i = nondet_uint(), j = nondet_uint();
    __CPROVER_assume(i < rows && j < cols);
    assert(i * cols + j < rows * cols && j * rows + i < rows * cols);
  }
}

void list_budget(void) {
  cas_scan s = {nondet_uint(), nondet_uint()}, old = s;
  __CPROVER_assume(s.used <= CAS_SIMPLIFY_DEPTH && s.left <= CAS_SCAN_NODES);
  unsigned n = nondet_uint();
  int entered = cas_list_take(&s, n);
  if (!entered) {
    assert(s.used == old.used && s.left == old.left);
    assert(!n || n > old.left || old.used == CAS_SIMPLIFY_DEPTH);
    return;
  }
  assert(0 < s.used && s.used <= CAS_SIMPLIFY_DEPTH && s.used == old.used + 1);
  assert(s.left < old.left && s.left + n == old.left && n > 0);
  unsigned bytes = 8 * n + 24 + 16, available = nondet_uint();
  assert(bytes == (uint64_t)8 * n + 24 + 16 && bytes <= 16424);
  if (cas_room_for(available, bytes))
    assert((uint64_t)bytes + CAS_HEAP_RESERVE <= available);
  unsigned nested = nondet_uint();
  __CPROVER_assume(nested <= s.left);
  s.left -= nested;
  int complete = nondet_bool();
  assert(cas_list_release(&s, complete) == complete);
  assert(s.used == old.used && s.left + n + nested == old.left);
}

void pair_bounds(void) {
  unsigned n = nondet_uint(), j = nondet_uint();
  __CPROVER_assume(n >= 2 && j < n);
  if (j + 1 < n) {
    unsigned next = j + 1;
    assert(next > j && next < n && n - next < n - j);
  }
  cas_range range = {nondet_uint(), nondet_uint()};
  unsigned first = nondet_uint();
  __CPROVER_assume(range.lo < range.hi && range.hi <= n);
  __CPROVER_assume(range.lo <= first && first <= range.hi);
  unsigned span = range.hi - range.lo, mid = cas_middle(range);
  assert(range.lo <= mid && mid < range.hi && mid < n);
  // The lower bound may be n when the key is larger than every entry.
  cas_narrow(&range, mid, mid < first ? 1 : -1);
  assert(range.lo <= first && first <= range.hi && range.hi <= n);
  assert(range.hi - range.lo < span);
  if (n <= INT_MAX) {
    int position = (int)j + 1;
    assert(position >= 1 && (unsigned)(position - 1) == j);
  }
}

extern double nondet_double(void);
void branch_index(void) {
  double rounded = nondet_double();
  int index = nondet_int(), saved = index;
  int finite_range = rounded <= INT_MAX && rounded >= -INT_MAX;
  if (cas_branch_index(rounded, &index)) {
    assert(finite_range && index >= -INT_MAX && index <= INT_MAX);
    // For the already rounded input this is exact. The stronger contract
    // also covers non-integral values and verifies truncation toward zero.
    double back = (double)index;
    if (rounded < 0)
      assert(back >= rounded && back - 1.0 < rounded);
    else
      assert(back <= rounded && back + 1.0 > rounded);
  } else
    assert(!finite_range && saved == index);
}

void retries(void) {
  cas_simplify_run r = {nondet_uint(), nondet_uint(), nondet_bool()}, old = r;
  __CPROVER_assume(r.depth && r.depth <= CAS_SIMPLIFY_DEPTH && r.left <= CAS_SIMPLIFY_CALLS);
  if (cas_simplify_charge(&r)) {
    assert(!old.refused && old.left && r.left + 1 == old.left);
    assert(!r.refused && r.left < CAS_SIMPLIFY_CALLS);
    unsigned k = nondet_uint();
    __CPROVER_assume(k <= CAS_SIMPLIFY_CALLS - old.left);
    assert(k + 1 <= CAS_SIMPLIFY_CALLS && k + 1 <= INT_MAX);
  } else {
    assert(r.refused && r.left == old.left && (old.refused || !old.left));
    assert(!cas_simplify_charge(&r));
  }
  assert(r.depth == old.depth);
}

void trig_split(void) {
  int exponent = nondet_int();
  cas_trig_power p = cas_split_power(exponent);
  assert(-1 <= p.remainder && p.remainder <= 1);
  assert(2 * p.half + p.remainder == exponent);
  assert(p.remainder == 0 || ((p.remainder < 0) == (exponent < 0)));
  int reciprocal = -p.half;
  assert(-2 * (int64_t)reciprocal + p.remainder == exponent);
}

void scratch_span(void) {
  unsigned a = nondet_uint(), bytes = nondet_uint();
  uint64_t end = (uint64_t)a + bytes;
  int overlap = (a < 0x88200000u && end > 0x881f8000u) ||
                (a < 0x8c200000u && end > 0x8c1f8000u);
  int ok = cas_scratch_span(a, bytes);
  assert(ok == (a && a % 4 == 0 && bytes && bytes <= 16384 &&
                end <= 0x100000000ull && !overlap));
  if (ok) {
    unsigned j = nondet_uint();
    __CPROVER_assume(j < bytes);
    assert(!cas_stack_alias(a + j));
  }
}
