// Machine-integer contracts for the code included by kglobal, kgen,
// yderive and zvecteur on SH4. All nondeterministic inputs are universal.
#include "../../src/cas/cas_bounds.h"
#include <assert.h>

extern unsigned nondet_uint(void);
extern int nondet_int(void);
extern signed char nondet_schar(void);

void resources(void) {
  unsigned p = nondet_uint(), sp = nondet_uint(), free = nondet_uint();
  int hit = cas_stack_alias(p);
  assert(hit == ((p >= 0x881f8000 && p < 0x88200000) || (p >= 0x8c1f8000 && p < 0x8c200000)));
  if ((p >= 0x88480000 && p < 0x88600000) || (p >= 0x8c480000 && p < 0x8c600000))
    assert(!hit);

  int64_t distance = (int64_t)p - (int64_t)sp;
  assert(cas_out_of_space(p, sp, free) == (free < 32768 || distance >= 65536));
  unsigned size = nondet_uint(), old = size;
  if (cas_push_frame(&size)) {
    assert(size == old + 1 && size > 0 && size <= CAS_MAX_DEPTH);
    assert(size - 1 < CAS_MAX_DEPTH);
  } else {
    assert(old >= CAS_MAX_DEPTH && size == old);
  }
}

void arithmetic(void) {
  int x = nondet_int();
  int64_t magnitude = x < 0 ? -(int64_t)x : (int64_t)x;
  assert(cas_magnitude(x) == magnitude);
  unsigned n = nondet_uint(), left = nondet_uint(), right = nondet_uint();
  // The largest product of two uint32_t values fits exactly in uint64_t.
  // The unbounded-integer induction for partial sums is in identities.py.
  assert(!cas_dot_fits(0, left, right));
  if (cas_dot_fits(n, left, right)) {
    assert(n > 0);
    assert((uint64_t)left * right <= INT_MAX);
    assert(((uint64_t)left * right) * n <= INT_MAX);
  }

  int order = nondet_int(), left_to_do = nondet_int();
  if (cas_derivative_step(order, left_to_do)) {
    int done = order - left_to_do;
    assert(done >= 0 && done < 256);
    int next = left_to_do - 1;
    assert(next >= 0 && next < left_to_do && next + done + 1 == order);
    if (done == 255)
      assert(!cas_derivative_step(order, next));
  } else if (0 <= left_to_do && left_to_do <= order) {
    assert(left_to_do == 0 || order - left_to_do >= 256);
  }
}

void degrees(void) {
  int m = nondet_int(), n = nondet_int();
  int count = cas_geometric_count(m, n);
  assert(count >= 0);
  if (count)
    assert(m > 0 && n > 0 && m % n == 0 && count == m / n);
  if (m <= 0 || n <= 0)
    assert(count == 0);
}

// A nonempty slice has a valid cursor and an inclusive endpoint inside
// the same array, in either direction. The span ranks successive reads.
static int valid(cas_slice s, int length) {
  if (length <= 0 || !s.step || s.pos >= (unsigned)length)
    return 0;
  return s.step < 0 ? s.span <= s.pos : s.span < (unsigned)length - s.pos;
}

void slice_start(void) {
  int length = nondet_int(), first = nondet_int(), last = nondet_int();
  int step = nondet_int(), colon = nondet_int();
  cas_slice s;
  int ok = cas_slice_init(&s, length, first, last, step, colon);
  if (ok) {
    assert(valid(s, length));
    assert(s.step == step);
    assert(s.pos == (first < 0 ? first + length : first));
    assert(s.span < (unsigned)length);
    assert(cas_magnitude(step) != 0);
  } else if (first >= 0 && first < length && last >= 0 && last < length && !colon &&
             ((step > 0 && first <= last) || (step < 0 && first >= last))) {
    assert(0);
  }
}

void slice_step(void) {
  int length = nondet_int();
  cas_slice s = {nondet_uint(), nondet_uint(), nondet_int()};
  __CPROVER_assume(valid(s, length));
  cas_slice old = s;
  if (cas_slice_next(&s)) {
    assert(valid(s, length));
    assert(s.span < old.span && s.step == old.step);
    assert(old.span - s.span == cas_magnitude(old.step));
    assert((int64_t)s.pos == (int64_t)old.pos + old.step);
  } else {
    assert(cas_magnitude(old.step) > old.span);
    assert(s.pos == old.pos && s.span == old.span);
  }
}

void repetition(void) {
  unsigned width = nondet_uint(), copies = nondet_uint(), cap = nondet_uint();
  if (cas_repeat_fits(width, copies, cap)) {
    uint64_t wanted = (uint64_t)width * copies;
    assert(wanted <= cap && wanted == width * copies);
  }
}

void lookup(void) {
  signed char token = nondet_schar();
  assert(cas_token(token) == token + (token < 0 ? 512 : 256));
  cas_range r = {nondet_uint(), nondet_uint()};
  unsigned key = nondet_uint();
  __CPROVER_assume(r.lo < r.hi && key >= r.lo && key < r.hi);
  unsigned old_width = r.hi - r.lo;
  unsigned mid = cas_middle(r);
  assert(r.lo <= mid && mid < r.hi);
  if (mid != key) {
    cas_narrow(&r, mid, key < mid ? -1 : 1);
    assert(r.lo <= key && key < r.hi);
    assert(r.hi - r.lo <= old_width / 2);
  }
  // Also show termination for keys absent from the table.
  cas_range gap = {nondet_uint(), nondet_uint()};
  __CPROVER_assume(gap.lo < gap.hi);
  old_width = gap.hi - gap.lo;
  cas_narrow(&gap, cas_middle(gap), nondet_int());
  assert(gap.lo <= gap.hi && gap.hi - gap.lo <= old_width / 2);
}

void counted_tag(void) {
  unsigned char type = (unsigned char)nondet_uint();
  assert(cas_counted(type) == (type > 1 && type != 13 && type != 21));
}

void ownership(void) {
  int count = nondet_int(), before = count;
  cas_retain(&count);
  if (before > 0 && before < INT_MAX) {
    assert(count == before + 1);
    int destroyed = cas_drop(&count);
    assert(!destroyed && count == before);
  } else {
    assert(count == before);
  }
  int last = cas_drop(&count);
  assert(last == (before == 1));
  assert(count == (before > 0 ? before - 1 : before));
  if (last) {
    assert(count == 0);
    assert(!cas_drop(&count) && count == 0);
  }
  // An assignment may acquire a child before the old container releases
  // all its copies. After those releases at least our copy remains.
  int owners = nondet_int(), copies = nondet_int();
  __CPROVER_assume(owners > 0 && owners <= (1 << 29));
  __CPROVER_assume(copies >= 0 && copies <= owners);
  count = owners;
  cas_retain(&count);
  assert(count - copies > 0);
}

void storage(void) {
  unsigned available = nondet_uint(), bytes = nondet_uint();
  assert(cas_room_for(available, bytes) == ((uint64_t)bytes + 32768 <= available));
  unsigned size = nondet_uint(), n = nondet_uint();
  if (cas_repeat_fits(size, n, 65535)) {
    unsigned requested = 4 * (size * n + 1);
    assert(requested <= 262144 && requested >= 4);
    assert(requested == 4 * ((uint64_t)size * n + 1));
  }
}
