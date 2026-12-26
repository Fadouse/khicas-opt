// The shape tests use the same numeric tag boundary as the packed gen.
// Each opaque leaf supplies the full unsigned cost returned by taille.
#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
extern "C" unsigned char __CPROVER_memory[];
extern unsigned nondet_uint();

enum { _INT_, _DOUBLE_, _ZINT, _REAL, _CPLX, _POLY, _IDNT, _VECT, _SYMB, _OTHER };
enum { at_pow = 1, at_sqrt, at_ln, at_abs, at_atan, at_sin, at_cos, at_surd, at_NTHROOT,
       at_inv, at_division, at_plus, at_prod, at_neg };
typedef unsigned unary_function_ptr;
struct sym;
struct vecteur;
struct gen {
  unsigned type, cost;
  sym * _SYMBptr;
  vecteur * _VECTptr;
};
struct sym {
  unsigned sommet;
  gen feuille;
};
typedef const gen * const_iterateur;
struct vecteur {
  gen * data;
  unsigned length;
  const_iterateur begin() const { return data; }
  const_iterateur end() const { return data + length; }
};
static unsigned taille(const gen & g, unsigned limit) {
  assert(limit == 257 && g.type != _SYMB && g.type != _VECT);
  assert(g.type == _ZINT || g.type > _IDNT);
  return g.cost;
}
#include "../../src/cas/cas_visit.inc"
#include "../../src/cas/simplify_ops.inc"

void summary_operators() {
  unsigned op = nondet_uint(), m = simplify_op_bit(op);
  assert(m <= 255);
  assert(bool(m & op_power) == (op == at_pow));
  assert(bool(m & op_sqrt) == (op == at_sqrt));
  assert(bool(m & op_log) == (op == at_ln));
  assert(bool(m & op_abs) == (op == at_abs));
  assert(bool(m & op_atan) == (op == at_atan));
  assert(bool(m & op_sincos) == (op == at_sin || op == at_cos));
  assert(bool(m & op_root) == (op == at_surd || op == at_NTHROOT));
  assert(bool(m & op_quotient) == (op == at_inv || op == at_division));
}

static gen leaf() {
  gen v = {nondet_uint(), nondet_uint(), 0, 0};
  __CPROVER_assume(v.type <= 255 && v.type != _VECT && v.type != _SYMB);
  return v;
}

static uint64_t cost(const gen & v) {
  if (v.type == _ZINT || v.type > _IDNT)
    return uint64_t(v.cost);
  return 1;
}

void summary_walk() {
  // The right argument must still be visited after a large left argument.
  // Vary both widths independently, including empty and shared subtrees.
  gen cells[2] = {leaf(), leaf()};
  vecteur tail;
  tail.data = cells;
  tail.length = nondet_uint();
  __CPROVER_assume(tail.length <= 2);
  sym inner = {nondet_uint(), {_VECT, 0, 0, &tail}};
  sym outer = {nondet_uint(), {_SYMB, 0, &inner, 0}};
  gen pair[2] = {cells[0], {_SYMB, 0, &outer, 0}};
  vecteur args;
  args.data = pair;
  args.length = nondet_uint();
  __CPROVER_assume(args.length <= 2);
  sym head = {nondet_uint(), {_VECT, 0, 0, &args}};
  gen input = {_SYMB, 0, &head, 0};
  unsigned flags = nondet_uint(), initial = flags;
  unsigned size = simplify_summary(input, flags);
  unsigned expected = initial | simplify_op_bit(head.sommet);
  uint64_t weight = 1;
  if (args.length)
    weight += cost(cells[0]);
  if (args.length == 2) {
    expected |= simplify_op_bit(inner.sommet) | simplify_op_bit(outer.sommet);
    weight += 2;
    if (tail.length)
      weight += cost(cells[0]);
    if (tail.length == 2)
      weight += cost(cells[1]);
  }
  unsigned threshold = nondet_uint();
  __CPROVER_assume(threshold <= 256);
  assert(flags == expected);
  assert((size <= threshold) == (weight <= threshold));
  assert(size <= 3 + 3 * 257);
}
