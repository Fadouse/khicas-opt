// Compile the production preflight with an abstract tagged Giac layout.
// Unused pointers are null, so a read before the tag check is observable.
#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
// CBMC's C++ frontend needs this builtin declaration for abstract
// address expressions. All pointer and bounds checks stay enabled.
extern "C" unsigned char __CPROVER_memory[];
extern unsigned nondet_uint();
extern int nondet_int();
extern bool nondet_bool();

enum { _INT_, _IDNT, _DOUBLE_, _ZINT, _FRAC, _CPLX, _VECT, _SYMB, _OTHER };
enum { _SEQ__VECT = 1, _VECTOR__VECT = 7, _MATRIX__VECT = 11, _SORTED__VECT = 19,
       _LIST__VECT = 23 };
// All other unsigned operator ids denote an opaque call.
enum { at_plus = 1, at_prod, at_pow, at_division, at_binary_minus, at_neg,
       at_inv, at_sqrt, at_ln, at_exp, at_abs, at_sin, at_cos, at_tan, at_asin,
       at_acos, at_atan, at_sinh, at_cosh, at_tanh, at_factorial, at_equal };

struct unary_function_ptr {
  unsigned id;
  unsigned ptr() const { return id; }
  bool operator==(unsigned k) const { return k == id; }
  bool operator!=(unsigned k) const { return k != id; }
};

struct sym;
struct vecteur;
struct fraction;
struct gen {
  unsigned type, subtype;
  int val;
  sym *_SYMBptr;
  vecteur *_VECTptr;
  gen *_CPLXptr;
  fraction *_FRACptr;
  gen() : type(_INT_), subtype(0), val(0), _SYMBptr(0), _VECTptr(0), _CPLXptr(0), _FRACptr(0) {}
  bool is_symb_of_sommet(unsigned k) const;
};
struct sym {
  unary_function_ptr sommet;
  gen feuille;
};
struct fraction { gen num, den; };
struct vecteur {
  gen *data;
  unsigned length;
  unsigned size() const { return length; }
  bool empty() const { return !length; }
  const gen &operator[](unsigned i) const {
    assert(i < length);
    return data[i];
  }
};

bool gen::is_symb_of_sommet(unsigned k) const {
  return type == _SYMB && _SYMBptr->sommet == k;
}
static bool is_undef(const gen &g) { return g.val == -1; }
#include "../../src/cas/simplify_scan.inc"

void scan_head() {
  unsigned op = nondet_uint(), n = nondet_uint();
  __CPROVER_assume(n <= 3);
  gen parts[3];
  for (unsigned i = 0; i < 3; ++i)
    parts[i].val = nondet_int();
  vecteur vector;
  vector.data = &parts[0];
  vector.length = n;
  bool list = nondet_bool();
  sym root;
  root.sommet.id = op;
  if (list) {
    root.feuille.type = _VECT;
    root.feuille._VECTptr = &vector;
    root.feuille.subtype = _SEQ__VECT;
  }
  gen tree;
  tree.type = _SYMB;
  tree._SYMBptr = &root;
  bool large;
  int allowed = simplify_preflight(tree, large, true);
  // The spec uses contiguous id ranges in the model only. The production
  // matcher compares immutable operator pointers, never id ranges.
  bool arithmetic = op >= at_plus && op <= at_prod;
  bool binary = op >= at_pow && op <= at_binary_minus;
  bool unary = op >= at_neg && op <= at_factorial;
  assert(allowed == ((arithmetic && list && n) || (binary && list && n == 2) ||
                     (unary && !list)));
  bool ordinary = simplify_preflight(tree, large, false);
  assert(ordinary == (op != 0 && (!(binary || op == at_equal) || (list && n == 2))));
}

// Only arithmetic heads may introduce a sorted operand vector. Its
// children still pass the same scanner, even in a previously sorted sum.
void scan_sorted() {
  unsigned op = nondet_uint(), index = nondet_uint();
  __CPROVER_assume(index < 2);
  gen values[2], expr;
  sym hidden, root;
  hidden.sommet.id = nondet_uint();
  __CPROVER_assume(hidden.sommet.id > at_factorial);
  vecteur args;
  args.data = &values[0];
  args.length = 2;
  root.sommet.id = op;
  root.feuille.type = _VECT;
  root.feuille._VECTptr = &args;
  root.feuille.subtype = _SORTED__VECT;
  expr.type = _SYMB;
  expr._SYMBptr = &root;
  bool large;
  bool approved = op == at_plus || op == at_prod;
  assert(simplify_preflight(expr, large, true) == approved);
  assert(!simplify_preflight(root.feuille, large, true));
  assert(simplify_data_held(&root.feuille));
  values[index].type = _SYMB;
  values[index]._SYMBptr = &hidden;
  assert(!simplify_preflight(expr, large, true));
}

void scan_descendants() {
  unsigned shape = nondet_uint(), which = nondet_uint(), opaque = nondet_uint();
  __CPROVER_assume(shape < 3 && which < 2 && opaque > at_factorial);
  gen children[2];
  sym effect;
  effect.sommet.id = opaque;
  children[which].type = _SYMB;
  children[which]._SYMBptr = &effect;
  gen root;
  vecteur v;
  v.data = &children[0];
  v.length = 2;
  fraction f;
  f.num = children[0];
  f.den = children[1];
  if (shape == 0) {
    root.type = _VECT;
    root._VECTptr = &v;
  } else if (shape == 1) {
    root.type = _FRAC;
    root._FRACptr = &f;
  } else {
    root.type = _CPLX;
    root._CPLXptr = &children[0];
  }
  bool large;
  assert(!simplify_preflight(root, large, true));
  effect.sommet.id = at_neg;
  assert(simplify_preflight(root, large, true));
}

void scan_atom() {
  unsigned tag = nondet_uint(), subtype = nondet_uint();
  __CPROVER_assume(tag != _SYMB && tag != _VECT && tag != _CPLX && tag != _FRAC);
  gen x;
  x.type = tag;
  x.subtype = subtype;
  x.val = nondet_int();
  bool large;
  bool admit = simplify_preflight(x, large, true);
  assert(admit == ((tag == _INT_ && subtype == 0) || tag == _ZINT ||
                   ((tag == _DOUBLE_ || tag == _IDNT) && x.val != -1)));
}

void scan_container() {
  gen x;
  x.type = _VECT;
  x.subtype = nondet_uint();
  bool data = x.subtype == 0 || x.subtype == _LIST__VECT ||
              x.subtype == _VECTOR__VECT || x.subtype == _MATRIX__VECT;
  // No payload access is needed to dispatch a vector, even an empty one.
  assert(simplify_container(x) == data);
  assert(simplify_data_held(&x) == !data);
  x.type = nondet_uint();
  __CPROVER_assume(x.type != _SYMB && x.type != _FRAC && x.type != _VECT);
  assert(!simplify_container(x) && simplify_data_held(&x));
}

void scan_fraction() {
  // An uninspected fraction may not be compared recursively. The root
  // guard recognizes an exact half and no other integer ratio here.
  fraction f;
  f.num.val = nondet_int();
  f.den.val = nondet_int();
  f.num.type = nondet_bool() ? _ZINT : _INT_;
  f.den.type = nondet_bool() ? _ZINT : _INT_;
  sym inverse;
  inverse.sommet.id = at_inv;
  gen parts[2];
  parts[0].type = _SYMB;
  parts[0]._SYMBptr = &inverse;
  parts[1].type = _FRAC;
  parts[1]._FRACptr = &f;
  vecteur args;
  args.data = &parts[0];
  args.length = 2;
  sym power;
  power.sommet.id = at_pow;
  power.feuille.type = _VECT;
  power.feuille._VECTptr = &args;
  gen root;
  root.type = _SYMB;
  root._SYMBptr = &power;
  bool half = f.num.type == _INT_ && f.den.type == _INT_ && f.num.val == 1 && f.den.val == 2;
  assert(simplify_data_held(&root) == half);
}

void scan_cycle() {
  // A cyclic borrowed graph cannot overrun the pending-frame arrays.
  // Either the function quota or the depth limit must stop traversal.
  sym cycle;
  cycle.sommet.id = nondet_bool() ? at_sin : at_neg;
  cycle.feuille.type = _SYMB;
  cycle.feuille._SYMBptr = &cycle;
  assert(simplify_data_held(&cycle.feuille));
}

#include "../../src/cas/solve_bounds.h"
enum { at_equal2 = at_equal + 1, at_same };
#include "../../src/cas/solve_shape.inc"

void solve_shape_head() {
  gen input, child[3];
  sym head;
  vecteur args;
  args.data = &child[0];
  args.length = nondet_uint();
  __CPROVER_assume(args.length <= 3);
  unsigned op = head.sommet.id = nondet_uint();
  bool list = nondet_bool();
  if (list) {
    head.feuille.type = _VECT;
    head.feuille._VECTptr = &args;
  }
  input.type = _SYMB;
  input._SYMBptr = &head;
  bool binary = (op >= at_pow && op <= at_binary_minus) || (op >= at_equal && op <= at_same);
  bool ok = solve_shape(input);
  assert(ok == (op && (!binary || (list && args.length == 2))));
}

void solve_shape_cycle() {
  gen arg;
  sym head;
  head.sommet.id = at_neg;
  head.feuille.type = _SYMB;
  head.feuille._SYMBptr = &head;
  arg.type = _SYMB;
  arg._SYMBptr = &head;
  assert(!solve_shape(arg));
}
