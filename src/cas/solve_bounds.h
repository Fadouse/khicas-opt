// Shared by the CG50 solver and its machine-level contracts.
#ifndef KHICAS_SOLVE_BOUNDS_H
#define KHICAS_SOLVE_BOUNDS_H
#include "cas_bounds.h"

#if defined(FXCG) && defined(__sh__)
#define KHICAS_SOLVE_ROM __attribute__((section(".solve_rules")))
#else
#define KHICAS_SOLVE_ROM
#endif

enum {
  CAS_SOLVE_DEPTH = 64,
  CAS_SOLVE_CALLS = 24576,
  CAS_SOLVE_TREE = 64,
  CAS_SOLVE_NODES = 2048,
  CAS_SOLVE_FUNCTIONS = 12,
  CAS_SOLVE_ABS = 10,
  CAS_SOLVE_DEGREE = 192,
  CAS_SOLVE_BRANCHES = 64,
  CAS_SOLVE_MATRIX = 4096,
  CAS_SOLVE_CELLS = 16384,
  CAS_SOLVE_BITS = 262144,
  CAS_SOLVE_READY = 0,
  CAS_SOLVE_CANCELLED = 1,
  CAS_SOLVE_LIMIT = 2
};

typedef struct {
  unsigned depth, left;
  int stop;
} cas_solve_run;

// Only the outer owner starts a new run. A rejected entry owns no frame.
// Siblings share the remaining calls and the first reason for stopping.
static inline int cas_solve_enter(cas_solve_run * r, int external) {
  if (!r->depth) {
    r->left = CAS_SOLVE_CALLS;
    r->stop = CAS_SOLVE_READY;
  }
  if (!r->stop)
    r->stop = external;
  if (r->stop)
    return 0;
  if (r->depth >= CAS_SOLVE_DEPTH || !r->left) {
    r->stop = CAS_SOLVE_LIMIT;
    return 0;
  }
  --r->left;
  ++r->depth;
  return 1;
}

static inline void cas_solve_leave(cas_solve_run * r, int owner) {
  if (owner && r->depth)
    --r->depth;
}

// Guard the sum before addition. Two ILP32 factors fit exactly in uint64_t.
static inline int cas_solve_fits(unsigned used, unsigned add, unsigned width, unsigned limit) {
  if (!width)
    return 1;
  if (used > limit || add > limit - used)
    return 0;
  return (uint64_t)(used + add) * width <= limit;
}

// A vector has width zero here. A single row is a valid alternative
// spelling of one right-hand side. A matrix carries one RHS per column.
enum { RHS_INVALID, RHS_VECTOR, RHS_ROW, RHS_COLUMNS };
static inline int cas_solve_rhs(unsigned n, unsigned rows, unsigned width) {
  if (!n)
    return RHS_INVALID;
  if (rows == n)
    return width ? RHS_COLUMNS : RHS_VECTOR;
  return rows == 1 && width == n ? RHS_ROW : RHS_INVALID;
}

// Admission estimate for sxa, with the packed CG50 gen and row header.
// Only bounded scratch rows can be constructed by try_simplify_vector.
static inline unsigned cas_solve_storage(unsigned rows, unsigned vars) {
  if (vars >= CAS_SOLVE_NODES || !cas_solve_fits(vars, 1, rows, CAS_SOLVE_CELLS))
    return 0;
  return rows * ((vars + 1) * 8 + 20 + 16);
}

// Reserve for the dense reduction before the first temporary matrix.
// Charge five gen-sized planes (including integer work arrays) plus
// row headers, pivots and scratch vectors. Variable-size limbs are extra.
static inline unsigned cas_solve_workspace(unsigned rows, unsigned cols) {
  if (!rows || !cols || !cas_solve_fits(0, rows, cols, UINT_MAX / 256u))
    return 0;
  return rows * (5 * 8 * cols + 6 * (20 + 16));
}

// Admission estimates for optional dense work and materialized results.
// Zero means an unsupported shape. The estimator never expands an expression.
static inline unsigned cas_solve_coefficients(unsigned degree) {
  if (degree > CAS_SOLVE_DEGREE)
    return 0;
  unsigned side = degree + 1;
  return 2 * 8 * side * side;
}

static inline unsigned cas_solve_elimination(unsigned branches) {
  return branches > CAS_SOLVE_BRANCHES ? 0 : 4 * branches * branches * branches;
}

static inline unsigned cas_solve_result(unsigned used, unsigned add, unsigned width) {
  if (!width || !cas_solve_fits(used, add, width, CAS_SOLVE_CELLS))
    return 0;
  // Allow for the child result, the merged rows and output formatting.
  return (used + add) * width * 32;
}

// Order can be signed (reciprocal roots). Reject out-of-range values
// before taking a magnitude, including the most negative machine integer.
static inline int cas_solve_branch(unsigned * cost, int order) {
  if (!order || order < -CAS_SOLVE_BRANCHES || order > CAS_SOLVE_BRANCHES)
    return 0;
  unsigned factor = (unsigned)(order < 0 ? -order : order);
  if (*cost > CAS_SOLVE_BRANCHES / factor)
    return 0;
  *cost *= factor;
  return 1;
}

// Real signs of u with u^n = rhs. The magnitude is handled symbolically.
enum { SOLVE_NEGATIVE = 1, SOLVE_ZERO = 2, SOLVE_POSITIVE = 4 };
static inline unsigned cas_solve_signs(int n, int rhs) {
  if (n <= 0)
    return 0;
  if (!rhs)
    return SOLVE_ZERO;
  if (n % 2)
    return rhs < 0 ? SOLVE_NEGATIVE : SOLVE_POSITIVE;
  return rhs < 0 ? 0u : SOLVE_NEGATIVE | SOLVE_POSITIVE;
}

// Splitting a positive power at zero never requires its expansion.
static inline int cas_solve_dense(int sum, int split, int exponent) {
  // Unsplit powers must also fit the signed short polynomial exponent.
  int limit = sum ? CAS_SOLVE_DEGREE : SHRT_MAX;
  return !(split && exponent > 0) && (exponent > limit || exponent < -limit);
}

static inline int cas_solve_node(unsigned * left, unsigned depth) {
  if (!*left || depth >= CAS_SOLVE_TREE)
    return 0;
  --*left;
  return 1;
}

// Inverting a principal root can create an exact integer raised to
// its denominator. Units have constant size regardless of that order.
static inline int cas_solve_literal(int base, int order) {
  if (base >= -1 && base <= 1)
    return 1;
  if (order < 1 || order > CAS_SOLVE_BITS)
    return 0;
  unsigned bits = 0;
  do {
    ++bits;
    base /= 2;
  } while (base);
  return (unsigned)order <= CAS_SOLVE_BITS / bits;
}

#endif
