// Use the real C++ call boundary and RAII restorers with an opaque scalar
// core. CG50 has no exceptions. The core can refuse, cancel, or succeed.
#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
extern unsigned nondet_uint();
extern int nondet_int();
extern bool nondet_bool();
#define FXCG
#define GINT_MALLOC
#define NO_STDEXCEPT
#define GIAC_CONTEXT const int *contextptr
typedef unsigned gen;
static bool ctrl_c, interrupted;
#include "../../src/cas/simplify_control.inc"

static int steps, mode;
static bool complex_mode;
static bool called, failed, cancel;
static unsigned replacement;
static gen arbitrary_core(const gen &input, GIAC_CONTEXT) {
  called = true;
  simplify_setting<int> silent(steps, 0);
  simplify_setting<int> ordinary(mode, 0);
  simplify_setting<bool> complex(complex_mode, true);
  assert(!steps && !mode && complex_mode);
  simplify_run.refused = failed;
  interrupted = cancel;
  if (failed || cancel)
    return input;
  steps = nondet_int();
  mode = nondet_int();
  complex_mode = nondet_bool();
  return replacement;
}

void scope_cpp() {
  unsigned input = nondet_uint();
  replacement = nondet_uint();
  int s = steps = nondet_int(), m = mode = nondet_int();
  bool c = complex_mode = nondet_bool();
  bool stopped = ctrl_c = nondet_bool();
  failed = nondet_bool();
  cancel = nondet_bool();
  gen output = simplify_checked(input, arbitrary_core, 0);
  assert(called == !stopped);
  assert(output == (stopped || failed || cancel ? input : replacement));
  assert(!simplify_run.depth);
  assert(s == steps && m == mode && c == complex_mode);
}
