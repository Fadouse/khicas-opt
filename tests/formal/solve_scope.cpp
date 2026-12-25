// Exercise the actual C++ scope across early return, nested cancellation,
// resource exhaustion, and the evaluator's next clean top-level call.
#include "../../src/cas/solve_bounds.h"
#include <assert.h>
extern unsigned nondet_uint();
extern bool nondet_bool();
#define FXCG
#define GINT_MALLOC
#define TIMEOUT
static bool ctrl_c, interrupted, cas_limit_hit, pressed;
static void control_c() {
  if (pressed)
    ctrl_c = true;
}
#include "../../src/cas/solve_control.inc"

static bool mode;
static bool attempt(unsigned cause) {
  solve_scope outer;
  assert(outer.owner && solve_run.depth == 1);
  solve_mode_guard restore(mode);
  mode = !mode;
  if (cause == 1)
    pressed = true;
  if (cause == 2)
    cas_limit_hit = true;
  if (cause == 3)
    solve_run.left = 0;
  {
    solve_scope inner;
    if (!inner.owner)
      return false;
    if (cause == 4)
      solve_limit();
    if (cause == 5)
      interrupted = true;
    if (solve_stopped())
      return false;
  }
  return !solve_stopped();
}

void solve_scope_cpp() {
  unsigned cause = nondet_uint();
  __CPROVER_assume(cause <= 5);
  bool saved = mode = nondet_bool();
  bool published = attempt(cause);
  assert(published == (cause == 0));
  assert(solve_run.depth == 0 && mode == saved);
  assert(ctrl_c == !published && interrupted == !published);
  assert(cas_limit_hit == (cause >= 2 && cause <= 4));
  assert(solve_run.stop == (published ? CAS_SOLVE_READY :
                            cas_limit_hit ? CAS_SOLVE_LIMIT : CAS_SOLVE_CANCELLED));
  pressed = ctrl_c = interrupted = cas_limit_hit = false;
  assert(attempt(0));
  assert(!solve_run.depth && !solve_run.stop && solve_run.left == CAS_SOLVE_CALLS - 2);
  assert(!ctrl_c && !interrupted && !cas_limit_hit && mode == saved);
}
