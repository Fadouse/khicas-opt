// Full production extent, eight-byte cells. Payload equivalence is checked
// separately in lists.c and Lean. Here even a callback that reports failure
// after writing must stop the loop and prevent publication.
#include "../../src/cas/simplify_bounds.h"
#include <assert.h>
extern unsigned nondet_uint(void);
extern _Bool nondet_bool(void);
extern uint64_t nondet_cell(void);

typedef uint64_t cas_list_item;
typedef unsigned cas_list_context;
// Keep the observers separate from the context to avoid introducing
// spurious aliases and quadratic array encodings during unrolling.
static unsigned inspected, polls, witness;
static _Bool saved_held, called;
static uint64_t replacement;
static _Bool held, stopped, failed;
static cas_list_item input[CAS_SCAN_NODES], output[CAS_SCAN_NODES];

static int cas_list_stopped(cas_list_context *s) {
  assert(!stopped && !failed);
  ++polls;
  stopped = nondet_bool();
  return stopped;
}

static int cas_list_protected(const cas_list_item *cell, cas_list_context *s) {
  assert(inspected < *s && cell == &input[inspected]);
  held = nondet_bool();
  if (inspected == witness)
    saved_held = held;
  ++inspected;
  return held;
}

static int cas_list_reduce(const cas_list_item *cell, cas_list_item *out, cas_list_context *s) {
  assert(!held && !stopped && !failed && inspected);
  assert(cell == &input[inspected - 1] && out == &output[inspected - 1]);
  *out = nondet_cell();
  if (inspected - 1 == witness) {
    called = 1;
    replacement = *out;
  }
  failed = nondet_bool();
  return !failed;
}
// One arbitrary observed slot represents all positions. Both the input
// and any callback result are arbitrary 64-bit words.
#define CORRECT_SLOT (!called == saved_held && \
    output[witness] == (saved_held ? input[witness] : replacement))
#define CAS_LIST_CONTRACT \
  __CPROVER_assigns(i, inspected, polls, held, stopped, failed, saved_held, called, \
                    replacement, output) \
  __CPROVER_loop_invariant(i <= n && polls == i && inspected == i && !failed && !stopped && \
                           (i <= witness ? !called : CORRECT_SLOT)) \
  __CPROVER_decreases(n - i)
#include "../../src/cas/simplify_list.inc"

void full_list_span(void) {
  assert(sizeof(void *) == 4 && sizeof(cas_list_item) == 8);
  unsigned n = nondet_uint();
  __CPROVER_assume(n <= CAS_SCAN_NODES);
  cas_list_context state = n;
  witness = nondet_uint();
  __CPROVER_assume(witness < CAS_SCAN_NODES);
  input[witness] = nondet_cell();
  inspected = polls = 0;
  stopped = failed = held = saved_held = called = 0;
  int ok = cas_map_list(input, n, output, n, &state);
  assert(inspected <= n);
  assert(ok == (!stopped && !failed));
  if (ok) {
    assert(inspected == n && polls == n + 1);
    if (witness < n)
      assert(CORRECT_SLOT);
  }
}
