// Single evaluator on the CG50. A host build has a separate run per thread.
#if defined(FXCG) && defined(GINT_MALLOC)
static cas_simplify_run simplify_run;
#else
static thread_local cas_simplify_run simplify_run;
#endif

static bool simplify_retry() {
#ifdef TIMEOUT
  control_c();
#endif
  return !ctrl_c && !interrupted && cas_simplify_charge(&simplify_run);
}

// No early return inside a core can skip the matching leave. The device
// uses NO_STDEXCEPT. On the host, also unwind the counter on exceptions.
static gen simplify_checked(const gen & input, gen (*core)(const gen &, GIAC_CONTEXT),
                            GIAC_CONTEXT) {
#ifdef TIMEOUT
  control_c();
#endif
  if (ctrl_c || interrupted || !cas_simplify_enter(&simplify_run))
    return input;
#ifndef NO_STDEXCEPT
  try {
#endif
    gen result = core(input, contextptr);
    if (!cas_simplify_leave(&simplify_run, ctrl_c || interrupted))
      return input;
    return result;
#ifndef NO_STDEXCEPT
  } catch (...) {
    cas_simplify_leave(&simplify_run, 1);
    throw;
  }
#endif
}

// The accessors return references to Giac's context fields. Restore the
// exact previous value on every return, including nested cancellation.
template <typename T> class simplify_setting {
  T &field;
  T saved;
public:
  simplify_setting(T &ref, T value) : field(ref), saved(ref) { field = value; }
  ~simplify_setting() { field = saved; }
};
