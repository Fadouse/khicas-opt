// One evaluator on the calculator. Threads on a host have separate runs.
#if defined(FXCG) && defined(GINT_MALLOC)
static cas_solve_run solve_run;
#else
static thread_local cas_solve_run solve_run;
#endif

static int solve_interruption() {
#ifdef TIMEOUT
  control_c();
#endif
#if defined(FXCG) && defined(GINT_MALLOC)
  if (cas_limit_hit)
    return CAS_SOLVE_LIMIT;
#endif
  return ctrl_c || interrupted ? CAS_SOLVE_CANCELLED : CAS_SOLVE_READY;
}

static bool solve_stopped() {
  if (!solve_run.stop)
    solve_run.stop = solve_interruption();
  if (!solve_run.stop)
    return false;
#if defined(FXCG) && defined(GINT_MALLOC)
  if (solve_run.stop == CAS_SOLVE_LIMIT)
    cas_limit_hit = true;
#endif
  ctrl_c = interrupted = true;
  return true;
}

static void solve_limit() {
  if (!solve_stopped()) {
    solve_run.stop = CAS_SOLVE_LIMIT;
    solve_stopped();
  }
}

class solve_scope {
  solve_scope(const solve_scope &);
  solve_scope & operator=(const solve_scope &);

public:
  bool owner;
  solve_scope() : owner(cas_solve_enter(&solve_run, solve_interruption())) {
    if (!owner)
      solve_stopped();
  }
  ~solve_scope() {
    cas_solve_leave(&solve_run, owner);
  }
};

// The real and complex shortcuts both have early returns.
class solve_mode_guard {
  bool & field;
  bool saved;

public:
  explicit solve_mode_guard(bool & value) : field(value), saved(value) {}
  ~solve_mode_guard() {
    field = saved;
  }
};
