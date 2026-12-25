// A null context is Giac's default environment. Keep table traversal in a
// separate function: SH GCC 7.3 at -Os removed the original null branch
// during VRP, even for calls from has_evalf with context0.
#if defined(FXCG) && defined(__GNUC__)
#define CAS_LOOKUP __attribute__((noinline, noclone))
#else
#define CAS_LOOKUP
#endif

// Each local binding holds a protection level followed by its value.
static bool local_pairs(const vecteur * entries) {
  return entries && entries->size() >= 2 && !(entries->size() & 1u);
}

static CAS_LOOKUP bool lookup_scoped(identificateur & id, int level, const gen & orig, gen & evaled,
                                     const context & scope, bool No38Lookup) {
  const context * contextptr = &scope;
#ifndef FXCG
  if (storcl_38 && !No38Lookup && abs_calc_mode(contextptr) == 38 &&
      storcl_38(evaled, NULL, id.id_name, undef, false, contextptr, NULL, true))
    return true;
#endif
  const context * cur = contextptr;
  int local_levels = python_compat(contextptr) ? 2 : 0;
  for (; cur->previous; cur = cur->previous) {
    if (!cur->tabptr)
      return false;
    sym_tab::const_iterator it = cur->tabptr->find(id.id_name);
    if (it != cur->tabptr->end()) {
      if (!level || !it->second.in_eval(level, evaled, scope.globalcontextptr))
        evaled = it->second;
      return true;
    }
    if (local_levels && !--local_levels) {
      while (cur->previous)
        cur = cur->previous;
      break;
    }
  }
  if (!cur->tabptr || (cur->quoted_global_vars && !cur->quoted_global_vars->empty() &&
                       equalposcomp(*cur->quoted_global_vars, orig)))
    return false;
#ifndef FXCG
  if (storcl_38 && !No38Lookup && abs_calc_mode(contextptr) == 38 &&
      storcl_38(evaled, NULL, id.id_name, undef, false, contextptr, NULL, false))
    return true;
#endif
  sym_tab::const_iterator it = cur->tabptr->find(id.id_name);
  if (it == cur->tabptr->end())
    return false;
  if (!it->second.in_eval(level, evaled, scope.globalcontextptr))
    evaled = it->second;
  return true;
}

static CAS_LOOKUP bool lookup_default(identificateur & id, int level, const gen & orig,
                                      gen & evaled) {
  const context * const contextptr = 0;
  if (id.localvalue && !id.localvalue->empty() && local_eval(contextptr)) {
    if (!local_pairs(id.localvalue))
      return false;
    evaled = do_local_eval(id, level, true);
    return true;
  }
  if (id.quoted && (*id.quoted & 1))
    return false;
#ifndef FXCG
  if (current_folder_name.type == _IDNT && current_folder_name._IDNTptr->value &&
      current_folder_name._IDNTptr->value->type == _VECT) {
    evaled = find_in_folder(*current_folder_name._IDNTptr->value->_VECTptr, orig);
    return (evaled != orig);
  }
#endif
  if (id.value) {
    evaled = id.value->eval(level, contextptr);
    return true;
  }
#if !defined NSPIRE && !defined FXCG && !defined GIAC_HAS_STO_38
  if (!secure_run && variables_are_files(contextptr)
#ifndef __MINGW_H
      && !access((id.name() + string(cas_suffixe)).c_str(), R_OK)
#endif
  ) {
    ifstream inf((id.name() + string(cas_suffixe)).c_str());
    evaled = read1arg_from_stream(inf, contextptr);
    if (!child_id) {
      id.value = new gen(evaled);
      evaled = evaled.eval(level, contextptr);
    }
    return true;
  }
#endif
  evaled = orig;
  if (!local_eval(contextptr))
    evaled.subtype = _GLOBAL__EVAL;
  return true;
}

#undef CAS_LOOKUP

bool identificateur::in_eval(int level, const gen & orig, gen & evaled, const context * contextptr,
                             bool No38Lookup) {
  if (!contextptr)
    return lookup_default(*this, level, orig, evaled);
  return lookup_scoped(*this, level, orig, evaled, *contextptr, No38Lookup);
}
