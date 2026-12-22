#ifndef KHI_HYPER_H
#define KHI_HYPER_H

namespace giac {
  inline bool school_number(const gen & g) {
    return (g.type == _INT_ && !g.subtype) || g.type == _ZINT ||
           (g.type == _FRAC && g._FRACptr->num.is_integer() && g._FRACptr->den.is_integer());
  }
  // Keep a rational coefficient outside the following term for display.
  inline gen school_scale(const gen & k, const gen & term) {
    if (k.type == _FRAC)
      return k._FRACptr->num * term / k._FRACptr->den;
    return k * term;
  }

  extern const unary_function_ptr * const at_sech;
  extern const unary_function_ptr * const at_csch;
  extern const unary_function_ptr * const at_coth;
  extern const unary_function_ptr * const at_intsteps;
  bool school_turn(const gen & angle, int & index);
  gen circular_power(const gen & x, const gen & den, const gen & a, const gen & k, int n,
                     bool ratio, gen * working, GIAC_CONTEXT);
  bool compact_circle(const gen & g, gen & out, GIAC_CONTEXT);
  bool pole_free_angle(const gen & a, const gen & b, bool cosine, GIAC_CONTEXT);
  bool fold_exp_powers(const gen & g, gen & out, GIAC_CONTEXT);
  bool trig_rewrite(const gen & g, gen & out, GIAC_CONTEXT);
  bool hyper_log_values(const gen & arg, gen & s, gen & c, GIAC_CONTEXT);
  bool compact_hyper(const gen & g, gen & out, GIAC_CONTEXT);
  gen integral_radicands(const gen & g, GIAC_CONTEXT);
  bool bind_integral(vecteur & v, GIAC_CONTEXT);
  gen integral_name(const gen & g, const gen & from, const gen & to);
  bool bounded_integral(const vecteur & args, gen & out, GIAC_CONTEXT);
  bool exact_lesson(const vecteur & args, gen & out, bool steps, GIAC_CONTEXT);
  bool integrate_school(const vecteur & args, gen & out, GIAC_CONTEXT);
  bool integrate_hyper(const vecteur & args, gen & out, GIAC_CONTEXT);
} // namespace giac
#endif
