#ifndef KHICAS_MATHVIEW_H
#define KHICAS_MATHVIEW_H

namespace giac {
  // A non-null source is an unevaluated input. EXE and EXIT both leave it
  // untouched. False asks the caller to use the original selectable editor.
  bool math_view(const gen & request, const gen & result, GIAC_CONTEXT, const gen * labels = 0,
                 bool editable = true, const char * source = 0);
} // namespace giac

#endif
