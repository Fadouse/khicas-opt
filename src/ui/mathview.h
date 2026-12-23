#ifndef KHICAS_MATHVIEW_H
#define KHICAS_MATHVIEW_H

namespace giac {
  // False asks the caller to use the original selectable editor.
  bool math_view(const gen & request, const gen & result, GIAC_CONTEXT, const gen * labels = 0,
                 bool editable = true);
} // namespace giac

#endif
