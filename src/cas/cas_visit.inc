// Skip calls that are no-ops in the corresponding recursive walker.
// Keep these filters separate. Fractions, for example, are visited by
// lvar but not by lidnt. Each filter is checked over all 256 byte tags.
static inline bool cas_visit_identifier(unsigned type) {
  return type == _IDNT || type == _VECT || type == _SYMB;
}
static inline bool cas_visit_variable(unsigned type) {
  return type >= _IDNT;
}
static inline bool cas_visit_operator(unsigned type) {
  return type == _VECT || type == _SYMB;
}
static inline bool cas_visit_coefficient(unsigned type) {
  return type != _INT_;
}
