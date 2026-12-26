// Build the prefix offsets from the same sorted rows used for lookup.
// Both tables stay in ROM and keep their existing order and record layout.
#ifndef KHICAS_CAS_LEXER_INDEX_H
#define KHICAS_CAS_LEXER_INDEX_H

#include "cas_bounds.h"
#include "input_lexer.h"

#ifndef NO_NAMESPACE_GIAC
namespace giac {
#endif

  constexpr const char * lexer_name(const charptr_gen_unary & entry) {
    return entry.s;
  }

  constexpr const char * lexer_name(const lexer_tab_int_type & entry) {
    return entry.keyword;
  }

  constexpr bool lexer_before(const char * a, const char * b) {
    return *a == *b ? *a && lexer_before(a + 1, b + 1) : (unsigned char)*a < (unsigned char)*b;
  }

  // Split the check so its constexpr recursion depth stays logarithmic in N.
  template <class T> constexpr bool lexer_names_valid(const T * table, unsigned n) {
    return n == 1
               ? lexer_name(*table)[0] >= 'A' && lexer_name(*table)[0] <= 'z' &&
                     lexer_name(*table)[1] != 0
               : lexer_names_valid(table, n / 2) && lexer_names_valid(table + n / 2, n - n / 2) &&
                     lexer_before(lexer_name(table[n / 2 - 1]), lexer_name(table[n / 2]));
  }

  // One bit splits the second byte at the middle of the lowercase alphabet.
  // The key is monotone in strcmp order, including digits and mixed case.
  constexpr unsigned lexer_bucket(const char * name) {
    return 2 * ((unsigned char)name[0] - 'A') + ((unsigned char)name[1] >= 'n');
  }

  template <class T>
  constexpr unsigned lexer_lower(const T * table, unsigned bucket, unsigned lo, unsigned hi) {
    return lo == hi ? lo
           : lexer_bucket(lexer_name(table[(lo + hi) / 2])) < bucket
               ? lexer_lower(table, bucket, (lo + hi) / 2 + 1, hi)
               : lexer_lower(table, bucket, lo, (lo + hi) / 2);
  }

  // C++11 index sequence for all buckets and the final end offset.
  template <unsigned N, unsigned... I> struct lexer_buckets : lexer_buckets<N - 1, N - 1, I...> {};
  template <unsigned... I> struct lexer_buckets<0, I...> {};

  template <class Offset> struct lexer_index {
    enum { size = 2 * ('z' - 'A' + 1) + 1 };
    Offset start[size];

    template <class T, unsigned N, unsigned... I>
    constexpr lexer_index(const T (&table)[N], lexer_buckets<0, I...>)
        : start{Offset(lexer_lower(table, I, 0, N))...} {
      static_assert(N <= Offset(-1), "lexer index overflow");
    }

    template <class T, unsigned N>
    constexpr lexer_index(const T (&table)[N]) : lexer_index(table, lexer_buckets<size>()) {}

    cas_range range(unsigned bucket) const {
      return {start[bucket], start[bucket + 1]};
    }
  };

  extern const lexer_index<unsigned char> keyword_index;

#ifndef NO_NAMESPACE_GIAC
} // namespace giac
#endif
#endif
