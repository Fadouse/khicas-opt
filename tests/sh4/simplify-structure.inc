// Integration checks on the linked SH4 image. Generate typed syntax directly.
// No parser, calculator history, numerical reference or expression fixture.
#include "simplify_bounds.h"
#include "kdisplay.h"
#include "hyper.h"

namespace {
  using namespace giac;

  static bool same_container(const gen & a, const gen & b) {
    return a.type == _VECT && b.type == _VECT && a.subtype == b.subtype &&
           a._VECTptr->size() == b._VECTptr->size();
  }

  static bool simplify_structure() {
    const unary_function_ptr *heads[] = {at_derive, at_integrate, at_limit, at_sum, at_subst,
                                         at_equal, at_quote, at_sto, at_when, at_piecewise,
                                         at_intsteps, at_simplify};
    const int tags[] = {_LIST__VECT, 0, _MATRIX__VECT, _VECTOR__VECT};
    // No protected syntax may be rebuilt, even inside an arithmetic head.
    for (unsigned i = 0; i < sizeof(heads) / sizeof(*heads); ++i) {
      for (unsigned arity = 0; arity <= 4; ++arity) {
        gen opaque = symbolic(heads[i], gen(vecteur(arity, gen(int(i))), _SEQ__VECT));
        gen nested = symbolic(at_neg, opaque);
        for (unsigned t = 0; t < sizeof(tags) / sizeof(*tags); ++t) {
          vecteur row(3);
          row[arity % 3] = opaque;
          row[(arity + 1) % 3] = nested;
          row[(arity + 2) % 3] = undef;
          gen data(row, tags[t]), original(vecteur(1, data), _LIST__VECT);
          for (int entry = 0; entry < 3; ++entry) {
            gen reduced = entry == 0 ? _simplify(original, contextptr)
                          : entry == 1 ? simplify(original, contextptr)
                                       : eval(symbolic(at_simplify, original), 1, contextptr);
            if (!same_container(reduced, original))
              return false;
            const gen & inner = reduced._VECTptr->front();
            if (!same_container(inner, data))
              return false;
            for (unsigned k = 0; k < 3; ++k) {
              const gen & item = (*inner._VECTptr)[k];
              if (row[k].type == _SYMB) {
                if (item.type != _SYMB || item._SYMBptr != row[k]._SYMBptr)
                  return false;
              } else if (!is_undef(item))
                return false;
            }
          }
        }
      }
    }
    // Verify that eligible cells are actually processed, with duplicates,
    // replacement after cache wrap, and an existing undefined slot.
    for (unsigned n = 0; n <= 3 * CAS_MEMO_SIZE; ++n) {
      vecteur cells;
      for (unsigned i = 0; i < n; ++i) {
        int j = int(i % (CAS_MEMO_SIZE + 1)) + 1;
        cells.push_back(i == n / 2 ? undef : gen(symbolic(at_plus, makesequence(j, j))));
      }
      gen data(cells, _LIST__VECT);
      gen reduced = eval(symbolic(at_simplify, data), 1, contextptr);
      if (!same_container(data, reduced))
        return false;
      for (unsigned i = 0; i < n; ++i) {
        const gen & item = (*reduced._VECTptr)[i];
        if (i == n / 2 ? !is_undef(item) : item != 2 * (int(i % (CAS_MEMO_SIZE + 1)) + 1))
          return false;
      }
    }
    return true;
  }

  static bool simplify_pairs() {
    // All prefix lengths, short values (identity), surplus values,
    // descending keys, and an undefined handle in every position.
    gen keys[] = {gen(identificateur("z")), gen(identificateur("y")),
                  gen(identificateur("x")), gen(identificateur("t"))};
    for (unsigned n = 0; n <= 4; ++n) {
      vecteur names;
      for (unsigned j = 0; j < n; ++j)
        names.push_back(keys[j]);
      for (unsigned m = 0; m <= 5; ++m) {
        for (unsigned err = 0; err <= m; ++err) {
          vecteur values;
          for (unsigned k = 0; k < m; ++k)
            values.push_back(k == err ? undef : gen(int(k)));
          for (unsigned j = 0; j < n; ++j) {
            gen result = subst(names[j], names, values, true, contextptr);
            if (result != (j < m ? values[j] : names[j]))
              return false;
          }
        }
      }
    }
    return true;
  }

  static bool simplify_budget() {
    // Only the complete input is legal on refusal, including a refusal in
    // the last child after earlier siblings have already been processed.
    gen tree = symbolic(at_plus, makesequence(1, 1));
    for (unsigned i = 0; i < CAS_SIMPLIFY_DEPTH; ++i)
      tree = gen(vecteur(1, tree), _LIST__VECT);
    gen data(makevecteur(symbolic(at_plus, makesequence(1, 1)), tree), _LIST__VECT);
    gen original = _simplify(data, contextptr);
    if (!same_container(original, data) || original._VECTptr != data._VECTptr)
      return false;
    gen wide(vecteur(CAS_SCAN_NODES + 1, zero), _LIST__VECT);
    original = _simplify(wide, contextptr);
    if (!same_container(original, wide) || original._VECTptr != wide._VECTptr)
      return false;
    int steps = step_infolevel(contextptr), mode = calc_mode(contextptr);
    bool was_complex = complex_mode(contextptr);
    execution_in_progress = 1;
    set_abort();
    vm_press_ac();
    original = _simplify(data, contextptr);
    bool stopped = ctrl_c && interrupted;
    clear_abort();
    execution_in_progress = 0;
    esc_flag = ctrl_c = interrupted = kbd_interrupted = 0;
    gen next = _simplify(data._VECTptr->front(), contextptr);
    return stopped && same_container(data, original) && data._VECTptr == original._VECTptr &&
           next == 2 && steps == step_infolevel(contextptr) && mode == calc_mode(contextptr) &&
           was_complex == complex_mode(contextptr);
  }

  static bool simplify_storage() {
    if (try_simplify_vector(0) || try_simplify_vector(CAS_SCAN_NODES + 1) ||
        try_simplify_vector(~0u))
      return false;
    // Repeated input rows must produce independent writable storage.
    gen source(vecteur(31, gen(-0.125)), _LIST__VECT);
    source._VECTptr->front() = change_subtype(gen(1), _INT_BOOLEAN);
    gen duplicate(vecteur(2, source), _MATRIX__VECT);
    gen copied = _simplifier(duplicate, contextptr);
    if (!same_container(copied, duplicate))
      return false;
    gen & first = copied._VECTptr->front(), & last = copied._VECTptr->back();
    if (!same_container(first, source) || !same_container(last, source) ||
        first._VECTptr == last._VECTptr || first._VECTptr == source._VECTptr ||
        last._VECTptr == source._VECTptr ||
        memcmp(first._VECTptr->begin(), source._VECTptr->begin(), 31 * sizeof(gen)) ||
        memcmp(last._VECTptr->begin(), source._VECTptr->begin(), 31 * sizeof(gen)))
      return false;
    first._VECTptr->back() = 42;
    if (source._VECTptr->back()._DOUBLE_val != -0.125 || last._VECTptr->back()._DOUBLE_val != -0.125)
      return false;
    gen marker = symbolic(at_quote, plus_one);
    int before = marker.ref_count();
    {
      // Retain all owners simultaneously, exhausting both fixed pools.
      vecteur keep;
      keep.reserve(1100);
      for (unsigned i = 0; i < 1100; ++i) {
        unsigned n = 1 + i % 7;
        ref_vecteur *p = try_simplify_vector(n);
        if (!p)
          return false;
        gen row(p, _LIST__VECT);
        if (p->v.size() != n)
          return false;
        for (unsigned j = 0; j < n; ++j)
          if (p->v[j].type != _INT_ || p->v[j].val)
            return false;
        p->v.back() = marker;
        keep.push_back(row);
      }
      if (marker.ref_count() != before + 1100)
        return false;
    }
    return marker.ref_count() == before;
  }

  static bool simplify_pressure() {
    // Allocate the immutable input BEFORE reserving the arena. Leave enough
    // for the entry poll, but too little for the requested scratch vector.
    gen original(vecteur(512, plus_one), _LIST__VECT);
    // malloc updates the arena outside the compiler's model of a builtin
    // allocation. Read the live counter again after reserving the block.
    const volatile kmalloc_gint_stats_t *stats = kmalloc_get_gint_stats(&ram3M);
    unsigned keep = CAS_HEAP_RESERVE + 1024;
    if (stats->free_memory < keep)
      return false;
    void *block = malloc(stats->free_memory - keep);
    if (!block)
      return false;
    bool close = stats->free_memory >= CAS_HEAP_RESERVE &&
                 stats->free_memory < CAS_HEAP_RESERVE + 512 * sizeof(gen);
    set_abort();
    gen declined = _simplify(original, contextptr);
    bool stopped = cas_limit_hit && ctrl_c && interrupted;
    clear_abort();
    free(block);
    esc_flag = ctrl_c = interrupted = kbd_interrupted = 0;
    set_abort();
    gen after = _simplify(original, contextptr);
    bool recovered = !cas_limit_hit && !ctrl_c && !interrupted;
    clear_abort();
    return close && stopped && recovered && same_container(original, declined) &&
           same_container(original, after) && declined._VECTptr == original._VECTptr &&
           after._VECTptr != original._VECTptr;
  }

  static bool simplify_fragmentation() {
    // Isolated VM: one real allocation must fail despite ample total free
    // space. Alternating live blocks prevent forming a 16 KiB extent.
    gen input(new_ref_vecteur(CAS_SCAN_NODES), _LIST__VECT);
    const volatile kmalloc_gint_stats_t *stats = kmalloc_get_gint_stats(&ram3M);
    void *blocks[192];
    unsigned used = 0;
    while (used < 192 && stats->free_memory > 9216) {
      void *p = malloc(8192);
      if (!p)
        break;
      blocks[used++] = p;
    }
    for (unsigned i = 1; i + 1 < used; i += 2) {
      free(blocks[i]);
      blocks[i] = 0;
    }
    bool prepared = !stats->fragmentation_failures && !stats->exhaustion_failures &&
                    stats->free_memory > CAS_HEAP_RESERVE + CAS_SCAN_NODES * sizeof(gen);
    bool fallback;
    {
      set_abort();
      gen backed = _simplify(input, contextptr);
      clear_abort();
      fallback = same_container(input, backed) && backed._VECTptr != input._VECTptr &&
                 stats->fragmentation_failures == 1;
    }
    vm_deny_fallback(1);
    set_abort();
    gen declined = _simplify(input, contextptr);
    clear_abort();
    vm_deny_fallback(0);
    bool refused = !cas_limit_hit && !ctrl_c && !interrupted &&
                   stats->fragmentation_failures == 2 && !stats->exhaustion_failures;
    while (used)
      free(blocks[--used]);
    set_abort();
    gen retry = _simplify(input, contextptr);
    clear_abort();
    return prepared && fallback && refused && same_container(input, declined) &&
           same_container(input, retry) && input._VECTptr == declined._VECTptr &&
           input._VECTptr != retry._VECTptr && stats->fragmentation_failures == 2 &&
           !stats->exhaustion_failures;
  }

  static bool simplify_editor() {
    for (unsigned n = 0; n < 6; ++n) {
      vecteur cells;
      for (unsigned i = 0; i < n; ++i)
        cells.push_back(gen(int(i)));
      for (unsigned nested = 0; nested <= 2; ++nested) {
        gen input(cells, _LIST__VECT), selection;
        if (nested) {
          gen row(cells, nested == 1 ? 0 : _LIST__VECT);
          input = gen(vecteur(1, row), _LIST__VECT);
        }
        gen layout = xcas::Equation_compute_size(input, attributs(18, 0xffff, 0), 384, contextptr);
        if (!xcas::do_select(layout, true, selection) || selection.type != _EQW)
          return false;
        const gen & value = selection._EQWptr->g;
        if (!same_container(value, input) || *value._VECTptr != *input._VECTptr)
          return false;
        if (nested && !same_container(value._VECTptr->front(), input._VECTptr->front()))
          return false;
      }
    }
    return true;
  }
}
