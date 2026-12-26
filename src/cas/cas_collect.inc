// Compact a sorted array in place. Each run is fully consumed before any
// write. The prefix ends at or before the current run, so even when a sum
// cancels to zero the unread suffix is never overwritten.
static unsigned cas_collect_terms(cas_term * terms, unsigned n) {
  unsigned used = 0;
  for (unsigned i = 0; i < n;) {
    unsigned first = i++;
    if (i < n && terms[i].index == terms[first].index) {
      gen sum = terms[first].value;
      do {
        sum = sum + terms[i++].value;
      } while (i < n && terms[i].index == terms[first].index);
      if (is_zero(sum))
        continue;
      terms[used].value = sum;
      if (used != first)
        terms[used].index = terms[first].index;
    } else {
      if (is_zero(terms[first].value))
        continue;
      if (used != first)
        terms[used] = terms[first];
    }
    ++used;
  }
  return used;
}
