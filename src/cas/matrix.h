static inline __attribute__((always_inline)) bool
int_matrix_entry(const gen & item, unsigned & largest) {
  if (item.type != _INT_ || item.subtype)
    return false;
  unsigned magnitude = cas_magnitude(item.val);
  if (magnitude > largest)
    largest = magnitude;
  return true;
}

// Scan once per input. The resulting bound limits every prefix of a dot
// product, including prefixes whose large terms cancel in the final sum.
static bool int_matrix_bound(const matrice & a, unsigned width, unsigned & maximum) {
  unsigned largest = 0;
  for (const_iterateur row = a.begin(), end = a.end(); row != end; ++row) {
    if (row->type != _VECT || row->_VECTptr->size() != width)
      return false;
    const vecteur & v = *row->_VECTptr;
    const_iterateur it = v.begin(), stop = v.end();
    // Peel the short prefix once. Each full block spans four adjacent cells.
    for (unsigned j = width & 3u; j; --j, ++it)
      if (!int_matrix_entry(*it, largest))
        return false;
    for (; it != stop; it += 4)
      if (!int_matrix_entry(it[0], largest) || !int_matrix_entry(it[1], largest) ||
          !int_matrix_entry(it[2], largest) || !int_matrix_entry(it[3], largest))
        return false;
  }
  maximum = largest;
  return true;
}

typedef gen cas_matrix_cell;
#include "cas_row.inc"
static inline int cas_row_value(const gen * coeff, unsigned k) {
  return coeff[k].val;
}
static inline const gen * cas_row_data(const gen * rows, unsigned k) {
  return &rows[k]._VECTptr->front();
}
#include "cas_row_terms.inc"
typedef const cas_matrix_cell * cas_pair_cursor;
#include "cas_row_pair.inc"

static bool wide_int_row(gen * dst, const gen * coeff, const gen * rows, unsigned n,
                         unsigned cols) {
  int64_t other = 0;
  for (unsigned j = 0; j < cols; ++j) {
#ifdef TIMEOUT
    control_c();
#endif
    if (ctrl_c || interrupted)
      return false;
    int64_t sum = cas_wide_select(coeff, rows, n, j, cols, &other);
    if (sum == INT64_MIN)
      return false;
    if (sum >= -INT_MAX && sum <= INT_MAX) {
      dst[j].val = (int)sum;
      continue;
    }
#if defined(KHICAS_OWNER_SLOTS) && defined(BF2GMP)
    // INT_MIN must be promoted too. Publish only after the owner and
    // both limbs are available. A failed conversion retains no owner.
    if (!cas_require_room(sizeof(ref_mpz_t) + sizeof(int64_t)))
      return false;
#endif
    dst[j] = gen((longlong)sum);
  }
  return !ctrl_c && !interrupted;
}

static bool matrix_product_error(matrice & result) {
  // Release all completed and partial rows before allocating the diagnostic.
  result.clear();
  result.push_back(gensizeerr(context0));
  return true;
}

static bool small_int_product(const matrice & a, const matrice & b, matrice & result) {
  if (a.empty() || b.empty() || b.front().type != _VECT || &result == &a || &result == &b)
    return false;
  unsigned n = b.size(), cols = b.front()._VECTptr->size(), left, right;
  if (!cols || !int_matrix_bound(a, n, left) || !int_matrix_bound(b, cols, right))
    return false;
  // Keep the cheaper paired rows for small coefficients. If even a
  // signed 64-bit prefix is not guaranteed, retain Giac's general path.
  bool wide = !cas_dot_fits(n, left, right);
  if (wide && (!cas_wide_fits(n, (uint64_t)left * right) || a.size() > CAS_SCAN_NODES ||
               cols > CAS_SCAN_NODES))
    return false;

  // Both shapes and all tags have been checked. A zero bound leaves the
  // zero-filled rows final, with no coefficients or right rows to read.
  if (!left || !right)
    n = 0;

  // Use checked storage for both levels on the wide path. No transpose,
  // flattened copies or modular buffers are needed.
  result.clear();
  if (wide) {
    ref_vecteur * outer = try_simplify_vector(a.size());
    if (!outer)
      return matrix_product_error(result);
    result.swap(outer->v);
    delete_ref_vecteur(outer);
  } else
    result.reserve(a.size());
  for (const_iterateur row = a.begin(); row != a.end(); ++row) {
    if (ctrl_c || interrupted)
      return matrix_product_error(result);
    // Reuse the checked zero-filled allocation for bounded rows. Longer
    // vectors retain their normal uSTL allocation and size semantics.
    ref_vecteur * storage =
        cols <= CAS_SCAN_NODES ? try_simplify_vector(cols) : new_ref_vecteur(cols);
    if (!storage || storage->v.size() != cols) {
      delete_ref_vecteur(storage);
      return matrix_product_error(result);
    }
    gen * dst = &storage->v.front();
    const gen * coeff = &row->_VECTptr->front();
    if (wide) {
      result[row - a.begin()] = storage;
      if (!wide_int_row(dst, coeff, &b.front(), n, cols))
        return matrix_product_error(result);
    } else {
      result.push_back(storage);
      cas_matrix_row(dst, coeff, &b.front(), n, cols);
    }
  }
  return true;
}

// Bareiss elimination for small dense integer matrices. The update is a
// difference of products of two signed 32-bit numbers, which fits in int64.
// Once a minor grows beyond machine precision use Giac's exact integers.
static bool small_int_determinant(const matrice & a, gen & out) {
  const unsigned limit = 10;
  unsigned n = a.size(), largest;
  if (!n || n > limit || !int_matrix_bound(a, n, largest))
    return false;
  if (n <= 2) {
    const vecteur &x = *a.front()._VECTptr, &y = *a.back()._VECTptr;
    out = n == 1 ? x[0] : gen(longlong(x[0].val) * y[1].val - longlong(x[1].val) * y[0].val);
    return true;
  }
  gen cells[limit * limit], *row[limit], previous = 1;
  for (unsigned i = 0; i < n; ++i) {
    row[i] = cells + i * n;
    const vecteur & v = *a[i]._VECTptr;
    for (unsigned j = 0; j < n; ++j)
      row[i][j].val = v[j].val;
  }
  bool negative = false;
  for (unsigned k = 0; k + 1 < n; ++k) {
    if (ctrl_c || interrupted)
      return false;
    unsigned r = k;
    while (r < n && is_exactly_zero(row[r][k]))
      ++r;
    if (r == n) {
      out = 0;
      return true;
    }
    if (r != k) {
      gen * tmp = row[r];
      row[r] = row[k];
      row[k] = tmp;
      negative = !negative;
    }
    const gen & pivot = row[k][k];
    for (unsigned i = k + 1; i < n; ++i) {
      const gen & factor = row[i][k];
      for (unsigned j = k + 1; j < n; ++j) {
        gen & v = row[i][j];
        const gen & top = row[k][j];
        if (!(v.type | pivot.type | factor.type | top.type | previous.type)) {
          longlong delta = longlong(v.val) * pivot.val - longlong(factor.val) * top.val;
          if (k)
            delta /= previous.val;
          if (delta >= -INT32_MAX && delta <= INT32_MAX)
            v.val = int(delta);
          else
            v = gen(delta);
        } else {
          gen delta = v * pivot - factor * top;
          v = k ? iquo(delta, previous) : delta;
          if (!v.is_integer())
            return false;
        }
      }
    }
    previous = pivot;
  }
  out = negative ? -row[n - 1][n - 1] : row[n - 1][n - 1];
  return true;
}

// Closed-form adjugates for small exact matrices. Keep modular entries,
// approximations, structured objects and requested reduction steps on mrref.
static bool small_inverse(const matrice & a, matrice & out, GIAC_CONTEXT) {
  unsigned n = a.size();
  if ((n != 2 && n != 3) || step_infolevel(contextptr) || approx_mode(contextptr))
    return false;
  const gen * row[3];
  bool rational = true;
  for (unsigned i = 0; i < n; ++i) {
    if (a[i].type != _VECT || a[i]._VECTptr->size() != n)
      return false;
    row[i] = &a[i]._VECTptr->front();
    for (unsigned j = 0; j < n; ++j) {
      const gen & v = row[i][j];
      if ((v.type == _INT_ && !v.subtype) || v.type == _ZINT ||
          (v.type == _FRAC && v._FRACptr->num.is_integer() && v._FRACptr->den.is_integer()))
        continue;
      if (n != 2 || v.type != _IDNT || is_undef(v) || is_inf(v) || v == cst_pi)
        return false;
      rational = false;
    }
  }
  gen adj[9], values[9], d = 0;
  if (n == 2) {
    adj[0] = row[1][1];
    adj[1] = -row[0][1];
    adj[2] = -row[1][0];
    adj[3] = row[0][0];
  } else {
    for (unsigned i = 0; i < 3; ++i) {
      unsigned u = (i + 1) % 3, v = (i + 2) % 3;
      for (unsigned j = 0; j < 3; ++j) {
        const gen *x = row[(j + 1) % 3], *y = row[(j + 2) % 3];
        adj[3 * i + j] = x[u] * y[v] - x[v] * y[u];
      }
    }
  }
  for (unsigned i = 0; i < n; ++i)
    d += row[0][i] * adj[n * i];
  if (!rational)
    d = ratnormal(d, contextptr);
  if (is_exactly_zero(d) || is_undef(d) || is_inf(d))
    return false;
  for (unsigned i = 0; i < n * n; ++i) {
    unsigned j = 0;
    if (!rational)
      for (; j < i; ++j)
        if (adj[j] == adj[i])
          break;
    if (!rational && j < i)
      values[i] = values[j];
    else {
      values[i] = rdiv(adj[i], d, contextptr);
      if (!rational)
        values[i] = ratnormal(values[i], contextptr);
      if (is_undef(values[i]) || is_inf(values[i]))
        return false;
    }
  }
  out.reserve(n);
  for (unsigned i = 0; i < n; ++i)
    out.push_back(vecteur(values + i * n, values + (i + 1) * n));
  return true;
}
