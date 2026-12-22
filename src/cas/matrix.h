// Included inside namespace giac. Scan each input once. The bound below
// guarantees that all partial sums (not just the final sum) fit in int.
static bool int_matrix_bound(const matrice & a, unsigned width, unsigned & maximum) {
  maximum = 0;
  for (const_iterateur row = a.begin(); row != a.end(); ++row) {
    if (row->type != _VECT || row->_VECTptr->size() != width)
      return false;
    const vecteur & v = *row->_VECTptr;
    for (const_iterateur it = v.begin(); it != v.end(); ++it) {
      if (it->type != _INT_ || it->subtype)
        return false;
      unsigned magnitude = it->val < 0 ? 0u - unsigned(it->val) : unsigned(it->val);
      if (magnitude > maximum)
        maximum = magnitude;
    }
  }
  return true;
}

static bool small_int_product(const matrice & a, const matrice & b, matrice & result) {
  if (a.empty() || b.empty() || b.front().type != _VECT || &result == &a || &result == &b)
    return false;
  unsigned n = b.size(), cols = b.front()._VECTptr->size(), left, right;
  if (!cols || !int_matrix_bound(a, n, left) || !int_matrix_bound(b, cols, right) ||
      ulonglong(left) * right > unsigned(INT32_MAX) / n)
    return false;

  // Traverse B in row order, keeping just one result row live. No transpose,
  // flattened copies, modular buffers or temporary gen objects in the inner loop.
  result.clear();
  result.reserve(a.size());
  for (const_iterateur row = a.begin(); row != a.end(); ++row) {
    if (ctrl_c || interrupted) {
      result = vecteur(1, gensizeerr(context0));
      return true;
    }
    result.push_back(new_ref_vecteur(0));
    vecteur & dst = *result.back()._VECTptr;
    dst.resize(cols);
    const vecteur & v = *row->_VECTptr;
    for (unsigned k = 0; k < n; ++k) {
      int x = v[k].val;
      if (!x)
        continue;
      const gen *in = &b[k]._VECTptr->front(), *end = in + (cols & ~3u);
      gen * sum = &dst.front();
      while (in != end) {
        sum[0].val += x * in[0].val;
        sum[1].val += x * in[1].val;
        sum[2].val += x * in[2].val;
        sum[3].val += x * in[3].val;
        in += 4;
        sum += 4;
      }
      for (unsigned j = 0; j < (cols & 3); ++j)
        sum[j].val += x * in[j].val;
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
