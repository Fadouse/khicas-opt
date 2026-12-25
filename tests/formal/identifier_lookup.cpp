// Use the device's dispatcher and both actual lookup bodies. Symbol maps,
// recursive evaluation and the binding stack expose only their contracts.
#include <assert.h>
#define FXCG
extern "C" unsigned char __CPROVER_memory[];
extern bool nondet_bool();
extern unsigned nondet_uint();
extern int nondet_int();
enum { _GLOBAL__EVAL = -1 };
struct context;
static const context * owner;
static int query_level;
static bool local, python, recursive;
static unsigned local_reads, table_reads, scoped, default_reads;

struct vecteur {
  unsigned count;
  bool quoted;
  unsigned size() const {
    return count;
  }
  bool empty() const {
    return !count;
  }
};
struct gen {
  unsigned tag;
  int subtype;
  bool in_eval(int level, gen & result, const context * ctx) const {
    assert(ctx == owner && level == query_level);
    if (recursive)
      result.tag = tag + 10;
    return recursive;
  }
  gen eval(int level, const context * ctx) const {
    assert(!ctx && level == query_level);
    ++default_reads;
    return *this;
  }
};
struct entry {
  gen second;
};
struct sym_tab {
  typedef entry * const_iterator;
  bool present;
  entry item;
  const_iterator find(const char * name) {
    assert(scoped == 1 && name);
    ++table_reads;
    if (present)
      return &item;
    return 0;
  }
  const_iterator end() const {
    return 0;
  }
};
struct context {
  sym_tab * tabptr;
  context * globalcontextptr;
  context * previous;
  vecteur * quoted_global_vars;
};
struct identificateur {
  const char * id_name;
  vecteur * localvalue;
  short * quoted;
  gen * value;
  bool in_eval(int, const gen &, gen &, const context *, bool);
};
static bool local_eval(const context * ctx) {
  assert(!ctx && !scoped);
  return local;
}
static bool python_compat(const context * ctx) {
  assert(ctx);
  ++scoped;
  return python;
}
static int equalposcomp(const vecteur & names, const gen & key) {
  assert(names.count && key.tag == 1);
  return names.quoted;
}
static gen do_local_eval(const identificateur & id, int level, bool globalize) {
  assert(globalize && level == query_level && local && !scoped);
  assert(id.localvalue && id.localvalue->count >= 2 && id.localvalue->count % 2 == 0);
  ++local_reads;
  gen found;
  found.tag = 3;
  found.subtype = 0;
  return found;
}
#include "../../src/cas/identifier_lookup.inc"

void lookup_null() {
  query_level = nondet_int();
  local = nondet_bool();
  vecteur stack;
  stack.count = nondet_uint();
  stack.quoted = false;
  short quoted = nondet_bool() ? 1 : 0;
  gen orig, value, result;
  orig.tag = 1;
  value.tag = 2;
  result.tag = orig.subtype = value.subtype = result.subtype = 0;
  bool bound = nondet_bool(), hidden = nondet_bool(), active = nondet_bool();
  identificateur id;
  id.id_name = "x";
  id.localvalue = active ? &stack : 0;
  id.quoted = hidden ? &quoted : 0;
  id.value = bound ? &value : 0;
  bool hit = id.in_eval(query_level, orig, result, 0, nondet_bool());
  assert(!scoped && !table_reads);
  bool use_stack = active && local && stack.count != 0;
  if (use_stack) {
    assert(hit == (stack.count % 2 == 0));
    assert(result.tag == (hit ? 3u : 0u) && local_reads == (unsigned)hit && !default_reads);
  } else {
    assert(!local_reads && hit == !(hidden && quoted));
    assert(default_reads == (unsigned)(hit && bound));
    assert(result.tag == (!hit ? 0u : bound ? 2u : 1u));
    assert(result.subtype == (hit && !bound && !local ? -1 : 0));
  }
}

// The first three frames are locals and the last one is global. Start
// at any of them. Independent tables can be absent, empty or contain x.
void lookup_context() {
  query_level = nondet_int();
  python = nondet_bool();
  recursive = nondet_bool();
  vecteur quotes;
  quotes.count = nondet_uint();
  quotes.quoted = nondet_bool();
  context frames[4];
  sym_tab tables[4];
  unsigned first = nondet_uint();
  __CPROVER_assume(first <= 3);
  bool mask = nondet_bool();
  owner = &frames[3];
  for (unsigned i = 0; i < 4; ++i) {
    tables[i].present = nondet_bool();
    tables[i].item.second.tag = 4 + i;
    tables[i].item.second.subtype = 0;
    frames[i].tabptr = nondet_bool() ? &tables[i] : 0;
    frames[i].previous = i < 3 ? &frames[i + 1] : 0;
    frames[i].globalcontextptr = &frames[3];
    frames[i].quoted_global_vars = mask ? &quotes : 0;
  }
  gen orig, result;
  orig.tag = 1;
  result.tag = orig.subtype = result.subtype = 0;
  identificateur id;
  id.id_name = "x";
  id.localvalue = 0;
  id.quoted = 0;
  id.value = 0;
  bool hit = id.in_eval(query_level, orig, result, &frames[first], nondet_bool());
  assert(scoped == 1 && !local_reads && !default_reads);
  unsigned reads = 0, expected = 0;
  for (unsigned i = first; i < 4; ++i) {
    if (i != 3 && python && i >= first + 2)
      continue;
    if (!frames[i].tabptr || (i == 3 && mask && quotes.count && quotes.quoted))
      break;
    ++reads;
    if (tables[i].present) {
      expected = 4 + i + (recursive && (i == 3 || query_level) ? 10 : 0);
      break;
    }
  }
  assert(reads == table_reads && hit == (expected != 0) && result.tag == expected);
}
