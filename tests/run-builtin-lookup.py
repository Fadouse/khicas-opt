#!/usr/bin/env python3
"""Keep builtin lookup names, aliases, tokens and initialization behavior unchanged."""

from repository import source_path
from pathlib import Path
import argparse
import json
import re
import subprocess
import tempfile
from integration_build import ROOT as root, function

p = argparse.ArgumentParser(
    description="Compare complete lexer lookup bodies using actual registration tables and instrumented pointer/token fixtures."
)
p.add_argument("--output", type=Path)
args = p.parse_args()
baseline = function(
    subprocess.check_output(["git", "show", "dff6974:kglobal.cc"], cwd=root, text=True),
    "    int find_or_make_symbol(",
).replace("find_or_make_symbol(", "before_find_or_make_symbol(", 1)
source = source_path("kglobal.cc").read_text()
signature = "  int find_or_make_symbol("
candidate = function(source, signature).replace("find_or_make_symbol(", "after_find_or_make_symbol(", 1)
start = source.index("  constexpr charptr_gen_unary builtin_lexer_functions")
builtin_rows = source[start : source.index(signature, start)]
lexer = source_path("input_lexer.cc").read_text()
start = lexer.index("    constexpr lexer_tab_int_type lexer_tab_int_values")
keywords = lexer[start : lexer.index("#ifndef NO_NAMESPACE_GIAC", start)]
if keywords not in source_path("input_lexer.ll").read_text():
    raise AssertionError("generated lexer and Flex keyword definitions differ")
# Keep all real keyword names and their ordering. Distinct stand-ins suffice
# for parser constants because both lookup bodies use the same metadata.
definitions = re.sub(r"//.*", "", source_path("lexer_tab_int.h").read_text())
constants = set(re.findall(r"\b(?:_\w+|T_\w+)\b", definitions)) - {"T_TO", "T_SYMBOL", "T_UNARY_OP"}
pointers = sorted(
    set(re.findall(r"^at_\w+", (source_path("static_lexer_.h")).read_text(), re.M))
)
text = r"""
#include <algorithm>
#include <cstring>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <new>
using namespace std; namespace ustl=std;
static bool count_allocations=false;static unsigned allocations=0;
void *operator new(size_t n){if(count_allocations)++allocations;void *p=malloc(n);if(!p)throw bad_alloc();return p;}
void operator delete(void *p) noexcept {free(p);}
#define GIAC_CONTEXT const context *contextptr
#define T_UNARY_OP 265
#define T_SYMBOL 259
#define T_TO 310
struct context { mutable int status=77;};
int &index_status(const context *p){return p->status;}
struct unary_function_ptr {uintptr_t marker;};
static void (*on_pointer_construction)()=0;
struct gen {uintptr_t _FUNC_; int subtype,type;string symbol;
 gen(int n=0):_FUNC_(n),subtype(0),type(0){}
 gen(const unary_function_ptr *p):_FUNC_(reinterpret_cast<uintptr_t>(p)),subtype(1),type(13){if(on_pointer_construction){auto hook=on_pointer_construction;on_pointer_construction=0;hook();}}
};
gen identificateur(const string &s){gen r;r.type=6;r.symbol=s;return r;}
const gen plus_one=1;
struct charptr_gen_unary{const char *s;uintptr_t _FUNC_;unsigned short reserved;signed char subtype;unsigned char type;};
struct lexer_tab_int_type {
  const char *keyword;
  unsigned char status;
  int value;
  signed char subtype;
  short return_value;
};
// Supply the same table interfaces without including the calculator ABI.
#define __GIAC_INPUT_LEXER_H__
#define NO_NAMESPACE_GIAC
#include "cas_lexer_index.h"
"""
text += "enum { " + ", ".join(sorted(constants)) + " };\n"
text += builtin_rows + keywords
text += r"""
using charptr_gen=pair<const char*,gen>;
vector<charptr_gen> make_metadata(){vector<charptr_gen> v;for(auto &b:builtin_lexer_functions){gen g;g._FUNC_=b._FUNC_;g.subtype=b.subtype;g.type=b.type;v.emplace_back(b.s,g);}return v;}
vector<charptr_gen> metadata=make_metadata();
charptr_gen *builtin_lexer_functions_begin(){return metadata.data();}
charptr_gen *builtin_lexer_functions_end(){return metadata.data()+metadata.size();}
bool tri(const charptr_gen &a,const charptr_gen &b){return strcmp(a.first,b.first)<0;}
bool tri1(const lexer_tab_int_type &a,const lexer_tab_int_type &b){return strcmp(a.keyword,b.keyword)<0;}
using sym_string_tab = map<string, gen>;
// Each implementation sees its own first insertion and subsequent hits.
sym_string_tab symbols[2];
unsigned active;
sym_string_tab &syms() { return symbols[active]; }
int lock_syms_mutex() { return 0; }
void unlock_syms_mutex() {}
"""
for i, p in enumerate(pointers):
    text += f"const unary_function_ptr object_{p}={{{i}}};const unary_function_ptr *const {p}=&object_{p};\n"
text += baseline + candidate
text += r"""
const unary_function_ptr * const expected_pointers[] = {
#include "static_lexer_.h"
};
// Reject tables that would invalidate the short-name or sorted-range shortcuts.
constexpr lexer_tab_int_type bad_short[] = {{"x"}};
constexpr lexer_tab_int_type bad_initial[] = {{"0a"}};
constexpr lexer_tab_int_type bad_order[] = {{"zero"}, {"zebra"}};
constexpr lexer_tab_int_type duplicate[] = {{"if"}, {"if"}};
static_assert(!lexer_names_valid(bad_short, 1) && !lexer_names_valid(bad_initial, 1) &&
                  !lexer_names_valid(bad_order, 2) && !lexer_names_valid(duplicate, 2),
              "invalid lexer table accepted");

static context ctx;
static int nested_calls = 0;
void nested_lookup() {
  gen r;
  if (after_find_or_make_symbol("evalf", r, 0, false, &ctx) != T_UNARY_OP ||
      r._FUNC_ != reinterpret_cast<uintptr_t>(at_evalf))
    abort();
  ++nested_calls;
}

static unsigned compared;
void equal(const string & s) {
  ++compared;
  context a, b;
  gen old, newer;
  active = 0;
  int ta = before_find_or_make_symbol(s, old, 0, false, &a);
  active = 1;
  int tb = after_find_or_make_symbol(s, newer, 0, false, &b);
  if (ta != tb || old._FUNC_ != newer._FUNC_ || old.subtype != newer.subtype ||
      old.type != newer.type || old.symbol != newer.symbol || a.status != b.status ||
      symbols[0].size() != symbols[1].size()) {
    cerr << "DIFFERENCE " << s << endl;
    exit(1);
  }
}

template <class Offset, class T, size_t N>
void check_ranges(const lexer_index<Offset> & index, const T (&rows)[N]) {
  unsigned next = 0;
  for (unsigned i = 0; i + 1 < index.size; ++i) {
    cas_range r = index.range(i);
    if (r.lo != next || r.lo > r.hi || r.hi > N)
      abort();
    for (; next < r.hi; ++next) {
      const char * name = lexer_name(rows[next]);
      if (lexer_bucket(name) != i || (next && strcmp(lexer_name(rows[next - 1]), name) >= 0))
        abort();
    }
  }
  if (next != N)
    abort();
}

int main() {
  check_ranges(builtin_index, builtin_lexer_functions);
  check_ranges(keyword_index, lexer_tab_int_values);
  // First candidate lookup is reentered during the selected pointer conversion.
  on_pointer_construction = nested_lookup;
  gen r;
  int first = after_find_or_make_symbol("sin", r, 0, false, &ctx);
  if (nested_calls != 1 || first != T_UNARY_OP || r._FUNC_ != reinterpret_cast<uintptr_t>(at_sin))
    abort();
  for (size_t i = 0; i < metadata.size(); ++i) {
    equal(metadata[i].first);
    context c;
    gen g;
    int token = after_find_or_make_symbol(metadata[i].first, g, 0, false, &c);
    auto & m = builtin_lexer_functions[i];
    int expected = m.subtype + (m.subtype < 0 ? 512 : 256);
    if (token != expected ||
        g._FUNC_ != reinterpret_cast<uintptr_t>(expected_pointers[i]) + (m._FUNC_ % 2))
      abort();
  }
  for (const char * s : {"False", "True", "while", "", "a_new_symbol",
                         "a_very_long_new_symbol_to_test_lifetime_without_copy"}) {
    equal(s);
    equal(s);
  }
  for (const auto & row : lexer_tab_int_values)
    equal(row.keyword);
  // Include every byte at both decision boundaries, all empty buckets,
  // and strict prefixes and extensions of registered names.
  for (unsigned i = 1; i <= 255; ++i) {
    string name(1, char(i));
    equal(name);
    equal(name + "m");
    equal(name + "n");
    equal(string("a") + char(i));
  }
  auto neighbors = [](const string & name) {
    equal(name + "_missing");
    for (size_t i = 1; i < name.size(); ++i)
      equal(name.substr(0, i));
  };
  for (const auto & row : builtin_lexer_functions)
    neighbors(row.s);
  for (const auto & row : lexer_tab_int_values)
    neighbors(row.keyword);
  const char * longest = "";
  for (auto & p : metadata)
    if (strlen(p.first) > strlen(longest))
      longest = p.first;
  const string s(longest);
  context c;
  allocations = 0;
  count_allocations = true;
  before_find_or_make_symbol(s, r, 0, false, &c);
  count_allocations = false;
  unsigned before = allocations;
  allocations = 0;
  count_allocations = true;
  after_find_or_make_symbol(s, r, 0, false, &c);
  count_allocations = false;
  unsigned after = allocations;
  if (!before || after)
    abort();
  cout << "{\"builtin_count\":" << metadata.size()
       << ",\"all_tokens_aliases_identical\":true,\"first_call_reentry\":true"
       << ",\"keyword_count\":" << lexer_tab_int_values_n
       << ",\"keyword_symbol_cases\":" << compared - metadata.size()
       << ",\"long_name_allocations_before\":" << before
       << ",\"long_name_allocations_after\":" << after << "}" << endl;
}
"""
with tempfile.TemporaryDirectory(prefix="khicas-builtin-lookup-") as tmp:
    d = Path(tmp)
    (d / "lookup.cc").write_text(text)
    rows = []
    for release in [False, True]:
        exe = d / ("release" if release else "debug")
        subprocess.run(
            [
                "c++",
                "-std=c++11",
                "-O2",
                "-fno-threadsafe-statics",
                "-iquote",
                str(source_path("static_lexer.h").parent),
                "-iquote",
                str(source_path("cas_lexer_index.h").parent),
                str(d / "lookup.cc"),
                "-o",
                str(exe),
            ]
            + (["-DRELEASE"] if release else []),
            check=True,
        )
        out = subprocess.check_output([str(exe)], text=True)
        j = json.loads(out)
        j["release"] = release
        rows.append(j)
        print(out, end="")
    if args.output:
        args.output.write_text(
            json.dumps(
                {
                    "scope": (
                        "Original and candidate lookup bodies with repository builtin and keyword "
                        "tables, mock parser constants and gen/pointer objects."
                    ),
                    "cases": rows,
                },
                indent=2,
            )
            + "\n"
        )
