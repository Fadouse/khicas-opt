// Run the packaged add-in at its linked addresses. No Casio ROM needed.
#include "giacPCH.h"
#include "input_lexer.h"
#include "console.h"
#include <gint/kmalloc.h>

extern giac::context * contextptr;
extern int esc_flag;
extern kmalloc_arena_t ram3M;
extern char *pythonjs_static_heap, malloc_heap[];

extern const char ram_filename[];
extern int chk_ram2M(const char *, int);
extern void run(const char *, int);
extern "C" {
void vm_serial(const char *);
void vm_stop();
void vm_press_ac();
void vm_deny_fallback(int);
void * cas_buffer_resize(void *, size_t);
void cas_buffer_free(void *);
int vm_idle();
char * c_load_script(const char *);
}

#ifdef VM_SIMPLIFY_CONTRACTS
#include "simplify-structure.inc"
#endif
#ifdef VM_POOLED_OWNERS
#include "owners.inc"
#endif

static void field(unsigned x) {
  char buf[10];
  char * p = buf + sizeof(buf);
  do {
    *--p = '0' + x % 10;
    x /= 10;
  } while (x);
  while (p != buf + sizeof(buf))
    *(volatile char *)0xffe8000c = *p++;
  vm_serial("\t");
}

#ifndef VM_POOLED_OWNERS
static void * bf_resize(void *, void * p, size_t n) {
  return realloc(p, n);
}
#endif

// QEMU SH4 TMU0 runs on the virtual clock. With -icount the number of
// ticks reflects guest work, independent of the host's CPU frequency.
static volatile unsigned char & tstr = *(volatile unsigned char *)0xffd80004;
static volatile unsigned & tcnt = *(volatile unsigned *)0xffd8000c;

// A broken SH carry bit silently changes signs in the floating-point runtime.
static bool rotate_ok() {
  unsigned value = ~0u, left, right;
  __asm__ volatile("rotl %0\n\tmovt %1\n\trotr %0\n\tmovt %2"
                   : "+r"(value), "=&r"(left), "=&r"(right)::"t");
  return left && right;
}

static bool cancel_test() {
  giac::execution_in_progress = 1;
  giac::set_abort();
  giac::set_abort();
  giac::clear_abort();
  vm_press_ac();
  bool stopped = esc_flag && ctrl_c && interrupted && giac::kbd_interrupted &&
                 giac::is_undef(giac::factorial(500));
  giac::clear_abort();
  giac::clear_abort();
  giac::execution_in_progress = 0;
  return stopped && vm_idle();
}

#ifndef VM_LEGACY
// The default environment is a null pointer on the CG50. Dispatch must be
// observable even for an unbound name and must not consult a fake table.
static bool lookup_test() {
  giac::gen name = giac::identificateur("vm_lookup");
  giac::identificateur & id = *name._IDNTptr;
  giac::gen out = 0;
  if (giac::context0 || !giac::local_eval(0) || !id.quoted ||
      !id.in_eval(1, name, out, 0) || out != name)
    return false;
  out = 0;
  *id.quoted = 1;
  if (id.in_eval(1, name, out, 0) || out != 0)
    return false;
  *id.quoted = 0;
  id.value = new giac::gen(17);
  if (id.in_eval(1, name, out, contextptr) || out != 0 ||
      !id.in_eval(1, name, out, 0) || out != 17)
    return false;
  id.push(-1, 23);
  if (!id.in_eval(1, name, out, 0) || out != 23 || !giac::local_eval(0))
    return false;
  id.localvalue->push_back(0); // incomplete pair must not access end() - 2
  return !id.in_eval(1, name, out, 0) && out == 23;
}

// The parser normally represents 1/x as an inverse. Construct a genuine
// internal _FRAC to test the quotient rule on a nonconstant denominator.
static bool fraction_test() {
  using namespace giac;
  // Evaluate the same borrowed input twice. A returned fraction must not
  // own or mutate either argument, even on a divide-by-zero path.
  gen pair = makesequence(gen(-35), gen(15));
  symbolic divide(at_division, pair), subtract(at_binary_minus, pair);
  int owners = pair.ref_count();
  for (unsigned i = 0; i < 2; ++i) {
    gen q = divide.eval(1, contextptr);
    if (q.type != _FRAC || q._FRACptr->num != -7 || q._FRACptr->den != 3 ||
        subtract.eval(1, contextptr) != -50 || pair.ref_count() != owners ||
        pair[0] != -35 || pair[1] != 15)
      return false;
  }
  if (!is_undef(symbolic(at_division, makesequence(0, 0)).eval(1, contextptr)) ||
      !is_inf(symbolic(at_division, makesequence(7, 0)).eval(1, contextptr)))
    return false;
  gen flag(1);
  flag.subtype = _INT_BOOLEAN;
  gen mixed = makesequence(flag, gen(3));
  if (symbolic(at_division, mixed).eval(1, contextptr) != rdiv(flag, gen(3), contextptr) ||
      mixed[0].subtype != _INT_BOOLEAN)
    return false;
  giac::gen x(giac::identificateur("x"));
  giac::gen f(giac::fraction(x + 1, x - 1));
  giac::gen d = giac::derive(f, x, contextptr);
  for (int i = -5; i <= 6; ++i) {
    if (i == 1)
      continue;
    giac::gen value = giac::subst(d, x, giac::gen(i), false, contextptr);
    if (!(value * giac::gen((i - 1) * (i - 1)) == -2))
      return false;
  }
  return f.type == giac::_FRAC;
}

// Exercise the linked uSTL adapter, including exhaustion, reuse and growth.
// The first free slot must return to its original state after every round.
static bool buffer_test() {
  static unsigned char * slots[576];
  void * first = cas_buffer_resize(NULL, 8);
  if (!first)
    return false;
  cas_buffer_free(first);
  void * first48 = cas_buffer_resize(NULL, 48);
  if (!first48)
    return false;
  cas_buffer_free(first48);
  for (unsigned round = 0; round < 3; ++round) {
    for (unsigned i = 0; i < 576; ++i) {
      slots[i] = (unsigned char *)cas_buffer_resize(NULL, 48);
      if (!slots[i] || (!i && slots[i] != first48))
        return false;
      for (unsigned j = 0; j < 48; ++j)
        slots[i][j] = (i + j) ^ (i >> 8);
    }
    for (unsigned i = 0; i < 576; ++i) {
      void * p = cas_buffer_resize(slots[i], 96);
      if (!p)
        return false;
      for (unsigned j = 0; j < 48; ++j)
        if (((unsigned char *)p)[j] != (unsigned char)((i + j) ^ (i >> 8)))
          return false;
      cas_buffer_free(p);
    }
  }
  // A real vector must use the restored slot, retain every live gen through
  // growth and leave the moved-from vector empty.
  giac::vecteur v;
  v.push_back(giac::gen(7));
  if (v.begin() != first)
    return false;
  for (unsigned i = 1; i < 80; ++i)
    v.push_back(giac::gen(int(i)) / 7);
  giac::gen result(giac::take_vector(v));
  if (!v.empty() || result._VECTptr->size() != 80 || result[0] != 7)
    return false;
  for (int i = 1; i < 80; ++i)
    if (7 * result[i] != i)
      return false;
  return true;
}

#endif

// Fill the header pool and cross its boundary, free alternate slots, then reuse them.
static bool pool_test() {
  giac::vecteur v;
  v.reserve(1152);
  for (unsigned i = 0; i < 1152; ++i)
    v.push_back(giac::new_ref_vecteur(giac::vecteur(1, giac::gen(int(i)))));
  for (unsigned i = 0; i < 1152; i += 2)
    v[i] = 0;
  for (unsigned i = 0; i < 1152; i += 2)
    v[i] = giac::new_ref_vecteur(giac::vecteur(1, giac::gen(int(i))));
  for (unsigned i = 0; i < 1152; ++i)
    if (v[i]._VECTptr->front().val != int(i))
      return false;
  return true;
}

// Force the non-Hessenberg entry, independent of the starting point
// chosen by a particular algebraic root finder. An unconstructed global
// diagnostics vector used to stop the guest even on a one-element matrix.
static bool schur_test() {
  giac::std_matrix<giac::gen> h, p;
  h.push_back(giac::vecteur(1, giac::gen(7)));
  return giac::francis_schur(h, 0, 1, p, 16, 1e-12, false, false, false, true, contextptr) &&
         h.size() == 1 && h[0].size() == 1 && h[0][0] == 7;
}

// The right hand side can be owned by the object being assigned to.
static bool alias_test() {
  for (int i = 1; i <= 128; ++i) {
    giac::gen v(giac::vecteur(2, giac::gen(i) / 3));
    giac::gen a(giac::vecteur(2, v));
    v = 0;
    a = a._VECTptr->front();
    a = a._VECTptr->back();
    a = a;
    if (3 * a != i)
      return false;
    a = giac::gen(giac::vecteur(1, giac::gen(i + .25)));
    a = a._VECTptr->front();
    if (a.type != giac::_DOUBLE_ || a._DOUBLE_val != i + .25)
      return false;
  }
  return true;
}

static bool help_test() {
  const char *how = 0, *syntax = 0, *examples = 0, *related = 0;
  static const char point_examples[] = "diff(x^3,x=2);diff(x^3,x,2);";
  return giac::has_static_help("intsteps", 2, how, syntax, examples, related) && how && *how &&
         syntax && !strcmp(syntax, "intsteps(f[,x[,a,b]])") && examples && *examples && related &&
         *related && giac::has_static_help("sech", 2, how, syntax, examples, related) &&
         giac::has_static_help("diff", 2, how, syntax, examples, related) && syntax &&
         !strcmp(syntax, "f,x[,n] or f,x=a[,n]") && examples &&
         !strncmp(examples, point_examples, sizeof(point_examples) - 1);
}

// The staged medium is read-only. Vary the reported length and read status
// to exercise the calculator's script loader without executing any script.
static bool script_test() {
  volatile int * size = (volatile int *)0x8e000000;
  volatile int * fault = (volatile int *)0x8e00003c;
  const char * file = (const char *)0x8e000004;
  int saved = *size;
  *size = 19;
  char * data = c_load_script(file);
  bool ok = data && !memcmp(data, (const void *)0x8f000000, 19) && !data[19] && !data[23];
  free(data);
  *fault = 1;
  ok = ok && !c_load_script(file) && vm_idle();
  *fault = -1;
  ok = ok && !c_load_script(file) && vm_idle();
  *fault = 0;
  *size = -1;
  ok = ok && !c_load_script(file) && vm_idle();
  *size = 0;
  data = c_load_script(file);
  ok = ok && data && !*data;
  free(data);
  *size = saved;
  return ok && !c_load_script(0) && !c_load_script("") && vm_idle();
}

static bool reload_test() {
  volatile unsigned * p = (volatile unsigned *)0xac200000;
  if (chk_ram2M(ram_filename, 0) != 1)
    return false;
  *p ^= 1;
  return !chk_ram2M(ram_filename, 0) && chk_ram2M(ram_filename, 1) == 1 &&
         chk_ram2M(ram_filename, 0) == 1 && vm_idle();
}

extern int dconsole_mode;
extern unsigned char * Edit_Line;
extern console_line * Line;
extern location Cursor;
extern "C" void vm_keys(const unsigned char *, unsigned);
extern "C" int vm_selected(const char *);
extern "C" int vm_keys_consumed();
extern "C" void vm_watch_view(unsigned, unsigned short *);
extern "C" const char * vm_view_menu();
extern void check_do_graph(giac::gen &, const giac::gen &, int, GIAC_CONTEXT);
extern void drawLine(int, int, int, int, int);
namespace giac {
  void draw_line(int, int, int, int, int);
}

// Cross-check the display path and the CAS pixel path. A reversed line used
// to step by 255 forever on the real big-endian target.
#ifdef TURTLETAB
namespace giac {
  int turtle_stack_push_back(const logo_turtle &);
}

static bool turtle_storage() {
  using namespace giac;
  if (turtle_stack_size)
    return false;
  logo_turtle t;
  if (t.s != -1 || t.turtle_length != 1)
    return false;
  // Check all widths in the serialized state, including those only
  // accessible by restoring a drawing. Exercise the last physical row.
  for (unsigned i = 1; i < 2048; ++i) {
    t.x = i + 0.25;
    t.color = i;
    t.turtle_length = i & 255;
    t.mark = (i & 1) != 0;
    t.visible = (i & 2) != 0;
    t.direct = (i & 4) != 0;
    if (i <= 256) {
      gen state = turtle2gen(t);
      if (state.type != _VECT || state._VECTptr->size() != 6)
        return false;
      logo_turtle u = vecteur2turtle(*state._VECTptr);
      if (u.turtle_length != (i & 255) || u.color != t.color || u.mark != t.mark ||
          u.visible != t.visible || u.direct != t.direct || u.s != -1)
        return false;
    }
    if (turtle_stack_push_back(t) != int(i + 1))
      return false;
  }
  for (unsigned i = 1; i < 2048; ++i)
    if (tablogo[i].x != i + 0.25 || tablogo[i].color != int(i) ||
        tablogo[i].turtle_length != (i & 255))
      return false;
  turtle_stack_size = 0;
  return true;
}
#endif

static bool graphics_test() {
#ifdef TURTLETAB
  if (!turtle_storage())
    return false;
#endif
  volatile unsigned short * screen = (volatile unsigned short *)0x8d200000;
  for (int cas = 0; cas < 2; ++cas) {
    void (*line)(int, int, int, int, int) = cas ? giac::draw_line : drawLine;
    const unsigned short ink = cas ? 0x5678 : 0x1234;
    line(12, 192, 12, 24, ink);
    line(383, 30, 0, 30, ink);
    line(83, 93, 22, 32, ink);
    line(83, 32, 22, 93, ink);
    for (int i = 24; i <= 192; ++i)
      if (screen[i * 384 + 12] != ink)
        return false;
    for (int i = 0; i < 384; ++i)
      if (screen[30 * 384 + i] != ink)
        return false;
    for (int i = 0; i <= 61; ++i)
      if (screen[(i + 32) * 384 + 22 + i] != ink || screen[(93 - i) * 384 + 22 + i] != ink)
        return false;
    if (screen[31 * 384 + 83] == ink || screen[94 * 384 + 83] == ink)
      return false;
  }
  return true;
}

static bool menu_test(bool custom) {
  dconsole_mode = 1;
  if (Console_Init() != 0 || !Edit_Line)
    return false;
  const unsigned char exit_key = 15, ac = 35, up = 11, down = 16, execute = 52;
  if (custom) {
    // An overlong line is skipped as one entry. An unterminated final
    // entry is selectable in full even when the display is clipped.
    const unsigned char sequence[] = {0, 1, execute};
    vm_keys(sequence, sizeof(sequence));
    return Console_GetKey() == 0 && vm_selected("FunctionWithALongMenuEntry") &&
           !strcmp((const char *)Edit_Line, "FunctionWithALongMenuEntry(x)");
  }
  const unsigned char letter_g[] = {12, 24}; // ALPHA then G
  vm_keys(letter_g, sizeof(letter_g));
  if (Console_GetKey() != 0 || !vm_keys_consumed() || strcmp((const char *)Edit_Line, "G"))
    return false;
  Console_Clear_EditLine();
  const char * const initial[] = {"simplify(", "'", "plot("};
  for (unsigned round = 0; round < 12; ++round) {
    for (unsigned char f = 0; f < 3; ++f) {
      const unsigned char sequence[] = {f, round % 2 ? ac : exit_key};
      vm_keys(sequence, sizeof(sequence));
      if (Console_GetKey() != -3 || !vm_selected(initial[f]) || *Edit_Line)
        return false;
    }
  }
  const unsigned char select[] = {0, 42};
  vm_keys(select, sizeof(select));
  if (Console_GetKey() != 0 || !vm_selected("simplify(") ||
      strcmp((const char *)Edit_Line, "simplify("))
    return false;
  Console_Clear_EditLine();
  // Repeated switches must not grow the stack or continue at EOF.
  unsigned char repeated[132];
  for (unsigned i = 0; i < 128; ++i)
    repeated[i] = i % 2;
  repeated[128] = up;
  repeated[129] = up;
  repeated[130] = down;
  repeated[131] = execute;
  vm_keys(repeated, sizeof(repeated));
  if (Console_GetKey() != 0 || !vm_selected("diff(") || strcmp((const char *)Edit_Line, "diff("))
    return false;
  Console_Clear_EditLine();
  const unsigned char shifted[] = {6, 0, execute};
  vm_keys(shifted, sizeof(shifted));
  return Console_GetKey() == 0 && vm_selected("!") && !strcmp((const char *)Edit_Line, "!");
}

#ifdef VM_CONSOLE_HISTORY
#include "history.inc"
#endif

// Submit a line with EXE and leave its automatic formula view with EXIT.
// Check both the retained CAS value and what got printed after the view.
static void console_result(const char * input) {
  dconsole_mode = 1;
  if ((!Line && Console_Init()) || Console_Input((const unsigned char *)input)) {
    vm_serial("CONSOLE INPUT FAILED\n");
    vm_stop();
  }
  const unsigned char keys[] = {52, 15};
  vm_keys(keys, sizeof(keys));
  const char * expr = (const char *)Console_GetLine();
  if (!expr || strcmp(expr, input)) {
    vm_serial("CONSOLE LINE CHANGED\n");
    vm_stop();
  }
  vm_watch_view(1, 0);
  run(expr, 7);
  const giac::vecteur & history = giac::history_out(contextptr);
  if (history.empty() || !vm_keys_consumed() || !*vm_view_menu() || !vm_idle() ||
      strcmp(history.back().print(contextptr).c_str(), (const char *)Edit_Line)) {
    vm_serial("CONSOLE RESULT FAILED\n");
    vm_stop();
  }
  vm_serial("CONSOLE\t");
  vm_serial((const char *)Edit_Line);
  vm_serial("\n");
  if (Console_NewLine(LINE_TYPE_OUTPUT, 1) != CONSOLE_NEW_LINE_SET)
    vm_stop();
  Console_Disp();
  dconsole_mode = 0;
}

// Exercise the normal result dispatcher and keyboard loop. Export the last
// frame in lossless runs of RGB565 pixels, excluding the OS status line.
static void view_test(const char * input, bool draft) {
  unsigned char keys[144];
  unsigned n = 0;
  if (draft)
    keys[n++] = 24;                             // unshifted fraction key, labelled G
  const char choices[] = "123456LURDXEAG0+-<>"; // < and > hold F5 and F6
  const unsigned char codes[] = {0,  1,  2,  3,  4,  5,  10, 11,  17, 16,
                                 15, 52, 35, 24, 48, 45, 46, 132, 133};
  static_assert(sizeof(choices) - 1 == sizeof(codes), "key table mismatch");
  bool copied = false;
  while (*input && *input != ':' && n < sizeof(keys) - unsigned(draft)) {
    const char * k = strchr(choices, *input++);
    if (!k)
      break;
    copied |= *k == '2';
    keys[n++] = codes[k - choices];
  }
  if (*input != ':' || n == unsigned(draft)) {
    vm_serial("BAD VIEW REQUEST\n");
    vm_stop();
  }
  ++input;
  giac::gen source, result;
  if (draft) {
    dconsole_mode = 1;
    if (Console_Init() || Console_Input((const unsigned char *)input)) {
      vm_serial("DRAFT INPUT FAILED\n");
      vm_stop();
    }
    keys[n++] = 10; // return from Console_GetKey by moving left in the same line
  } else {
    source = giac::gen(input, contextptr);
    result = giac::eval(source, 1, contextptr);
  }
  const giac::gen saved = result;
  unsigned short * vram = (unsigned short *)0x8d200000;
  for (unsigned i = 0; i < 384 * 24; ++i)
    vram[i] = 0x5a5a;
  unsigned short * snapshot = draft ? (unsigned short *)0x8d400000 : 0;
  vm_keys(keys, n);
  vm_watch_view(draft ? 2 : 1, snapshot);
  unsigned start = tcnt;
  if (draft) {
    int column = Line[0].start_col + Cursor.x;
    if (Console_GetKey() || strcmp((const char *)Edit_Line, input) ||
        (copied && strcmp(paste_clipboard(), input)) ||
        Line[0].start_col + Cursor.x != (column ? column - 1 : 0)) {
      vm_serial("DRAFT CHANGED\n");
      vm_stop();
    }
    dconsole_mode = 0;
  } else
    check_do_graph(result, source, 1, contextptr);
  unsigned elapsed = start - tcnt;
  if (!vm_keys_consumed() || !vm_idle() || !(saved == result) || !*vm_view_menu()) {
    vm_serial("VIEW FAILED\n");
    vm_stop();
  }
  const volatile unsigned short * screen = draft ? snapshot : vram;
  for (unsigned i = 0; i < 384 * 24; ++i)
    if (screen[i] != 0x5a5a) {
      vm_serial("STATUS ROW OVERWRITTEN\n");
      vm_stop();
    }
  vm_serial("SOFTKEYS\t");
  vm_serial(vm_view_menu());
  vm_serial("\n");
  vm_serial("FRAME\t");
  field(elapsed);
  for (unsigned i = 384 * 24; i < 384 * 216;) {
    unsigned end = i + 1;
    while (end < 384 * 216 && screen[i] == screen[end])
      ++end;
    field(end - i);
    field(screen[i]);
    i = end;
  }
  vm_serial("\n");
}

// Resolve every release entry without executing a command or touching a
// peripheral. The host independently dereferences its expected ELF symbol.
static void registry_test() {
  unsigned count = giac::builtin_lexer_functions_end() - giac::builtin_lexer_functions_begin();
  for (unsigned i = 0; i < count; ++i) {
    const char * name = giac::builtin_lexer_functions[i].s;
    giac::gen value;
    int token = giac::find_or_make_symbol(name, value, NULL, false, contextptr);
    vm_serial("ENTRY\t");
    vm_serial(name);
    vm_serial("\t");
    field(token);
    field(value.type);
    field(value._FUNC_);
    vm_serial("\n");
  }
}

// Stay above the 432 KiB add-in RAM alias ending at 0x8c1cd000.
// Measure touched words below the current frame. This is a watermark, not
// an upper bound. Keep both passes outside the timed intervals.
static const unsigned stack_floor = 0x8c1d0000;
static unsigned mark_stack() {
  unsigned sp;
  __asm__ volatile("mov r15,%0" : "=r"(sp) : : "memory");
  if (sp < stack_floor || sp > 0x8c200000)
    vm_stop();
  for (unsigned p = stack_floor; p < sp; p += 4)
    *(volatile unsigned *)p = p ^ 0xa59463cbu;
  return sp;
}

static unsigned touched_stack(unsigned sp) {
  unsigned p = stack_floor;
  while (p < sp && *(volatile unsigned *)p == (p ^ 0xa59463cbu))
    p += 4;
  return sp - p;
}

extern "C" void vm_main() {
  vm_serial("KHICAS-SH4\n");
  if (!rotate_ok()) {
    vm_serial("SH4 ROTATE ERROR\n");
    vm_stop();
  }
  kmalloc_init();
  ram3M.name = "_3M";
  ram3M.is_default = 1;
  ram3M.start = (void *)0x8c480000;
  ram3M.end = (void *)0x8c600000;
  kmalloc_init_arena(&ram3M, true);
  kmalloc_add_arena(&ram3M);
  pythonjs_static_heap = malloc_heap;
  int loaded = chk_ram2M(ram_filename, 2);
  if (!vm_idle()) {
    vm_serial("OS_ERROR\n");
    vm_stop();
  }
  if (loaded <= 0) {
    vm_serial("LOAD_ERROR\t");
    field(unsigned(-loaded));
    vm_serial("\n");
    vm_stop();
  }
  kmalloc_gint_stats_t * stats = kmalloc_get_gint_stats(&ram3M);
  bf_ctx_ptr = malloc(sizeof(bf_context_t));
#ifdef VM_POOLED_OWNERS
  bf_context_init((bf_context_t *)bf_ctx_ptr, cas_number_resize, NULL);
#else
  bf_context_init((bf_context_t *)bf_ctx_ptr, bf_resize, NULL);
#endif
  giac::context ct;
  contextptr = &ct;
  // Batch CAS runs have no editor until the UI test calls Console_Init.
  dconsole_mode = 0;
  giac::rand_seed(1, contextptr);
  tstr = 0;
  *(volatile unsigned short *)0xffd80010 = 0;
  *(volatile unsigned *)0xffd80008 = ~0u;
  tcnt = ~0u;
  tstr = 1;
  bool profile = false;
  void * pressure = NULL;
  // Input is a series of NUL-terminated expressions and a final empty one.
  for (const char * s = (const char *)0x8e000040; *s; s += strlen(s) + 1) {
    esc_flag = ctrl_c = interrupted = giac::kbd_interrupted = 0;
    if (!strcmp(s, "@registry")) {
      registry_test();
      continue;
    }
    if (!strcmp(s, "@profile")) {
      profile = true;
      vm_serial("@profile\tOK\n");
      continue;
    }
    if (!strncmp(s, "@reserve:", 9)) {
      // Allocate from the same arena the add-in uses. Zero releases it.
      free(pressure);
      pressure = NULL;
      unsigned keep = 0;
      for (const char * p = s + 9; *p; ++p) {
        if (*p < '0' || *p > '9' || keep > 200000)
          vm_stop();
        keep = keep * 10 + (*p - '0');
      }
      if (keep && keep < stats->free_memory) {
        pressure = malloc(stats->free_memory - keep);
        if (!pressure)
          vm_stop();
      }
      vm_serial("FREE\t");
      field(stats->free_memory);
      vm_serial("\n");
      continue;
    }
#ifdef VM_CONSOLE_HISTORY
    if (!strcmp(s, "@tokens")) {
      if (!display_tokens() || !vm_idle() || ram3M.stats.total_failures) {
        vm_serial("DISPLAY TOKEN FAILED\n");
        vm_stop();
      }
      vm_serial("@tokens\tOK\n");
      continue;
    }
    if (!strcmp(s, "@history")) {
      if (!history_test() || !vm_idle() || ram3M.stats.total_failures != 1) {
        vm_serial("HISTORY FAILED\t");
        field(Last_Line);
        field(ram3M.stats.total_failures);
        field(stats->used_memory);
        vm_stop();
      }
      vm_serial("@history\tOK\n");
      continue;
    }
#endif
    if (!strncmp(s, "@console:", 9)) {
      console_result(s + 9);
      continue;
    }
    if (!strncmp(s, "@view:", 6)) {
      view_test(s + 6, false);
      continue;
    }
    if (!strncmp(s, "@draft:", 7)) {
      view_test(s + 7, true);
      continue;
    }
#ifdef VM_POOLED_OWNERS
#ifdef VM_PAIRED_ROWS
    if (!strcmp(s, "@matrix-refusal")) {
      unsigned used = stats->used_memory;
      if (!wide_pressure() || !matrix_refusal() || !vm_idle() ||
          used != stats->used_memory || ram3M.stats.total_failures != 1) {
        vm_serial("MATRIX_REFUSAL_FAILED\t");
        field(ram3M.stats.total_failures);
        field(stats->used_memory - used);
        vm_stop();
      }
      vm_serial("@matrix-refusal\tOK\n");
      continue;
    }
#endif
    if (!strcmp(s, "@owner-refusal")) {
      unsigned used = stats->used_memory;
      if (!owner_refusal(16) || !owner_refusal(32) || !owner_refusal(48) || !owner_refusal(160) ||
          !vm_idle() || used != stats->used_memory || ram3M.stats.total_failures != 4) {
        vm_serial("OWNER_REFUSAL_FAILED\t");
        field(ram3M.stats.total_failures);
        field(stats->used_memory - used);
        vm_stop();
      }
      vm_serial("@owner-refusal\tOK\n");
      continue;
    }
#endif
#ifdef VM_SIMPLIFY_CONTRACTS
    if (!strcmp(s, "@simplify-fragmentation")) {
      unsigned used = stats->used_memory;
      bool ok = simplify_fragmentation();
      if (!ok || !vm_idle() || used != stats->used_memory || ram3M.stats.total_failures != 2) {
        vm_serial("FRAGMENTATION_FAILED\t");
        field(stats->fragmentation_failures);
        field(stats->exhaustion_failures);
        field(ram3M.stats.total_failures);
        field(stats->used_memory - used);
        vm_serial("\n");
        vm_stop();
      }
      vm_serial("@simplify-fragmentation\tOK\n");
      continue;
    }
#endif
    if (*s == '@') {
      unsigned used = stats->used_memory;
#ifdef VM_SIMPLIFY_CONTRACTS
      unsigned probe_sp = profile && !strncmp(s, "@simplify-", 10) ? mark_stack() : 0;
      if (probe_sp)
        stats->peak_used_memory = used;
#endif
      bool menu = !strcmp(s, "@menu") || !strcmp(s, "@menufile");
      bool ok = (menu && menu_test(!strcmp(s, "@menufile"))) ||
#ifndef VM_LEGACY
#ifdef VM_POOLED_OWNERS
                (!strcmp(s, "@owners") && owner_test()) ||
#endif
#ifdef VM_SIMPLIFY_CONTRACTS
                (!strcmp(s, "@simplify-structure") && simplify_structure()) ||
                (!strcmp(s, "@simplify-pairs") && simplify_pairs()) ||
                (!strcmp(s, "@simplify-budget") && simplify_budget()) ||
                (!strcmp(s, "@simplify-editor") && simplify_editor()) ||
                (!strcmp(s, "@simplify-storage") && simplify_storage()) ||
                (!strcmp(s, "@simplify-pressure") && simplify_pressure()) ||
#endif
                (!strcmp(s, "@lookup") && lookup_test()) ||
                (!strcmp(s, "@buffers") && buffer_test()) ||
                (!strcmp(s, "@fractions") && fraction_test()) ||
#endif
                (!strcmp(s, "@graphics") && graphics_test()) ||
                (!strcmp(s, "@script") && script_test()) || (!strcmp(s, "@help") && help_test()) ||
                (!strcmp(s, "@cancel") && cancel_test()) || (!strcmp(s, "@pool") && pool_test()) ||
                (!strcmp(s, "@schur") && schur_test()) || (!strcmp(s, "@alias") && alias_test()) ||
                (!strcmp(s, "@reload") && reload_test());
      vm_serial(s);
      if (!ok || !vm_idle() || (!menu && used != stats->used_memory) ||
          ram3M.stats.total_failures) {
        vm_serial("\tFAILED\n");
        vm_stop();
      }
      vm_serial("\tOK\n");
#ifdef VM_SIMPLIFY_CONTRACTS
      if (probe_sp) {
        vm_serial("WATERMARK\t");
        field(touched_stack(probe_sp));
        field(stats->peak_used_memory - used);
        field(stats->used_memory - used);
        vm_serial("\n");
      }
#endif
      continue;
    }
    vm_serial("BEGIN\t");
    vm_serial(s);
    vm_serial("\n");
    unsigned sp = profile ? mark_stack() : 0;
    {
      unsigned start = tcnt;
      giac::gen input(s, contextptr);
      giac::gen expr = giac::equaltosto(input, contextptr);
      unsigned parsed = start - tcnt;
      stats->peak_used_memory = stats->used_memory;
      unsigned used = stats->used_memory;
      unsigned blocks = ram3M.stats.total_blocks;
      giac::execution_in_progress = 1;
      giac::set_abort();
      unsigned t = tcnt;
      giac::gen answer = giac::eval(expr, 1, contextptr);
      unsigned elapsed = t - tcnt;
      giac::clear_abort();
      giac::execution_in_progress = 0;
#ifndef VM_LEGACY
      if (giac::cas_limit_hit)
        answer = giac::string2gen("CAS resource limit", false);
#endif
      if (!vm_idle()) {
        vm_serial("OS_ERROR\n");
        vm_stop();
      }
      unsigned allocated = ram3M.stats.total_blocks - blocks;
      unsigned peak = stats->peak_used_memory - used;
      vm_serial("RESULT\t");
      field(parsed);
      field(elapsed);
      field(allocated);
      field(peak);
      field(ram3M.stats.total_failures);
      vm_serial(answer.print(contextptr).c_str());
      vm_serial("\n");
    }
    vm_serial("HEAP\t");
    field(stats->used_memory);
    vm_serial("\n");
    if (profile) {
      unsigned touched = touched_stack(sp);
      vm_serial("PROFILE\t");
      field(touched);
      field(stats->free_memory);
      field(ram3M.stats.total_failures);
      field(ctrl_c || interrupted);
      vm_serial("\n");
    }
  }
  vm_serial("DONE\n");
  vm_stop();
}
