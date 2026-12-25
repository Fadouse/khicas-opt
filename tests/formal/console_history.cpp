// Model one arbitrary retained row. The actual device transition runs with
// the full 64-entry layout. Separate memory.c contracts cover byte moves.
#include <assert.h>
extern "C" unsigned char __CPROVER_memory[];
extern int nondet_int();
extern unsigned nondet_uint();
extern bool nondet_bool();
enum {
  LINE_MAX = 64,
  LINE_DISP_MAX = 9,
  EDIT_LINE_MAX = 2048,
  LINE_TYPE_INPUT = 0,
  LINE_TYPE_OUTPUT = 1,
  CONSOLE_NEW_LINE_SET = 1,
  CONSOLE_MEM_ERR = -1,
  CONSOLE_ARG_ERR = -2,
  CONSOLE_NO_EVENT = -3
};
static const unsigned minbufsize = 256;
struct console_line {
  unsigned char * str;
  short readonly, type;
  int start_col, disp_len;
};
struct location {
  int x, y;
};
static location Cursor;
static int Start_Line, Last_Line, console_changed;
static console_line rows[LINE_MAX], *Line;
static unsigned char edit, fresh, first, retained, *Edit_Line;
static unsigned calls, copies, releases, moves, watch, bytes, capacity;
static bool deny, malformed;

static unsigned text_length(const char * p) {
  if (p == (const char *)&edit)
    return bytes;
  assert(!edit && *p == 'D');
  return 4;
}
static int Console_GetDispLen(const unsigned char * text) {
  return malformed ? CONSOLE_ARG_ERR : (int)text_length((const char *)text);
}
static void * console_malloc(unsigned n) {
  assert(n <= EDIT_LINE_MAX + 1 && !copies && !moves && !releases);
  capacity = n;
  ++calls;
  return deny ? 0 : &fresh;
}
static void console_free(void * p) {
  assert(p == &first && !releases && copies && !moves && calls && !deny);
  ++releases;
}
static void transfer(unsigned char * dst, const unsigned char * src, unsigned n) {
  assert(dst != src && n == text_length((const char *)src) + 1);
  assert((dst == &first && n <= minbufsize) || (dst == &fresh && n <= capacity && !deny));
  ++copies;
}
static void shift(console_line * dst, const console_line * src, unsigned n) {
  assert(dst == Line && src == Line + 1 && n == (LINE_MAX - 2) * sizeof(console_line));
  assert(watch >= 1 && watch < LINE_MAX - 1);
  dst[watch - 1] = src[watch - 1];
  ++moves;
}
#define strlen text_length
#define memcpy transfer
#define memmove shift
#include "../../src/ui/console_history.inc"

void history_roll() {
  Line = rows;
  int last = Last_Line = nondet_int();
  __CPROVER_assume(last >= 0 && last < LINE_MAX);
  int y = Cursor.y = nondet_int();
  __CPROVER_assume(y >= 0 && y < LINE_DISP_MAX && y <= last);
  Cursor.x = 5;
  Start_Line = last - y;
  Edit_Line = &edit;
  bytes = nondet_uint();
  deny = nondet_bool();
  malformed = nondet_bool();
  edit = bytes ? 'x' : 0;
  int kind = nondet_bool() ? LINE_TYPE_INPUT : LINE_TYPE_OUTPUT;
  watch = nondet_uint();
  __CPROVER_assume(watch >= 1 && watch < LINE_MAX - 1);
  Line[0].str = &first;
  if (watch < (unsigned)last)
    Line[watch].str = &retained;
  Line[last].str = Edit_Line;
  Line[last].type = kind;
  bool full = last == LINE_MAX - 1;
  unsigned size = bytes ? bytes : 4;
  bool reuse = full && size < minbufsize;
  int status = Console_NewLine(kind, 1);
  int expected = !bytes && kind == LINE_TYPE_INPUT   ? CONSOLE_NO_EVENT
                 : size > EDIT_LINE_MAX || malformed ? CONSOLE_ARG_ERR
                 : !reuse && deny                    ? CONSOLE_MEM_ERR
                                                     : CONSOLE_NEW_LINE_SET;
  assert(status == expected && Edit_Line == &edit);
  if (status != CONSOLE_NEW_LINE_SET) {
    assert(!copies && !moves && !releases && !console_changed);
    assert(Last_Line == last && Start_Line == last - y && Cursor.y == y && Cursor.x == 5);
    assert(Line[last].str == Edit_Line && edit == (bytes ? 'x' : 0));
    if (last)
      assert(Line[0].str == &first);
    return;
  }
  assert(Last_Line == (full ? last : last + 1));
  assert(Last_Line == Start_Line + Cursor.y && Cursor.y >= 0 && Cursor.y < LINE_DISP_MAX);
  assert(!Cursor.x && !edit && console_changed);
  assert(copies == 1 && moves == (unsigned)full && calls == (unsigned)!reuse);
  assert(releases == (unsigned)(full && !reuse));
  assert(Line[Last_Line].str == Edit_Line && !Line[Last_Line].readonly);
  const console_line & saved = Line[Last_Line - 1];
  assert(saved.str == (reuse ? &first : &fresh) && saved.readonly == 1 && saved.type == kind);
  assert(saved.disp_len == (int)size && !saved.start_col);
  if (watch < (unsigned)last)
    assert(Line[watch - (unsigned)full].str == &retained);
}

void history_invalid() {
  Line = nondet_bool() ? &rows[0] : 0;
  Edit_Line = nondet_bool() ? &edit : 0;
  Last_Line = nondet_int();
  Start_Line = nondet_int();
  Cursor.y = nondet_int();
  edit = 'x';
  // There is no valid borrowed row, including when the indices are valid.
  assert(Console_NewLine(LINE_TYPE_INPUT, 1) == CONSOLE_ARG_ERR);
  assert(!calls && !copies && !releases && !moves && edit == 'x');
}
