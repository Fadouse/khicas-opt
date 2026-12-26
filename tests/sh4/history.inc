// OS test doubles can collect every rendered chunk without clipping.
extern int print_color(int, int, const char *, int, bool, bool, GIAC_CONTEXT);
extern "C" void vm_expect_text(const unsigned char *);
extern "C" int vm_text_matched();

static bool display_tokens() {
  unsigned char text[EDIT_LINE_MAX + 1];
  const unsigned lengths[] = {125, 126, 127, 128, 129, 255, 256, 257, 1023, EDIT_LINE_MAX - 1};
  for (unsigned n : lengths) {
    for (unsigned kind = 0; kind < 5; ++kind) {
      memset(text, kind == 0 ? ' ' : kind == 1 ? '7' : 't', n);
      if (kind >= 3) {
        text[0] = text[n - 1] = '"';
        if (kind == 4)
          for (unsigned i = 1; i + 2 < n; i += 2) {
            text[i] = 0xe5;
            text[i + 1] = 0x9b;
          }
      }
      text[n] = 0;
      vm_expect_text(text);
      print_color(0, 0, (const char *)text, 0, false, false, contextptr);
      if (!vm_text_matched())
        return false;
    }
  }
  return true;
}

// Exercise the linked console with real allocations and screen indices.
extern int Start_Line, Last_Line;

static bool history_test() {
  dconsole_mode = 1;
  if (Console_Init() || !Edit_Line || Console_NewLine(LINE_TYPE_INPUT, 1) != CONSOLE_NO_EVENT)
    return false;
  const volatile kmalloc_gint_stats_t * stats = kmalloc_get_gint_stats(&ram3M);
  const unsigned base = stats->used_memory;
  unsigned char * draft = Edit_Line;
  unsigned peak = 0;
  for (int i = 0; i < 4 * LINE_MAX; ++i) {
    memset(draft, 'A' + i % 26, 255);
    draft[255] = 0;
    unsigned char * oldest = Line[0].str;
    bool full = i >= LINE_MAX - 1;
    if (Console_NewLine(i % 2, 1) != CONSOLE_NEW_LINE_SET || draft != Edit_Line || *draft ||
        Last_Line != (full ? LINE_MAX - 1 : i + 1) || Line[Last_Line].str != draft ||
        Start_Line + Cursor.y != Last_Line || Cursor.y < 0 || Cursor.y >= LINE_DISP_MAX)
      return false;
    if (!full)
      peak = stats->used_memory;
    else if (peak != stats->used_memory || Line[Last_Line - 1].str != oldest)
      return false;
    for (int j = 0; j < Last_Line; ++j) {
      const console_line & row = Line[j];
      int seq = i + 1 - Last_Line + j;
      if (!row.str || row.str == draft || row.str[0] != 'A' + seq % 26 ||
          row.str[254] != row.str[0] || row.str[255] || row.disp_len != 255 ||
          row.type != seq % 2 || !row.readonly)
        return false;
    }
  }
  // A 256-byte string needs more than a minimum slot once terminated.
  // Refuse the allocation and check that the exact same draft can retry.
  memset(draft, 'q', 256);
  draft[256] = 0;
  console_line before[LINE_MAX];
  memcpy(before, Line, sizeof(before));
  void * held = malloc(stats->free_memory - 128);
  if (!held || stats->free_memory > 128)
    return false;
  vm_deny_fallback(1);
  int rc = Console_NewLine(LINE_TYPE_INPUT, 1);
  vm_deny_fallback(0);
  free(held);
  if (rc != CONSOLE_MEM_ERR || memcmp(before, Line, sizeof(before)) || Edit_Line != draft ||
      draft[0] != 'q' || draft[255] != 'q' || draft[256] || stats->used_memory != peak)
    return false;
  if (Console_NewLine(LINE_TYPE_INPUT, 1) != CONSOLE_NEW_LINE_SET ||
      Line[Last_Line - 1].disp_len != 256 || Line[Last_Line - 1].str[255] != 'q' ||
      Line[Last_Line - 1].str[256])
    return false;
  draft[0] = 0xe5;
  draft[1] = 0;
  if (Console_NewLine(LINE_TYPE_INPUT, 1) != CONSOLE_ARG_ERR || draft[0] != 0xe5)
    return false;
  memset(draft, 'z', EDIT_LINE_MAX - 1);
  draft[EDIT_LINE_MAX - 1] = 0;
  if (Console_NewLine(LINE_TYPE_INPUT, 1) != CONSOLE_NEW_LINE_SET ||
      Line[Last_Line - 1].disp_len != EDIT_LINE_MAX - 1)
    return false;
  Line[Last_Line].type = LINE_TYPE_OUTPUT;
  if (Console_NewLine(LINE_TYPE_OUTPUT, 1) != CONSOLE_NEW_LINE_SET ||
      strcmp((const char *)Line[Last_Line - 1].str, "Done"))
    return false;
  dconsole_mode = 0;
  return !Console_Init() && stats->used_memory == base && !Last_Line && !Start_Line;
}
