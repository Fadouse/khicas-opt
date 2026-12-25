// The last entry borrows Edit_Line. All earlier entries own distinct
// console_malloc buffers. Finish every fallible step before rotating them.
int Console_NewLine(int pre_line_type, int pre_line_readonly) {
  if (!Line || !Edit_Line || (unsigned)Last_Line >= LINE_MAX || Start_Line < 0 ||
      Start_Line > Last_Line || (unsigned)Cursor.y >= LINE_DISP_MAX ||
      Cursor.y != Last_Line - Start_Line || Line[Last_Line].str != Edit_Line)
    return CONSOLE_ARG_ERR;
  const unsigned char * text = Edit_Line;
  if (!*text) {
    if (Line[Last_Line].type != LINE_TYPE_OUTPUT)
      return CONSOLE_NO_EVENT;
    static const unsigned char done[] = "Done";
    text = done;
  }
  const unsigned length = strlen((const char *)text);
  if (length > EDIT_LINE_MAX)
    return CONSOLE_ARG_ERR;
  const int columns = Console_GetDispLen(text);
  if (columns < 0)
    return CONSOLE_ARG_ERR;
  const bool full = Last_Line == LINE_MAX - 1;
  unsigned char * oldest = full ? Line[0].str : 0;
  if (full && (!oldest || oldest == Edit_Line))
    return CONSOLE_ARG_ERR;
  // Every console_malloc allocation can hold minbufsize bytes including
  // the terminator. A longer replacement needs independent storage.
  unsigned char * saved =
      oldest && length < minbufsize ? oldest : (unsigned char *)console_malloc(length + 1);
  if (!saved)
    return CONSOLE_MEM_ERR;
  memcpy(saved, text, length + 1);
  if (full) {
    if (oldest != saved)
      console_free(oldest);
    // The live edit buffer stays at the end of the array.
    memmove(Line, Line + 1, (LINE_MAX - 2) * sizeof(console_line));
    --Last_Line;
    if (Start_Line)
      --Start_Line;
  }
  console_line & row = Line[Last_Line++];
  row.str = saved;
  row.type = pre_line_type;
  row.readonly = pre_line_readonly;
  row.start_col = 0;
  row.disp_len = columns;
  Edit_Line[0] = 0;
  console_line & edit = Line[Last_Line];
  edit.str = Edit_Line;
  edit.readonly = 0;
  edit.type = LINE_TYPE_INPUT;
  edit.start_col = edit.disp_len = 0;
  Cursor.x = 0;
  if (Last_Line - Start_Line >= LINE_DISP_MAX)
    ++Start_Line;
  Cursor.y = Last_Line - Start_Line;
  console_changed = 1;
  return CONSOLE_NEW_LINE_SET;
}
