// Copy one display chunk. Long input stops at a character boundary, with
// room for the second byte of a Casio character and a trailing NUL.
enum { CONSOLE_TOKEN_BYTES = 128 };

static unsigned console_piece(char * word, const char * start, unsigned left) {
  unsigned n = left;
  if (left >= CONSOLE_TOKEN_BYTES) {
    n = 0;
    while (n < CONSOLE_TOKEN_BYTES - 2) {
      const unsigned char c = start[n];
      n += is_wchar(c) ? 2 : 1;
    }
  }
  memcpy(word, start, n);
  word[n] = 0;
  return n;
}
