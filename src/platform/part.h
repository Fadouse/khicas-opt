// The packer replaces these two words in the main binary after extracting the
// matching .rominram. Volatile keeps the compiler from folding their values.
static const volatile unsigned part_tag[2] = {0x4b484932u, 0x41433221u}; // KHI2AC2!
static const unsigned part_limit = 2500 * 1024 - 4;                      // prizm.ld and prizmemu.ld

static bool valid_part_size(int bytes) {
  return bytes > 0 && unsigned(bytes) <= part_limit && unsigned(bytes) == part_tag[0];
}

// A word-at-a-time FNV-style checksum for accidental truncation, mismatched
// builds and media errors. Only read bytes belonging to the payload.
static bool valid_part(const unsigned * p, unsigned bytes) {
  unsigned h = 2166136261u;
  for (; bytes >= 4; bytes -= 4)
    h = (h ^ *p++) * 16777619u;
  const unsigned char * tail = (const unsigned char *)p;
  for (; bytes; --bytes)
    h = (h ^ *tail++) * 16777619u;
  return h == part_tag[1];
}
