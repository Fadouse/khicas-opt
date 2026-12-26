// Small test doubles for the fx-CG50 OS services used by the CAS entry point.
// A new, unexpected OS call stops the test instead of returning a fake success.
#include <stddef.h>
#include <stdint.h>
#include <string.h>

volatile unsigned vm_call;
static void (*timer)(void);
static int running;
static int pressed;
static int bad_timer;
static int open_file;
static int display_buffer;
static int deny_fallback;

void vm_deny_fallback(int deny) {
  deny_fallback = deny;
}

void vm_serial(const char * s) {
  while (*s)
    *(volatile char *)0xffe8000c = *s++;
}

void vm_stop(void) {
  *(volatile unsigned short *)0xa4000030 = 1; // R2D PA_POWOFF
  for (;;)
    __asm__ volatile("sleep");
}

void vm_press_ac(void) {
  pressed = 1;
  if (running && timer)
    timer();
  pressed = 0;
}

int vm_idle(void) {
  return !bad_timer && !timer && !running && !open_file && !display_buffer && !deny_fallback;
}

static void vm_itoa(int value, unsigned char * dest) {
  unsigned n = value < 0 ? 0u - (unsigned)value : (unsigned)value;
  if (value < 0)
    *dest++ = '-';
  unsigned char buffer[10];
  unsigned count = 0;
  do {
    buffer[count++] = '0' + n % 10;
    n /= 10;
  } while (n);
  while (count)
    *dest++ = buffer[--count];
  *dest = 0;
}

// Casio key matrix positions. A wait without an expected event is a test failure.
static const unsigned char * keys;
static unsigned remaining;
static unsigned setup;
static char highlight[64];
static int menu_error;
static unsigned displays;
static unsigned capture_at;
static unsigned short * snapshot;
static char footer[64];
static unsigned status_draws;
static unsigned hold_ms, held_key;

// A console preview repaints the edit line before Console_GetKey returns.
// Save that preview at its final key wait. PrintMini belongs to the OS,
// so capture its native arguments separately from the application's pixels.
void vm_watch_view(unsigned at, unsigned short * pixels) {
  capture_at = at;
  snapshot = pixels;
  footer[0] = 0;
  status_draws = 0;
}

const char * vm_view_menu(void) {
  return !capture_at && status_draws ? footer : "";
}

void vm_keys(const unsigned char * sequence, unsigned count) {
  keys = sequence;
  remaining = count;
  highlight[0] = 0;
  displays = 0;
  hold_ms = 0;
}

int vm_selected(const char * expected) {
  return !menu_error && !remaining && displays && *highlight && !strcmp(highlight, expected);
}

int vm_keys_consumed(void) {
  return !remaining && displays && !menu_error;
}

static int name_matches(unsigned a, const char * file) {
  const unsigned short * name = (const unsigned short *)a;
  while (*name && *name == (unsigned char)*file) {
    ++name;
    ++file;
  }
  return !*name && !*file;
}

// PrintMini does not advance x in this test double. Observe the entire
// token and require every native call to end at a character boundary.
static const unsigned char * expected_text;
static int mismatched;
void vm_expect_text(const unsigned char * text) {
  expected_text = text;
  mismatched = 0;
}

int vm_text_matched(void) {
  int ok = !mismatched && expected_text && !*expected_text;
  expected_text = NULL;
  return ok;
}

static void check_text(const unsigned char * s) {
  unsigned count = 0;
  int trail = 0;
  while (*s && !mismatched) {
    if (++count >= 128 || *s != *expected_text) {
      mismatched = 1;
      return;
    }
    trail = !trail && (*s == 0x7f || *s == 0xf7 || *s == 0xf9 || *s == 0xe5 || *s == 0xe6 || *s == 0xe7);
    ++s;
    ++expected_text;
  }
  if (trail)
    mismatched = 1;
}

int vm_syscall(unsigned a, unsigned b, unsigned c, unsigned d, unsigned limit, unsigned p6,
               unsigned p7, unsigned fg, unsigned bg, unsigned writeflag, unsigned p11) {
  switch (vm_call) {
  case 0x01e6:
    return 0x8d200000; // GetVRAMAddress
  case 0x08c8:
    return 0; // Cursor_SetFlashOff
  case 0x1d81:
    ++status_draws;
    return 0; // DisplayStatusArea
  case 0x1d77:
    return 0;    // DefineStatusMessage
  case 0x023c: { // PrintMini, selected popup entry in reverse video
    if (expected_text)
      check_text((const unsigned char *)c);
    int x = *(int *)a, y = *(int *)b;
    // The menu cache can span several waits while a key is held. Track
    // the most recent row, including transitions from the console.
    if (capture_at && x == 0 && y == 174 && !d) {
      status_draws = 0;
      if (limit != ~0u || p6 || p7 || fg || bg != 34800 || writeflag != 1 || p11 ||
          strlen((const char *)c) >= sizeof(footer))
        footer[0] = 0;
      else
        strcpy(footer, (const char *)c);
    }
    if (d == 4) {
      if (x < 0 || x >= 384 || y < 0 || y >= 192 || !*(const char *)c)
        menu_error = 1;
      if (strlen((const char *)c) >= sizeof(highlight))
        menu_error = 1;
      else
        strcpy(highlight, (const char *)c);
    }
    return 0;
  }
  case 0x025f:
    ++displays;
    return 0; // Bdisp_PutDisp_DD
  case 0x0031:
    return a == 0x14 ? setup : 0;
  case 0x0032:
    if (a == 0x14)
      setup = b;
    return 0;
  case 0x12bf: { // GetKeyWait_OS
    if (!remaining || c != 2) {
      vm_serial("UNEXPECTED KEY WAIT\n");
      vm_stop();
    }
    if (capture_at && remaining == capture_at) {
      if (!*footer || !status_draws)
        menu_error = 1;
      if (snapshot)
        memcpy(snapshot, (const void *)0x8d200000, 384 * 216 * sizeof(unsigned short));
      capture_at = 0;
    }
    unsigned code = *keys++;
    --remaining;
    if (code == 132 || code == 133) {
      code -= 128;
      held_key = code == 4 ? 39 : 29;
      hold_ms = 410;
    }
    *(int *)a = code == 35 ? 1 : 7 - code % 6;
    *(int *)b = 10 - code / 6;
    return 1;
  }
  case 0x1349: { // strlen
    const char * p = (const char *)a;
    while (*p)
      ++p;
    return p - (const char *)a;
  }
  case 0x1170:
    vm_itoa((int)a, (unsigned char *)b);
    return 0;
  case 0x02c1:
    return 1;  // RTC_GetTicks, fixed seed
  case 0x1f44: // The OS heap also backs the fallback arena of kmalloc.
    if (deny_fallback)
      return 0;
    if (display_buffer || a > 65536)
      break;
    display_buffer = 1;
    return 0x8d100000;
  case 0x1f42:
    if (a != 0x8d100000 || !display_buffer)
      break;
    display_buffer = 0;
    return 0;
  case 0x0d09: // Bdisp_MMPrint, editor labels use an OS font
  case 0x021b: // PrintMiniMini
  case 0x0272:
    return 0; // Bdisp_AllClr_VRAM
  case 0x1bb4:
    hold_ms = a < hold_ms ? hold_ms - a : 0;
    return 0; // OS_InnerWait_ms
  case 0x02c7:
    return 0;  // HourGlass
  case 0x08d9: // Timer_Install
    if (timer || !b || !c)
      bad_timer = 1;
    timer = (void (*)(void))b;
    return 1;
  case 0x08db:
    if (a != 1 || !timer || running)
      bad_timer = 1;
    running = 1;
    return 0;
  case 0x08dc:
    if (a != 1 || !running)
      bad_timer = 1;
    running = 0;
    return 0;
  case 0x08da:
    if (a != 1 || running || !timer)
      bad_timer = 1;
    timer = NULL;
    return 0;
  case 0x0d39: // PRGM_GetKey_OS
    ((unsigned char *)a)[1] = hold_ms ? held_key / 10 : pressed;
    ((unsigned char *)a)[2] = hold_ms ? (held_key % 10) << 4 : 0;
    return 0;
  case 0x1ddc: // Bfile_StrToName_ncpy
    for (unsigned i = 0; i < c; ++i)
      ((unsigned short *)a)[i] = ((const unsigned char *)b)[i];
    return 0;
  case 0x1da3: // Bfile_OpenFile_OS
    if (open_file)
      return -1;
    if (name_matches(a, (const char *)0x8e000004))
      open_file = 1;
    else if (name_matches(a, "\\\\fls0\\FMENU.py") && *(const char *)0x8d300000)
      open_file = 2;
    else
      return -1;
    return open_file;
  case 0x1da6:
    if (open_file == 2)
      return strlen((const char *)0x8d300000);
    return open_file ? *(int *)0x8e000000 : -1;
  case 0x1dac: // Bfile_ReadFile_OS
    if (open_file == 2 && a == 2 && !d && c == strlen((const char *)0x8d300000)) {
      memcpy((void *)b, (const void *)0x8d300000, c);
      return c;
    }
    if (!open_file || a != 1 || d || c > 0x280000 || c > *(unsigned *)0x8e000000)
      return -1;
    // Last input header word selects a read failure or short read.
    if (*(int *)0x8e00003c < 0)
      return -1;
    if (*(int *)0x8e00003c > 0 && c)
      --c;
    memcpy((void *)b, (const void *)0x8f000000, c);
    return c;
  case 0x1da4:
    open_file = 0;
    return 0;
  }
  {
    unsigned char number[12];
    vm_itoa(vm_call, number);
    vm_serial("UNKNOWN SYSCALL ");
    vm_serial((const char *)number);
    vm_serial("\n");
    vm_stop();
    return -1;
  }
}
