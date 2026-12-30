#ifndef CAS50_QUICK_EXIT_H
#define CAS50_QUICK_EXIT_H

// KEYSC row 8 contains SHIFT (column 7) and MENU (column 4).
// Read both in one sample so a latched SHIFT doesn't discard a session.
inline bool quick_exit_pressed() {
  const unsigned mask = (1u << 6) | (1u << 3);
  return (*reinterpret_cast<volatile const unsigned short *>(0xa44b0008) & mask) == mask;
}

namespace giac {
  void stop_abort_timer();
}

[[noreturn]] void quick_exit_to_menu();

#endif
