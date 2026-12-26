// Add one base-2^LIMB_BITS digit and propagate the high half to the next.
// Read both inputs before the store, even when the buffers alias.
#ifndef MP_LIMB_OBSERVER
static inline limb_t mp_add_limb(limb_t * dst, const limb_t * src, limb_t i, limb_t b,
                                 limb_t carry) {
  limb_t a = src[i], prev = dst[i];
#if defined(__SH4A__) && defined(__GNUC__) && LIMB_BITS == 32
  // With B = 2^32, (B-1)^2 + carry <= B^2-B. Thus the first high
  // addition clears T before the low addition of prev. The full sum
  // fits in B^2-1. Keep both early outputs separate from live inputs.
  limb_t lo, hi;
  __asm__("dmulu.l %[a],%[b]\n\t"
          "clrt\n\t"
          "sts macl,%[lo]\n\t"
          "sts mach,%[hi]\n\t"
          "addc %[carry],%[lo]\n\t"
          "addc %[zero],%[hi]\n\t"
          "addc %[prev],%[lo]\n\t"
          "addc %[zero],%[hi]"
          : [lo] "=&r"(lo), [hi] "=&r"(hi)
          : [a] "r"(a), [b] "r"(b), [carry] "r"(carry), [prev] "r"(prev), [zero] "r"(0u)
          : "mach", "macl", "t");
  dst[i] = lo;
  return hi;
#else
  dlimb_t value = (dlimb_t)a * b + carry + prev;
  dst[i] = (limb_t)value;
  return value >> LIMB_BITS;
#endif
}
#endif

// Peel the short prefix so that every block has four valid words.
// Within each block the same carry visits the columns in ascending order.
static limb_t mp_add_mul1(limb_t * tabr, const limb_t * taba, limb_t n, limb_t b) {
  limb_t i, carry = 0;
  for (i = 0; i < (n & 3); ++i)
#ifdef MP_LIMB_PREFIX_CONTRACT
    MP_LIMB_PREFIX_CONTRACT
#endif
    {
      carry = mp_add_limb(tabr, taba, i, b, carry);
    }
  for (; i < n; i += 4)
#ifdef MP_LIMB_BLOCK_CONTRACT
    MP_LIMB_BLOCK_CONTRACT
#endif
    {
      carry = mp_add_limb(tabr, taba, i, b, carry);
      carry = mp_add_limb(tabr, taba, i + 1, b, carry);
      carry = mp_add_limb(tabr, taba, i + 2, b, carry);
      carry = mp_add_limb(tabr, taba, i + 3, b, carry);
    }
  return carry;
}
