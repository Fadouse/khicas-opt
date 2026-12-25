#include <cassert>
#include <algorithm>
#include <cstring>
#include <iostream>
#include <random>
#include <vector>

static void exercise(unsigned size,unsigned capacity,unsigned char *base){
  std::vector<void *> live(capacity,nullptr);
  // Saturation preserves the original lowest-free-slot order.
  for (unsigned i=0;i<capacity;++i){
    live[i]=optimized::allocfast(size);
    assert(live[i]==base+i*size);
    std::memset(live[i],i&255,size);
  }
  void *fallback=optimized::allocfast(size);
  assert(fallback && (uintptr_t(fallback)<uintptr_t(base) || uintptr_t(fallback)>=uintptr_t(base)+capacity*size));
  optimized::deletefast(fallback);
  optimized::fail_alloc=true;
  assert(!optimized::allocfast(size));
  optimized::fail_alloc=false;
  std::mt19937 rng(size);
  for (unsigned n=0;n<40000;++n){
    unsigned i=rng()%capacity;
    if (live[i]){
      for(unsigned j=0;j<size;++j) assert(static_cast<unsigned char *>(live[i])[j]==(i&255));
      optimized::deletefast(live[i]);live[i]=nullptr;
    } else {
      unsigned first=0;while(live[first]) ++first;
      live[first]=optimized::allocfast(size);
      assert(live[first]==base+first*size);
      std::memset(live[first],first&255,size);
    }
  }
  for(void *p:live) if(p) optimized::deletefast(p);
  // Full exhaustion must not leave the cursor stuck after freeing slot zero.
  for(unsigned i=0;i<capacity;++i) live[i]=optimized::allocfast(size);
  optimized::deletefast(live[0]);
  assert(optimized::allocfast(size)==live[0]);
  for(void *p:live) optimized::deletefast(p);
}

static void exercise_buffers() {
  using namespace optimized;
  struct allocation {
    unsigned char *ptr;
    unsigned size;
    unsigned char mark;
  };
  // Outnumber both tiers. Include exact boundaries, cross-tier growth,
  // heap reallocations, shrinking, and failed allocations interleaved.
  std::vector<allocation> slots(730);
  const unsigned sizes[] = {0, 1, 8, 24, 47, 48, 49, 64, 96, 159, 160, 161, 256, 4096};
  std::mt19937 random(334221);
  unsigned failures = 0;
  for (unsigned round = 0; round < 40000; ++round) {
    allocation &old = slots[random() % slots.size()];
    unsigned n = sizes[random() % (sizeof(sizes) / sizeof(sizes[0]))];
    fail_alloc = random() % 7 == 0;
    void *p = round % 2 ? cas_number_resize(nullptr, old.ptr, n) : cas_buffer_resize(old.ptr, n);
    if (n && !p) {
      assert(fail_alloc);
      ++failures;
      for (unsigned j = 0; j < old.size; ++j)
        assert(old.ptr[j] == old.mark);
    } else {
      assert((p != nullptr) == (n != 0));
      auto *data = static_cast<unsigned char *>(p);
      for (unsigned j = 0; j < std::min(old.size, n); ++j)
        assert(data[j] == old.mark);
      old = {data, n, static_cast<unsigned char>(random())};
      if (n)
        std::memset(data, old.mark, n);
    }
    fail_alloc = false;
  }
  for (const allocation &item : slots)
    cas_buffer_free(item.ptr);
  assert(failures && freeslot160 == UINT_MAX);
  for (unsigned word : freeslot48)
    assert(word == UINT_MAX);
  for (unsigned n : {20u, 24u, 32u, 48u, 160u, 161u}) {
    void *p = cas_owner_alloc(n);
    assert(p);
    std::memset(p, 0xab, n);
    cas_owner_free(p);
  }
  assert(freeslot160 == UINT_MAX && freeslot24[0] == UINT_MAX && freeslot48[0] == UINT_MAX);
  std::cout << "PASS: 40000 mixed resizes, " << failures << " allocation failures preserved data\n";
}

int main(){
  exercise_buffers();
  exercise(16,optimized::ALLOC16,reinterpret_cast<unsigned char *>(optimized::tab16));
  exercise(24,optimized::ALLOC24,reinterpret_cast<unsigned char *>(optimized::tab24));
  exercise(48,ALLOC48,reinterpret_cast<unsigned char *>(optimized::tab48));
#ifdef ALLOC32
  exercise(32,ALLOC32,reinterpret_cast<unsigned char *>(optimized::tab32));
#endif
  // Sustained near-full symbolic pool: count bitmap words inspected, not timing.
  std::vector<void*> a,b;
  for(unsigned i=0;i<baseline::ALLOC16-1;++i){
    a.push_back(baseline::allocfast(16));b.push_back(optimized::allocfast(16));
  }
  baseline::probes=optimized::probes=0;
  for(unsigned i=0;i<100000;++i){
    void *x=baseline::allocfast(16),*y=optimized::allocfast(16);
    baseline::deletefast(x);optimized::deletefast(y);
  }
  assert(optimized::probes*8<baseline::probes);
  std::cout<<"PASS: pool allocation/reuse/exhaustion; bitmap probes "<<baseline::probes<<" -> "<<optimized::probes<<" per 100000 near-full allocations\n";
  for(void *p:a) baseline::deletefast(p);
  for(void *p:b) optimized::deletefast(p);
  optimized::deletefast(nullptr);
  for(unsigned n: {1u,8u,32u,128u}){
    void *p=optimized::allocfast(n);assert(p);optimized::deletefast(p);
  }
}
