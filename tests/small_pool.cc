#include <cassert>
#include <algorithm>
#include <cstring>
#include <iostream>
#include <random>
#include <vector>

template <class Pool> static void empty_pool(const Pool & pool) {
  for (unsigned word : pool.used)
    assert(!word);
  assert(!pool.first);
}

template <class Map, class Cells, class Get, class Release>
static void exercise(Map & pool, Cells & cells, Get get, Release release) {
  using namespace optimized;
  const unsigned size = sizeof(cells[0]), capacity = sizeof(cells) / size;
  assert(capacity == 32 * sizeof(pool.used) / sizeof(unsigned));
  assert(!(uintptr_t(cells) & 31));
  std::vector<void *> live(capacity, nullptr);
  auto take = [&]() {
    void * p = nullptr;
    bool ok = get(p);
    assert(ok == (p != nullptr));
    return p;
  };
  auto drop = [&](void * p) { assert(release(p)); };
  for (unsigned i = 0; i < capacity; ++i) {
    live[i] = take();
    assert(live[i] == cells[i]);
    std::memset(live[i], i & 255, size);
  }
  assert(!take());
  assert(!release(cells[0] + 1));
  std::mt19937 rng(size);
  for (unsigned n = 0; n < 40000; ++n) {
    unsigned i = rng() % capacity;
    if (live[i]) {
      for (unsigned j = 0; j < size; ++j)
        assert(static_cast<unsigned char *>(live[i])[j] == (i & 255));
      drop(live[i]);
      assert(!release(live[i]));
      live[i] = nullptr;
    } else {
      unsigned first = 0;
      while (live[first])
        ++first;
      live[first] = take();
      assert(live[first] == cells[first]);
      std::memset(live[first], first & 255, size);
    }
  }
  for (void * p : live)
    if (p)
      drop(p);
  for (void *& p : live)
    p = take();
  assert(!take());
  drop(live[0]);
  assert(take() == live[0]);
  for (void * p : live)
    drop(p);
  empty_pool(pool);
}

static void exhaust_classes() {
  using namespace optimized;
  std::vector<void *> live;
  fail_alloc = true;
  for (auto & cell : cas_cells.pool16) {
    live.push_back(cas_buffer_resize(nullptr, 8));
    assert(live.back() == cell);
  }
  for (auto & cell : cas_cells.pool32) {
    live.push_back(cas_buffer_resize(nullptr, 8));
    assert(live.back() == cell);
  }
  for (auto & cell : cas_cells.pool48) {
    live.push_back(cas_buffer_resize(nullptr, 8));
    assert(live.back() == cell);
  }
  assert(!cas_buffer_resize(nullptr, 8));
  void *header = cas_owner_alloc(20), *medium = cas_buffer_resize(nullptr, 96);
  assert(header == cas_cells.pool20[0] && medium == cas_cells.pool160[0]);
  cas_owner_free(header);
  cas_buffer_free(medium);
  fail_alloc = false;
  void * extra = cas_buffer_resize(nullptr, 8);
  assert(extra && !CAS_CONTAINS(pool16, extra) && !CAS_CONTAINS(pool32, extra) &&
         !CAS_CONTAINS(pool48, extra));
  cas_buffer_free(extra);
  for (void * p : live)
    cas_buffer_free(p);
}

static void exercise_buffers() {
  using namespace optimized;
  struct allocation {
    unsigned char * ptr;
    unsigned size;
    unsigned char mark;
  };
  // Outnumber both tiers. Include exact boundaries, cross-tier growth,
  // heap reallocations, shrinking, and failed allocations interleaved.
  std::vector<allocation> slots(730);
  const unsigned sizes[] = {0,  1,  8,  15, 16, 17,  20,  24,  31,  32,  33,
                            47, 48, 49, 64, 96, 159, 160, 161, 256, 4096};
  std::mt19937 random(334221);
  unsigned failures = 0;
  for (unsigned round = 0; round < 40000; ++round) {
    allocation & old = slots[random() % slots.size()];
    unsigned n = sizes[random() % (sizeof(sizes) / sizeof(sizes[0]))];
    fail_alloc = random() % 7 == 0;
    void * p = round % 2 ? cas_number_resize(nullptr, old.ptr, n) : cas_buffer_resize(old.ptr, n);
    if (n && !p) {
      assert(fail_alloc);
      ++failures;
      for (unsigned j = 0; j < old.size; ++j)
        assert(old.ptr[j] == old.mark);
    } else {
      assert((p != nullptr) == (n != 0));
      auto * data = static_cast<unsigned char *>(p);
      for (unsigned j = 0; j < std::min(old.size, n); ++j)
        assert(data[j] == old.mark);
      old = {data, n, static_cast<unsigned char>(random())};
      if (n)
        std::memset(data, old.mark, n);
    }
    fail_alloc = false;
  }
  for (const allocation & item : slots)
    cas_buffer_free(item.ptr);
  assert(failures);
  for (unsigned n : {20u, 24u, 32u, 48u, 160u, 161u}) {
    void * p = cas_owner_alloc(n);
    assert(p);
    std::memset(p, 0xab, n);
    cas_owner_free(p);
  }
#define CHECK_EMPTY(words, bytes) empty_pool(cas_maps.pool##bytes);
  CAS_CLASSES(CHECK_EMPTY)
#undef CHECK_EMPTY
  std::cout << "PASS: 40000 mixed resizes, " << failures << " allocation failures preserved data\n";
}

int main() {
  using namespace optimized;
#define EXERCISE(words, bytes)                                                                     \
  exercise(cas_maps.pool##bytes, cas_cells.pool##bytes,                                            \
           [](void *& p) { return CAS_TAKE(pool##bytes, p); },                                    \
           [](void * p) { return CAS_RELEASE(pool##bytes, p); });
  CAS_CLASSES(EXERCISE)
#undef EXERCISE
  exhaust_classes();
  exercise_buffers();
  // Sustained near-full symbolic pool: count bitmap words inspected, not timing.
  std::vector<void *> a, b;
  for (unsigned i = 0; i < baseline::ALLOC16 - 1; ++i) {
    a.push_back(baseline::allocfast(16));
    b.push_back(optimized::cas_owner_alloc(16));
  }
  baseline::probes = optimized::probes = 0;
  for (unsigned i = 0; i < 100000; ++i) {
    void *x = baseline::allocfast(16), *y = optimized::cas_owner_alloc(16);
    baseline::deletefast(x);
    optimized::cas_owner_free(y);
  }
  assert(optimized::probes * 8 < baseline::probes);
  std::cout << "PASS: pool allocation/reuse/exhaustion; bitmap probes " << baseline::probes
            << " -> " << optimized::probes << " per 100000 near-full allocations\n";
  for (void * p : a)
    baseline::deletefast(p);
  for (void * p : b)
    optimized::cas_owner_free(p);
  optimized::cas_owner_free(nullptr);
  for (unsigned n : {1u, 8u, 32u, 128u}) {
    void * p = optimized::cas_owner_alloc(n);
    assert(p);
    optimized::cas_owner_free(p);
  }
}
