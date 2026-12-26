// Host-side QEMU 11 plugin. Track the single r2d CPU only between the
// outermost set_abort/clear_abort entries. No hooks in the add-in itself.
#include <qemu-plugin.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

QEMU_PLUGIN_EXPORT int qemu_plugin_version = QEMU_PLUGIN_VERSION;

enum { SIZES = 3, WAYS = 4, SHIFT = 5, MAX_SETS = 256 };
typedef struct {
  uint32_t tags[MAX_SETS][WAYS];
  uint64_t misses, load_misses;
} cache;
typedef struct {
  cache code, allocate, bypass;
} model;
static model models[SIZES];
static unsigned begin, end, depth, scopes, errors;
static uint32_t last_instruction;
static uint64_t instructions, reads, writes;
static FILE *output;

// Host-only direction models. SH4A BT/BF compare against PC+2 when
// falling through. BT/S and BF/S execute the slot at PC+2 on both paths.
// Decode the signed displacement from the two big-endian instruction bytes.
enum { PREDICTORS = 3, ENTRIES = 4096 };
typedef struct {
  uint32_t pc, target, fallthrough;
  bool slot;
} pending_branch;
typedef struct {
  pending_branch pending;
  unsigned char counters[PREDICTORS][ENTRIES];
  uint64_t resolved, taken, ambiguous, static_misses, misses[PREDICTORS];
} predictor;
static predictor flow;

static void cold_start(predictor *p) {
  p->pending.pc = 0;
  memset(p->counters, 1, sizeof p->counters); // weakly not taken
}

static bool branch_step(predictor *p, uint32_t pc, uint16_t word) {
  pending_branch *b = &p->pending;
  if (b->pc) {
    if (b->slot) {
      b->slot = false;
      return pc == b->pc + 2;
    }
    if (pc != b->target && pc != b->fallthrough)
      return false;
    if (b->target == b->fallthrough) {
      ++p->ambiguous;
    } else {
      bool taken = pc == b->target;
      ++p->resolved;
      p->taken += taken;
      p->static_misses += taken != (b->target < b->pc);
      for (unsigned i = 0; i < PREDICTORS; ++i) {
        unsigned mask = (256u << (2 * i)) - 1;
        unsigned char *c = &p->counters[i][(b->pc >> 1) & mask];
        p->misses[i] += taken != (*c >= 2);
        if (taken)
          *c += *c < 3;
        else
          *c -= *c > 0;
      }
    }
    b->pc = 0;
  }
  // 1000 1x01 and 1000 1x11, with bit 10 selecting a delay slot.
  if ((word & 0xf900) == 0x8900) {
    b->pc = pc;
    b->slot = (word & 0x0400) != 0;
    b->target = pc + 4 + 2 * (int8_t)word;
    b->fallthrough = pc + (b->slot ? 4 : 2);
  }
  return true;
}

static bool direction_test(void) {
  predictor p = {0};
  cold_start(&p);
  // Backward loop taken twice then exited. Forward delayed branch taken
  // once. The next delayed branch falls through to its own target.
  if (!branch_step(&p, 100, 0x8bfc) || !branch_step(&p, 96, 9) ||
      !branch_step(&p, 100, 0x8bfc) || !branch_step(&p, 96, 9) ||
      !branch_step(&p, 100, 0x8bfc) || !branch_step(&p, 102, 0x8d02) ||
      !branch_step(&p, 104, 9) || !branch_step(&p, 110, 0x8f00) ||
      !branch_step(&p, 112, 9) || !branch_step(&p, 114, 9))
    return false;
  if (p.resolved != 4 || p.taken != 3 || p.ambiguous != 1 || p.static_misses != 2)
    return false;
  for (unsigned i = 0; i < PREDICTORS; ++i)
    if (p.misses[i] != 3)
      return false;
  cold_start(&p);
  return branch_step(&p, 100, 0x89fc) && branch_step(&p, 96, 9) && p.misses[0] == 4 &&
         branch_step(&p, 102, 0x8d03) && !branch_step(&p, 112, 9);
}

// Line zero is outside all observed regions and serves as the empty tag.
static void touch(cache *c, unsigned sets, uint32_t line, bool store, bool write_allocate) {
  uint32_t *way = c->tags[line & (sets - 1)];
  unsigned i = 0;
  while (i < WAYS && way[i] != line)
    ++i;
  if (i == WAYS) {
    ++c->misses;
    if (!store)
      ++c->load_misses;
    else if (!write_allocate)
      return;
    --i;
  }
  for (; i; --i)
    way[i] = way[i - 1];
  way[0] = line;
}

static bool self_test(void) {
  cache c = {0};
  for (unsigned i = 1; i <= WAYS; ++i)
    touch(&c, 64, i * 64, false, true);
  touch(&c, 64, 64, false, true);     // Promote the oldest line.
  touch(&c, 64, 320, true, false);    // Bypass leaves recency unchanged.
  touch(&c, 64, 320, true, true);     // Evict 128.
  touch(&c, 64, 64, false, true);
  touch(&c, 64, 128, false, true);
  touch(&c, 64, 129, false, true);    // Independent set.
  return c.misses == 8 && c.load_misses == 6 && c.tags[0][0] == 128 &&
         c.tags[0][1] == 64 && c.tags[0][2] == 320 && c.tags[0][3] == 256;
}

static void execute(unsigned cpu, void *user) {
  uint32_t pc = (uint32_t)(uintptr_t)user;
  if (pc == begin && depth++ == 0) {
    ++scopes;
    cold_start(&flow);
    last_instruction = 0;
    for (unsigned i = 0; i < SIZES; ++i) {
      model *m = &models[i];
      memset(m->code.tags, 0, sizeof m->code.tags);
      memset(m->allocate.tags, 0, sizeof m->allocate.tags);
      memset(m->bypass.tags, 0, sizeof m->bypass.tags);
    }
  }
  // Resolve a preceding conditional even at the outer boundary. Exclude
  // the first instruction of clear_abort itself from both event streams.
  if (depth) {
    uint16_t word = pc == end && depth == 1 ? 0 : (uintptr_t)user >> 32;
    if (!branch_step(&flow, pc, word))
      ++errors;
    if (pc == end)
      --depth;
  }
  if (!depth)
    return;
  ++instructions;
  // Consecutive fetches from the same line cannot evict each other.
  uint32_t line = pc >> SHIFT;
  if (last_instruction != line) {
    last_instruction = line;
    for (unsigned i = 0; i < SIZES; ++i)
      touch(&models[i].code, 64u << i, line, false, true);
  }
}

static void memory(unsigned cpu, qemu_plugin_meminfo_t info, uint64_t address, void *user) {
  if (!depth || address < 0x300000 || address >= 0xa0000000)
    return;
  unsigned shift = qemu_plugin_mem_size_shift(info);
  if (shift > SHIFT) {
    ++errors;
    return;
  }
  bool store = qemu_plugin_mem_is_store(info);
  uint32_t last = (address + (1u << shift) - 1) >> SHIFT;
  for (uint32_t line = address >> SHIFT; line <= last; ++line) {
    if (store)
      ++writes;
    else
      ++reads;
    for (unsigned i = 0; i < SIZES; ++i) {
      touch(&models[i].allocate, 64u << i, line, store, true);
      touch(&models[i].bypass, 64u << i, line, store, false);
    }
  }
}

static void translate(struct qemu_plugin_tb *tb, void *user) {
  for (size_t i = 0, n = qemu_plugin_tb_n_insns(tb); i < n; ++i) {
    struct qemu_plugin_insn *insn = qemu_plugin_tb_get_insn(tb, i);
    uint32_t pc = qemu_plugin_insn_vaddr(insn);
    if (!((pc >= 0x300000 && pc < 0x500000) || (pc >= 0x8c200000 && pc < 0x8c480000)))
      continue;
    _Static_assert(sizeof(uintptr_t) >= 8, "requires 64-bit host");
    uint8_t bytes[2];
    if (qemu_plugin_insn_data(insn, bytes, sizeof bytes) != sizeof bytes) {
      ++errors;
      continue;
    }
    uintptr_t word = ((unsigned)bytes[0] << 8) | bytes[1];
    qemu_plugin_register_vcpu_insn_exec_cb(insn, execute, QEMU_PLUGIN_CB_NO_REGS,
                                           (void *)((word << 32) | pc));
    qemu_plugin_register_vcpu_mem_cb(insn, memory, QEMU_PLUGIN_CB_NO_REGS,
                                     QEMU_PLUGIN_MEM_RW, NULL);
  }
}

static void finish(void *user) {
  if (flow.pending.pc)
    ++errors;
  fprintf(output, "%u %u %u %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
          scopes, depth, errors, instructions, reads, writes);
  for (unsigned i = 0; i < SIZES; ++i) {
    const model *m = &models[i];
    fprintf(output, "%u %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
            8u << i, m->code.misses, m->allocate.misses, m->allocate.load_misses,
            m->bypass.misses, m->bypass.load_misses);
  }
  fprintf(output, "%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64,
          flow.resolved, flow.taken, flow.ambiguous, flow.static_misses);
  for (unsigned i = 0; i < PREDICTORS; ++i)
    fprintf(output, " %" PRIu64, flow.misses[i]);
  fputc('\n', output);
  fclose(output);
}

QEMU_PLUGIN_EXPORT int qemu_plugin_install(qemu_plugin_id_t id, const qemu_info_t *info,
                                          int argc, char **argv) {
  if (!self_test() || !direction_test() || !info->system_emulation || info->system.smp_vcpus != 1 ||
      argc != 3 || sscanf(argv[0], "begin=%x", &begin) != 1 ||
      sscanf(argv[1], "end=%x", &end) != 1 || !begin || !end || begin == end ||
      strncmp(argv[2], "output=", 7))
    return -1;
  output = fopen(argv[2] + 7, "w");
  if (!output)
    return -1;
  qemu_plugin_register_vcpu_tb_trans_cb(id, translate, NULL);
  qemu_plugin_register_atexit_cb(id, finish, NULL);
  return 0;
}
