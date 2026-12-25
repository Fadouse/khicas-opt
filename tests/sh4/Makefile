# Run from .build/optimized with -f Makefile -f ../../tests/sh4/Makefile vm.
VM_DIR := ../../tests/sh4
VM_TARGET := khicas50
VM_ELF := khicasen.elf
VM_NAME = vm-$(VM_TARGET)

vm-start.o: $(VM_DIR)/start.S $(VM_DIR)/Makefile Makefile
	$(CC) -mb $(FP) -c $< -o $@

# The timing/profile protocol also links against the previous release.
# Only the new internal probes and resource flag need the new CAS symbols.
ifeq ($(wildcard cas_bounds.h),)
vm-driver.o: CXXFLAGS += -DVM_LEGACY
endif

ifneq ($(wildcard simplify_bounds.h),)
vm-driver.o: CXXFLAGS += -DVM_SIMPLIFY_CONTRACTS
vm-driver.o: $(VM_DIR)/simplify-structure.inc simplify_bounds.h
endif

ifneq ($(wildcard cas_owners.h),)
vm-driver.o: CXXFLAGS += -DVM_POOLED_OWNERS
vm-driver.o: cas_owners.h $(VM_DIR)/owners.inc
endif

ifneq ($(wildcard console_history.inc),)
vm-driver.o: CXXFLAGS += -DVM_CONSOLE_HISTORY
vm-driver.o: $(VM_DIR)/history.inc
endif

ifneq ($(wildcard cas_row_terms.inc),)
vm-driver.o: CXXFLAGS += -DVM_PAIRED_ROWS
endif

vm-driver.o: $(VM_DIR)/driver.cc $(VM_DIR)/Makefile Makefile
	$(CXX) $(CXXFLAGS) -c $< -o $@

vm-os.o: $(VM_DIR)/os.c $(VM_DIR)/Makefile Makefile
	$(CC) -mb $(FP) -mhitachi -O2 -ffreestanding -ffunction-sections -c $< -o $@

$(VM_NAME).elf: vm-start.o vm-driver.o vm-os.o $(VM_ELF) $(VM_DIR)/r2d.ld
	$(CXX) -static -nostdlib -T$(VM_DIR)/r2d.ld -Wl,--gc-sections,--just-symbols=$(VM_ELF) $(filter %.o,$^) -o $@

$(VM_NAME).bin: $(VM_NAME).elf
	$(OBJCOPY) -O binary -R .syscall $< $@

$(VM_NAME).os.bin: $(VM_NAME).elf
	$(OBJCOPY) -O binary -j .syscall $< $@

.PHONY: vm
vm: $(VM_TARGET).g3a $(VM_TARGET).ac2 $(VM_NAME).bin $(VM_NAME).os.bin
