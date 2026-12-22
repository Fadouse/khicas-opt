OUTPUT_FORMAT(elf32-sh)
OUTPUT_ARCH(sh3)
ENTRY(vm_start)

/* Resolve the driver's references from the matching add-in ELF. The VM
   executes Giac directly from the packaged .g3a and .ac2 at device addresses. */
PHDRS
{
  syscall PT_LOAD FLAGS(5);
  code PT_LOAD FLAGS(5);
  data PT_LOAD FLAGS(6);
}
SECTIONS
{
  .syscall 0x80020070 : { KEEP(*(.syscall)) } :syscall
  .text 0x8d000000 : { KEEP(*(.start)) *(.text .text.*) } :code
  .rodata : { *(.rodata .rodata.*) }
  .data : { *(.data .data.*) } :data
  .bss (NOLOAD) : { *(.bss .bss.*) *(COMMON) } :data
  /DISCARD/ : { *(.debug_* .comment) }
}
