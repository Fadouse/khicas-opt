! Load the same initialized data that the add-in's crt0 copies at entry.
! QEMU zeroes SDRAM and the VM starts in a fresh process for every batch.
.section .start,"ax"
.global vm_start
vm_start:
    mov.l stack_top,r15
    mov.l source,r0
    mov.l dest,r2
    mov.l limit,r3
1:  cmp/hs r3,r2
    bt 2f
    mov.l @r0+,r1
    mov.l r1,@r2
    bra 1b
    add #4,r2
2:  mov.l run,r0
    jmp @r0
    nop
.align 2
stack_top: .long 0x8c200000
source:    .long _datald
dest:      .long _sdata
limit:     .long _edata
run:       .long _vm_main

! libfxcg jumps to 0x80020070 with the OS call number in r0.
.section .syscall,"ax"
    mov.l number,r2
    mov.l r0,@r2
    mov.l handler,r2
    jmp @r2
    nop
.align 2
number: .long _vm_call
handler: .long _vm_syscall
