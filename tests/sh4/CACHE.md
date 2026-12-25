# SH4 缓存与内存布局复测

[缓存探针](cache_probe.c) 通过 QEMU 插件在主机侧记录大端 SH4 实际执行的取指和数据访问。计算器文件里没有计数代码。[比较脚本](check_cache.py) 为两套固件各启动带探针和不带探针的虚拟机，核对每一项的答案、计时和堆统计。输出 JSON 包含输入、探针与两套固件的摘要，以及各模型的原始计数。

## 复测

常规工具链默认关闭 QEMU 插件。首次进行缓存测量时，选用空的独立目录构建带插件的版本。脚本使用仓库固定的 QEMU 11.1.3 和两份 SH4 补丁。已有同版带插件的模拟器时，可直接给比较脚本传入 `--qemu` 和 `--include`，后者指向含 `qemu-plugin.h` 的目录。

```sh
export TOOLS_DIR="$PWD/.build/macos-profile"
QEMU_PLUGINS=1 bash tools/setup-macos.sh
python3.12 -B tools/build.py --vm optimized
python3.12 -B tools/check-resources.py --report .build/resources.json
baseline=$(mktemp -d "$PWD/.build/baseline.XXXXXX")
git archive 116b37f | tar -x -C "$baseline"
(cd "$baseline" && python3.12 -B tools/build.py --vm optimized)
python3.12 -B tests/sh4/check_cache.py --baseline "$baseline/.build/optimized" --out .build/cache.json
```

基线和当前构建均使用各自的 G3A、AC2、虚拟机驱动、OS 测试实现和 `khicasen.elf.symbols`。同一套固件的文件必须匹配。每次运行使用一颗虚拟 CPU。探针自检覆盖冷读、命中、替换、写未命中及不同组的独立性。各组分别执行 44 项通用计算、24 项结构化简、192 棵分数树、4 个多项式展开和 36 项含初始化的矩阵运算。通用组在一次会话内连续执行，专门的 [计时脚本](compare.py) 会在精度变更后重启会话。

## 口径和限制

- 按每份链接符号表找到最外层 `set_abort` 与 `clear_abort`，进入时清空模拟缓存，退出时停止记录。每个普通表达式必须恰好对应一次完整区间。只统计从主程序或 AC2 代码段执行的指令，排除解析、打印以及驱动和 OS 内部的访问。
- [Renesas SH‑4A 软件手册第 8 章](https://www.renesas.com/en/document/mas/sh-4a-software-manual#page=181) 描述了四路组相联和 32 字节缓存行。这里分别模拟 8、16、32 KiB 指令缓存与数据缓存，使用虚拟地址、独立的 LRU 替换以及写未命中时分配或绕过两种策略。
- JSON 的 `reads` 和 `writes` 按缓存行计数，跨行操作分别计入。默认数据命中率等于 `1 - data_misses / (reads + writes)`，指令命中率等于 `1 - instruction_misses / instructions`。脚本显示的是未命中次数的相对变化。比较时应同时看访问次数、未命中次数和命中率。
- 这是对地址局部性的估算。实际设备的 MMU 映射、替换策略、系统活动和内存等待时间可能不同。虚拟机计时与缓存模型互相独立，两者都不能直接给出真机加速比。
