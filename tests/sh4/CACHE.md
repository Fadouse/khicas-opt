# SH4 缓存、条件分支和内存布局复测

[缓存探针](cache_probe.c) 通过 QEMU 插件在主机侧记录大端 SH4 实际执行的取指、条件分支去向和数据访问。计算器文件里没有计数代码。[比较脚本](check_cache.py) 为两套固件各启动带探针和不带探针的虚拟机，核对每一项的答案、计时和堆统计。输出 JSON 包含输入、探针与两套固件的摘要，以及各模型的原始计数。`totals` 汇总所有求值事件之后计算命中率，不对各组百分数取平均。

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

示例使用可从 Git 还原的历史基线。比较两份已有构建时，直接向 `--baseline` 和 `--dir` 传入相应目录。报告中的固件摘要用于确认具体基线。

基线和当前构建均使用各自的 G3A、AC2、虚拟机驱动、OS 测试实现和 `khicasen.elf.symbols`。同一套固件的文件必须匹配。每次运行使用一颗虚拟 CPU。探针自检覆盖冷读、命中、替换、写未命中及不同组的独立性。各组分别执行 44 项通用计算、24 项结构化简、192 棵分数树、4 个多项式展开和 36 项含初始化的矩阵运算。通用组在一次会话内连续执行，专门的 [计时脚本](compare.py) 会在精度变更后重启会话。

## 逐题独立回放

[历史与挑战输入探针](check_history_cache.py) 用[验收脚本](assurance.py)同一组输入，每题使用全新虚拟机。它在开、关插件两种状态下检查求值返回值、计时和堆数据，并与已有 CSV 中的逐题答案核对。只有一条通用矩阵乘法需要先赋值，单独重放完全相同的前缀并减去它的累计计数，因此这组计数只包含待测表达式。每一项求值都会清空模型状态。

```sh
old="$baseline/.build/optimized"
python3.12 -B tests/sh4/assurance.py --baseline "$old" --jobs 4 --corpus .build/history.csv
python3.12 -B tests/sh4/check_history_cache.py --baseline "$old" --csv .build/history.csv --work .build/history-events --out .build/history-cache.json --qemu "$TOOLS_DIR/bin/qemu-system-sh4eb" --include "$TOOLS_DIR/include"
```

如上文使用自备 QEMU，请传入对应二进制和插件头文件目录。每题原始计数、分组和合计写在输出中。工作目录按输入 CSV、两套程序与驱动、脚本、探针和 QEMU 的摘要分开。需要从头测量时指定空的工作目录。

## 条件分支

按 [Renesas SH-4A 软件手册表 3.8](https://www.renesas.com/en/document/mas/sh-4a-software-manual#page=59) 解码大端 `BT`、`BF`、`BT/S` 和 `BF/S`。分支目标等于分支地址加 4 再加两倍有符号 8 位位移。带延迟槽的分支先检查下一条指令是否位于分支地址加 2 处，再用后继地址判定去向。两个去向相同时只记入 `same_successor`。目标与顺序地址均不匹配、延迟槽不符或还有未决分支时，探针拒绝本次结果。探针需要 64 位主机。

- `resolved` 只计可辨认的条件分支。无条件跳转、调用和返回不在此分母中。
- 静态模型假设向后跳转、向前顺序执行。动态模型按 `(PC >> 1) & (容量 - 1)` 索引 256、1,024 或 4,096 项二位饱和计数器。每次求值开始时初始化为弱不跳转。方向正确率为 `1 - 误判次数 / resolved`。
- 这三个容量只用于检查地址冲突的敏感性。计算器的实际预测器、流水线停顿和失误代价没有在此测出。

## 口径和限制

- 按每份链接符号表找到最外层 `set_abort` 与 `clear_abort`，进入时清空模拟缓存，退出时停止记录。每个普通表达式必须恰好对应一次完整区间。只统计从主程序或 AC2 代码段执行的指令，排除解析、打印以及驱动和 OS 内部的访问。
- [Renesas SH‑4A 软件手册第 8 章](https://www.renesas.com/en/document/mas/sh-4a-software-manual#page=181) 描述了四路组相联和 32 字节缓存行。这里分别模拟 8、16、32 KiB 指令缓存与数据缓存，使用虚拟地址、独立的 LRU 替换以及写未命中时分配或绕过两种策略。
- JSON 的 `reads` 和 `writes` 按缓存行计数，跨行操作分别计入。默认数据命中率等于 `1 - data_misses / (reads + writes)`，指令命中率等于 `1 - instruction_misses / instructions`。每组的 D、I 和 no-allocate 数值是未命中次数的相对变化。写绕过时所有未命中的写仍计入未命中。比较时应同时看访问次数、未命中次数和命中率。
- 这是对地址局部性的估算。实际设备的 MMU 映射、替换策略、系统活动和内存等待时间可能不同。虚拟机计时与缓存模型互相独立，两者都不能直接给出真机加速比。
