# Cas50 计算内核的形式化验证

在仓库根目录运行以下命令。完整验证使用 Python 3.12、CBMC 工具集（含 `goto-cc` 和 `goto-instrument`）、Z3 和 Lean 4。验证过程中不访问计算器。

```sh
python3.12 -B tools/build.py --vm optimized
python3.12 -B tests/formal/verify.py --lean --sh4 .build/optimized --out .build/proofs.json
```

[验证入口](verify.py) 为每个函数单独运行 CBMC，采用 32 位大端 ILP32 模型。它检查断言、数组下标、指针、有符号溢出、除数和位移量，开启循环展开断言。求解失败、超时、未知、缺少预期断言或出现反例都会让命令失败。可用 `--jobs 1` 降低主机峰值内存。单个 CBMC 任务默认限时 420 秒，繁忙主机可以用 `--timeout 1800` 调整。正向证明和反向测试使用相同的时限，展开边界和断言保持不变。JSON 中记录工具版本、输入文件摘要、检查编号、代数引理和反向测试结果。不同版本的 CBMC 可能产生不同数量的检查。

[化简的证明范围和复验步骤](SIMPLIFY.md) 列出了结构归纳、循环合约、生产代码和模型之间的对应关系。可用 `--lean /path/to/lean` 指定可执行文件。省略 `--lean` 会跳过 Lean，并在报告中把相应定理数量记为零。

[求解器的证明与低内存复验](SOLVE.md) 说明了读行前的形状检查、结果矩阵构造、递归预算以及实根的符号分支。[SH4 缓存复测](../sh4/CACHE.md) 另行记录实际访存和模型假设。

## 直接检查的代码

### 控制台历史

[控制台分段](../../src/ui/console_token.inc) 使用 128 字节临时数组。短段直接复制，长段在完整字符处暂停，留出终止符空间。[CBMC](console_token.cpp) 对任意 32 位剩余长度以及每步任意一或二字节的字符宽度验证源下标、复制上界、末尾零和严格推进。假定调用方给出有效的输入范围，复制接口满足合约。SH4 测试还逐字节检查传给系统绘制函数的 50 种输入片段，覆盖长空格、数字、名称、引号和双字节字符。

[换行实现](../../src/ui/console_history.inc) 把编辑缓冲区借给最后一行。更早的每行单独拥有一块由 `console_malloc` 分配的存储。64 个槽位可保存 63 条历史行，余下一个用于编辑。历史满时，长度不超过 255 字节的行可以连同终止符写进移出的最旧缓冲区。更长的行先申请新空间，成功后才释放被替换的缓冲区。只平移保留行，编辑缓冲区不参与移动。

[CBMC](console_history.cpp) 编译实际换行函数。模型检查完整的行号范围、任意保留行、无效状态、行长度、分配失败、释放次数、草稿和光标。假定输入已终止，历史行独占有效缓冲区且容量至少为 256 字节。字符宽度、分配和内存复制采用接口合约。内存移动另由 [memory.c](../../src/runtime/memory.c) 的检查覆盖。[Lean](Pools.lean) 对任意有限次追加、复用、替换或拒绝证明缓冲区计数守恒。满之后成功分配次数与释放次数相同，实际字节数可随行长变化。

[SH4 探针](../sh4/history.inc) 逐行比对滚动后的字符、类型和位置，实际压低可用内存并拒绝一次扩容后重试，另查 255、256、2047 字节与不完整字符。[求解器回放](../sh4/decimal_checks.py) 连续从控制台输入 128 次，核对历史、显示、后续计算和稳定状态下的堆占用。上述检查覆盖追加及滚动，未穷举任意脚本、编辑操作或系统异常。

### 计算内核

| 代码与验证入口 | 覆盖的性质及前提 |
| --- | --- |
| [无符号多字乘加](../../src/runtime/libbf_limb.inc) · [单字](limb.c) · [循环](limb_span.c) | CBMC 以大端 32 位字检查 C 分支的高低位、同址读写和相邻字不变。对所有可寻址的字数分别归纳前缀和四字循环，检查每步下标、操作数、进位传递、终止与零长度。循环观察器以任意高位替代已验证的单步运算。 |
| [固定槽](../../src/cas/cas_bounds.h) · [pool.c](pool.c) | 任意占用位图与合法起始游标。最多 64 个 32 位字。分配选最低空位，耗尽时保持可恢复。释放仅改变对应位，拒绝槽内偏移、越界偏移和重复释放。每个实际池分别验证。适配器的模型仅构造首槽空闲或游标耗尽的目标池，展开 3 次且检查截断。任意位图和游标的独立检查仍展开 66 次。16、20、32、48、160 字节的步长与组数必须匹配固件定义，20、48、160 字节槽的乘法寻址与直接除法核对。 |
| [缓冲区](../../src/cas/cas_buffers.inc) · [引用对象](../../src/cas/cas_owners.inc) · [cache.c](cache.c) | 对任意请求大小检查 16、32、48、160 字节缓冲区的申请、原地缩放、跨档迁移与堆回退。验证 20 字节固定对象的选池和归还。迁移时选取任意已占用的源槽，目标各档独立取有空位或已满，检查复制源、目标、长度和释放时机。 |
| [表达式赋值](../../src/cas/cas_assign.inc) · [gen_owner.cpp](gen_owner.cpp) | 直接检查持有新引用、复制再释放旧引用的顺序。模型允许两项共享对象、自赋值、源项来自旧对象的子项、静态引用和即时值。以两个字段表示位拷贝，析构回调观察释放的标签、引用数及子项。 |
| [求解器](SOLVE.md) · [solve_contracts.py](solve_contracts.py) | 检查方程预处理前的结构遍历、分支和空间计数、矩阵形状、结果发布和中断恢复。完整证明边界见专题。 |
| [引用赋值](../../src/cas/cas_index_assign.inc) · [index_owner.cpp](index_owner.cpp) | 对指针表示的多项式索引，验证自赋值和共享引用不改计数，替换时只归还最后一个旧引用。假定有效的活动计数在 1 至 2²⁹ 之间，检查止于传给 `delete` 的指针。 |
| [比较](../../src/cas/cas_equal.inc) · [遍历](../../src/cas/cas_visit.inc) · [equality.cpp](equality.cpp) | 覆盖两项各 256 个标签的分派，名字、递归比较与重载结果采用抽象值。另检查双整数参数的长度、标签和子类型，以及支持程序名与普通模式下的标识符准入。 |
| [边界与引用计数](bounds.c) | 检查静态对象的负计数、最后一次释放、持有子引用再释放父对象的计数不变量。还检查栈地址区间、资源阈值、深度计数、查找区间、令牌转换、切片起点及每一步、字符串容量、点积范围与求导预算。 |
| [分数入口](../../src/cas/cas_fraction_dispatch.inc) · [fraction_dispatch.cpp](fraction_dispatch.cpp) | 检查整数组件、子类型、非标准分数的回退和减除次序。`dispatch_order` 抽象约分与窄化的成功条件，`dispatch_domain` 接入实际乘积与窄化检查，核对零除数、溢出和失败时输出不变。 |
| [精确分数](../../src/cas/cas_exact.h) · [exact.c](exact.c) · [exact_loop.c](exact_loop.c) | 对任意 32 位分量验证输入检查、同分母加减、64 位交叉乘积、窄化及拒绝时输出未改。排除零分母和 `INT_MIN` 后，用循环合约验证整个约分过程的范围和递减性。保留 −31 至 31 的端到端展开检查。 |
| [多项式乘法](../../src/cas/cas_product.h) · [合并同类项](../../src/cas/cas_collect.inc) · [product.c](product.c) | 对角线区间、配对唯一性、容量、四维指数打包与逐行归并。验证指数相加不串位、游标不越界和系数上界。对长度不超过 6 的任意升序键和绝对值不超过一百万的整数系数，核对压缩顺序、零项消除和系数和。 |
| [数值行](../../src/cas/cas_plain.inc) · [plain.c](plain.c) | 对任意请求长度和任意观察位置，证明接受的行有 1 到 2,048 项且只包含无引用的整数或双精度数。SH4 驱动另验重复行的独立存储、子类型和位拷贝。 |
| [矩阵行](../../src/cas/cas_row.inc) · [系数遍历](../../src/cas/cas_row_terms.inc) | [行宽归纳](row_span.c) 检查前缀和四列分组依次覆盖每一列。[系数归纳](row_terms.c) 观察任意非零项恰好参与一次。[单元格](row_cell.c) 验证读写和传参，[乘加](row_arithmetic.c) 按范围条件检查有符号运算。 |
| [双列点积](../../src/cas/cas_row_pair.inc) | [列选择](row_columns.c) 与[游标归纳](row_pair.c) 分别核对奇数列前缀、第二列的复用、每行两个相邻下标和中断返回。Lean 的 `zero_product`、`wide_sentinel` 证明零乘积及中断标记的取值边界。 |
| [复制与移动](../../src/runtime/memory.c) · [buffers.c](buffers.c) | 对 24 字节缓冲区内所有合法长度、对齐和偏移检查字节、返回指针和重叠移动。对 4 字节对齐且互不重叠的 16、32、48、160 字节迁移，额外检查实际复制函数中任意源字、目标字和未写后缀。 |
| [字形像素](../../src/ui/mathpixels.h) · [pixels.c](pixels.c) | 检查全部 256 种压缩字节的大端像素顺序，验证把覆盖率乘 5 提到两次插值之前的等价性，最终调色板下标介于 0 和 15。 |

[Lean 多字证明](Exact.lean)以低位在前的任意长字对列表为输入，证明输出长度和数值恒等式。设基数为 B，每个字均小于 B。乘积加上传入进位至多为 B² − B，所以第一次高位加法后进位为零。再加上原目标字至多为 B² − 1。若两片存储有重叠，列表对应顺序读到的值。将输入理解为运算前的两个完整整数，还要求写入不能改变后续未读源字。

[机器码检查器](sh4_limb.py)在装入的 G3A 代码区定位 `mp_add_mul1`，核对 ELF 字节、前缀、位移、跳转延迟槽、下一字的进位寄存器与写回次序。按 [Renesas SH-4A 软件手册的 ADDC](https://www.renesas.com/en/document/mas/sh-4a-software-manual#page=227) 与 [DMULU.L](https://www.renesas.com/en/document/mas/sh-4a-software-manual#page=259) 语义，Z3 对五处乘加序列检查全部有效乘积的包围区间、任意输入进位和任意原目标字。反向检查包含实际可由 32 位乘积得到的算术反例，以及对指令布局和操作数的破坏。内联汇编的提前写入约束和被修改的寄存器遵循 [GCC 7.3 扩展汇编接口](https://gcc.gnu.org/onlinedocs/gcc-7.3.0/gcc/Extended-Asm.html)。编译器若改变寄存器分配或指令布局，需要重新审查。此检查假设指针有效，仅覆盖对应内核。

[大整数虚拟机对照](../sh4/check_limbs.py)用 Python 整数乘法和整数平方根核对双端完整结果，包含连续进位、不同字数、正负混合、抵消以及完全平方数。所选乘积不触及 FFT 切换阈值。主机可以另运行 `python3.12 -B tests/run-native.py` 检查 32 位和 64 位字实现。

观察位或观察字节由求解器自由选取。对每一个这样的选择均成立的结论覆盖整个相应数组。分配与释放的单步证明以游标之前所有组已满为不变量。[Pools.lean](Pools.lean) 对任意长度的合法操作序列证明槽和分配句柄的对应关系、复制期间源和目标同时有效、迁移失败保留状态、其他句柄不受影响以及不同槽的地址分离。一个分配句柄可以由多个表达式共享。该模型假定释放请求来自当前所有者，不能检测已经归还的陈旧指针。

## 数学论证如何连接实现

[identities.py](identities.py) 逐条向 Z3 发送整数或实数公式，先确认假设可满足，再询问假设成立而结论不成立的模型。必须依次得到 `sat`、`unsat` 才接受。程序用代数恒等式验证局部推理，下面的归纳说明这些步骤如何组合。

1. [Exact.lean](Exact.lean) 的 `Fast` 只包含每一步都满足机器范围及非零分母条件的表达式。对任意深度的有限树，`expression_normal_form` 证明逐步约分和用无界整数构造整棵树的分子、分母后再约分，得到同一对整数。`mixed_order` 只对普通整数和分数的加法、乘法允许交换顺序。
2. `factor_twos` 和 `split_unique` 证明正整数的二次幂因子与奇数部分唯一。`odd_step` 证明保留较小奇数、去除两数之差的全部二次幂因子不改变最大公约数。`odd_correct` 按两数之和递减归纳，`common_correct` 还原共同的二次幂因子并覆盖零输入。`Int.tdiv` 对应 C 有符号整数向零截断。`reduce_exact`、`normal_form`、`unique` 和 `idempotent` 分别证明非零倍数关系、正分母和互素、规范结果唯一以及重复约分不变。

   对多项式，`pair_in_range` 和 `pair_once` 证明每个乘积恰好出现在一个对角线位置。`run_sum` 与 `collect_exact` 证明按相同幂分组的任意有限整数系数序列，左折叠后删去零和仍保留每个幂的系数。分组由排序提供。重载算术和排序器本身没有纳入此证明。

3. [Matrix.lean](Matrix.lean) 的 `drive_exact` 证明跳过零项和合并相邻非零项不改变点积。若共享维度 n 及两输入绝对值上界 A、B 满足 nAB ≤ 2,147,483,647，则每个前缀的绝对值至多为其长度乘 AB。`single_safe`、`pair_safe` 给出机器乘法、两项相加和累加所需的局部界。若 32 位条件不满足，`wide_guard` 用两个 32 位乘积与进位验证 nAB ≤ 2⁶³−1 的判定，`wide_safe` 证明每个前缀仍在有符号 64 位范围。`skip_inert` 证明从有限向量中跳过不改变遍历状态的项会保留最终状态。
4. 取整积分把实数写成 n+f，其中 n 为下取整，0≤f<1。分别检查单段斜率与跨整数点的连续性。对分块余数还检查跨块衔接。换元、指数极点和三角公式均在各自前提下验证。已知函数的导数、极限、三角加法公式和特殊积分的解析结论属于数学前提。
5. 令 `s=sin(u)`、`c=cos(u)`。在实数单位圆上，`periodic_root` 和 `periodic_slope` 验证主平方根为绝对值，且非零时商化为符号函数。交换 s、c 适用于另一项。`periodic_contact` 结合二倍角公式证明两个折点集合互斥。`periodic_join` 和 `periodic_cancel` 比较左右斜率，分别处理另一项光滑和相同内函数两种情形。`periodic_stationary` 用二次余项界验证驻点处的差商估计。这里以主值复合函数分段线性、每段斜率的绝对值为 1，及实多项式驻点的二次余项界为前提。

[SH4 对照程序](../sh4/assurance.py) 用有理数表示以 π 为单位的角度和函数值。它在精确三角波上取左右差商，独立检查求导、定点代入和手动化简。另验证角度制、百分度制、复数模式、已赋值变量与积分分段。浮点近似无法可靠地判定恰好落在折点。

验证脚本在临时目录中引入错误，例如漏设占用位、错误移动游标、改变负号、提前归还迁移失败的槽。若相应断言无法发现错误，验证失败。源码不会被改动。

## 边界与复验

各层证明通过列出的前置条件和后置条件衔接。Lean 检查无界数学模型，CBMC 检查 C/C++ 辅助函数，Z3 另验代数引理。加上 `--sh4 .build/optimized` 时，另行核对[上下文查找的 SH4 分派指令](sh4_lookup.py)和[矩阵点积的进位链](sh4_product.py)。后者逐字节比对 ELF 与 AC2，核对 `mmult` 和 `cas_wide_pair` 内的带符号乘法、寄存器、栈槽、循环跳转、中断检查与延迟槽。按 [Renesas SH-4A 手册](https://www.renesas.com/en/document/mas/sh-4a-software-manual#page=55) 的指令语义，在操作数已正确读入的前提下，由 Z3 对任意 64 位乘积与累加器验证单列及双列各自的 `ADDC` 进位链。改变高半部进位或读取错误的乘积半部都必须产生反例。其余编译产物及从全部 C++ 到 Lean 的翻译仍在证明范围之外。矩阵检查要求有效且等宽的输入行、独立的输出、正确的元素界及零初始化。普通 Giac 大数回退、整套符号改写、任意程序的终止性、浮点库精度、通用堆实现和实体设备行为均在这些结论之外。低内存和深度保护属于在现有检查点执行的防护，不能保证所有资源耗尽路径都能恢复。

```sh
python3.12 -B tools/build.py --vm optimized
python3.12 -B tools/check-resources.py --report .build/resources.json
python3.12 -B tests/run-pool.py
python3.12 -B tests/sh4/check_kernels.py --rounds 128 --out .build/kernels.json
python3.12 -B tests/sh4/check_simplify.py --rounds 128 --out .build/structural.json
python3.12 -B tests/sh4/solve_checks.py --out .build/solve.json
python3.12 -B tests/sh4/check_solve_pressure.py --out .build/pressure.json
python3.12 -B tests/sh4/assurance.py --corpus .build/corpus.csv
python3.12 -B tests/sh4/history_math.py .build/corpus.csv --out .build/history.csv
python3.12 -B tests/sh4/tests.py
python3.12 -B tests/sh4/display.py --out .build/screens
```

[内核联调](../sh4/check_kernels.py) 用 Python 分数和整数逐项独立对照。专用命令在实际固件中创建和销毁对象，并在独立虚拟机里制造扩容失败、矩阵行分配失败和化简期间的堆碎片。`tests/run-pool.py` 使用主机地址与未定义行为检查器，另核对实际槽适配器在反复扩缩容后的数据及位图状态。

历史答案核对需要 mpmath。逐题结果区分文字一致、整理系数与顺序后同形、定积分数值采样、原函数数值求导。后两种使用 55 位十进制工作精度，跳过不在可计算域的点，每题至少取得三个有限样本。采样不证明全域等价或收敛性。48 道挑战题在历史批次中检查返回和恢复，数学对照以独立的专项检查为准。

与基线比较时，基线固件和驱动必须对应。若旧构建没有 `@profile`，可在旧构建目录中用当前版测试驱动重新链接两个 VM 文件。以下命令保留旧 ELF、G3A 和 AC2。环境中需有对应的交叉工具。

```sh
VM_DIR="$PWD/tests/sh4"
export PATH="$PWD/toolchain/macos/bin:$PATH"
gmake -C "$BASE_BUILD" -f Makefile -f "$VM_DIR/Makefile" VM_DIR="$VM_DIR" \
  CASIOLOCAL="$PWD/toolchain/macos/sh3eb-elf" -o khicasen.elf \
  vm-khicas50.bin vm-khicas50.os.bin
python3.12 -B tests/sh4/assurance.py --baseline "$BASE_BUILD" --corpus .build/corpus.csv
python3.12 -B tests/sh4/check_products.py --baseline "$BASE_BUILD" --out .build/products.json  # SymPy
python3.12 -B tests/sh4/check_kernels.py --baseline "$BASE_BUILD" --repetitions 5 --rounds 128 --out .build/kernels.json
python3.12 -B tests/sh4/check_simplify.py --baseline "$BASE_BUILD" --rounds 128 --out .build/structural.json
python3.12 -B tests/sh4/compare.py --baseline "$BASE_BUILD" --repetitions 5 --csv .build/general.csv
python3.12 -B tests/sh4/compare_integrals.py --baseline "$BASE_BUILD" --steps --csv .build/integrals.csv
python3.12 -B tests/sh4/compare_views.py --baseline "$BASE_BUILD" --out .build/preview.csv
```

求值计时来自 SH4 虚拟时钟。分配次数只统计通用堆，固定池复用不计作堆分配。栈水位通过对预填充字的读取测得，覆盖解析、求值和打印。它反映本次执行触及的位置，无法给出所有执行的栈上界。
